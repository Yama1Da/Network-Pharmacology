"""可达性恢复基准 + w(R) 标定网格(方案 §3.3 B7 定稿版;清单 §1.7,队友实现;
产出负责人复核签字后才进参数快照)。

真值纪律:定点靶点来自 **1.10 精选 CSV**(硬闸——不收临时手填清单);
"待定/否决"行不计入真值(宁缺毋滥)。非定点 = **同药**其余有活性明细的靶点
(陷阱#1:拿别的药的靶点当对照会让 AUROC 虚高到没有意义)。

输入口径(2026-12-12,负责人选 A):个案读**一期 merged 靶点缓存**——生产三处
调用点喂给 compute_reachability 的同一张表(ChEMBL 经黑名单/pChEMBL 阈值/佐证
过滤后并入 DGIdb)。此前读原始 ChEMBL 缓存:黑名单在标定里从不生效(实测
metformin 322 行含 LMNA/GMNN/CYP),标定量的不是生产管线。RWR 基线种子 =
merged 表全部基因,与生产 run_network_tests_task 的 drug_seeds 同源同参数。

标定硬性项(§1.7,2026-11-27 负责人核可,全部落进本文件):
  1. w_unknown 网格必测五点 {0.3, 0.4, 0.5, 0.7, 1.0}——1.0 = demote-only
     对照(缺失证据不奖励);定稿初值 0.5 维持运行,网格选出更优值仍须
     负责人复核签字才改(B3 协议不变,网格点不落 config,§5.2);
  2. ΔRecall 按判档覆盖率分层报告(高覆盖药组 vs 低覆盖药组,中位数切分,
     阈值可传参)——权重有效性 ∝ 判档覆盖率,混层平均会掩埋低覆盖失真;
  3. metformin 低覆盖失真工况 = 验收必测点(少数判档记录对大量 unknown 的
     分数碾压,把机制靶点挤出 Top-K)——网格必须证伪或收敛该工况,否则
     加权排序降级 demote-only。

边界敏感性对照表(方案 §3.2;负责人 2026-12-13 定:只进标定输出,作为一张表):
备选可达边界取 config.R_SENSITIVITY_BOUNDS(R≥3 / R≥9 两档),个案内重分箱复用
reachability.boundary_sensitivity(R 值与边界无关,只重分箱不重算),sensitivity_table
汇成"药 × 边界"一张表,落 sensitivity_table.csv。它只报告档位随边界的变动——
不改主定义(R≥1)、不参与网格扫描与任何指标、不进网页产品。

隔离纪律(§5.1/§5.2):标定集/测试集 = 精选药按**药物级** 70/30 切分
(一切隔离以药物为单位,不以记录为单位);分层维度 = 治疗类别(CSV 无类别
列时如实单层切分,不臆造);切分种子固定、清单进快照;网格扫描**只在标定
药组**上跑——测试集指标只允许走一次正式版(include_test 显式旗标 +
experiments.log 记录,§5.2-4)。

指标(§5.1-3,全部 sklearn/scipy 现成函数):AUROC(定点 vs 非定点的 R 区分度)、
Mann-Whitney U p(陷阱#2:R 分布严重偏态,不要 t 检验)、ΔRecall@K(暴露加权
前后,加权口径复用 reach_compare.build_reach_compare——产品同款 score×w,
禁止复制实现)。
"""

import argparse
import json
import logging
import os

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from sklearn.metrics import roc_auc_score

logger = logging.getLogger(__name__)

# v1→v2(2026-12-13):标定结果增 sensitivity 表(边界敏感性对照,落
# sensitivity_table.csv);v1 的旧 summary.json 没有这一张,据此区分新旧标定产出。
BENCHMARK_SCHEMA = "reachability_benchmark.v2"
# §1.7 硬性项#1:网格在跑标定之前预登记(§5.2-1),跑完不得增删候选
W_UNKNOWN_GRID = (0.3, 0.4, 0.5, 0.7, 1.0)
W_UNKNOWN_DEMOTE_ONLY = 1.0
BASE_WEIGHTS = {"reachable": 1.0, "partial": 0.6,
                "unknown": 0.5, "unreachable": 0.2}  # B3 定稿初值
_DECISION_PASS = ("确认", "y", "yes")


# ---- 真值适配(1.10 CSV,硬闸) ----

def parse_targets_cell(cell) -> list[str]:
    """机制靶点格解析:逗号/分号/空格分隔,统一大写去空。"""
    import re

    raw = str(cell or "").strip()
    if not raw or raw.lower() in ("na", "待定", "none"):
        return []
    return [t.strip().upper() for t in re.split(r"[,;、\s]+", raw) if t.strip()]


def load_curated_csv(path: str) -> dict:
    """1.10 精选 CSV → {drug: 定点基因集合}。仅 decision ∈ _DECISION_PASS 的
    行计入真值(待定/否决宁缺毋滥,§1.10-2);# 注释头按一期约定跳过。
    读取必须用工具侧 read_rows(行级跳 #)——禁用 pandas comment="#"：label_section
    的值本身含 "#<setid>#43679-0"，字符级截断会把 decision 之后的列全吞掉
    （bug 台账 A11 同款坑，2026-11-30 标定首跑即被真值闸拦截而暴露）。"""
    from WY.tools.dailymed_curate import read_rows

    rows = read_rows(path)
    df = pd.DataFrame(rows)
    need = {"drug", "label_mechanism_targets", "decision"}
    missing = need - set(df.columns)
    if missing:
        raise RuntimeError(f"1.10 CSV 缺列: {sorted(missing)}(校验器应已拦)")
    df["decision"] = df["decision"].astype(str).str.strip().str.lower()
    curated: dict[str, set] = {}
    for _, r in df.iterrows():
        if r["decision"] not in _DECISION_PASS:
            continue  # 待定/否决不计入真值(宁缺毋滥,§1.10-2)
        drug = str(r["drug"]).strip()
        genes = parse_targets_cell(r["label_mechanism_targets"])
        if drug and genes:
            curated.setdefault(drug, set()).update(genes)
    if not curated:
        raise RuntimeError("1.10 CSV 无确认行,真值为空(宁缺毋滥,拒绝跑标定)")
    return curated


# ---- 药物级隔离(§5.1-2:一切隔离以药物为单位) ----

def assert_drug_isolation(calib_drugs, test_drugs) -> None:
    overlap = sorted(set(calib_drugs) & set(test_drugs))
    assert not overlap, (
        f"药物级隔离被破坏: {overlap[:5]} 同药跨标定/测试两侧(§5.1-2)")


def split_drugs(drugs, *, test_frac: float = 0.3, seed: int = 0,
                strata: dict | None = None) -> dict:
    """药物级 70/30 切分(固定种子;分层维度=治疗类别,strata 缺失时单层
    切分并如实注记);切分清单整体返回(进参数快照,§5.1-2)。"""
    drugs = sorted({str(d).strip() for d in drugs})
    if strata:
        groups: dict[str, list] = {}
        for d in drugs:
            groups.setdefault(strata.get(d, "unknown"), []).append(d)
    else:
        groups = {"all": list(drugs)}
    rng = np.random.default_rng(seed)
    calib, test = [], []
    for _cat, members in sorted(groups.items()):
        members = sorted(members)
        rng.shuffle(members)
        k_test = max(1, int(round(len(members) * float(test_frac)))) if members else 0
        test += members[:k_test]
        calib += members[k_test:]
    assert_drug_isolation(calib, test)
    return {"calib": sorted(calib), "test": sorted(test),
            "stratified": bool(strata), "seed": int(seed)}


# ---- 指标(陷阱#2:MWU,不要 t 检验;AUROC 用 sklearn) ----

def auroc_mwu(rows: pd.DataFrame, *, r_col: str = "r_value",
              cur_col: str = "is_curated") -> dict:
    """定点 vs 非定点的 R 区分度:AUROC + Mann-Whitney U 单侧 p。
    任一侧空 → None 如实缺报。"""
    cur = rows.loc[rows[cur_col].fillna(False), r_col].dropna()
    non = rows.loc[~rows[cur_col].fillna(False), r_col].dropna()
    if len(cur) == 0 or len(non) == 0:
        return {"auroc": None, "mwu_p": None, "n_curated": int(len(cur)),
                "n_noncurated": int(len(non))}
    auc = float(roc_auc_score(rows[cur_col].fillna(False), rows[r_col]))
    stat, p = mannwhitneyu(cur, non, alternative="greater")
    return {"auroc": auc, "mwu_p": float(p), "n_curated": int(len(cur)),
            "n_noncurated": int(len(non))}


def recall_at_k(ranked: list[str], curated: set, k: int) -> float:
    """Recall@K:排名前 K 里命中定点基因的比例;分母 = 定点∩排名全域
    (排名外的定点基因单独立账不入分母)。"""
    in_rank = curated & set(ranked)
    if not in_rank:
        raise RuntimeError("定点基因与排序全域无交集(检查靶点缓存/真值)")
    top = ranked[:max(1, int(k))]
    return float(len(set(top) & in_rank) / len(in_rank))


# ---- 药个案(复用 compute_reachability 与 build_reach_compare,禁止复制) ----

def load_drug_targets_cache(drug: str):
    """同药 merged 靶点缓存(一期整合产物;缓存命中即用,缺失返回 None 由调用方
    skip 记账,不联网——批量补缓存走一期分析链路 get_drug_targets_merged)。
    口径对齐生产(2026-12-12,负责人选 A):与 retrieve/analysis 喂给
    compute_reachability 的同一张表;文件名带 TARGET_FILTER_VERSION 前缀,
    过滤规则升级后只认当前版本(旧版本 merged 自然读不到)。"""
    from WY import config
    from WY.core.caching import open_named_csv_cache

    _p, cached = open_named_csv_cache(
        config.MERGED_CACHE_DIR, config.MERGED_DRUG_PREFIX, drug,
        label=f"merged drug targets for '{drug}'")
    return cached


def drug_case(ctx, drug: str, curated: set, *,
              species: str = "Human",
              baseline_seed_scores: dict | None = None) -> dict | None:
    """单药个案:同药 merged 靶点缓存 → compute_reachability(逐靶点 R/档)→
    定点 vs 非定点的 R 区分度(AUROC+MWU)→ build_reach_compare 的
    等权/加权双排序底稿。非定点 = 同药其余有活性明细的靶点(陷阱#1)。
    RWR 基线种子 = merged 全部基因(大写去重),与生产 drug_seeds 同源;
    生产侧多传的 annotate(疾病基因标注)只附加非种子行标注,不改种子得分。
    另带 drug_tier(主定义药级档)与 sensitivity(各备选可达边界下的重分箱,
    方案 §3.2 边界敏感性对照;个案内一次算好,供 sensitivity_table 汇总)。"""
    from WY.core import reachability as rch
    from WY.core.network_algorithms import run_rwr_cached
    from WY.core.reach_compare import build_reach_compare

    targets = load_drug_targets_cache(drug)
    if targets is None or targets.empty:
        logger.warning("跳过 %s:merged 靶点缓存缺失(不联网补抓)", drug)
        return None
    res = rch.compute_reachability(targets, drug)
    detail = res["targets"]
    rows = detail[detail["r_value"].notna()].copy()  # 判档行;未判档如实不计入区分度
    rows["is_curated"] = rows["gene"].isin(curated)
    metrics = auroc_mwu(rows)
    tiers = {r["gene"]: r["tier"] for r in detail.to_dict("records")}
    if baseline_seed_scores is None:
        seeds_in = sorted({str(g).strip().upper() for g in
                           targets["approvedSymbol"].dropna()})
        rwr = run_rwr_cached(seeds_in, species=species)
        baseline_seed_scores = ({r["gene"]: r["score"] for r in rwr["seeds"]}
                                if rwr.get("ok") else {})
    comp = build_reach_compare(baseline_seed_scores, tiers)
    coverage = (res["n_computed"] / res["n_targets"]) if res["n_targets"] else 0.0
    return {"drug": drug, "rows": rows, "tiers": tiers,
            "seed_scores": baseline_seed_scores, "compare": comp,
            "coverage": float(coverage), "metrics": metrics,
            "n_targets": int(res["n_targets"]),
            "n_computed": int(res["n_computed"]),
            "drug_tier": res["tier"], "sensitivity": rch.boundary_sensitivity(res)}


def _recall_from_compare(comp: dict, curated: set, k: int,
                         col: str) -> float | None:
    """排序全域与真值无交集 → None（该药本轮不可判卷,调用方跳过并立账,
    不炸整批——真值对而预测数据缺（如 glimepiride 的 ABCC8/KCNJ11 不在
    ChEMBL 缓存）是数据现实,不是异常;有交集照常 Recall@K。"""
    ranked = list(comp["rows"].sort_values(col)["gene"])
    if not (curated & set(ranked)):
        return None
    return recall_at_k(ranked, curated, k)


def grid_scan(cases: list[dict], curated_map: dict, *, k: int = 100,
              grid=tuple(W_UNKNOWN_GRID),
              coverage_threshold=None) -> pd.DataFrame:
    """w_unknown 网格扫描(硬性项#1):每个网格点**按该点权重重建加权重排**
    (build_reach_compare,产品同款 score×w)——不得复用默认权重的一次性
    compare(首版真 bug:网格全走默认权重,ΔRecall 恒 0,手算测试当场抓住);
    ΔRecall@K = 加权后 recall − 等权前 recall;按判档覆盖率分层(硬性项#2,
    中位数切分,阈值可传参——显式传则用之,复核点)。网格点不落 config(§5.2)。"""
    from WY.core.reach_compare import build_reach_compare

    if not cases:
        raise RuntimeError("无可用药个案(检查 ChEMBL 缓存与 RWR 缓存)")
    covers = sorted(c["coverage"] for c in cases)
    thr = (float(coverage_threshold) if coverage_threshold is not None
           else float(np.median(covers)))
    rows = []
    for w_unk in grid:
        weights = {**BASE_WEIGHTS, "unknown": float(w_unk)}
        for stratum, pick in (("high", lambda c: c["coverage"] >= thr),
                              ("low", lambda c: c["coverage"] < thr),
                              ("overall", lambda c: True)):
            deltas, before, after = [], [], []
            skipped = []
            for c in cases:
                if not pick(c):
                    continue
                curated = curated_map.get(c["drug"], set())
                if not curated:
                    continue
                comp = build_reach_compare(c["seed_scores"], c["tiers"],
                                           weights=weights)
                rb_rank = _recall_from_compare(comp, curated, k, "rank_before")
                ra_rank = _recall_from_compare(comp, curated, k, "rank_after")
                if rb_rank is None or ra_rank is None:
                    # 真值基因不在排序全域(预测数据缺该靶点记录)——个案跳过立账,
                    # 不炸整批(数据现实非异常;清单进 summary 供负责人复核)
                    skipped.append(c["drug"])
                    continue
                before.append(rb_rank)
                after.append(ra_rank)
                deltas.append(ra_rank - rb_rank)
            if skipped:
                logger.info("网格 w_unknown=%s 分层 %s: 跳过不可判卷药 %s",
                            w_unk, stratum, skipped)
            if deltas:
                rows.append({"w_unknown": float(w_unk), "stratum": stratum,
                             "n_drugs": len(deltas),
                             "recall_before": float(np.mean(before)),
                             "recall_after": float(np.mean(after)),
                             "delta_recall": float(np.mean(deltas))})
    logger.info("w_unknown 网格扫描完成: %d 点 × 3 分层", len(grid))
    return pd.DataFrame(rows)


def metformin_case(cases: list[dict], curated_map: dict, *,
                   k: int = 3,
                   grid=tuple(W_UNKNOWN_GRID),
                   mechanisms=("SLC22A1",)) -> dict:
    """metformin 低覆盖失真工况(硬性项#3,验收必测):逐网格点检查机制靶点
    是否回到 Top-K;无任何网格点收敛 → 加权排序降级 demote-only 建议
    (w_unknown=1.0),交负责人签字(§1.7 硬性项#3)。
    mechanisms 默认=基因符号口径 SLC22A1（清单 §1.7 写的 OCT1 是同一基因的
    蛋白名——2026-11-29 实跑确认 RWR 全域只含基因符号,双写会假阴性永不收敛;
    机制子集可传参扩展）。"""
    from WY.core.reach_compare import build_reach_compare  # 复用纪律:产品同款加权

    case = next((c for c in cases if c["drug"].lower() == "metformin"), None)
    if case is None:
        return {"ok": False, "reason": "no_metformin_case",
                "note": "标定药组无 metformin 个案,工况必测点未覆盖(须补)"}
    curated = curated_map.get("metformin", set()) | set(mechanisms)
    rows = []
    for w_unk in grid:
        weights = {**BASE_WEIGHTS, "unknown": float(w_unk)}
        comp = build_reach_compare(case["seed_scores"], case["tiers"],
                                   weights=weights)
        ranked = list(comp["rows"].sort_values("rank_after")["gene"])
        ranks = {m: (ranked.index(m) + 1 if m in ranked else None)
                 for m in mechanisms}
        fixed = all(r is not None and r <= k for r in ranks.values())
        rows.append({"w_unknown": float(w_unk), "ranks": ranks,
                     "top_k_converged": fixed})
    converged = [r["w_unknown"] for r in rows if r["top_k_converged"]]
    return {"ok": True, "k": k, "mechanisms": list(mechanisms),
            "grid_rows": rows, "converged_at": converged,
            "recommendation": ("keep_grid_best" if converged
                               else "demote_only(w_unknown=1.0)——无网格点收敛,"
                                    "交负责人签字定案(§1.7 硬性项#3)")}


SENSITIVITY_TABLE_COLUMNS = (
    "drug", "group", "coverage", "tier_main", "reachable_min", "occupancy",
    "drug_tier", "tier_changed", "n_reachable", "n_partial", "n_unreachable",
    "n_computed", "n_changed", "changed_frac")


def sensitivity_table(cases: list[dict], split: dict | None = None) -> pd.DataFrame:
    """边界敏感性对照表(方案 §3.2;负责人 2026-12-13 定:只进标定输出,一张表)。
    行 = 药 × 备选可达边界(config.R_SENSITIVITY_BOUNDS),数据取个案内算好的
    sensitivity(reachability.boundary_sensitivity,R 值不重算):
      drug / group(标定组|测试组,按切分清单标注)/ coverage(判档覆盖率)/
      tier_main(主定义 R≥1 的药级档)/ reachable_min / occupancy(= b/(1+b))/
      drug_tier(该边界下的药级档:任一靶点达档即最高权档)/ tier_changed(药级档
      是否与主定义不同)/ n_reachable / n_partial / n_unreachable(该边界下的
      靶点计数)/ n_computed(判档靶点数,各边界相同)/ n_changed(档位变动的
      靶点数)/ changed_frac(= n_changed / n_computed)。
    全 unknown 的药(无判档靶点):drug_tier 与 tier_changed 为空、各计数为 0,
    如实留行不删。个案例外缺 sensitivity/drug_tier 键时该药不出行(不臆造)。"""
    group_of = {}
    for name in ("calib", "test"):
        for d in (split or {}).get(name, []):
            group_of[d] = name
    rows = []
    for c in cases:
        n_computed = int(c.get("n_computed") or 0)
        for s in c.get("sensitivity") or []:
            counts = s["tier_counts"]
            n_changed = int(s["n_changed"])
            drug_tier = s.get("drug_tier")
            tier_main = c.get("drug_tier")
            rows.append({
                "drug": c["drug"], "group": group_of.get(c["drug"], ""),
                "coverage": float(c.get("coverage") or 0.0),
                "tier_main": tier_main,
                "reachable_min": float(s["reachable_min"]),
                "occupancy": float(s["occupancy"]),
                "drug_tier": drug_tier,
                "tier_changed": (None if drug_tier is None or tier_main is None
                                 else drug_tier != tier_main),
                "n_reachable": int(counts["reachable"]),
                "n_partial": int(counts["partial"]),
                "n_unreachable": int(counts["unreachable"]),
                "n_computed": n_computed,
                "n_changed": n_changed,
                "changed_frac": (float(n_changed) / n_computed) if n_computed else None,
            })
    return pd.DataFrame(rows, columns=list(SENSITIVITY_TABLE_COLUMNS))


# ---- 编排(§5.2 隔离:网格只在标定药组;测试集走显式正式版旗标) ----

def assert_calibration_isolation(case_drugs, test_drugs) -> None:
    leaked = sorted(set(case_drugs) & set(test_drugs))
    assert not leaked, (
        f"标定函数加载了测试集药物: {leaked[:5]}(§5.2-2,加载即报错)")


def run_calibration(ctx, curated_csv: str, *, k: int = 100,
                    test_frac: float = 0.3, seed: int = 0,
                    species: str = "Human", include_test: bool = False,
                    score_threshold=None, coverage_threshold=None,
                    grid=tuple(W_UNKNOWN_GRID)) -> dict:
    """标定编排:1.10 CSV → 药物级切分 → 个案(标定组;测试组仅在
    include_test=True 的正式版跑,§5.2-4 一次性)→ 网格扫描 + metformin
    工况 + 边界敏感性对照表 → experiments.log 追加(§5.3)。"""
    curated_map = load_curated_csv(curated_csv)
    split = split_drugs(sorted(curated_map), test_frac=test_frac, seed=seed)
    want = (split["calib"] + split["test"]) if include_test else split["calib"]
    cases = []
    for d in want:
        if not include_test:
            assert_calibration_isolation([d], split["test"])  # 加载即报错
        c = drug_case(ctx, d, curated_map.get(d, set()), species=species)
        if c is not None:
            cases.append(c)
    if not cases:
        raise RuntimeError("无可用个案(merged 靶点缓存/RWR 均缺,先走一期分析链路)")
    table = grid_scan(cases, curated_map, k=k, grid=grid,
                      coverage_threshold=coverage_threshold)
    mf = metformin_case(cases, curated_map, k=3, grid=grid)
    from WY import config

    # TFV 入账(2026-12-12,选 A):个案读 merged 后结果随过滤规则版本而变,
    # 日志行与 summary 须能定位"哪一版过滤规则下的标定"
    log_line = (f"{datetime_now():%Y-%m-%d %H:%M:%S} | "
                f"PK_NORM_VERSION={config.PK_NORM_VERSION} | "
                f"TARGET_FILTER_VERSION={config.TARGET_FILTER_VERSION} | "
                f"{_git_short()} | seed={seed} | k={k},test_frac={test_frac},"
                f"grid={list(grid)},include_test={include_test} | "
                f"drugs_calib={len(split['calib'])},cases={len(cases)}\n")
    _append_log(log_line)
    return {"schema": BENCHMARK_SCHEMA, "split": split,
            "target_filter_version": int(config.TARGET_FILTER_VERSION),
            "table": table, "metformin_case": mf,
            # 边界敏感性对照(方案 §3.2):只报告,不参与网格与任何指标
            "sensitivity": sensitivity_table(cases, split),
            "cases": [{"drug": c["drug"], "coverage": c["coverage"],
                       "metrics": c["metrics"]} for c in cases],
            "grid": list(grid)}


# ---- IO 与 CLI ----

def _append_log(line: str) -> None:
    log_path = os.path.join(os.path.dirname(__file__), "experiments.log")
    with open(log_path, "a", encoding="utf-8") as f:
        f.write(line)


def datetime_now():
    from datetime import datetime

    return datetime.now()


def _git_short() -> str:
    import subprocess

    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True).stdout.strip()
    except Exception:
        return "unknown"


def save_results(res: dict, out_dir: str) -> dict:
    """标定产出落盘:summary.json(非表字段;两张表另存 CSV)+ grid_table.csv
    (w_unknown 网格)+ sensitivity_table.csv(边界敏感性对照,v2 增)。"""
    from WY.core.caching import save_csv_cache, save_json_file

    os.makedirs(out_dir, exist_ok=True)
    summary = {k: v for k, v in res.items() if not hasattr(v, "to_dict")}
    save_json_file(os.path.join(out_dir, "summary.json"), summary, indent=1)
    save_csv_cache(res["table"], os.path.join(out_dir, "grid_table.csv"),
                   skip_empty=False)
    save_csv_cache(res["sensitivity"],
                   os.path.join(out_dir, "sensitivity_table.csv"),
                   skip_empty=False)
    return {"summary": os.path.join(out_dir, "summary.json"),
            "grid_table": os.path.join(out_dir, "grid_table.csv"),
            "sensitivity_table": os.path.join(out_dir, "sensitivity_table.csv")}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="可达性恢复基准 + w(R) 标定网格(§1.7)")
    ap.add_argument("--curated-csv", required=True, help="1.10 精选 CSV(真值硬闸)")
    ap.add_argument("--k", type=int, default=100)
    ap.add_argument("--test-frac", type=float, default=0.3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--include-test", action="store_true",
                    help="正式版一次性跑测试集(§5.2-4,默认只跑标定组)")
    ap.add_argument("--coverage-threshold", type=float, default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)
    try:
        from WY.core.network_algorithms import _lcc_context

        res = run_calibration(_lcc_context("Human"), args.curated_csv,
                              k=args.k, test_frac=args.test_frac,
                              seed=args.seed, include_test=args.include_test,
                              coverage_threshold=args.coverage_threshold)
        paths = save_results(res, args.out)
        mf = res["metformin_case"]
        print(json.dumps({"paths": paths,
                          "recommendation": mf.get("recommendation"),
                          "converged_at": mf.get("converged_at")},
                         ensure_ascii=False, default=str))
        return 0
    except Exception as exc:  # noqa: BLE001 —— CLI 边界统一转退出码
        print(f"benchmark failed: {exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
