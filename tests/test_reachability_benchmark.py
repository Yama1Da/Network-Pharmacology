"""benchmark/reachability_benchmark 单元测试(清单 §1.7,队友;产出负责人复核)。

重点:
  - 1.10 CSV 真值闸:确认行计入/待定与否决宁缺毋滥/# 注释头
  - 药物级隔离(§5.1-2):split 断言 + 标定函数加载测试药=加载即报错
  - w_unknown 网格(硬性项#1):五点预登记常量;ΔRecall 方向随 w 变化
  - metformin 失真工况(硬性项#3,机制级复现):合成"w=0.5 机制靶点被挤出
    Top-3、w=0.3 收敛"的个案——网格必须抓到 converged_at=[0.3]
"""

import json
import os

import pandas as pd
import pytest

from WY import config
from WY.benchmark import reachability_benchmark as rb
from WY.core.reach_compare import build_reach_compare


# ---- 1.10 CSV 真值闸 ----

class TestCuratedCSV:
    def test_decision_filter_and_parse(self, tmp_path):
        p = tmp_path / "dailymed_primary_targets.csv"
        p.write_text(
            "# 版本: v1\n# 填表人: 队友\n"
            "drug,label_mechanism_targets,ot_moa_prefill,spl_pharm_class,"
            "label_section,decision,curator,date,notes\n"
            'metformin,"OCT1, SLC22A1",,大环内酯类,,确认,队友,2026-11-29,\n'
            "ramipril,ACE,,ACE 抑制剂,,y,队友,2026-11-29,\n"
            "caffeine,ADORA2A,,-,,待定,队友,2026-11-29,\n"
            "warfarin,VKORC1,,-,,x,队友,2026-11-29,\n",
            encoding="utf-8")
        curated = rb.load_curated_csv(str(p))
        assert curated["metformin"] == {"OCT1", "SLC22A1"}
        assert curated["ramipril"] == {"ACE"}
        assert "caffeine" not in curated and "warfarin" not in curated  # 宁缺毋滥

    def test_empty_curated_loud(self, tmp_path):
        p = tmp_path / "empty.csv"
        p.write_text("drug,label_mechanism_targets,decision\nmetformin,X,待定\n",
                     encoding="utf-8")
        with pytest.raises(RuntimeError):
            rb.load_curated_csv(str(p))


# ---- 药物级隔离(§5.1-2) ----

class TestIsolation:
    def test_split_and_isolation(self):
        split = rb.split_drugs([f"d{i}" for i in range(10)],
                               test_frac=0.3, seed=0)
        assert len(split["calib"]) == 7 and len(split["test"]) == 3
        assert not set(split["calib"]) & set(split["test"])
        rb.assert_drug_isolation(split["calib"], split["test"])
        with pytest.raises(AssertionError):
            rb.assert_drug_isolation(["d0"], ["d0", "d1"])

    def test_calibration_isolation_loud(self):
        """§5.2-2:标定函数加载测试集药物=加载即报错。"""
        with pytest.raises(AssertionError):
            rb.assert_calibration_isolation(["metformin"], ["metformin"])
        rb.assert_calibration_isolation(["metformin"], ["ramipril"])

    def test_deterministic(self):
        a = rb.split_drugs([f"d{i}" for i in range(10)], seed=0)
        b = rb.split_drugs([f"d{i}" for i in range(10)], seed=0)
        assert a == b


# ---- 指标(陷阱#2:MWU 非 t 检验) ----

class TestMetrics:
    def test_auroc_mwu_separable(self):
        rows = pd.DataFrame({
            "gene": ["C1", "C2", "N1", "N2"],
            "r_value": [50.0, 40.0, 0.3, 0.1],
            "is_curated": [True, True, False, False],
        })
        m = rb.auroc_mwu(rows)
        assert m["auroc"] == pytest.approx(1.0)
        # 2v2 完全分离的 MWU 精确 p = 1/C(4,2) = 1/6(小样本下限,非 0.05 量级)
        assert m["mwu_p"] == pytest.approx(1 / 6)
        assert m["n_curated"] == 2

    def test_empty_side_none(self):
        rows = pd.DataFrame({"gene": ["C1"], "r_value": [1.0],
                             "is_curated": [True]})
        m = rb.auroc_mwu(rows)
        assert m["auroc"] is None and m["mwu_p"] is None

    def test_recall_at_k(self):
        assert rb.recall_at_k(["A", "B", "C", "D"], {"A", "D"}, 2) == 0.5
        with pytest.raises(RuntimeError):  # 分母外定点 → 响亮拒绝
            rb.recall_at_k(["A"], {"X"}, 1)


# ---- metformin 失真工况(硬性项#3,机制级复现) ----

class TestMetforminCase:
    def _case(self):
        """复现清单 §1.7 工况:LMNA(reachable,R=3536 级)对大量 unknown 的
        分数碾压;OCT1(partial)在 w=0.5 被挤出 Top-3、w=0.3 收敛。"""
        tiers = {"LMNA": "reachable", "OCT1": "partial",
                 "SLC22A1": "partial"}  # 两个机制靶点均已判档(partial)
        seed_scores = {"LMNA": 0.020, "U1": 0.025, "U2": 0.022,
                       "OCT1": 0.016, "SLC22A1": 0.014}
        comp = build_reach_compare(seed_scores, tiers)
        return {"drug": "metformin", "seed_scores": seed_scores,
                "tiers": tiers, "compare": comp, "coverage": 0.02,
                "n_targets": 168, "n_computed": 3}

    def test_grid_captures_distortion(self):
        mf = rb.metformin_case([self._case()], {"metformin": {"OCT1"}},
                               k=3, mechanisms=("OCT1", "SLC22A1"))
        assert mf["ok"] is True
        rows = {r["w_unknown"]: r for r in mf["grid_rows"]}
        # w=0.5(定稿初值):unknown 只降到 0.5 → 机制靶点被挤出前三(工况在案)
        assert rows[0.5]["top_k_converged"] is False
        assert rows[0.5]["ranks"]["OCT1"] > 3 and rows[0.5]["ranks"]["SLC22A1"] > 3
        # w=0.3:unknown 压低 → 机制靶点回前三(网格收敛点)
        assert rows[0.3]["top_k_converged"] is True
        assert mf["converged_at"] == [0.3]
        assert "demote_only" not in mf["recommendation"]

    def test_no_convergence_recommends_demote_only(self):
        """全部网格点都不收敛 → 降级 demote-only 建议(§1.7 硬性项#3)。"""
        tiers = {"LMNA": "reachable"}  # 机制靶点全 unknown:任何 w 都救不回
        seed_scores = {"LMNA": 0.020, "OCT1": 0.008, "SLC22A1": 0.007,
                       "U1": 0.030, "U2": 0.022}
        comp = build_reach_compare(seed_scores, tiers)
        case = {"drug": "metformin", "seed_scores": seed_scores,
                "tiers": tiers, "compare": comp, "coverage": 0.02,
                "n_targets": 168, "n_computed": 1}
        mf = rb.metformin_case([case], {"metformin": set()}, k=3)
        assert mf["converged_at"] == []
        assert "demote_only" in mf["recommendation"]


# ---- 边界敏感性对照表(方案 §3.2;负责人 2026-12-13 定:只进标定输出一张表) ----

def _s(reachable_min, drug_tier, counts, n_changed):
    """boundary_sensitivity 单行同形桩(表构造只吃这些键)。"""
    return {"reachable_min": reachable_min,
            "occupancy": reachable_min / (1.0 + reachable_min),
            "tier_counts": counts, "drug_tier": drug_tier,
            "n_changed": n_changed, "changed": []}


class TestSensitivityTable:
    def test_shape_and_tier_changed(self):
        """行 = 药 × 边界;group 按切分清单标注;tier_changed 三态
        (主定义与该边界不同 → True;相同 → False;全 unknown → None);
        changed_frac = n_changed / n_computed。"""
        cases = [
            {"drug": "lo", "coverage": 0.9, "drug_tier": "reachable",
             "n_computed": 4,
             "sensitivity": [_s(3.0, "reachable",
                                {"reachable": 2, "partial": 1, "unreachable": 1}, 0),
                             _s(9.0, "partial",
                                {"reachable": 1, "partial": 2, "unreachable": 1}, 1)]},
            {"drug": "hi", "coverage": 0.1, "drug_tier": "reachable",
             "n_computed": 4,
             "sensitivity": [_s(3.0, "reachable",
                                {"reachable": 3, "partial": 1, "unreachable": 0}, 0),
                             _s(9.0, "reachable",
                                {"reachable": 2, "partial": 2, "unreachable": 0}, 1)]},
        ]
        split = {"calib": ["lo"], "test": ["hi"]}
        tab = rb.sensitivity_table(cases, split)
        assert list(tab.columns) == list(rb.SENSITIVITY_TABLE_COLUMNS)
        assert len(tab) == 4 and set(tab["drug"]) == {"lo", "hi"}
        assert set(tab.loc[tab["drug"] == "lo", "group"]) == {"calib"}
        assert set(tab.loc[tab["drug"] == "hi", "group"]) == {"test"}
        lo9 = tab[(tab["drug"] == "lo") & (tab["reachable_min"] == 9.0)].iloc[0]
        assert lo9["tier_main"] == "reachable" and lo9["drug_tier"] == "partial"
        assert bool(lo9["tier_changed"]) is True
        assert lo9["changed_frac"] == pytest.approx(0.25)
        hi9 = tab[(tab["drug"] == "hi") & (tab["reachable_min"] == 9.0)].iloc[0]
        assert hi9["tier_changed"] is False or bool(hi9["tier_changed"]) is False
        assert hi9["n_reachable"] == 2 and hi9["n_partial"] == 2

    def test_all_unknown_drug_keeps_rows_with_nulls(self):
        """全 unknown 的药(无判档靶点):drug_tier/tier_changed 为 None、计数 0、
        changed_frac None——如实留行,不静默删。"""
        cases = [{"drug": "empty", "coverage": 0.0, "drug_tier": "unknown",
                  "n_computed": 0,
                  "sensitivity": [_s(3.0, None,
                                     {"reachable": 0, "partial": 0,
                                      "unreachable": 0}, 0),
                                  _s(9.0, None,
                                     {"reachable": 0, "partial": 0,
                                      "unreachable": 0}, 0)]}]
        tab = rb.sensitivity_table(cases, None)
        assert len(tab) == 2
        assert (tab["drug_tier"].isna()).all() and (tab["tier_changed"].isna()).all()
        assert (tab[["n_reachable", "n_partial", "n_unreachable"]] == 0).all().all()
        assert tab["changed_frac"].isna().all()
        assert (tab["group"] == "").all()   # 无切分清单 → 如实空串

    def test_case_without_sensitivity_omitted(self):
        """个案例外缺 sensitivity 键(旧桩/异常路径):该药不出行,不臆造。"""
        tab = rb.sensitivity_table([{"drug": "x", "coverage": 0.5,
                                     "drug_tier": "reachable",
                                     "n_computed": 3}], None)
        assert tab.empty


# ---- 网格扫描与编排 ----

class TestGridAndCalibration:
    def test_grid_scan_stratified(self):
        cases = [
            {"drug": "hi", "coverage": 0.9},
            {"drug": "lo", "coverage": 0.05},
        ]
        for c in cases:
            comp = build_reach_compare(
                {"G": 0.02, "U": 0.05},
                {"G": "reachable", "U": "unknown"})
            c["seed_scores"] = {"G": 0.02, "U": 0.05}
            c["tiers"] = {"G": "reachable", "U": "unknown"}
            c["compare"] = comp
        curated_map = {"hi": {"G"}, "lo": {"G"}}
        table = rb.grid_scan(cases, curated_map, k=1)
        assert set(table["w_unknown"]) == set(rb.W_UNKNOWN_GRID)   # 五点预登记
        assert set(table["stratum"]) == {"high", "low", "overall"}
        # w_unknown ↑ → unknown 分数 ↑ → G(reachable)名次下滑 → ΔRecall↓
        hi = table[(table["w_unknown"] == 0.3) & (table["stratum"] == "high")]
        hi10 = table[(table["w_unknown"] == 1.0) & (table["stratum"] == "high")]
        assert hi10["delta_recall"].iloc[0] < hi["delta_recall"].iloc[0]

    @pytest.mark.parametrize("seed", [0, 3])
    def test_run_calibration_end_to_end(self, monkeypatch, tmp_path, seed):
        """合成桩全链路:沙箱归一化缓存 + merged/RWR 桩 → 标定组网格 +
        metformin 工况;隔离断言全程在位。桩为 merged 缓存形态(选 A 后标定读
        merged),并钉 RWR 种子 = merged 全部基因(含 DGIdb 独有基因)——与生产
        drug_seeds 同源。两个切分种子(台账 B15):seed=0 时 metformin 落测试组
        (钉隔离:测试组药物不被加载),seed=3 时落标定组(钉失真工况确实被跑到)。
        日志改捕获(台账 B13):此前写真实 experiments.log,每跑一次测试就往
        审计日志追加一行沙箱行。"""
        log_lines: list[str] = []
        monkeypatch.setattr(rb, "_append_log", log_lines.append)
        monkeypatch.setattr(config, "PK_NORM_VERSION", 7, raising=False)
        raw = os.path.join(config.CACHE_DIR, config.PKDB_CACHE_SUBDIR)
        os.makedirs(raw, exist_ok=True)
        with open(os.path.join(raw, "substance_map.json"), "w",
                  encoding="utf-8") as f:
            f.write('{"nodes": [{"sid": "metformin", "name": "metformin", '
                    '"synonyms": [], "parents": [], "annotations": [], '
                    '"xrefs": [], "substance": {"mass": 129.167}}]}')
        studies = {
            "metformin": [
                ("study", "g", "intervention", "measurement_type", "substance",
                 "tissue", "time", "time_unit", "mean", "se", "unit"),
                [["M1", "control", "MET1000", "cmax", "metformin", "plasma",
                  "NA", "NA", "1000", "na", "ng/ml"]],
            ],
            "ramipril": [
                ("study", "g", "intervention", "measurement_type", "substance",
                 "tissue", "time", "time_unit", "mean", "se", "unit"),
                [["R1", "all", "RIL10", "cmax", "ramipril", "plasma",
                  "NA", "NA", "52", "na", "ng/ml"]],
            ],
        }
        for sid, (header, rows) in studies.items():
            with open(os.path.join(raw, f"{sid}.json"), "w",
                      encoding="utf-8") as f:
                json.dump({"sid": sid, "licence": "CC0", "access": "open",
                           "tsv": [{"file": f".{sid}_Tab1.tsv", "url": "u",
                                    "rows": [header] + rows}], "skipped": []},
                          f, ensure_ascii=False)
        from WY.core import reachability as rch

        rch.build_normalized_cache(force=True)

        # merged 缓存形态(选 A):逐条 ChEMBL 明细分号串联、位置对齐;
        # 纯 DGIdb 基因无活性明细(两明细列为空)
        targets = {
            "metformin": pd.DataFrame([
                {"approvedSymbol": "LMNA", "chmbl_assay_types": "F",
                 "chmbl_pchembl_values": "8.46"},   # LMNA→3.5nM(reachable,R 大)
                {"approvedSymbol": "OCT1", "chmbl_assay_types": "F",
                 "chmbl_pchembl_values": "4.7"},    # OCT1→20µM(R≈0.39,partial)
                {"approvedSymbol": "U1", "chmbl_assay_types": None,
                 "chmbl_pchembl_values": None},     # DGIdb 独有 → unknown
            ]),
            "ramipril": pd.DataFrame([
                {"approvedSymbol": "ACE", "chmbl_assay_types": "F",
                 "chmbl_pchembl_values": "8.3"},    # → ≈5nM(reachable)
                {"approvedSymbol": "U1", "chmbl_assay_types": None,
                 "chmbl_pchembl_values": None},     # DGIdb 独有 → unknown
            ]),
        }
        monkeypatch.setattr(rb, "load_drug_targets_cache",
                            lambda drug: targets.get(drug))
        import WY.core.network_algorithms as na

        rwr_calls: set = set()

        def fake_rwr(seeds, species="Human", **kw):
            rwr_calls.add(frozenset(seeds))
            return {
                "ok": True,
                "seeds": [{"gene": g, "score": s} for g, s in
                          {"LMNA": 0.020, "OCT1": 0.016, "SLC22A1": 0.014,
                           "U1": 0.025, "U2": 0.022, "ACE": 0.018}.items()
                          if g in set(seeds)],
                "top_nonseed": [{"gene": g, "score": s} for g, s in
                                (("U1", 0.025), ("U2", 0.022))],
                "coverage": {"seed_in_lcc": len(seeds), "seed_total": len(seeds)},
            }

        monkeypatch.setattr(na, "run_rwr_cached", fake_rwr)
        csv_path = tmp_path / "curated.csv"
        csv_path.write_text(
            "drug,label_mechanism_targets,decision\n"
            'metformin,"OCT1, SLC22A1",确认\n'
            "ramipril,ACE,确认\n"
            "caffeine,ADORA2A,待定\n", encoding="utf-8")
        res = rb.run_calibration(None, str(csv_path), k=4, test_frac=0.3,
                                 seed=seed, include_test=False)
        assert res["schema"] == rb.BENCHMARK_SCHEMA
        assert res["split"]["stratified"] is False        # CSV 无类别列,如实单层
        assert set(res["table"]["w_unknown"]) == set(rb.W_UNKNOWN_GRID)
        assert "metformin_case" in res
        # 边界敏感性对照(v2 增):行 = 标定组药 × 两档边界;主定义药级档在列
        # (桩世界:metformin 有暴露且 LMNA/OCT1 判档 → reachable;
        #  ramipril 无物质节点、无暴露 → unknown,行内计数如实为 0)
        sens = res["sensitivity"]
        assert set(sens["drug"]) == set(res["split"]["calib"])
        assert set(sens["reachable_min"]) == {3.0, 9.0}
        exp_tier = {"metformin": "reachable",
                    "ramipril": "unknown"}[res["split"]["calib"][0]]
        assert (sens["tier_main"] == exp_tier).all()
        # 日志只追加一行,带两个版本戳(选 A 后结果随过滤规则版本而变)
        assert len(log_lines) == 1
        assert f"PK_NORM_VERSION={config.PK_NORM_VERSION}" in log_lines[0]
        assert f"TARGET_FILTER_VERSION={config.TARGET_FILTER_VERSION}" in log_lines[0]
        assert res["target_filter_version"] == config.TARGET_FILTER_VERSION
        # 两药 70/30 切分:一组一药。隔离纪律(§5.2-2)要求测试组药物不被加载——
        # RWR 只以标定组那一个药的 merged 全部基因调用(含 DGIdb 独有基因 U1)
        calib, test = res["split"]["calib"], res["split"]["test"]
        assert len(calib) == 1 and len(test) == 1
        assert set(calib) | set(test) == {"metformin", "ramipril"}
        expected = {"LMNA", "OCT1", "U1"} if calib == ["metformin"] else {"ACE", "U1"}
        assert rwr_calls == {frozenset(expected)}
        if calib == ["metformin"]:
            # metformin 落标定组:低覆盖失真工况(硬性项#3)在端到端层面被跑到
            assert res["metformin_case"]["ok"] is True


# ---- 输入口径(选 A,2026-12-12):标定读 merged 缓存,与生产同一张表 ----

def _write_csv(path, frame):
    from WY.core.caching import save_csv_cache

    save_csv_cache(frame, path, skip_empty=False)
    return path


class TestMergedInput:
    def test_loader_reads_merged_and_ignores_raw_cache(self):
        """读的是 merged 缓存;同药原始 ChEMBL 缓存存在也不读(旧口径位置);
        只有原始缓存的药 → None(调用方 skip,不联网)。"""
        from WY.core.text_utils import safe_name

        merged = pd.DataFrame([{"approvedSymbol": "TP53", "source_chmbl": 1,
                                "source_dgidb": 0, "source_count": 1,
                                "chmbl_assay_types": "F",
                                "chmbl_pchembl_values": "7.0"}])
        _write_csv(os.path.join(
            config.MERGED_CACHE_DIR,
            f"{config.MERGED_DRUG_PREFIX}{safe_name('probeA')}.csv"), merged)
        raw = pd.DataFrame([{"approvedSymbol": "LMNA", "assay_type": "F",
                             "pchembl_value": 9.0}])
        for drug in ("probeA", "probeB"):
            _write_csv(os.path.join(config.DRUG_CACHE_DIR,
                                    f"ChEMBL_{safe_name(drug)}.csv"), raw)
        got = rb.load_drug_targets_cache("probeA")
        assert list(got["approvedSymbol"]) == ["TP53"]
        assert rb.load_drug_targets_cache("probeB") is None

    def test_loader_pins_current_filter_version(self):
        """文件名带 TARGET_FILTER_VERSION 前缀:旧过滤版本的 merged 读不到。"""
        from WY.core.text_utils import safe_name

        merged = pd.DataFrame([{"approvedSymbol": "TP53", "source_chmbl": 1,
                                "source_dgidb": 0, "source_count": 1}])
        old_prefix = f"merged_drug_v{int(config.TARGET_FILTER_VERSION) - 1}_"
        _write_csv(os.path.join(
            config.MERGED_CACHE_DIR,
            f"{old_prefix}{safe_name('probeV')}.csv"), merged)
        assert rb.load_drug_targets_cache("probeV") is None

    def test_production_merge_respects_blacklist_through_loader(self, monkeypatch):
        """生产整合 → 标定读取 全链:黑名单基因进不了 merged,因而进不了标定;
        DGIdb 独有基因以无活性明细的形态进入(排序全域与生产一致)。"""
        from WY.core import targets as tg

        no_std = {"standard_type": None, "standard_value": None,
                  "standard_units": None}
        monkeypatch.setattr(config, "CHEMBL_PCHEMBL_THRESHOLD", 6.0)
        monkeypatch.setattr(config, "CHEMBL_TARGET_BLACKLIST", ("LMNA",))
        monkeypatch.setattr(config, "CHEMBL_CORROBORATION_REQUIRED", False)
        monkeypatch.setattr(config, "DGIDB_MIN_SCORE", 0.3)
        monkeypatch.setattr(tg, "fetch_drug_targets_chembl", lambda name: (
            pd.DataFrame([
                {"approvedSymbol": "LMNA", "assay_type": "F",
                 "pchembl_value": 9.0, **no_std},
                {"approvedSymbol": "TP53", "assay_type": "F",
                 "pchembl_value": 7.0, **no_std},
            ]), "stub"))
        monkeypatch.setattr(tg, "fetch_drug_targets_dgidb_stated", lambda name: (
            pd.DataFrame([{"approvedSymbol": "KRAS", "interaction_score": 0.9,
                           "interaction_pmids": "1"}]), "ok"))
        merged = tg.get_drug_targets_merged("probeC")
        assert "LMNA" not in set(merged["approvedSymbol"])
        got = rb.load_drug_targets_cache("probeC")
        assert set(got["approvedSymbol"]) == {"TP53", "KRAS"}


# ---- 落盘(v2):summary.json + grid_table.csv + sensitivity_table.csv ----

def test_save_results_writes_three_files(tmp_path):
    """标定产出三件:v2 增 sensitivity_table.csv;两张 DataFrame 表不进
    summary.json(与 grid_table 同款纪律)。"""
    table = pd.DataFrame([{"w_unknown": 0.5, "stratum": "overall",
                           "n_drugs": 1, "recall_before": 1.0,
                           "recall_after": 1.0, "delta_recall": 0.0}])
    sens = rb.sensitivity_table(
        [{"drug": "d1", "coverage": 1.0, "drug_tier": "reachable",
          "n_computed": 2,
          "sensitivity": [_s(3.0, "reachable",
                             {"reachable": 2, "partial": 0, "unreachable": 0}, 0),
                          _s(9.0, "partial",
                             {"reachable": 1, "partial": 1, "unreachable": 0}, 1)]}],
        {"calib": ["d1"], "test": []})
    res = {"schema": rb.BENCHMARK_SCHEMA, "split": {"calib": ["d1"], "test": []},
           "target_filter_version": 8, "table": table,
           "metformin_case": {"ok": False, "reason": "no_metformin_case"},
           "sensitivity": sens, "cases": [], "grid": [0.5]}
    paths = rb.save_results(res, str(tmp_path))
    assert set(paths) == {"summary", "grid_table", "sensitivity_table"}
    back = pd.read_csv(paths["sensitivity_table"])
    assert list(back.columns) == list(rb.SENSITIVITY_TABLE_COLUMNS)
    assert len(back) == 2 and set(back["drug"]) == {"d1"}
    summary = json.loads(open(paths["summary"], encoding="utf-8").read())
    assert "table" not in summary and "sensitivity" not in summary
    assert summary["schema"] == rb.BENCHMARK_SCHEMA
