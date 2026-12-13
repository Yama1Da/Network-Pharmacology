"""WY.cli 的测试:参数解析与落盘纪律(不打网络,core 层一律打桩)。

阶段三第 4 批新写(仿原方案示例 D,import 按现行 WY. 绝对导入约定)。
打桩打在"使用者的命名空间"里:PPI 抓边/建图/指标/MCC 与富集的计算已收敛到
core.analysis(build_ppi_stack/run_enrichment_step),桩替换 analysis 命名空间里的
那个名字;cli 自己的编排函数(get_targets_concurrent/run_pair 等)仍打在 cli 命名空间。
"""
import argparse
import json
import os

import pandas as pd
import pytest

from WY import cli
from WY.core import analysis as ana


# ---------- 通用小工具 ----------


def test_slug_basic_and_truncation():
    """目录名:各段 safe_name 后双下划线连接;超长截断并带短哈希防撞。"""
    assert cli._slug("metformin", "Type 2 diabetes") == "metformin__Type_2_diabetes"
    long = cli._slug("x" * 300, "y" * 300)
    assert len(long) <= cli._SLUG_MAX_LEN and "~" in long


def test_resolve_out_dir(tmp_path, monkeypatch):
    """--out 三级解析:显式参数优先;无参数回退 ./results;--out 撞上已存在文件 → None。"""
    out = cli._resolve_out_dir(str(tmp_path / "made"))
    assert os.path.isdir(out)
    monkeypatch.setattr(config_CLI(), "CLI_RESULTS_DIR", "")
    fallback = cli._resolve_out_dir(None)  # 兜底 ./results(仓库根,已存在)
    assert os.path.isdir(fallback)
    existing_file = tmp_path / "occupied.txt"
    existing_file.write_text("x", encoding="utf-8")
    assert cli._resolve_out_dir(str(existing_file)) is None


def config_CLI():
    from WY import config
    return config


def test_save_csv_discipline(tmp_path, monkeypatch):
    """落盘纪律:utf-8-sig(Excel 不乱码)、空表不落盘、被占用(PermissionError)不崩溃。"""
    path = str(tmp_path / "t.csv")
    assert cli._save_csv(pd.DataFrame({"g": ["TP53"]}), path) == path
    assert "TP53" in open(path, encoding="utf-8-sig").read()
    assert cli._save_csv(pd.DataFrame(), path) is None
    assert cli._save_csv(None, path) is None
    monkeypatch.setattr(pd.DataFrame, "to_csv",
                        lambda *a, **k: (_ for _ in ()).throw(PermissionError("locked")))
    assert cli._save_csv(pd.DataFrame({"g": [1]}), path) is None


def test_read_genes_formats(tmp_path):
    """基因清单三种来源:字面列表(逗号/分号/空白分隔,去重保序)、CSV 取基因列、
    文本文件(# 注释忽略)。目录 → 空列表。"""
    assert cli._read_genes("TP53, EGFR;EGFR KRAS") == ["TP53", "EGFR", "KRAS"]
    csv = tmp_path / "common_targets.csv"
    pd.DataFrame({"gene": ["TP53", "EGFR"]}).to_csv(csv, index=False)
    assert cli._read_genes(str(csv)) == ["TP53", "EGFR"]
    txt = tmp_path / "seeds.txt"
    txt.write_text("TP53  # 种子\nAKT1\n", encoding="utf-8")
    assert cli._read_genes(str(txt)) == ["TP53", "AKT1"]
    assert cli._read_genes(str(tmp_path)) == []


def test_parse_sources_whitelist():
    """--sources:大小写不敏感、去重保序;白名单外的值报错返回 None(拼错不静默走空)。"""
    valid = cli._parse_sources("kegg,go:bp,KEGG")
    assert valid == ("KEGG", "GO:BP")
    assert cli._parse_sources("bogus_source") is None


def test_pvalue_validation():
    """--pvalue:必须在 (0,1] 内,越界/非数值按用法错误拦下(在进网络请求之前)。"""
    assert cli._pvalue("0.05") == 0.05
    assert cli._pvalue("1") == 1.0
    for bad in ("1.5", "0", "-1", "abc"):
        with pytest.raises(argparse.ArgumentTypeError):
            cli._pvalue(bad)


# ---------- 子命令:targets ----------


def test_targets_drug_only_writes_csv(tmp_path, monkeypatch):
    """npap targets(仅药物):打桩数据源整合 → 退出码 0 → 靶点表落在 --out 目录。"""
    monkeypatch.setattr(cli, "get_drug_targets_merged",
                        lambda drug: pd.DataFrame({"approvedSymbol": ["TP53", "EGFR"],
                                                   "score_dgidb": [0.9, 0.8]}))
    rc = cli.main(["targets", "--drug", "metformin", "--out", str(tmp_path)])
    assert rc == 0
    out_csv = tmp_path / "drug_targets.csv"
    assert out_csv.exists()
    assert "EGFR" in out_csv.read_text(encoding="utf-8-sig")


def test_targets_empty_side_is_failure(tmp_path, monkeypatch):
    """明确请求的一侧查无靶点按失败计(防拼写错误静默通过)。"""
    monkeypatch.setattr(cli, "get_drug_targets_merged", lambda drug: pd.DataFrame())
    rc = cli.main(["targets", "--drug", "不存在", "--out", str(tmp_path)])
    assert rc == 1


def test_targets_with_disease(tmp_path, monkeypatch):
    """带疾病:走并发编排入口,两张表都落盘;失败源列表非空时按失败退出。"""
    drug_df = pd.DataFrame({"approvedSymbol": ["TP53"]})
    disease_df = pd.DataFrame({"approvedSymbol": ["EGFR"]})
    monkeypatch.setattr(cli, "get_targets_concurrent",
                        lambda d, _dis, progress_cb=None: (drug_df, disease_df, []))
    rc = cli.main(["targets", "--drug", "d1", "--disease", "d2", "--out", str(tmp_path)])
    assert rc == 0
    assert (tmp_path / "drug_targets.csv").exists()
    assert (tmp_path / "disease_targets.csv").exists()
    monkeypatch.setattr(cli, "get_targets_concurrent",
                        lambda d, _dis, progress_cb=None: (drug_df, disease_df, ["dgidb"]))
    rc2 = cli.main(["targets", "--drug", "d1", "--disease", "d2", "--out",
                    str(tmp_path / "again")])
    assert rc2 == 1


# ---------- 子命令:ppi / enrich ----------


def _stub_ppi_chain(monkeypatch, edges):
    """PPI 链打桩:抓边打桩,图构建/指标/MCC 用真实小图跑(纯本地核心)。
    计算收敛后 build_ppi_stack 在 analysis 命名空间取这些名字,桩打在 ana 上。"""
    monkeypatch.setattr(ana, "fetch_string_ppi", lambda genes, **k: edges)
    import networkx as nx

    def fake_build(_edges_df, genes):
        g = nx.Graph()
        g.add_edges_from([("A", "B"), ("B", "C")])
        return g

    monkeypatch.setattr(ana, "build_ppi_graph", fake_build)
    monkeypatch.setattr(ana, "compute_ppi_metrics",
                        lambda g: pd.DataFrame({"gene": ["A", "B", "C"],
                                                "degree": [1, 2, 1],
                                                "betweenness": [0.0, 0.6, 0.0],
                                                "closeness": [0.4, 0.5, 0.4]}))
    monkeypatch.setattr(ana, "compute_mcc_scores",
                        lambda g: {"A": 1.0, "B": 2.0, "C": 1.0})


def test_ppi_command_happy_path(tmp_path, monkeypatch):
    """npap ppi:三张结果表落盘,退出码 0。"""
    _stub_ppi_chain(monkeypatch, pd.DataFrame({"protein1": ["A"], "protein2": ["B"]}))
    rc = cli.main(["ppi", "--genes", "A,B,C", "--out", str(tmp_path)])
    assert rc == 0
    for name in ("ppi_edges.csv", "ppi_metrics.csv", "core_targets.csv"):
        assert (tmp_path / name).exists(), name


def test_ppi_no_string_edges_is_failure(tmp_path, monkeypatch):
    """STRING 没返回任何互作(基因不被识别/无达标边):明确失败退出。"""
    monkeypatch.setattr(ana, "fetch_string_ppi", lambda genes, **k: None)
    rc = cli.main(["ppi", "--genes", "ZZZ1,ZZZ2", "--out", str(tmp_path)])
    assert rc == 1


def test_ppi_no_genes_parsed_is_failure(tmp_path):
    """--genes 解析不出任何基因:进网络请求前就失败退出。"""
    rc = cli.main(["ppi", "--genes", "   ", "--out", str(tmp_path)])
    assert rc == 1


def test_enrich_command_semantics(tmp_path, monkeypatch):
    """npap enrich 三态:有显著项 → 0 + 落盘;真无显著项(可信)→ 0;服务不可信 → 1。"""
    terms = pd.DataFrame([{"source": "KEGG", "term_name": "x", "p_value": 0.01}])
    monkeypatch.setattr(ana, "run_enrichment",
                        lambda genes, **k: (terms, "gProfiler"))
    rc = cli.main(["enrich", "--genes", "TP53", "--out", str(tmp_path)])
    assert rc == 0 and (tmp_path / "enrichment.csv").exists()

    def no_sig(genes, **k):
        status = k["status"]
        status.update(ok=True, reason="no_significant")
        return pd.DataFrame(), "g:Profiler"

    monkeypatch.setattr(ana, "run_enrichment", no_sig)
    rc2 = cli.main(["enrich", "--genes", "TP53", "--out", str(tmp_path / "b")])
    assert rc2 == 0  # 真无显著项属正常

    def down(genes, **k):
        status = k["status"]
        status.update(ok=False, reason="both_sources_down")
        return pd.DataFrame(), None

    monkeypatch.setattr(ana, "run_enrichment", down)
    rc3 = cli.main(["enrich", "--genes", "TP53", "--out", str(tmp_path / "c")])
    assert rc3 == 1  # 服务不可用必须非零退出暴露给脚本


def test_enrich_bad_sources_rejected(tmp_path):
    """--sources 拼错:用法层直接失败,不发任何请求。"""
    rc = cli.main(["enrich", "--genes", "TP53", "--sources", "bogus",
                   "--out", str(tmp_path)])
    assert rc == 1


# ---------- 子命令:proximity / rwr(依赖背景互作组) ----------


def test_proximity_and_rwr_skip_when_interactome_missing(tmp_path, monkeypatch):
    """背景互作组未构建:警告并跳过,CLI 绝不自动触发数 GB 下载。"""
    monkeypatch.setattr(cli.interactome, "is_built", lambda *a, **k: False)
    rc1 = cli.main(["proximity", "--drug", "d", "--disease", "x",
                    "--out", str(tmp_path)])
    rc2 = cli.main(["rwr", "--seeds", "TP53", "--out", str(tmp_path)])
    assert rc1 == 1 and rc2 == 1
    # modules 同款纪律(§4.4,模块C):未建互作组不跑、不自动下载
    rc3 = cli.main(["modules", "--genes", "TP53,EGFR", "--out", str(tmp_path)])
    assert rc3 == 1


# ---------- 子命令:modules(疾病模块三方法一致性,§4.4) ----------


def _stub_modules_chain(monkeypatch):
    """打桩模块C链路:ctx 注入 + consensus_targets/module_significance;
    export_consensus_csv 走真实现(纯 CSV 落盘,一并覆盖)。"""
    import pandas as pd

    monkeypatch.setattr(cli.interactome, "is_built", lambda *a, **k: True)
    monkeypatch.setattr("WY.core.network_algorithms._lcc_context",
                        lambda species: (["n1", "n2"], {}, None, {}))
    calls = {}

    def fake_consensus(ctx, seeds, n=None, k=None, k_add=None):
        calls["seeds"] = list(seeds)
        calls["n"], calls["k_add"], calls["k"] = n, k_add, k
        consensus = pd.DataFrame([
            {"gene": "TP53", "rwr_rank": 1, "diamond_rank": 1, "neighbor_rank": 2,
             "n_methods": 3, "consensus_score": 4.0 / 3, "consistent": True,
             "is_seed": True},
            {"gene": "EGFR", "rwr_rank": 2, "diamond_rank": None, "neighbor_rank": 1,
             "n_methods": 2, "consensus_score": 1.5, "consistent": True,
             "is_seed": True},
            {"gene": "ORF8", "rwr_rank": 3, "diamond_rank": 2, "neighbor_rank": None,
             "n_methods": 2, "consensus_score": 2.5, "consistent": True,
             "is_seed": False},
        ])
        return {"schema": "consensus.v1", "ok": True, "error": None,
                "modules": {"rwr": ["TP53", "EGFR", "ORF8"],
                            "diamond": ["TP53", "ORF8"],
                            "neighbor": ["EGFR", "TP53"]},
                "module_sizes": {"rwr": 3, "diamond": 2, "neighbor": 2},
                "consensus": consensus,
                "coverage": {"seeds_in_lcc": 2, "seeds_out_of_lcc": ["NOT_A_GENE"]},
                "k": 2}

    def fake_sig(ctx, seeds, n=None, k_add=None, n_perms=None, null_seed=None):
        calls["sig_k_add"], calls["n_perms"] = k_add, n_perms
        return {"schema": "consensus.v1", "n": n or 100, "k_add": k_add,
                "n_perms": n_perms or 200,
                "methods": {"rwr": {"observed_cohesion": 12, "null_mean": 3.0,
                                    "null_sd": 1.5, "n_perms": n_perms or 200,
                                    "p": 0.01}},
                "seed_in_lcc": 2}

    monkeypatch.setattr("WY.core.disease_modules.consensus_targets", fake_consensus)
    monkeypatch.setattr("WY.core.disease_modules.module_significance", fake_sig)
    return calls


def test_modules_consensus_writes_outputs(tmp_path, monkeypatch):
    """modules 子命令:三方法长表 + 共识表 + 显著性 + summary.json;参数快照
    记有效值(--add 显式、n_perms 有效轮数);LCC 外种子进 summary 不静默丢。
    规模口径为新增数 K(2026-12-13):共识与显著性拿到的都是 k_add,不回落到 n。"""
    calls = _stub_modules_chain(monkeypatch)
    genes_csv = tmp_path / "seeds.csv"
    pd.DataFrame({"approvedSymbol": ["TP53", "EGFR", "NOT_A_GENE"]}
                 ).to_csv(genes_csv, index=False)
    out = tmp_path / "res"
    rc = cli.main(["modules", "--genes", str(genes_csv), "--add", "50",
                   "--k", "2", "--n-perms", "30", "--out", str(out)])
    assert rc == 0
    assert calls["seeds"] == ["TP53", "EGFR", "NOT_A_GENE"]
    assert calls["k_add"] == 50 and calls["n"] is None and calls["k"] == 2
    assert calls["sig_k_add"] == 50 and calls["n_perms"] == 30
    for name in ("consensus.csv", "modules.csv", "significance.csv", "summary.json"):
        assert (out / name).exists(), name
    mods = pd.read_csv(out / "modules.csv")
    assert set(mods["method"]) == {"rwr", "diamond", "neighbor"}
    assert (mods.groupby("method")["rank"].min() == 1).all()  # 秩从 1 开始(陷阱#5)
    cons = pd.read_csv(out / "consensus.csv")
    assert list(cons["gene"]) == ["TP53", "EGFR", "ORF8"]  # 共识序不被导出打乱
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["params"] == {"k_add": 50, "k": 2, "n_perms": 30}
    assert summary["seeds_out_of_lcc"] == ["NOT_A_GENE"]  # 陷阱#3:不静默丢
    assert summary["seeds_in_lcc"] == 2
    # 一致计数分两本:含种子的总数(填入下游用)/ 只数新增基因(面板"一致新增"同一个数)
    assert summary["consistent_genes"] == 3
    assert summary["consistent_added"] == 1 and summary["added_total"] == 1
    assert set(summary["files"]) == {"consensus.csv", "modules.csv",
                                     "significance.csv", "summary.json"}


def test_modules_skip_significance_and_failures(tmp_path, monkeypatch):
    """--n-perms 0 显式跳过显著性(不出 significance.csv);空基因表与共识失败
    稳定令牌退出码 1;--add 不传走默认 100,非法值(<1)开跑前就拒绝。"""
    calls = _stub_modules_chain(monkeypatch)
    out = tmp_path / "res0"
    rc = cli.main(["modules", "--genes", "TP53", "--n-perms", "0", "--out", str(out)])
    assert rc == 0 and "n_perms" not in calls  # 显著性整段跳过,fake_sig 不被调
    assert calls["k_add"] == 100                             # 默认 K = 方案定稿值
    assert not (out / "significance.csv").exists()
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["significance"] is None and summary["params"] == {
        "k_add": 100, "k": 2, "n_perms": None}

    assert cli.main(["modules", "--genes", "TP53", "--add", "0",
                     "--out", str(tmp_path / "k0")]) == 1
    assert not (tmp_path / "k0" / "summary.json").exists()  # 开跑前拒绝,不落产物

    # 空基因表:rc 1
    empty = tmp_path / "empty.txt"
    empty.write_text("# 只有注释\n", encoding="utf-8")
    rc2 = cli.main(["modules", "--genes", str(empty), "--out", str(tmp_path / "e1")])
    assert rc2 == 1

    # 共识失败:稳定令牌(rc 1,detail 进 stderr 警告)
    def boom(ctx, seeds, n=None, k=None, k_add=None):
        return {"schema": "consensus.v1", "ok": False, "error": "rwr_failed",
                "consensus": None,
                "modules": {"diamond": [], "neighbor": [], "rwr": []},
                "coverage": {}}
    monkeypatch.setattr("WY.core.disease_modules.consensus_targets", boom)
    rc3 = cli.main(["modules", "--genes", "TP53", "--out", str(tmp_path / "e2")])
    assert rc3 == 1

    # 可新增基因不足 K:同样的退出码 1,另给一行"调小 --add"的提示
    monkeypatch.setattr("WY.core.disease_modules.consensus_targets",
                        lambda ctx, seeds, n=None, k=None, k_add=None: {
                            "ok": False, "error": "k_add_unavailable"})
    assert cli.main(["modules", "--genes", "TP53", "--out",
                     str(tmp_path / "e3")]) == 1


# ---------- 子命令:analyze / batch ----------


def _write_summary(pair_dir, summary):
    """与真实 run_pair 同职责:把 summary.json 落盘到结果目录。"""
    os.makedirs(pair_dir, exist_ok=True)
    with open(os.path.join(pair_dir, "summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f)
    return summary


def _fake_summary(ok=True, failed_step=None):
    steps = {"targets": {"status": "ok", "detail": "x"},
             "ppi": {"status": "ok", "detail": "x"},
             "enrichment": {"status": "ok", "detail": "x"},
             "proximity": {"status": "ok", "detail": "x"},
             "rwr": {"status": "ok", "detail": "x"}}
    if failed_step:
        steps[failed_step] = {"status": "failed", "detail": "boom"}
    return {"ok": ok, "steps": steps, "elapsed_seconds": 1.0}


def test_analyze_command_writes_summary(tmp_path, monkeypatch):
    """npap analyze:run_pair 打桩 → 每对一个子目录 + summary.json,全 ok 退出码 0。"""
    monkeypatch.setattr(cli, "run_pair",
                        lambda drug, disease, pair_dir:
                        _write_summary(pair_dir, _fake_summary(True)))
    rc = cli.main(["analyze", "--drug", "metformin", "--disease", "T2D",
                   "--out", str(tmp_path)])
    assert rc == 0
    pair_dir = tmp_path / "metformin__T2D"
    summary_file = pair_dir / "summary.json"
    assert summary_file.exists()
    assert json.loads(summary_file.read_text(encoding="utf-8"))["ok"] is True


def test_analyze_failed_steps_nonzero_exit(tmp_path, monkeypatch):
    """任一步骤失败:summary 如实记录,退出码 1(某步失败不阻断其余步骤)。"""
    monkeypatch.setattr(cli, "run_pair",
                        lambda drug, disease, pair_dir: _fake_summary(
                            ok=False, failed_step="ppi"))
    rc = cli.main(["analyze", "--drug", "d", "--disease", "x", "--out", str(tmp_path)])
    assert rc == 1


def test_analyze_keyboard_interrupt_exit_130(tmp_path, monkeypatch):
    """Ctrl+C:退出码 130(batch 复用同约定),不按普通崩溃处理。"""
    def interrupted(drug, disease, pair_dir):
        raise KeyboardInterrupt
    monkeypatch.setattr(cli, "run_pair", interrupted)
    rc = cli.main(["analyze", "--drug", "d", "--disease", "x", "--out", str(tmp_path)])
    assert rc == 130


def test_read_pairs_validation(tmp_path):
    """pairs.csv 解析:表头大小写不敏感、多余列忽略、空缺行记非法(行号从 2 计)、缺列抛错。"""
    csv = tmp_path / "pairs.csv"
    pd.DataFrame({"No.": [1, 2, 3], "Drug": ["a", "b", ""],
                  "Disease": ["x", "", "z"]}).to_csv(csv, index=False)
    pairs, bad = cli._read_pairs(str(csv))
    assert pairs == [("a", "x")]
    assert bad == [(3, "empty drug or disease"), (4, "empty drug or disease")]
    bad_csv = tmp_path / "bad.csv"
    pd.DataFrame({"foo": [1]}).to_csv(bad_csv, index=False)
    with pytest.raises(ValueError, match="drug"):
        cli._read_pairs(str(bad_csv))


def test_batch_happy_and_summary(tmp_path, monkeypatch):
    """npap batch:逐对跑完出 batch_summary.csv,全成功退出码 0。"""
    monkeypatch.setattr(cli, "run_pair",
                        lambda drug, disease, pair_dir:
                        _write_summary(pair_dir, _fake_summary(True)))
    csv = tmp_path / "pairs.csv"
    pd.DataFrame({"drug": ["a", "b"], "disease": ["x", "y"]}).to_csv(csv, index=False)
    rc = cli.main(["batch", "--pairs", str(csv), "--out", str(tmp_path)])
    assert rc == 0
    summary = pd.read_csv(tmp_path / "batch_summary.csv", encoding="utf-8-sig")
    assert len(summary) == 2 and set(summary["status"]) == {"ok"}


def test_batch_partial_failure_and_invalid_rows(tmp_path, monkeypatch):
    """批量:单对失败不中断;非法行按失败入汇总对账;有失败退出码 1。"""
    calls = {"n": 0}

    def flaky(drug, disease, pair_dir):
        calls["n"] += 1
        if drug == "b":
            raise RuntimeError("crashed")
        return _fake_summary(True)

    monkeypatch.setattr(cli, "run_pair", flaky)
    csv = tmp_path / "pairs.csv"
    pd.DataFrame({"drug": ["a", "b", ""], "disease": ["x", "y", "z"]}).to_csv(
        csv, index=False)
    rc = cli.main(["batch", "--pairs", str(csv), "--out", str(tmp_path)])
    assert rc == 1 and calls["n"] == 2
    summary = pd.read_csv(tmp_path / "batch_summary.csv", encoding="utf-8-sig")
    statuses = list(summary["status"])
    assert statuses.count("ok") == 1 and statuses.count("failed") == 2
    assert "invalid_row" in set(summary["failed_steps"])


def test_batch_resume_skips_successful(tmp_path, monkeypatch):
    """--resume:已有成功 summary.json 的对直接跳过(状态沿用落盘记录),不重跑。"""
    calls = {"n": 0}

    def counting(drug, disease, pair_dir):
        calls["n"] += 1
        return _write_summary(pair_dir, _fake_summary(True))

    monkeypatch.setattr(cli, "run_pair", counting)
    csv = tmp_path / "pairs.csv"
    pd.DataFrame({"drug": ["a"], "disease": ["x"]}).to_csv(csv, index=False)
    out1 = tmp_path / "run1"
    assert cli.main(["batch", "--pairs", str(csv), "--out", str(out1)]) == 0
    assert calls["n"] == 1
    rc = cli.main(["batch", "--pairs", str(csv), "--out", str(out1), "--resume"])
    assert rc == 0 and calls["n"] == 1  # 第二轮被 resume 跳过


# ---------- synergy 子命令 ----------

def _tframe(genes, scores):
    return pd.DataFrame({"approvedSymbol": genes,
                         "score_pchembl": scores, "score_dgidb": scores})


def _fake_synergy_contract(a_genes, b_genes, d_genes=None, **kw):
    return {"schema": "synergy.v1.2",
            "pair": {"drug_a": kw.get("drug_a", ""), "drug_b": kw.get("drug_b", "")},
            "inputs": {"power_limited": False},
            "separation": {"s_ab": 0.0808,
                           "null": {"p_lower": 0.005, "z": 2.6, "mean": 0.0,
                                    "sd": 0.03, "n_perm": kw.get("n_perm")}},
            "geometry_label": "separated"}


def _stub_synergy_chain(monkeypatch, contract_fn=_fake_synergy_contract,
                        a_genes=("G1", "G2"), b_genes=("G3", "G4"),
                        disease_genes=("D1", "D2"), archived="synergy_a_x_b_20261118_000000"):
    """打桩协同链路(打在使用者命名空间):四库合并靶点 → analyze_pair → archive_run。"""
    calls = {"archive": [], "analyze": []}

    monkeypatch.setattr(cli, "get_drug_targets_merged",
                        lambda name: _tframe(list(a_genes), [0.5] * len(a_genes))
                        if name == "A" else _tframe(list(b_genes), [0.5] * len(b_genes)))
    monkeypatch.setattr(cli, "get_disease_targets_merged",
                        lambda name: _tframe(list(disease_genes), [0.5] * len(disease_genes)))

    def fake_analyze(a_genes_, b_genes_, d_genes_=None, **kw):
        calls["analyze"].append({"a": a_genes_, "b": b_genes_, "d": d_genes_, **kw})
        return contract_fn(a_genes_, b_genes_, d_genes_, **kw)

    def fake_archive(_contract, drug_a, drug_b):
        calls["archive"].append((drug_a, drug_b))
        return archived

    monkeypatch.setattr(cli, "analyze_pair", fake_analyze)
    monkeypatch.setattr(cli, "archive_run", fake_archive)
    return calls


def test_synergy_single_mode_ok(tmp_path, monkeypatch):
    """npap synergy --a/--b:靶点传给 core、契约归档、退出码 0;单对模式不写汇总表。"""
    calls = _stub_synergy_chain(monkeypatch)
    rc = cli.main(["synergy", "--a", "A", "--b", "B", "--disease", "cancer",
                   "--n-perm", "50", "--top-n", "0"])
    assert rc == 0
    call = calls["analyze"][0]
    assert call["a"] == ["G1", "G2"] and call["b"] == ["G3", "G4"]
    assert call["d"] == ["D1", "D2"]                 # 疾病不切片,全量入参
    assert call["n_perm"] == 50 and call["proximity_n_perm"] == 50
    assert call["top_n"] is None                     # 0 = 全量,记账为 None
    assert call["sort_rule"] == cli.SORT_RULE
    assert calls["archive"] == [("A", "B")]
    assert not (tmp_path / "synergy_batch_summary.csv").exists()


def test_synergy_batch_mixed_summary(tmp_path, monkeypatch):
    """npap synergy --input:两列旧清单 + --b 固定 B;单对失败不中断,非法行对账,有失败退出 1。"""

    def contract_or_fail(a_genes, b_genes, d_genes=None, **kw):
        if kw.get("drug_b") == "B":
            raise cli.SynergyPrecheckError("too_few_targets_b", "3 in LCC")
        return _fake_synergy_contract(a_genes, b_genes, d_genes, **kw)

    calls = _stub_synergy_chain(monkeypatch, contract_fn=contract_or_fail)
    csv = tmp_path / "batch.csv"
    pd.DataFrame({"Drug_A": ["A", "A", "", "A"], "disease": ["cancer", "", "x", "flu"]}
                 ).to_csv(csv, index=False)  # 第 3 行整行空缺 → 非法行,其余 3 行合法但全被拒算
    rc = cli.main(["synergy", "--input", str(csv), "--b", "B", "--top-n", "0",
                   "--out", str(tmp_path)])
    assert rc == 1
    assert len(calls["analyze"]) == 3                # 合法行照跑不中断
    summary = pd.read_csv(tmp_path / "synergy_batch_summary.csv", encoding="utf-8-sig")
    assert len(summary) == 4                         # 3 合法行 + 1 非法行,每行一条记录
    assert set(summary["status"]) == {"failed"}
    assert "too_few_targets_b: 3 in LCC" in " ".join(str(v) for v in summary["detail"])
    assert "line 4" in " ".join(str(v) for v in summary["detail"])


def test_synergy_batch_ok_rows_and_slicing(tmp_path, monkeypatch):
    """批量成功行:s_ab/几何标签/归档目录进汇总表;切片按 top-n 生效(症状:全量 vs 切片);
    E6 可达性五列随契约摘要进表(v1.2),失败/降级对留空。"""
    calls = _stub_synergy_chain(monkeypatch)
    # 带分数档的靶点表覆盖(链桩默认分数恒同,测不出切片次序)
    monkeypatch.setattr(cli, "get_drug_targets_merged", lambda name: _tframe(
        ["G1", "G2", "G3"] if name == "A" else ["G4", "G5", "G6"],
        [0.1, 0.9, 0.5] if name == "A" else [0.2, 0.8, 0.4]))
    # 挂载桩(真挂载在单测环境会因归一化缓存未就绪降级为 null):固定摘要块,
    # sort_key=|z|×min(w)=2.6×0.6(展示口径,核心数学不在此测)
    def fake_mount(contract, ta=None, tb=None):
        contract["reachability"] = {
            "drug_a": {"tier": "reachable"}, "drug_b": {"tier": "partial"},
            "high_confidence": False, "sort_key": 2.6 * 0.6, "sort_key_note": None}
        return contract
    monkeypatch.setattr(cli, "mount_reachability", fake_mount)
    csv = tmp_path / "batch.csv"
    pd.DataFrame({"drug_a": ["A", "A"], "drug_b": ["B", "B"], "disease": ["cancer", ""]}
                 ).to_csv(csv, index=False)
    rc = cli.main(["synergy", "--input", str(csv), "--top-n", "2",
                   "--out", str(tmp_path)])
    assert rc == 0
    assert calls["analyze"][0]["a"] == ["G2", "G3"]  # dual_source_max_norm 切片取前 2
    assert calls["analyze"][0]["d"] == ["D1", "D2"]  # 有 disease 列的行走疾病锚
    assert calls["analyze"][1]["d"] == []            # 空 disease 单元格 = 无疾病锚
    summary = pd.read_csv(tmp_path / "synergy_batch_summary.csv",
                          encoding="utf-8-sig", dtype=str)
    ok = summary[summary["status"] == "ok"]
    assert len(ok) == 2
    assert (ok["s_ab"] == "0.0808").all()
    assert (ok["geometry_label"] == "separated").all()
    assert ok["directory"].notna().all()
    assert (ok["p_lower"] == "0.005").all()
    # E6 五列(展示列):档位/置信/排序键/标注;sort_key 定稿乘积形式 2.6×0.6
    assert (ok["r_tier_a"] == "reachable").all()
    assert (ok["r_tier_b"] == "partial").all()
    assert (ok["r_high_conf"] == "False").all()
    assert (ok["r_sort_key"] == "1.5600").all()
    assert ok["r_sort_key_note"].isna().all()       # 空 CSV 单元格读回即 NaN


def test_synergy_no_targets_token(tmp_path, monkeypatch):
    """四库查无靶点:按失败计退出码 1,detail 带稳定令牌(与 API/前端同词表)。"""
    monkeypatch.setattr(cli, "get_drug_targets_merged", lambda name: pd.DataFrame())
    monkeypatch.setattr(cli, "get_disease_targets_merged", lambda name: pd.DataFrame())
    rc = cli.main(["synergy", "--a", "A", "--b", "B"])
    assert rc == 1


def test_synergy_interactome_not_built(tmp_path, monkeypatch):
    """背景互作组未构建:core 抛 InteractomeNotBuiltError,CLI 记失败不崩溃。"""

    def not_built(*a, **k):
        raise cli.InteractomeNotBuiltError("interactome not built")

    _stub_synergy_chain(monkeypatch, contract_fn=not_built)
    rc = cli.main(["synergy", "--a", "A", "--b", "B"])
    assert rc == 1


def test_read_synergy_csv_validation(tmp_path):
    """批量 CSV 解析:drug_a 列必需(缺列抛错);--b 优先于列;空缺行记非法(行号从 2 计);
    disease 单元格缺失回退 --disease,两者都缺 = 无疾病锚。"""
    csv = tmp_path / "b.csv"
    pd.DataFrame({"drug_a": ["A1", "A2", "", "A4"], "drug_b": ["B", "", "B", "B"],
                  "disease": ["d1", "", "", ""]}).to_csv(csv, index=False)
    rows, bad = cli._read_synergy_csv(str(csv), None, "")
    assert rows == [("A1", "B", "d1"), ("A4", "B", "")]
    assert bad == [(3, "empty drug_a or drug_b"),   # A2 的 drug_b 空
                   (4, "empty drug_a or drug_b")]   # 空行
    rows2, bad2 = cli._read_synergy_csv(str(csv), "FixedB", "Dis")
    assert rows2 == [("A1", "FixedB", "d1"), ("A2", "FixedB", "Dis"),
                     ("A4", "FixedB", "Dis")]        # --b/--disease 作整批默认
    assert bad2 == [(4, "empty drug_a or drug_b")]
    no_a = tmp_path / "no_a.csv"
    pd.DataFrame({"drug": ["A1"]}).to_csv(no_a, index=False)
    with pytest.raises(ValueError, match="drug_a"):
        cli._read_synergy_csv(str(no_a), None, "")


def test_synergy_mode_validation(tmp_path):
    """用法校验:--input 与 --a 互斥(双给/都不给都报错);单对缺 --b 报错;--n-perm <10 报错。"""
    assert cli.main(["synergy"]) == 1
    assert cli.main(["synergy", "--a", "A", "--b", "B",
                     "--input", str(tmp_path / "x.csv")]) == 1
    assert cli.main(["synergy", "--a", "A"]) == 1
    assert cli.main(["synergy", "--a", "A", "--b", "B", "--n-perm", "5"]) == 1
    assert cli.main(["synergy", "--a", "A", "--b", "B", "--top-n", "-3"]) == 1


def test_synergy_pair_crash_does_not_abort_batch(tmp_path, monkeypatch):
    """批量中某对 analyze_pair 意外崩溃:该对记失败照跑下一对(与 batch 同纪律),退出码 1。"""
    calls = {"n": 0}

    def flaky(a_genes, b_genes, d_genes=None, **kw):
        calls["n"] += 1
        if kw.get("drug_b") == "B":
            raise RuntimeError("networkx exploded")
        return _fake_synergy_contract(a_genes, b_genes, d_genes, **kw)

    _stub_synergy_chain(monkeypatch, contract_fn=flaky)
    csv = tmp_path / "batch.csv"
    pd.DataFrame({"drug_a": ["A", "A"], "drug_b": ["B", "C"]}).to_csv(csv, index=False)
    rc = cli.main(["synergy", "--input", str(csv), "--out", str(tmp_path)])
    assert rc == 1 and calls["n"] == 2                 # 第二对照跑
    summary = pd.read_csv(tmp_path / "synergy_batch_summary.csv",
                          encoding="utf-8-sig", dtype=str)
    rows = summary.set_index("drug_b")
    assert rows.loc["C", "status"] == "ok"
    assert "RuntimeError" in rows.loc["B", "detail"]
