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

    def test_run_calibration_end_to_end(self, monkeypatch, tmp_path):
        """合成桩全链路:沙箱归一化缓存 + ChEMBL/RWR 桩 → 标定组网格 +
        metformin 工况 + experiments.log 追加;隔离断言全程在位。"""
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

        targets = {
            "metformin": pd.DataFrame({
                "approvedSymbol": ["LMNA", "OCT1"],
                "assay_type": ["F", "F"],
                "pchembl_value": [8.46, 4.7]}),  # LMNA→3.5nM(reachable,R 大);
            # OCT1→20µM(R≈0.39,partial)
            "ramipril": pd.DataFrame({
                "approvedSymbol": ["ACE"],
                "assay_type": ["F"],
                "pchembl_value": [8.3]}),        # → ≈5nM(reachable)
        }
        monkeypatch.setattr(rb, "load_drug_targets_cache",
                            lambda drug: targets.get(drug))
        import WY.core.network_algorithms as na

        monkeypatch.setattr(
            na, "run_rwr_cached",
            lambda seeds, species="Human", **kw: {
                "ok": True,
                "seeds": [{"gene": g, "score": s} for g, s in
                          {"LMNA": 0.020, "OCT1": 0.016, "SLC22A1": 0.014,
                           "U1": 0.025, "U2": 0.022, "ACE": 0.018}.items()
                          if g in set(seeds)],
                "top_nonseed": [{"gene": g, "score": s} for g, s in
                                (("U1", 0.025), ("U2", 0.022))],
                "coverage": {"seed_in_lcc": len(seeds), "seed_total": len(seeds)},
            })
        csv_path = tmp_path / "curated.csv"
        csv_path.write_text(
            "drug,label_mechanism_targets,decision\n"
            'metformin,"OCT1, SLC22A1",确认\n'
            "ramipril,ACE,确认\n"
            "caffeine,ADORA2A,待定\n", encoding="utf-8")
        res = rb.run_calibration(None, str(csv_path), k=4, test_frac=0.3,
                                 seed=0, include_test=False)
        assert res["split"]["stratified"] is False        # CSV 无类别列,如实单层
        assert set(res["table"]["w_unknown"]) == set(rb.W_UNKNOWN_GRID)
        assert "metformin_case" in res
        assert os.path.isfile(os.path.join("WY", "benchmark", "experiments.log"))
