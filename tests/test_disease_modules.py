"""core/disease_modules 单元测试(清单 §1.4,队友名下)。

手算对照全覆盖四个陷阱:
  #2 超几何参数顺序(M=全图节点数, n=模块内节点数, N=候选度数)——
     _diamond_pvalue(2,2,2,6)=C(2,2)/C(6,2)=1/15,填错位不报错但数值不同
  小图扩张顺序手算推演(论文式示例):A,B 种子 → C(k_out=2) → F → D
  #3 交集外基因计数入报告 / #4 三方法同 N / #5 秩从 1 开始
RWR 走合成 ctx(无需真实互作组),零改动复用一期 _rwr_from_context。
"""

import networkx as nx
import numpy as np
import pandas as pd
import pytest

from WY.core import disease_modules as dmo


def _ctx_from_graph(g: nx.Graph):
    """合成 LCC 上下文(与 network_algorithms._lcc_context 同构)。"""
    nodes = tuple(sorted(g.nodes()))
    idx = {x: i for i, x in enumerate(nodes)}
    Mt = nx.to_scipy_sparse_array(g, nodelist=nodes, weight=None, format="csr")
    degree_map = {x: int(d) for x, d in g.degree()}
    return nodes, idx, Mt, degree_map


@pytest.fixture()
def ctx():
    """6 节点小图:A-B,A-C,B-C(种子三角),A-D,D-E,B-F。
    度:A=3,B=3,C=2,D=2,E=1,F=1。扩张顺序可手算推演。"""
    g = nx.Graph()
    g.add_edges_from([("A", "B"), ("A", "C"), ("B", "C"),
                      ("A", "D"), ("D", "E"), ("B", "F")])
    return _ctx_from_graph(g)


class TestDiamond:
    def test_pvalue_param_order_hand_calc(self):
        """陷阱#2:手算对照。M=6, n_mod=2, k=2, k_out=2 →
        P(X≥2)=C(2,2)C(4,0)/C(6,2)=1/15≈0.0667;填错位会得到别的数。"""
        assert dmo._diamond_pvalue(2, 2, 2, 6) == pytest.approx(1 / 15)
        assert dmo._diamond_pvalue(1, 2, 2, 6) == pytest.approx(0.6)  # (8+1)/15
        assert dmo._diamond_pvalue(0, 2, 2, 6) == pytest.approx(1.0)  # 无连接

    def test_expansion_order_hand_calc(self, ctx):
        """小图扩张顺序手算推演(严格按原文逐步重算):
        step1 {A,B}: C: P(X≥2|6,2,2)=1/15 最小 → 入模;
        step2 {A,B,C}: F: P(X≥1|6,3,1)=0.5 < D 的 0.8 → 入模;
        step3: D: 14/15 < E 的 1 → 入模。n=5 时 join_order=[C,F,D]。"""
        res = dmo.diamond_expand(ctx, ["A", "B"], n=5)
        assert res["join_order"] == ["C", "F", "D"]
        assert res["module"] == ["A", "B", "C", "F", "D"]  # 种子在前基因序
        assert res["n_added"] == 3

    def test_seeds_out_of_lcc_counted(self, ctx):
        res = dmo.diamond_expand(ctx, ["A", "Z"], n=3)
        assert res["coverage"]["seeds_out_of_lcc"] == ["Z"]   # 不静默丢(陷阱#3)
        assert res["coverage"]["seeds_in_lcc"] == 1


class TestNeighbor:
    def test_ranking_by_seed_connection(self, ctx):
        """连接种子数降序:C(2)>D(1,度高)>F(1)>E(0);n=5 需 3 个 → C,D,F。"""
        res = dmo.neighbor_expansion(ctx, ["A", "B"], n=5)
        assert res["join_order"] == ["C", "D", "F"]
        assert res["module"] == ["A", "B", "C", "D", "F"]


class TestRwr:
    def test_reuse_and_size(self, ctx):
        res = dmo.rwr_module(ctx, ["A", "B"], n=5)
        assert res["ok"] is True
        assert len(res["module"]) == 5                       # 统一 N(陷阱#4)
        assert set(res["module"][:2]) == {"A", "B"}          # 种子在前(按 RWR 得分降序)
        assert set(res["join_order"]) <= {"C", "D", "E", "F"}

    def test_empty_seeds_reported(self, ctx):
        res = dmo.rwr_module(ctx, ["Z"], n=5)
        assert res["ok"] is False and res["error"] == "empty_after_filter"


class TestConsensus:
    def test_same_n_and_rank_semantics(self, ctx):
        out = dmo.consensus_targets(ctx, ["A", "B"], n=5, k=2)
        assert out["ok"] is True
        assert len(set(out["module_sizes"].values())) == 1   # 三方法同 N(陷阱#4)
        df = out["consensus"]
        assert df["rwr_rank"].min() == 1                     # 秩从 1(陷阱#5)
        assert df["diamond_rank"].min() == 1
        # C 在三种方法都是首个扩张成员 → n_methods=3 且 consistent;
        # 种子占秩 1-2,C 的三方法秩均=3 → 共识分 3.0,且为非种子最优
        c = df.set_index("gene").loc["C"]
        assert c["n_methods"] == 3 and bool(c["consistent"])
        assert c["consensus_score"] == pytest.approx(3.0)
        nonseed = df[~df["is_seed"]]
        assert c["consensus_score"] == nonseed["consensus_score"].min()
        assert bool(df.set_index("gene").loc["A", "is_seed"])

    def test_k_flag_and_out_of_lcc_merge(self, ctx):
        out = dmo.consensus_targets(ctx, ["A", "ZZ"], n=5, k=3)
        assert out["coverage"]["seeds_out_of_lcc"] == ["ZZ"]
        assert out["k"] == 3
        df = out["consensus"].set_index("gene")
        assert not bool(df.loc["D", "consistent"]) or df.loc["D", "n_methods"] >= 3

    def test_deterministic(self, ctx):
        a = dmo.consensus_targets(ctx, ["A", "B"], n=5)["consensus"]
        b = dmo.consensus_targets(ctx, ["A", "B"], n=5)["consensus"]
        pd.testing.assert_frame_equal(a, b)                  # 可复现红线


class TestSignificance:
    def test_smoke_small_perms(self, ctx):
        out = dmo.module_significance(ctx, ["A", "B"], n=5,
                                      n_perms=5, null_seed=0)
        assert set(out["methods"]) == {"rwr", "diamond", "neighbor"}
        for m in out["methods"].values():
            assert 0 < m["p"] <= 1.0                          # 经验单侧 p
            assert m["observed_cohesion"] >= 0
        again = dmo.module_significance(ctx, ["A", "B"], n=5,
                                        n_perms=5, null_seed=0)
        assert out["methods"] == again["methods"]             # 种子固定可复现

    def test_seed_module_cohesion_positive(self, ctx):
        out = dmo.module_significance(ctx, ["A", "B"], n=5,
                                      n_perms=3, null_seed=1)
        assert out["methods"]["diamond"]["observed_cohesion"] >= 2  # 种子三角+连接


class TestExport:
    def test_export_consensus_csv(self, ctx, tmp_path):
        out = dmo.consensus_targets(ctx, ["A", "B"], n=5)
        path = dmo.export_consensus_csv(out["consensus"],
                                        str(tmp_path / "consensus_targets.csv"))
        df = pd.read_csv(path, comment="#")
        assert "consensus_score" in df.columns and len(df) == len(out["consensus"])


class TestProgressHooks:
    """2026-11-28 UI 进度条钩子(§1.12):步进/逐置换回调只读不动结果——
    同输入同输出(可复现红线);CLI 不传即零开销,core 不解释回调语义。"""

    def test_diamond_step_progress_fires(self, ctx):
        calls = []
        res = dmo.diamond_expand(ctx, ["A", "B"], n=5,
                                 step_progress=lambda m, d, t: calls.append((m, d, t)))
        assert res["join_order"] == ["C", "F", "D"]  # 与无钩子逐字一致
        # 每入模一步上报一次:3 步扩张 → (diamond, 模块当前大小, n_target)
        assert calls == [("diamond", 3, 5), ("diamond", 4, 5), ("diamond", 5, 5)]

    def test_diamond_no_hook_same_result(self, ctx):
        assert (dmo.diamond_expand(ctx, ["A", "B"], n=5)["join_order"]
                == dmo.diamond_expand(ctx, ["A", "B"], n=5,
                                      step_progress=lambda *_: None)["join_order"])

    def test_consensus_passes_hook_through(self, ctx):
        calls = []
        dmo.consensus_targets(ctx, ["A", "B"], n=5, k=2,
                              step_progress=lambda m, d, t: calls.append((m, d, t)))
        assert calls and all(m == "diamond" for m, _d, _t in calls)  # 仅 DIAMOnD 步进

    def test_significance_perm_progress_fires(self, ctx):
        calls = []
        dmo.module_significance(ctx, ["A", "B"], n=3, n_perms=4,
                                perm_progress=lambda m, d, t: calls.append((m, d, t)))
        methods = [m for m, _d, _t in calls]
        assert methods == ["rwr"] * 4 + ["diamond"] * 4 + ["neighbor"] * 4
        assert all(d == i + 1 for i, (_m, d, _t) in enumerate(calls[:4]))
        assert {t for _m, _d, t in calls} == {4}


# ---- 无损提速等价性(2026-12-12):批量去重计算 vs 逐候选调用 ----

def _diamond_reference(ctx, seeds, n):
    """提速前 diamond_expand 的逐步逻辑(逐候选用 _diamond_pvalue),作等价性
    对照。只活在测试里:生产代码不留第二份算法实现。"""
    nodes, _idx, _Mt, degree_map = ctx
    g = dmo._graph_from_ctx(ctx)
    adjacency = {v: set(g[v]) for v in nodes}
    seed_in, _out = dmo._seeds_intersect(ctx, seeds)
    module, mod_set, join = list(seed_in), set(seed_in), []
    cands = [v for v in nodes if v not in mod_set]
    n_target = dmo._module_size(n)
    while len(module) < n_target and cands:
        best = None
        for v in cands:
            k = len(adjacency[v] & mod_set)
            p = (1.0 if k == 0 else
                 dmo._diamond_pvalue(k, len(mod_set), int(degree_map[v]), len(nodes)))
            key = (p, -k, v)
            if best is None or key < best:
                best = key
        cands.remove(best[2])
        module.append(best[2])
        mod_set.add(best[2])
        join.append(best[2])
    return join


class TestDiamondSpeedupEquivalence:
    def test_batch_pvalue_equals_scalar(self):
        """批量形与逐个调用逐元素完全相等。含边界:k_out=1、k_out=度数、
        k_out=模块大小、真实图量级的参数。"""
        for M, n_mod in ((6, 2), (10, 9), (300, 7), (300, 250), (15882, 1161)):
            pairs = [(k_out, k) for k in (1, 2, 5, 50, 300, 2000) if k <= M
                     for k_out in range(0, min(k, n_mod) + 1)]
            batch = dmo._diamond_pvalues([p[0] for p in pairs], n_mod,
                                         [p[1] for p in pairs], M)
            for (k_out, k), val in zip(pairs, batch):
                assert float(val) == dmo._diamond_pvalue(k_out, n_mod, k, M)

    @pytest.mark.parametrize("graph_kind,seed", [
        ("ba", 0), ("ba", 1), ("regular", 0), ("regular", 1), ("regular", 2)])
    def test_join_order_identical_to_scalar_reference(self, graph_kind, seed):
        """扩张顺序与提速前的逐候选实现完全相同。正则图度数全同 → p 值大量
        并列,专测 tie-break(p 升序 → k_out 降序 → 基因字典序)未被改动;
        BA 图度数异质,覆盖一般情形。"""
        if graph_kind == "ba":
            g = nx.barabasi_albert_graph(150, 3, seed=seed)
        else:
            g = nx.random_regular_graph(4, 150, seed=seed)
        assert nx.is_connected(g)
        g = nx.relabel_nodes(g, {i: f"G{i:03d}" for i in g.nodes})
        ctx = _ctx_from_graph(g)
        rng = np.random.default_rng(seed)
        for _ in range(4):
            seeds = sorted(rng.choice(sorted(g.nodes),
                                      size=int(rng.integers(1, 60)),
                                      replace=False).tolist())
            k_add = int(rng.integers(1, 40))
            n = len(seeds) + k_add          # 种子全在图内 → 恰好新增 k_add 个
            got = dmo.diamond_expand(ctx, seeds, n=n)
            assert got["join_order"] == _diamond_reference(ctx, seeds, n)
            assert len(got["join_order"]) == k_add


# ---- 新增数 K 口径(2026-12-13,网页面板 / CLI modules / 留一法回测统一) ----

class TestKAdd:
    """k_add = 每轮各方法新增的基因数,模块规模 = 落在 LCC 的种子数 + k_add。
    n 口径(模块总规模)原样保留,只给 benchmark/consensus_ablation.py 用。"""

    def test_expands_regardless_of_seed_count(self, ctx):
        """n 口径下种子数 ≥ N 即零扩张(网页面板 N 上限 300,大靶点集疾病全踩中,
        台账 B16);K 口径只看新增数。"""
        res = dmo.consensus_targets(ctx, ["A", "B"], k_add=1, k=2)
        assert res["ok"] is True and res["k_add"] == 1
        assert set(res["module_sizes"].values()) == {3}      # 2 种子 + 1,三方法等长
        assert res["modules"]["diamond"][2:] == ["C"]        # k_out=2 最显著者入模
        assert len(res["consensus"]) == 3

    def test_equals_n_mode_when_n_is_seeds_plus_k(self):
        """等价性:k_add=K 与 n=种子数+K 的模块与共识表逐格相同(种子全在图内)。"""
        g = nx.relabel_nodes(nx.barabasi_albert_graph(120, 3, seed=5),
                             {i: f"G{i:03d}" for i in range(120)})
        ctx = _ctx_from_graph(g)
        rng = np.random.default_rng(0)
        for _ in range(3):
            seeds = sorted(rng.choice(sorted(g.nodes), size=int(rng.integers(1, 60)),
                                      replace=False).tolist())
            k_add = int(rng.integers(1, 30))
            a = dmo.consensus_targets(ctx, seeds, k_add=k_add, k=2)
            b = dmo.consensus_targets(ctx, seeds, n=len(seeds) + k_add, k=2)
            pd.testing.assert_frame_equal(a["consensus"], b["consensus"])
            assert a["modules"] == b["modules"]
            assert a["k_add"] == k_add and b["k_add"] is None

    def test_seeds_out_of_lcc_not_counted(self, ctx):
        """目标规模只数落在 LCC 的种子(陷阱#3 的计数口径同源):[A, Z] + 新增 2 → 模块 3。"""
        res = dmo.diamond_expand(ctx, ["A", "Z"], k_add=2)
        assert len(res["module"]) == 3 and res["n_added"] == 2
        assert res["coverage"]["seeds_out_of_lcc"] == ["Z"]

    def test_unavailable_loud(self, ctx):
        """可新增的候选不足 K:响亮报错,不产出规模不齐的共识(陷阱#4)。n 口径
        同样情形沿用旧行为——零扩张、不报错(consensus_ablation 依赖)。"""
        res = dmo.consensus_targets(ctx, ["A", "B"], k_add=5)  # 图里只剩 4 个非种子
        assert res["ok"] is False and res["error"] == "k_add_unavailable"
        assert res["consensus"] is None and res["k_add"] == 5
        old = dmo.consensus_targets(ctx, ["A", "B"], n=1)
        assert old["ok"] is True and set(old["module_sizes"].values()) == {2}

    def test_bad_args_rejected(self, ctx):
        with pytest.raises(ValueError):
            dmo.diamond_expand(ctx, ["A", "B"], n=5, k_add=1)  # 两种口径只能给一个
        for bad in (0, -3):
            with pytest.raises(ValueError):
                dmo.consensus_targets(ctx, ["A", "B"], k_add=bad)
            with pytest.raises(ValueError):                   # 开跑置换之前就拒绝
                dmo.module_significance(ctx, ["A", "B"], k_add=bad, n_perms=2)

    def test_significance_same_k_for_null_seeds(self, ctx):
        """置换检验:零模型种子集与观测同样大小,K 口径下每次置换同样新增
        k_add 个——观测与零分布的模块规模才齐。"""
        out = dmo.module_significance(ctx, ["A", "B"], k_add=2, n_perms=3, null_seed=0)
        assert out["k_add"] == 2 and out["n"] == 4
        assert all(m["n_perms"] == 3 and 0 < m["p"] <= 1.0
                   for m in out["methods"].values())
