"""pytest 公共夹具:路径引导、绘图后端、临时缓存目录。

夹具(fixture)= pytest 替你"自动备料 + 自动收拾"的机制:
测试函数把夹具名写进参数表,pytest 就在测试开始前把东西准备好、
结束后自动回收。
"""
import glob
import os
import sys

import networkx as nx
import pytest

# ---- 让 from WY import config / from WY.core.* 生效(与业务代码同款绝对导入)----
# 可编辑安装(pip install -e .)已提供 WY 可见性时不动 sys.path,
# 与 tests/test_architecture.py 的「sys.path 零容忍」约定保持同一立场。
REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
try:
    import WY  # noqa: F401
except ImportError:
    sys.path.insert(0, REPO_ROOT)

# ---- 无界面绘图后端:必须在任何测试 import pyplot 之前钉死 ----
import matplotlib  # noqa: E402

matplotlib.use("Agg", force=True)

# 会写盘的 config 属性全清单(逐一核对过 config.py)。子目录在 config 导入期
# 已从 CACHE_DIR/DOWNLOADS_DIR 派生拼接好,所以必须逐个替换,只换 CACHE_DIR 无效:
# - 缓存目录:十类数据源/算法缓存
# - 对接缓存:四个子目录 + UniProt 基因映射缓存文件
# - 下载/日志:MD 结果、星形文件、GEO 结果、日志目录
# - 单文件:HTTP 缓存、DisGeNET 限流状态、UI 设置
_SANDBOX_ATTRS = (
    "CACHE_DIR",
    "PPI_CACHE_DIR", "ENRICHMENT_CACHE_DIR", "DRUG_CACHE_DIR",
    "DISEASE_CACHE_DIR", "MERGED_CACHE_DIR", "GSEA_GMT_DIR",
    "INTERACTOME_CACHE_DIR", "PROXIMITY_CACHE_DIR", "RWR_CACHE_DIR",
    "DOCKING_CACHE_DIR", "DOCKING_RECEPTOR_CACHE_DIR",
    "DOCKING_LIGAND_CACHE_DIR", "DOCKING_RAW_CACHE_DIR",
    "UNIPROT_LOOKUP_CACHE",
    "DOWNLOADS_DIR", "MD_RESULT_DIR", "MD_STAR_DIR", "GEO_RESULT_DIR",
    "TRANSFER_DIR",
    "LOG_DIR",
    "HTTP_CACHE_FILE", "DISGENET_RATE_LIMIT_STATE_FILE",
    "UI_SETTINGS_FILE",
)

# 互作组三目录仅在「双条件齐全」时豁免沙箱:NPAP_TEST_REAL_INTERACTOME=1
# 且当前测试带 @pytest.mark.real_interactome 标记。单靠环境变量不够——
# 缓存治理类测试(test_interactome_cache.py)默认假设自己在空沙箱里演练,
# 让它们见到真实目录会覆盖/删除真文件(2026-10 曾因此毁掉真实 v12.0 三件套,
# 靠 tools/build_interactome.py 重建才恢复)。
# 标记的 5 条测试在无数据的机器上开关无副作用:4 条集成测试 is_built() 为假 →
# 自动跳过;test_api 的状态端点冒烟不跳过,落到未构建形态照常通过。
# 豁免期间 *_real_and_cached 会把 selfcheck_* 前缀的缓存文件写进真实缓存
# 目录(带前缀自清理,与自检脚本时代同款)。
_REAL_INTERACTOME_ATTRS = (
    "INTERACTOME_CACHE_DIR", "PROXIMITY_CACHE_DIR", "RWR_CACHE_DIR",
)


@pytest.fixture(autouse=True)
def _sandbox_caches(request, tmp_path, monkeypatch):
    """把所有会写盘的缓存/输出路径统一指到本次测试的临时目录。

    autouse=True:不用声明就自动作用于每个测试;tmp_path 是 pytest 自带夹具,
    每个测试独享一个临时文件夹,测试结束自动删除——测试之间互不干扰,
    也绝不触碰真实 Static/ 下的缓存与下载数据。

    有意不进沙箱的属性:
    - CLI_RESULTS_DIR:默认空串即「不写 CLI 结果」,强行指向临时目录反而改变
      语义;需要它的测试自行 patch;
    - VINA_DIR/OBABEL_DIR 及各 EXE:外部工具发现结果,不写盘;
    - GEO_SERIES_CACHE_SUBDIR:相对子目录名,运行时由 CACHE_DIR 拼接,
      换 CACHE_DIR 即已生效;
    - 互作组三目录:仅在 NPAP_TEST_REAL_INTERACTOME=1 且测试带
      @pytest.mark.real_interactome 时豁免(双条件,缺一不可)。
    """
    from WY import config

    attrs = _SANDBOX_ATTRS
    if os.environ.get("NPAP_TEST_REAL_INTERACTOME") == "1" \
            and request.node.get_closest_marker("real_interactome"):
        attrs = tuple(a for a in _SANDBOX_ATTRS if a not in _REAL_INTERACTOME_ATTRS)
        # 可见性防线:碰真实数据必须留在终端里。print 连同 sys.__stdout__
        # 都会被 pytest 的 fd 级捕获吞掉,只有 terminal reporter 不受捕获影响
        reporter = request.config.pluginmanager.getplugin("terminalreporter")
        if reporter is not None:
            reporter.write_line(
                f"[real-interactome] 沙箱已豁免: {request.node.nodeid} "
                f"正接触真实目录 {', '.join(_REAL_INTERACTOME_ATTRS)}",
                yellow=True)
    for attr in attrs:
        monkeypatch.setattr(config, attr, str(tmp_path / attr.lower()))

    # ML 结果根(default_results_root = CLI_RESULTS_DIR 或 <BASE_DIR>/results)
    # 同样按测试隔离:history/runs 端点会扫描 results/mlscreen,不隔离会把
    # 机器上的历史 CLI 运行(如 GSE193066_fibrosis)读进"期望为空"的断言
    import WY.core.ml_pipeline as _mlp

    monkeypatch.setattr(_mlp, "default_results_root",
                        lambda: str(tmp_path / "results"), raising=False)

    # 基准实验日志同理(台账 B13):reachability_benchmark._append_log 的路径由模块
    # 自身位置拼出、不经 config,上面的路径沙箱覆盖不到——测试调 run_calibration
    # 曾把沙箱行写进真实 WY/benchmark/experiments.log(2026-11-29 队友侧 12 行中
    # 7 行、本机 6 行全是沙箱行)。统一改道本次测试的临时目录;要断言日志行的
    # 测试自行再 patch 成捕获(test_reachability_benchmark 即如此)。
    import WY.benchmark.reachability_benchmark as _rb

    def _append_log_sandbox(line: str, _path=str(tmp_path / "experiments.log")) -> None:
        with open(_path, "a", encoding="utf-8") as f:
            f.write(line)

    monkeypatch.setattr(_rb, "_append_log", _append_log_sandbox)


# ---- ML 测试降耗开关:默认瘦身跑,设 NPAP_ML_TEST_FULL=1 恢复生产参数 ----
# Boruta 影子检验每次迭代都要训一棵随机森林,是 ML 套件约八成耗时的来源。
# 日常 CI 只验证行为语义(信号召回/种子一致/LOOCV 切换/分母回归),不需要
# 12/5 轮/200 树的完整统计动力学;改统计参数(_BORUTA_ITER_*/_RF_N_TREES/
# 算法超参)或发版前,手动跑一次全参档:NPAP_ML_TEST_FULL=1 pytest
# 降档语义(有意为之,知悉再用):
# - Boruta 全量档 12→6:二项确认门仍可达(需 6/6 命中,p=0.016<0.05),确认分支仍被走到;
# - bootstrap 档 5→3:确认门在 3 轮下数学上不可达(p 最小 0.125>0.05),
#   rf_boruta 退化为纯 RF 增益(走产品代码里 confirmed 为空的分支,同样是定义行为)。
# - RF 树数 200→100(2026-11-07 探针对照:同种子同迭代下信号召回 10/15 不变,
#   label_shuffle 上限护栏余量反而增大 4→3,CV AUC/cv_mean 稳定,四重场景省 30%,
#   生产档仍 200 树)。
@pytest.fixture(autouse=True)
def _ml_slim_params(monkeypatch):
    if os.environ.get("NPAP_ML_TEST_FULL") == "1":
        yield
        return
    import WY.core.ml_screening as ml

    monkeypatch.setattr(ml, "_BORUTA_ITER_FULL", 6)
    monkeypatch.setattr(ml, "_BORUTA_ITER_BOOT", 3)
    monkeypatch.setattr(ml, "_RF_N_TREES", 100)
    yield


# ---- 跨文件共享的测试小助手(多个 test_*.py 逐字重复,统一于此防漂移) ----
# 变体版的假响应类(test_disgenet/fetch_chains/interactome 各有 payload/headers/
# 流式差异)仍留在各自文件,不强行归一。

class _FakeResp:
    """最小假响应:只需要 .json()。"""

    def __init__(self, payload):
        self._payload = payload

    def json(self):
        return self._payload


def _mkfile(path: str, content: str = "x") -> str:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(content)
    return path


def _karate() -> nx.Graph:
    G = nx.karate_club_graph()
    return nx.relabel_nodes(G, {i: f"G{i:02d}" for i in G.nodes()})


def _purge(pattern):
    """按 glob 模式删除旧缓存文件,文件不存在时为无害空操作。"""
    for old in glob.glob(pattern):
        try:
            os.remove(old)
        except OSError:
            pass


def _skip_unless_interactome_built(species: str = "Human") -> None:
    """带 real_interactome 标记的测试共用的跳过闸:读不到已构建的互作组就跳过。

    is_built() 为假有两种成因,按开关状态分别说明,免得提示语误导:
    - 未设 NPAP_TEST_REAL_INTERACTOME:沙箱把互作组目录换成了空临时目录,
      本机构建与否无从得知(也无需得知);
    - 已设开关:沙箱已豁免,是真的没构建——直接给出构建命令。
    """
    from WY.core import interactome as itx

    if itx.is_built(species):
        return
    if os.environ.get("NPAP_TEST_REAL_INTERACTOME") == "1":
        pytest.skip(f"{species} 背景互作组未构建:在 WY 目录下运行 python tools/build_interactome.py")
    pytest.skip(f"{species} 背景互作组被 conftest 沙箱屏蔽;"
                "设 NPAP_TEST_REAL_INTERACTOME=1 且本机已构建时才运行")


def _atom_line(rec: str, serial: int, name: str, resn: str, chain: str,
               resi: int, x: float, y: float, z: float, elem: str = "C") -> str:
    """按 PDB/pdbqt 列格式拼一条原子记录(elem 处 pdbqt 传 AutoDock 原子类型);
    列宽是唯一正确性要点,只保留一份防两处漂移。"""
    return (f"{rec:<6s}{serial:5d}  {name:<3s} {resn:>3s} {chain}{resi:>4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}\n")


def _write_tmp(path: str, lines: list[str]) -> str:
    with open(path, "w", encoding="utf-8") as f:
        f.write("".join(lines))
    return path


# ---- 二期桩地基(1.9 泛癌集 / 1.10 精选工具) ----
# 只提供"数据构造 + 假 HTTP"两件最小工具,具体 schema 属各模块自己的契约
# (DrugComb/CCLE 的桩留待对应的 benchmark 落地时补,不在这里替队友拍板)。

class _StubResp:
    """假响应:同时提供 .json()/.text/.status_code,够 http_client 与 requests 两路用。"""

    def __init__(self, status: int, payload=None, text: str | None = None):
        self.status_code = status
        self._payload = payload
        self.text = text if text is not None else ""
        self.encoding = "utf-8"

    def json(self):
        if self._payload is None:
            raise ValueError("no json body")
        return self._payload


class FakeHTTP:
    """按 URL 子串路由的假 HTTP:注册 JSON/文本响应,记录调用序列。

    用法:
        http = FakeHTTP().json("api.fda.gov", payload).text("dailymed", xml)
        monkeypatch.setattr(mod, "_request", http.handle)
    """

    def __init__(self):
        self.routes: list[tuple[str, _StubResp]] = []
        self.calls: list[tuple[str, str]] = []

    def json(self, needle: str, payload, status: int = 200) -> "FakeHTTP":
        self.routes.append((needle, _StubResp(status, payload=payload)))
        return self

    def text(self, needle: str, text: str, status: int = 200) -> "FakeHTTP":
        self.routes.append((needle, _StubResp(status, text=text)))
        return self

    def handle(self, method: str, url: str, **kwargs):
        self.calls.append((method, url))
        for needle, resp in self.routes:
            if needle in url:
                return resp
        return _StubResp(404)


@pytest.fixture()
def fake_http():
    """空路由的假 HTTP;用例里链式注册即可。"""
    return FakeHTTP()


def spl_xml(moa_text: str, setid: str = "07b4ee2a-8435-4d38-a6b0-b919e3424153") -> str:
    """最小可用 SPL XML:含 12.1 机制章节(LOINC 43679-0)与一个无关章节。"""
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<document xmlns="urn:hl7-org:v3">
  <setId root="{setid}"/>
  <component><structuredBody>
    <component><section ID="S7">
      <code code="34067-9" codeSystem="2.16.840.1.113883.6.1"/>
      <title>1 INDICATIONS AND USAGE</title>
      <text><paragraph>Not the mechanism.</paragraph></text>
    </section></component>
    <component><section ID="S12.1">
      <code code="43679-0" codeSystem="2.16.840.1.113883.6.1"/>
      <title>12.1 Mechanism of Action</title>
      <text><paragraph>{moa_text}</paragraph></text>
    </section></component>
  </structuredBody></component>
</document>"""


def cancermine_tsv(rows: list[tuple[str, str, int]]) -> str:
    """CancerMine collated 最小形状:gene_normalized / role / citation_count。"""
    lines = ["gene_normalized\tcancer_normalized\trole\tcitation_count"]
    for gene, role, citations in rows:
        lines.append(f"{gene}\tgeneric cancer\t{role}\t{citations}")
    return "\n".join(lines) + "\n"


@pytest.fixture()
def spl_xml_factory():
    """构造最小 SPL XML(可指定机制章节正文与 setid)。"""
    return spl_xml


@pytest.fixture()
def cancermine_factory():
    """构造 CancerMine collated TSV 文本。"""
    return cancermine_tsv
