"""WY.api 的冒烟测试(FastAPI TestClient,进程内,不占端口):50 个端点逐个「路由通」。

冒烟口径(不是端到端,业务语义的唯一定义在 core,由各自模块测试覆盖):
- 读端点:断言 200 + 响应形状;
- 写端点:断言校验防线(400/404/穿越拦截);
- job 端点:代表性走完「提交 → 轮询 → done/error」管线,任务体内的 core 重活
  一律打桩(打在任务函数实际解析的命名空间:api 模块命名空间或 core 源模块);
- 安全红线单列:路径穿越(../)与越权名必须在 400/404 被堵住。

不触碰真实落盘:conftest 沙箱接管全部缓存/下载/日志目录。会写盘的唯一例外是
save_api_env 会写 <repo>/WY/API.env(config.BASE_DIR 不在沙箱清单),该端点测试打桩替身;
另有一条只读例外:test_interactome_status_payload 带 real_interactome 标记,设
NPAP_TEST_REAL_INTERACTOME=1 时豁免沙箱读真实互作组元数据(状态端点不写盘)。
"""
import os
import time
from types import SimpleNamespace

import pandas as pd
import pytest

from WY import config


@pytest.fixture()
def client():
    from fastapi.testclient import TestClient

    from WY.api import app

    return TestClient(app)


def _wait_job(client, job_id, timeout=15.0):
    """轮询 job 到终态(线程在 daemon 池里跑,轮询带超时防挂死)。"""
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        r = client.get(f"/api/jobs/{job_id}")
        assert r.status_code == 200
        body = r.json()
        if body["status"] in ("done", "error"):
            return body
        time.sleep(0.02)
    raise AssertionError(f"job {job_id} 未在 {timeout}s 内结束")


# ======== 六类集合管理页:清单 / 打包 / 删除 ========

COLLECTION_KINDS = ("drug_sources", "disease_sources", "ppi", "enrichment",
                    "stars", "downloads")


@pytest.mark.parametrize("kind", COLLECTION_KINDS)
def test_collections_all_kinds(client, kind):
    r = client.get(f"/api/collections/{kind}")
    assert r.status_code == 200
    body = r.json()
    assert body["kind"] == kind and body["mode"] in ("files", "dirs")
    assert isinstance(body["items"], list)


def test_source_collection_marks_legacy_merged(client, monkeypatch):
    """来源页必须区分当前/旧版 merged;旧版仍归 merged 开关管理,不混入来源筛选项。"""
    drug_dir = os.path.join(config.CACHE_DIR, "drug")
    merged_dir = os.path.join(config.CACHE_DIR, "merged")
    monkeypatch.setattr(config, "DRUG_CACHE_DIR", drug_dir)
    monkeypatch.setattr(config, "MERGED_CACHE_DIR", merged_dir)
    os.makedirs(drug_dir, exist_ok=True)
    os.makedirs(merged_dir, exist_ok=True)
    source_name = "ChEMBL_probe.csv"
    current_name = f"{config.MERGED_DRUG_PREFIX}probe.csv"
    legacy_name = f"merged_drug_v{config.TARGET_FILTER_VERSION - 1}_probe.csv"
    for directory, name in ((drug_dir, source_name),
                            (merged_dir, current_name),
                            (merged_dir, legacy_name)):
        with open(os.path.join(directory, name), "w", encoding="utf-8") as f:
            f.write("approvedSymbol\nTP53\n")

    items = client.get("/api/collections/drug_sources").json()["items"]
    by_name = {it["name"]: it for it in items}
    assert by_name[source_name]["is_merged"] is False
    assert by_name[source_name]["merged_status"] is None
    assert by_name[current_name]["is_merged"] is True
    assert by_name[current_name]["merged_status"] == "current"
    assert by_name[legacy_name]["is_merged"] is True
    assert by_name[legacy_name]["merged_status"] == "legacy"


def test_collections_unknown_kind_404(client):
    assert client.get("/api/collections/nope").status_code == 404


def test_collection_delete_rejects_unknown_and_traversal(client):
    for bad in (["../evil"], ["ghost.csv"], [".", ".."]):
        r = client.post("/api/collections/ppi/delete", json={"names": bad})
        assert r.status_code == 400, f"{bad} 应被越权校验拦下"


def test_collection_zip_rejects_empty(client):
    assert client.post("/api/collections/ppi/zip",
                       json={"names": []}).status_code == 400


def test_collection_zip_delete_roundtrip(client, monkeypatch):
    """空沙箱里造一个 PPI 缓存文件 → 清单可见 → 打包出 zip → 删除生效。

    清单走 CACHE_DIR/ppi、路径解析走 PPI_CACHE_DIR(生产里两者是同一目录,
    沙箱逐属性独立指临时目录后才会分叉),测试里把后者对齐前者保持一致。"""
    ppi_dir = os.path.join(config.CACHE_DIR, "ppi")
    monkeypatch.setattr(config, "PPI_CACHE_DIR", ppi_dir)
    os.makedirs(ppi_dir, exist_ok=True)
    p = os.path.join(ppi_dir, "aspirin_cancer.csv")
    with open(p, "w", encoding="utf-8") as f:
        f.write("gene,score\nTP53,1\n")

    items = client.get("/api/collections/ppi").json()["items"]
    assert [it["name"] for it in items] == ["aspirin_cancer.csv"]

    z = client.post("/api/collections/ppi/zip", json={"names": ["aspirin_cancer.csv"]})
    assert z.status_code == 200 and z.content[:2] == b"PK"

    d = client.post("/api/collections/ppi/delete", json={"names": ["aspirin_cancer.csv"]})
    assert d.json() == {"deleted": 1, "failed": []}
    assert not os.path.exists(p)


# ======== 来源刷新 / 背景互作组 / 任务轮询 ========

def test_sources_refresh_unknown_kind_404(client):
    assert client.post("/api/sources/geo/refresh",
                       json={"filenames": None}).status_code == 404
    assert client.get("/api/sources/geo/job").status_code == 404


def test_sources_refresh_job_flow(client, monkeypatch):
    monkeypatch.setattr("WY.api.sources.update_all_cache_files",
                        lambda *a, **k: pd.DataFrame())
    r = client.post("/api/sources/drug/refresh", json={"filenames": None})
    assert r.status_code == 200
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"


def test_sources_job_status_replay_window(client, monkeypatch):
    """/api/sources/{kind}/job 跨页恢复端点:running 照常吐 job_id;
    done 未超回填窗口也吐(resume 回填结果表);超窗只报 running=False。
    两类来源各自记各自的 job,互不覆盖(可同时在后端各跑一个)。"""
    import threading

    from WY.core import jobs
    import WY.api.sources as sources_api

    # 注册表按测试隔离:避免其他用例提交过的刷新残留串扰
    monkeypatch.setattr(sources_api, "_last_refresh_job", {"drug": None, "disease": None})
    assert client.get("/api/sources/drug/job").json() == {"running": False}

    release = threading.Event()
    jid = jobs.submit(
        lambda progress: release.wait(timeout=10) or {"rows": []},
        "test drug sources refresh")
    monkeypatch.setattr(sources_api, "_last_refresh_job", {"drug": jid, "disease": None})

    body = client.get("/api/sources/drug/job").json()
    assert body["running"] is True and body["job_id"] == jid and body["status"] == "running"
    # disease 未登记过:仍是空态,两类互不串扰
    assert client.get("/api/sources/disease/job").json() == {"running": False}

    release.set()
    _wait_job(client, jid)
    # 完成未超回填窗口:仍吐 job_id(done),前端 resume 即回填结果表
    body = client.get("/api/sources/drug/job").json()
    assert body["running"] is False and body["job_id"] == jid and body["status"] == "done"

    # 超过回填窗口(窗口置 -1 模拟"恒已超窗"):不再吐 job_id,清单本身已是最新
    monkeypatch.setattr("WY.core.jobs.RESULT_REPLAY_WINDOW_S", -1)
    assert client.get("/api/sources/drug/job").json() == {"running": False}


@pytest.mark.real_interactome
def test_interactome_status_payload(client):
    """状态端点按真实状态返回对应形态:默认沙箱必为未构建;设
    NPAP_TEST_REAL_INTERACTOME=1 且本机已构建时为已构建形态(字段齐全)。
    豁免沙箱须同时带本标记(双条件缺一不可);状态端点只读元数据,不落盘。"""
    body = client.get("/api/interactome").json()
    if not body["built"]:
        assert body["version"] == config.STRING_VERSION
    else:
        for key in ("nodes", "edges", "version", "confidence",
                    "built_at", "age", "stale"):
            assert key in body, f"已构建形态缺字段 {key}"
        assert body["nodes"] >= 10000 and body["edges"] >= 0


def test_interactome_build_job_flow(client, monkeypatch):
    monkeypatch.setattr("WY.api.interactome.build_interactome",
                        lambda progress_cb=None: {"n_nodes": 2, "n_edges": 1})
    monkeypatch.setattr("WY.api.interactome.clean_old_version_caches", lambda name: 0)
    r = client.post("/api/interactome/build")
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done" and job["result"]["nodes"] == 2


def test_interactome_build_inflight_dedupe(client, monkeypatch):
    """在途防重(2026-11 审计 M):构建进行中重复提交返回同一 job_id 且带
    already_running 标记,不并发起第二个构建;结束后再次提交拿到新 job_id
    (登记已按结束状态清掉,防重不粘连)。"""
    import threading
    release = threading.Event()
    started = threading.Event()

    def slow_build(progress_cb=None):
        started.set()
        release.wait(timeout=10)
        return {"n_nodes": 2, "n_edges": 1}

    monkeypatch.setattr("WY.api.interactome.build_interactome", slow_build)
    monkeypatch.setattr("WY.api.interactome.clean_old_version_caches", lambda name: 0)

    r1 = client.post("/api/interactome/build")
    assert started.wait(timeout=5), "构建任务线程未按期启动"
    jid1 = r1.json()["job_id"]

    r2 = client.post("/api/interactome/build")
    assert r2.status_code == 200
    assert r2.json() == {"job_id": jid1, "already_running": True}

    release.set()
    job = _wait_job(client, jid1)
    assert job["status"] == "done"

    r3 = client.post("/api/interactome/build")
    jid3 = r3.json()["job_id"]
    assert jid3 != jid1 and "already_running" not in r3.json()
    _wait_job(client, jid3)


def test_interactome_status_exposes_inflight_build(client, monkeypatch):
    """状态端点透出在途构建(2026-11 A 组):building/job_id/progress 三字段随
    running 合并进 status,结束后消失——重进页面自动接进度条的数据来源。"""
    import threading

    release = threading.Event()
    started = threading.Event()

    def slow_build(progress_cb=None):
        started.set()
        release.wait(timeout=10)
        return {"n_nodes": 2, "n_edges": 1}

    monkeypatch.setattr("WY.api.interactome.build_interactome", slow_build)
    monkeypatch.setattr("WY.api.interactome.clean_old_version_caches", lambda name: 0)

    r = client.post("/api/interactome/build")
    assert started.wait(timeout=5)
    body = client.get("/api/interactome").json()
    assert body["building"] is True
    assert body["job_id"] == r.json()["job_id"]
    assert "progress" in body

    release.set()
    _wait_job(client, r.json()["job_id"])
    body2 = client.get("/api/interactome").json()
    assert not body2.get("building")


def test_pk_mirror_status_exposes_inflight_build(client, monkeypatch):
    """同上语义的 PK 镜像版:在途时 /api/pk-mirror 带 building 三件套,结束即无。"""
    import threading

    release = threading.Event()
    started = threading.Event()

    def slow_build(force=False, progress=None):
        started.set()
        release.wait(timeout=10)
        return {"built": 1, "skipped_existing": 0, "failures": [], "missing": []}

    monkeypatch.setattr("WY.api.pk_mirror.build_mirror", slow_build)

    r = client.post("/api/pk-mirror/build", json={"force": False})
    assert started.wait(timeout=5)
    body = client.get("/api/pk-mirror").json()
    assert body["building"] is True
    assert body["job_id"] == r.json()["job_id"]
    assert "progress" in body

    release.set()
    _wait_job(client, r.json()["job_id"])
    body2 = client.get("/api/pk-mirror").json()
    assert not body2.get("building")

def test_pk_mirror_build_cascades_normalization(client, monkeypatch):
    """级联(2026-11-25 负责人定稿):镜像构建任务完成后顺手跑归一化三件套
    (force=True,数据随镜像刷新);失败不推翻镜像结果,显式 normalize_error;
    状态载荷带 normalization 摘要块。触发链即 build_normalized_cache 的
    生产调用点(死代码保护注释所指)。"""
    calls = {}

    def fake_build(force=False, progress=None):
        return {"built": 2, "skipped_existing": 0, "failures": [], "missing": [],
                "studies": 2}

    def fake_norm(force=False, progress=None, max_studies=None):
        calls["force"] = force
        return {"substance_map": "a", "cmax_norm": "b", "fub_norm": "c"}

    monkeypatch.setattr("WY.api.pk_mirror.build_mirror", fake_build)
    monkeypatch.setattr("WY.core.reachability.build_normalized_cache", fake_norm)

    r = client.post("/api/pk-mirror/build", json={"force": False})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    assert calls["force"] is True
    assert job["result"]["normalized"] is True
    assert "normalize_error" not in job["result"]
    assert "normalization" in client.get("/api/pk-mirror").json()

    # 失败路径:归一化抛错 → 任务仍 done(镜像已落盘),载荷显式记错误令牌
    def boom(force=False, progress=None, max_studies=None):
        raise RuntimeError("norm cache broken")

    monkeypatch.setattr("WY.core.reachability.build_normalized_cache", boom)
    r2 = client.post("/api/pk-mirror/build", json={"force": False})
    job2 = _wait_job(client, r2.json()["job_id"])
    assert job2["status"] == "done"
    assert job2["result"]["normalized"] is False
    assert job2["result"]["normalize_error"] == "normalize_failed"


def test_targets_reachability_annotation(client, monkeypatch):
    """W7 逐靶点可达性标注端点(主页三表/分析页 hub 表共用数据源):
    merged 靶点 → compute → {gene: {r_value, tier}} + 药级摘要;
    无靶点 / 归一化缓存未就绪 → reachability=null 显式降级(不伪造、不 500,
    与 mount_reachability 同款语义);NaN r_value → JSON null。"""
    import pandas as pd

    def fake_merged(name):
        return pd.DataFrame({"approvedSymbol": ["ACE", "X"],
                             "score_pchembl": [8.0, 6.0], "score_dgidb": [0.5, 0.5]})

    def fake_compute(df, drug_name="", **kw):
        return {"schema": "reachability.v1.1", "pk_norm_version": 2,
                "drug": drug_name, "substance_sid": "s1", "tier": "reachable",
                "r_primary": 3.5, "unknown_reason": None,
                "exposure": {"cmax_molar_M": 1e-6, "n_cmax_obs": 2},
                "n_targets": 2, "n_computed": 1,
                "targets": pd.DataFrame([
                    {"gene": "ACE", "r_value": 3.5, "tier": "reachable",
                     "unknown_reason": None},
                    {"gene": "X", "r_value": float("nan"), "tier": "unknown",
                     "unknown_reason": "no_activity"},
                ])}

    monkeypatch.setattr("WY.core.targets.get_drug_targets_merged", fake_merged)
    monkeypatch.setattr("WY.core.reachability.compute_reachability", fake_compute)
    body = client.get("/api/targets/reachability",
                      params={"drug": "Ramipril"}).json()
    assert body["reachability"]["tier"] == "reachable"
    assert body["reachability"]["pk_norm_version"] == 2
    assert body["genes"]["ACE"]["r_value"] == 3.5 and body["genes"]["ACE"]["tier"] == "reachable"
    assert body["genes"]["X"]["r_value"] is None      # NaN → null(JSON 安全)
    assert body["genes"]["X"]["tier"] == "unknown"    # 四档独立,未知≠不可达
    # 真因透传(按真因拆词):no_activity → 前端显示"活性未知"而非"暴露未知"
    assert body["genes"]["X"]["unknown_reason"] == "no_activity"
    assert body["genes"]["ACE"]["unknown_reason"] is None

    # 降级 1:四库无靶点(空 merged 表)
    monkeypatch.setattr("WY.core.targets.get_drug_targets_merged",
                        lambda name: pd.DataFrame())
    body2 = client.get("/api/targets/reachability",
                       params={"drug": "no_such_drug_xyz"}).json()
    assert body2["reachability"] is None and body2["reason"] == "no_targets"

    # 降级 2:归一化缓存未就绪(RuntimeError → 显式 reason,不 500)
    def boom(df, drug_name="", **kw):
        raise RuntimeError("归一化缓存缺失")
    monkeypatch.setattr("WY.core.targets.get_drug_targets_merged", fake_merged)
    monkeypatch.setattr("WY.core.reachability.compute_reachability", boom)
    body3 = client.get("/api/targets/reachability",
                       params={"drug": "Ramipril"}).json()
    assert body3["reachability"] is None and body3["reason"] == "norm_cache_missing"




def test_ml_ppi_job_status_endpoints(client, monkeypatch):
    """/api/ml/job 与 /api/ppi/job:无在途时 running=False;登记后透出 ctx
    (gse/mode 与 mode/drug/disease)供前端采纳表单上下文;结束后 running 翻转。"""
    import threading

    from WY.core import jobs
    import WY.api.ml as ml_api
    import WY.api.ppi as ppi_api

    # 空登记:两个端点都是 running False(模块全局经 monkeypatch 隔离,测后还原)
    monkeypatch.setattr(ml_api, "_run_job_id", None)
    monkeypatch.setattr(ml_api, "_run_job_ctx", {})
    monkeypatch.setattr(ppi_api, "_analyze_job_id", None)
    monkeypatch.setattr(ppi_api, "_analyze_job_ctx", {})
    assert client.get("/api/ml/job").json() == {"running": False}
    assert client.get("/api/ppi/job").json() == {"running": False}

    release = threading.Event()
    jid = jobs.submit(lambda progress: release.wait(timeout=10) or {}, "test in-flight")
    monkeypatch.setattr(ml_api, "_run_job_id", jid)
    monkeypatch.setattr(ml_api, "_run_job_ctx", {"gse": "GSE_TEST", "mode": "gse"})
    monkeypatch.setattr(ppi_api, "_analyze_job_id", jid)
    monkeypatch.setattr(ppi_api, "_analyze_job_ctx",
                        {"mode": "names", "drug": "aspirin", "disease": "colorectal cancer"})

    body = client.get("/api/ml/job").json()
    assert body["running"] is True and body["gse"] == "GSE_TEST" and body["mode"] == "gse"
    body = client.get("/api/ppi/job").json()
    assert body["running"] is True
    assert body["drug"] == "aspirin" and body["disease"] == "colorectal cancer"

    release.set()
    _wait_job(client, jid)
    # 完成未超回填窗口:仍吐 job_id(status=done),前端 resume 即回填结果
    body = client.get("/api/ml/job").json()
    assert body["running"] is False and body["job_id"] == jid and body["status"] == "done"
    body = client.get("/api/ppi/job").json()
    assert body["running"] is False and body["job_id"] == jid and body["status"] == "done"

    # 超过回填窗口(窗口置 -1 模拟"恒已超窗",不依赖时钟走到 finished 之后):
    # 不再吐 job_id——空表单,结果走落盘渠道
    monkeypatch.setattr("WY.core.jobs.RESULT_REPLAY_WINDOW_S", -1)
    assert client.get("/api/ml/job").json() == {"running": False}
    assert client.get("/api/ppi/job").json() == {"running": False}


def test_synergy_job_status_replay_window(client, monkeypatch):
    """/api/synergy/job 同款回填窗口:done 未超窗吐 job_id,超窗只报 running=False。"""
    import threading

    from WY.core import jobs
    import WY.api.synergy as synergy_api

    monkeypatch.setattr(synergy_api, "_analyze_job_id", None)
    assert client.get("/api/synergy/job").json() == {"running": False}

    release = threading.Event()
    jid = jobs.submit(lambda progress: release.wait(timeout=10) or {}, "test synergy")
    monkeypatch.setattr(synergy_api, "_analyze_job_id", jid)
    assert client.get("/api/synergy/job").json()["running"] is True

    release.set()
    _wait_job(client, jid)
    body = client.get("/api/synergy/job").json()
    assert body["running"] is False and body["job_id"] == jid and body["status"] == "done"

    monkeypatch.setattr("WY.core.jobs.RESULT_REPLAY_WINDOW_S", -1)  # 恒已超窗,同 ppi/ml
    assert client.get("/api/synergy/job").json() == {"running": False}


def test_jobs_unknown_id_404(client):
    assert client.get("/api/jobs/no-such-job").status_code == 404


# ======== 日志页:清单 / 内容尾部 / 级别切换(含穿越拦截) ========

def test_logs_files_empty(client):
    assert client.get("/api/logs/files").json() == {"files": []}


def test_logs_content_roundtrip_traversal_and_truncation(client):
    os.makedirs(config.LOG_DIR, exist_ok=True)
    log = os.path.join(config.LOG_DIR, "app.log")
    with open(log, "w", encoding="utf-8", newline="") as f:
        f.write("hello log\n")

    body = client.get("/api/logs/content", params={"name": "app.log"}).json()
    assert body["content"] == "hello log\n" and body["truncated"] is False

    with open(log, "w", encoding="utf-8", newline="") as f:
        f.write("x" * 3000)
    body = client.get("/api/logs/content",
                      params={"name": "app.log", "max_bytes": 1000}).json()
    assert body["truncated"] is True and len(body["content"]) <= 1000

    assert client.get("/api/logs/content",
                      params={"name": "../secrets"}).status_code == 400
    assert client.get("/api/logs/content",
                      params={"name": "ghost.log"}).status_code == 404


def test_logs_level_roundtrip_and_bad_level(client):
    original = client.get("/api/logs/level").json()["level"]
    try:
        assert client.post("/api/logs/level",
                           json={"level": "debug"}).json()["level"] == "DEBUG"
        assert client.get("/api/logs/level").json()["level"] == "DEBUG"
        assert client.post("/api/logs/level",
                           json={"level": "WARN"}).status_code == 400
    finally:
        client.post("/api/logs/level", json={"level": original})


# ======== PPI 分析:校验防线 / job 全流程(分析器打桩)/ 产物伺服 ========

def test_ppi_analyze_validation(client):
    assert client.post("/api/ppi/analyze",
                       json={"mode": "wat"}).status_code == 400
    assert client.post("/api/ppi/analyze",
                       json={"mode": "names", "drug": "a"}).status_code == 400


def _fake_ppi_result():
    d = os.path.join(config.DOWNLOADS_DIR, "fake_data")
    os.makedirs(d, exist_ok=True)
    empty = pd.DataFrame()
    return {"prefix": "fake", "saved": {"directory": d}, "params": (),
            "genes": [], "metrics_df": empty, "edges_df": empty, "hub_df": empty,
            "hub_rule": "degree", "hub_method_eff": "degree",
            "string_fig": None, "cyto_fig": None, "expansion_df": None,
            "gsea": None, "rwr": None, "modules": None,
            "enrichment_source": "", "enrichment_reason": "", "enrichment_df": None}


def test_ppi_analyze_job_flow(client, monkeypatch):
    monkeypatch.setattr("WY.api.ppi.run_ppi_analysis", lambda *a, **k: _fake_ppi_result())
    r = client.post("/api/ppi/analyze",
                    json={"mode": "names", "drug": "aspirin", "disease": "cancer"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    body = job["result"]
    assert body["prefix"] == "fake" and body["nodes"] == 0 and "artifacts" in body


def test_artifacts_traversal_and_missing_404(client):
    assert client.get("/api/artifacts", params={"rel": "../API.env"}).status_code == 404
    assert client.get("/api/artifacts", params={"rel": "ghost.png"}).status_code == 404


def test_artifacts_serves_downloads_file(client):
    d = os.path.join(config.DOWNLOADS_DIR, "demo_data")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "plot.png"), "wb") as f:
        f.write(b"\x89PNG fake")
    r = client.get("/api/artifacts", params={"rel": "demo_data/plot.png"})
    assert r.status_code == 200
    assert r.headers["content-type"] == "image/png"


def test_ppi_rerun_modules_no_dir_404(client):
    assert client.post("/api/ppi/rerun-modules",
                       json={"directory_rel": "../outside", "prefix": "x"}).status_code == 404


def test_ppi_rerun_modules_job_error_terminal(client):
    """目录存在但缺产物 CSV:任务体内抛错 → job 走到 error 终态(错误管道的冒烟)。"""
    d = os.path.join(config.DOWNLOADS_DIR, "broken_data")
    os.makedirs(d, exist_ok=True)
    r = client.post("/api/ppi/rerun-modules", json={"directory_rel": "broken_data",
                                                    "prefix": "broken"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "error" and "FileNotFoundError" in job["error"]


def test_ppi_rerun_gsea_validation_and_flow(client, monkeypatch):
    assert client.post("/api/ppi/rerun-gsea",
                       json={"side": "wat", "drug": "a", "disease": "b",
                             "prefix": "p"}).status_code == 400
    monkeypatch.setattr("WY.core.analysis.gsea_prerank_side",
                        lambda *a, **k: (None, {"nes": 0.0}, "skipped"))
    r = client.post("/api/ppi/rerun-gsea",
                    json={"side": "drug", "drug": "aspirin", "disease": "cancer",
                          "prefix": "p"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done" and job["result"]["reason"] == "skipped"


# ======== 主页统计与设置 ========

def test_stats_shape(client):
    body = client.get("/api/stats").json()
    assert set(body) == {"databases", "compounds", "targets", "pathways"}
    assert all(isinstance(v, int) for v in body.values())


def test_stats_single_flight(monkeypatch):
    """回归测试(2026-11-10 缓存审计):stats 过期重算必须 single-flight。

    缺陷:_stats_cache 过期后并发请求,每个线程都各自跑一遍 _compute_stats
    (全目录 CSV 扫描,drug/disease/merged/enrichment 四个目录),过期瞬间
    N 个并发 = N 倍重复扫描,无锁无合并。
    复现要点:桩替 _compute_stats(计数 + 0.3s 制造重算窗口)→ 强制置过期
    → 4 线程并发调 home_stats → 修复(双检锁)前计数=4,修复后=1。
    结束后恢复缓存状态,不污染后续测试。
    """
    import threading

    import WY.api.stats as stats_mod

    calls: list[int] = []
    orig_compute = stats_mod._compute_stats

    def slow_compute() -> dict:
        calls.append(1)
        time.sleep(0.3)  # 制造重算窗口:无锁时其余线程全部进入重算
        return orig_compute()

    monkeypatch.setattr(stats_mod, "_compute_stats", slow_compute)
    stats_mod._stats_cache["data"] = None
    stats_mod._stats_cache["at"] = 0.0  # 强制过期
    try:
        threads = [threading.Thread(target=stats_mod.home_stats) for _ in range(4)]
        for th in threads:
            th.start()
        for th in threads:
            th.join()
        assert len(calls) == 1, \
            f"过期重算必须只放一个线程进锁,实际重算 {len(calls)} 次"
    finally:
        stats_mod._stats_cache["data"] = None  # 还原:后续测试按自己的流程重建缓存
        stats_mod._stats_cache["at"] = 0.0


def test_settings_snapshot_shape(client):
    body = client.get("/api/settings").json()
    for key in ("keys", "vina_dir", "string_version", "known_versions",
                "chembl_blacklist", "pocket_cutoff", "ui_lang"):
        assert key in body, f"设置快照缺 {key}"
    assert set(body["keys"]) == {"disgenet", "ncbi"}  # 密钥只回布尔不回值


def test_settings_string_version_same_and_bad_format(client):
    r = client.post("/api/settings/string-version",
                    json={"version": config.STRING_VERSION})
    assert r.status_code == 200 and r.json()["changed"] is False
    assert client.post("/api/settings/string-version",
                       json={"version": "bogus!!"}).status_code == 400


def test_settings_ui_validation_and_noop(client):
    current = client.get("/api/settings").json()["pocket_cutoff"]
    assert client.post("/api/settings/ui", json={"changes": {}}).status_code == 400
    assert client.post("/api/settings/ui",
                       json={"changes": {"NOPE": 1}}).status_code == 400
    assert client.post("/api/settings/ui",
                       json={"changes": {"POCKET_CUTOFF": 99}}).status_code == 400
    r = client.post("/api/settings/ui", json={"changes": {"POCKET_CUTOFF": current}})
    assert r.status_code == 200 and r.json()["changed"] == []
    assert r.json()["snapshot"]["pocket_cutoff"] == current


def test_settings_ui_lang_normalizes_and_restores(client):
    """UI_LANG:合法值归一小写并进快照与落盘,非法值 400;测后恢复原值。"""
    original = config.UI_LANG
    try:
        r = client.post("/api/settings/ui", json={"changes": {"UI_LANG": " EN "}})
        assert r.status_code == 200
        assert r.json()["changed"] == ["UI_LANG"]
        assert client.get("/api/settings").json()["ui_lang"] == "en"
        assert client.post("/api/settings/ui",
                           json={"changes": {"UI_LANG": "fr"}}).status_code == 400
    finally:
        client.post("/api/settings/ui", json={"changes": {"UI_LANG": original}})


def test_settings_ui_blacklist_normalizes_and_restores(client):
    original = list(config.CHEMBL_TARGET_BLACKLIST)
    try:
        r = client.post("/api/settings/ui",
                        json={"changes": {"CHEMBL_TARGET_BLACKLIST": [" tp53 "]}})
        assert r.status_code == 200
        assert r.json()["changed"] == ["CHEMBL_TARGET_BLACKLIST"]
        assert "TP53" in client.get("/api/settings").json()["chembl_blacklist"]
        assert client.post("/api/settings/ui",
                           json={"changes": {"CHEMBL_TARGET_BLACKLIST": [1]}}).status_code == 400
    finally:
        client.post("/api/settings/ui",
                    json={"changes": {"CHEMBL_TARGET_BLACKLIST": original}})


def test_settings_api_env_stubbed(client, monkeypatch):
    """save_api_env 会写真实 WY/API.env(BASE_DIR 不在沙箱),冒烟打桩验证 HTTP 形态。"""
    monkeypatch.setattr("WY.api.settings.save_api_env", lambda _changes: ["NCBI_API_KEY"])
    r = client.post("/api/settings/api-env",
                    json={"changes": {"NCBI_API_KEY": "x"}})
    assert r.status_code == 200 and r.json() == {"applied": ["NCBI_API_KEY"]}


# ======== 主页四库检索:job + 服务端 venn ========

def test_targets_retrieve_validation(client):
    assert client.post("/api/targets/retrieve",
                       json={"drug": " ", "disease": "cancer"}).status_code == 400


def test_targets_retrieve_and_venn(client, monkeypatch):
    # 假表带 source_count 列(2026-10 合并 master 后,端点对交集表做
    # drop(columns=["source_count"]) 无条件消费,假数据必须满足新契约)
    drug_df = pd.DataFrame({"approvedSymbol": ["TP53", "BRCA1"],
                            "score": [0.9, 0.8], "source_count": [2, 1]})
    disease_df = pd.DataFrame({"approvedSymbol": ["TP53", "EGFR"],
                               "score": [0.7, 0.6], "source_count": [3, 1]})
    monkeypatch.setattr("WY.core.targets.get_targets_concurrent",
                        lambda *a, **k: (drug_df, disease_df, []))
    r = client.post("/api/targets/retrieve",
                    json={"drug": "aspirin", "disease": "cancer"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    body = job["result"]
    assert (body["drug_count"], body["disease_count"], body["common_count"]) == (2, 2, 1)
    assert body["common_genes"] == ["TP53"] and body["failed"] == []
    # 行载荷契约:三张行表齐全,交集行已去掉 source_count 冗余列
    assert len(body["drug_rows"]) == 2 and len(body["disease_rows"]) == 2
    assert [row["approvedSymbol"] for row in body["common_rows"]] == ["TP53"]
    assert "source_count" not in body["common_rows"][0]

    venn = client.get("/api/targets/venn", params={"job_id": r.json()["job_id"]})
    assert venn.status_code == 200
    assert venn.headers["content-type"] == "image/png"
    assert venn.content[:4] == b"\x89PNG"
    # 暗色版按需渲染并缓存:同 job 二次请求不再画图,但同样出 PNG
    dark = client.get("/api/targets/venn",
                      params={"job_id": r.json()["job_id"], "theme": "dark"})
    assert dark.status_code == 200 and dark.content[:4] == b"\x89PNG"


def test_targets_venn_unknown_job_404(client):
    assert client.get("/api/targets/venn",
                      params={"job_id": "ghost"}).status_code == 404


# ======== 分子对接向导:会话 + 各步防线 ========

@pytest.fixture()
def sid(client):
    return client.post("/api/docking/session").json()["sid"]


def test_docking_session_create_and_expired_404(client):
    assert client.post("/api/docking/session").json()["sid"]
    r = client.post("/api/docking/deadbeef/source",
                    json={"mode": "manual", "manual_genes": "TP53"})
    assert r.status_code == 404


def test_docking_sources_empty(client):
    body = client.get("/api/docking/sources").json()
    assert body == {"ppi_dirs": [], "enr_files": [], "manual_dirs": []}


def test_docking_source_manual_and_bad_mode(client, sid):
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "wat"}).status_code == 400
    body = client.post(f"/api/docking/{sid}/source",
                       json={"mode": "manual",
                             "manual_genes": "tp53, brca1;;EGFR"}).json()
    assert body["candidates"] == ["BRCA1", "EGFR", "TP53"]  # 大写归一 + 分隔符切分
    assert body["label"] == "" and body["hub_count"] == 0


def test_docking_manual_dirs_listing_and_source_filter(client, sid):
    """manual_* 桶进专属清单(基因从 analysis_meta.json 读出),PPI/富集清单不再收录。"""
    import json as _json

    bucket = os.path.join(config.DOWNLOADS_DIR, "manual_abc12345_data")
    os.makedirs(bucket, exist_ok=True)
    with open(os.path.join(bucket, "analysis_meta.json"), "w", encoding="utf-8") as f:
        _json.dump({"genes": ["TP53", "EGFR", "APOE"]}, f)
    os.makedirs(config.ENRICHMENT_CACHE_DIR, exist_ok=True)
    with open(os.path.join(config.ENRICHMENT_CACHE_DIR,
                           "gProfiler_manual_abc12345.csv"), "w", encoding="utf-8") as f:
        f.write("term_id,genes\nhsa04115,TP53\n")

    body = client.get("/api/docking/sources").json()
    assert [m["name"] for m in body["manual_dirs"]] == ["manual_abc12345_data"]
    m = body["manual_dirs"][0]
    assert m["n_genes"] == 3 and m["genes"] == ["APOE", "EGFR", "TP53"]
    assert all(not d["name"].startswith("manual") for d in body["ppi_dirs"])
    assert all(not f["name"].startswith("gProfiler_manual") for f in body["enr_files"])

    # manual-file 模式:从桶元数据回填基因(与 manual 输入同构落 dock)
    r = client.post(f"/api/docking/{sid}/source",
                    json={"mode": "manual-file", "manual_file": "manual_abc12345_data"})
    assert r.status_code == 200
    assert r.json()["candidates"] == ["APOE", "EGFR", "TP53"]
    # 非法路径拒绝
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "manual-file", "manual_file": "../evil"}).status_code == 400
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "manual-file", "manual_file": "ppi_x_data"}).status_code == 400


def test_docking_check_structures_guards(client, sid):
    """未选任何来源时结构检查 400;手动模式已修通:候选即输入基因,直检走 direct 分支。"""
    fresh = client.post("/api/docking/session").json()["sid"]
    assert client.post(f"/api/docking/{fresh}/check-structures",
                       json={"use_struct": True}).status_code == 400
    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53"})
    body = client.post(f"/api/docking/{sid}/check-structures",
                       json={"use_struct": False}).json()
    assert body["job_id"] is None and body["direct"]["genes"] == ["TP53"]


def test_docking_source_enr_and_check_structures_direct(client, monkeypatch):
    """enr 来源:富集文件 → 候选基因;跳过结构检查(use_struct=False)走 direct 分支。"""
    os.makedirs(config.ENRICHMENT_CACHE_DIR, exist_ok=True)
    with open(os.path.join(config.ENRICHMENT_CACHE_DIR,
                           "gProfiler_aspirin_cancer.csv"), "w",
              encoding="utf-8") as f:
        f.write("term_id,genes\nhsa04115,TP53;BRCA1\n")
    sid = client.post("/api/docking/session").json()["sid"]
    src = client.post(f"/api/docking/{sid}/source",
                      json={"mode": "enr", "name": "gProfiler_aspirin_cancer.csv"})
    assert src.status_code == 200
    assert src.json()["candidates"] == ["BRCA1", "TP53"]
    body = client.post(f"/api/docking/{sid}/check-structures",
                       json={"use_struct": False}).json()
    assert body["job_id"] is None
    assert body["direct"]["genes"] == ["BRCA1", "TP53"]
    assert body["direct"]["structures"] == {}


def test_docking_ligand_guards(client, sid):
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "pubchem", "query": " "}).json()
    assert body["ok"] is False
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "smiles", "smiles": " "}).json()
    assert body["ok"] is False
    assert client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "wat"}).status_code == 400
    # SMILES 路径真实执行(RDKit 本地;obabel 缺失时按契约返回 ok=False 而非 500)
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "smiles", "smiles": "CCO"}).json()
    assert "ok" in body


def test_docking_ligand_manual_name_query_blocked(client, sid):
    """手动会话按药名盲查被拦(曾把 'manual' 直送 PubChem);CID 直查放行。"""
    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53"})
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "pubchem", "query": "manual"}).json()
    assert body["ok"] is False and "CID" in body["error"]
    # 纯数字 CID 经 resolve_cid 直通下载层,不触名称解析
    from WY.core.docking import resolve_cid
    assert resolve_cid("2244") == 2244  # 纯数字直通,不触网


def test_docking_source_name_traversal_rejected(client, sid):
    """回归测试(P1-C):ppi/enr 来源名不得携带路径分隔符或逃逸缓存根。

    缺陷:mode=ppi 的 name 直传 read_ppi_dataset(os.path.join 无包含校验),
    mode=enr 的 name 直拼 ENRICHMENT_CACHE_DIR 读 CSV——`../` 或盘符名可读
    缓存根之外的文件内容(以 hub/enrichment 基因行集形式回显);对照
    manual-file 分支早有 basename+形态校验,三模式口径不一。
    复现要点:`name="../WY/API.env"` 与 `name="C:/Windows/win.ini"` 在修复前
    均 400 之外的状态(ppi 以空集合 200 成功建会话,enr 读不到则 500);
    修复后统一 400。合法纯名保绿(数据集不存在按空集合处理)。
    """
    for mode, name in (("ppi", "../WY/API.env"), ("ppi", "C:/Windows/win.ini"),
                       ("enr", "../WY/API.env"), ("enr", "C:/Windows/win.ini"),
                       ("ppi", "sub/dir_data"), ("enr", "a/b.csv")):
        r = client.post(f"/api/docking/{sid}/source", json={"mode": mode, "name": name})
        assert r.status_code == 400, f"{mode}/{name} 必须 400,实际 {r.status_code}"
    # 保绿:合法纯名(数据集不存在,read_ppi_dataset 按空集合处理)
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "ppi", "name": "aspirin_cancer_data"}
                       ).status_code == 200


def test_docking_manual_guard_survives_source_switch(client, sid, monkeypatch):
    """回归测试(P1-D):先选 ppi 再切 manual,防呆判据不得被残留键绕过。

    缺陷:ppi/enr 分支写 dock["ppi_dir"]/["enr_file"],切 manual 时不清除,
    reset_downstream 的失效清单也不含它们;防呆判据从「未挂 ppi/enr」反推,
    残留使 is_manual_session 恒为 False——手动基因清单(如基因名被当药名)
    可直送 PubChem 盲查(注释记载的事故形态)。
    复现要点:mode=ppi(数据集不存在,read_ppi_dataset 按空集合处理)→ 切
    manual → 非数字药名查询。修复前走 resolve_cid 盲查(桩替记录调用并返回
    None,响应为「查无化合物」);修复后判据只看显式 source_mode,盲查不被
    调用,返回手动模式拦截文案;manual→ppi 反向切换后药名查询恢复放行。
    """
    import WY.core.docking as docking

    calls: list[str] = []
    monkeypatch.setattr(docking, "resolve_cid",
                        lambda query: (calls.append(query), None)[1])

    # 先选 ppi 来源,再切 manual:残留 ppi_dir 曾使防呆判据失效
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "ppi", "name": "aspirin_cancer_data"}
                       ).status_code == 200
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "manual", "manual_genes": "TP53"}
                       ).status_code == 200
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "pubchem", "query": "aspirin"}).json()
    assert calls == [], f"不得发生 PubChem 盲查,实际调用了 {calls}"
    assert body["ok"] is False and "CID" in body["error"], body["error"]

    # 反向切换 manual → ppi:显式来源后,药名查询应恢复放行(走盲查路径)
    assert client.post(f"/api/docking/{sid}/source",
                       json={"mode": "ppi", "name": "aspirin_cancer_data"}
                       ).status_code == 200
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "pubchem", "query": "aspirin"}).json()
    assert calls == ["aspirin"], f"ppi 来源的药名查询应放行解析: calls={calls}"
    assert "found no compound" in body["error"], body["error"]  # 桩返回 None 的固定文案


def test_docking_receptor_prepare_stale_discard(client, sid, monkeypatch):
    """回归测试(P0-B 后端兜底):受体准备任务写回前核对会话基因,被换即放弃写入。

    缺陷:prepare 任务闭包直接写共享会话 dock["rec_pdbqt"]/["pdb_id"],无代际
    核对——提交与写回之间基因被换(另一标签页/竞态),旧基因的受体会落进
    新基因的会话,canRun 满足后 vina 对错误靶点运行。
    复现要点:manual 会话种子 gene=TP53 → 提交 prepare(桩 download 2s)→
    立即把会话 gene 改为 EGFR → 任务终态 result.stale=True 且会话无受体写入。
    2026-11-10 升级:写回断言由固定键黑名单改为提交前后键集差分——stale 路径
    未来新增任何写入键都会红,而夹具/其他路径的新增键不误报(差分只框定本任务
    窗口;_touched 只变值不增键)。
    """
    import WY.core.docking as docking
    from WY.core import docking_session

    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53,EGFR"})
    dock = docking_session.get(sid)
    dock["gene"] = "TP53"
    dock["genes"] = ["TP53", "EGFR"]

    def slow_download(pdb_id):
        time.sleep(2)
        return f"C:/fake/{pdb_id}.pdb"

    monkeypatch.setattr(docking, "download_pdb", slow_download)
    monkeypatch.setattr(docking, "prepare_receptor_pdbqt", lambda p: "fake.pdbqt")

    before = set(docking_session.get(sid))  # 任务写入前键集基线(夹具写入已完成)
    job = client.post(f"/api/docking/{sid}/receptor/prepare",
                      json={"gene": "TP53", "pdb_id": "1XQ8"}).json()["job_id"]
    dock["gene"] = "EGFR"  # 提交后立刻换基因(模拟竞态)
    body = _wait_job(client, job)
    assert body["status"] == "done" and body["result"].get("stale") is True, body
    leaked = set(docking_session.get(sid)) - before
    assert not leaked, f"stale 受体任务不得向会话写入任何键,实际新增: {sorted(leaked)}"


def test_docking_receptor_prepare_stale_during_conversion(client, sid, monkeypatch):
    """回归测试(P0-B 残余窗口/检查③,2026-11-10):obabel 转换期间换基因,写回必须被拦。

    缺陷(修复前):下载后核了一道,但 prepare_receptor_pdbqt(obabel 子进程,
    最长 OBABEL_TIMEOUT=120s)的转换窗口内基因仍可能被换——转换完成后无检查
    直接写 dock["rec_pdbqt"]/["pdb_sel"],且 pdb_id/pdb_path 在转换前就已写入;
    换基因端点 pop 掉旧键后,旧基因的 rec_pdbqt 又落回新基因会话,重新推断盒子
    后 canRun 满足,vina 将对旧基因受体运行。
    复现要点:快下载 + 慢转换桩(2s);提交后 0.3s 翻基因(落点在转换窗口内)。
    修复前 result 无 stale 标记且会话出现 rec_pdbqt/pdb_sel(及 pdb_id/pdb_path)
    残留;修复后 stale=True 且受体相关五键全部不在会话(写入整体移到检查之后)。
    2026-11-10 升级:写回断言由固定键黑名单改为提交前后键集差分(同
    test_docking_receptor_prepare_stale_discard 的 docstring 说明)。
    """
    import WY.core.docking as docking
    from WY.core import docking_session

    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53,EGFR"})
    dock = docking_session.get(sid)
    dock["gene"] = "TP53"
    dock["genes"] = ["TP53", "EGFR"]

    monkeypatch.setattr(docking, "download_pdb",
                        lambda pdb_id: f"C:/fake/{pdb_id}.pdb")

    def slow_prepare(path):
        time.sleep(2)
        return "fake.pdbqt"

    monkeypatch.setattr(docking, "prepare_receptor_pdbqt", slow_prepare)

    before = set(docking_session.get(sid))  # 任务写入前键集基线(夹具写入已完成)
    job = client.post(f"/api/docking/{sid}/receptor/prepare",
                      json={"gene": "TP53", "pdb_id": "1XQ8"}).json()["job_id"]
    time.sleep(0.3)  # 让任务越过下载、进入转换窗口
    dock["gene"] = "EGFR"  # 转换进行中换基因(模拟另一标签页竞态)
    body = _wait_job(client, job)
    assert body["status"] == "done" and body["result"].get("stale") is True, body
    leaked = set(docking_session.get(sid)) - before
    assert not leaked, f"stale 受体任务不得向会话写入任何键,实际新增: {sorted(leaked)}"


def test_docking_ligand_stale_discard(client, sid, monkeypatch):
    """回归测试(P0-B 后端兜底):配体获取写回前核对来源上下文,被切即丢弃。

    缺陷:配体端点直接写 dock["cid"]/["lig_pdbqt"],来源在获取期间被切换时,
    旧来源的配体落进新来源会话,canRun 满足后 vina 对错误配体运行并打 ✓。
    复现要点:manual 会话 → smiles 获取(桩 2s)→ 1 秒时后台线程把
    source_mode 翻为 ppi → 响应 ok=False/stale=True 且会话无配体写入。
    2026-11-10 升级:写回断言由固定键黑名单改为提交前后键集差分(同
    test_docking_receptor_prepare_stale_discard 的 docstring 说明)。
    """
    import threading

    import WY.core.docking as docking
    from WY.core import docking_session

    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53"})
    assert docking_session.get(sid).get("source_mode") == "manual"

    def slow_smiles(_smiles, path):
        time.sleep(2)
        return path

    monkeypatch.setattr(docking, "smiles_to_sdf_3d", slow_smiles)
    monkeypatch.setattr(docking, "prepare_ligand_pdbqt", lambda p: "fake.pdbqt")

    def flip():
        d = docking_session.get(sid)
        if d is not None:
            d["source_mode"] = "ppi"

    before = set(docking_session.get(sid))  # 端点写入前键集基线
    threading.Timer(1.0, flip).start()
    body = client.post(f"/api/docking/{sid}/ligand",
                       json={"source": "smiles", "smiles": "CCO"}).json()
    assert body.get("ok") is False and body.get("stale") is True, body
    leaked = set(docking_session.get(sid)) - before
    assert not leaked, f"stale 配体任务不得向会话写入任何键,实际新增: {sorted(leaked)}"


def test_docking_receptor_candidates_guard_and_flow(client, sid, monkeypatch):
    assert client.post(f"/api/docking/{sid}/receptor/candidates",
                       json={"gene": "EGFR"}).status_code == 400
    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53"})
    import WY.core.docking as docking

    monkeypatch.setattr(docking, "fetch_receptor_pdb_candidates",
                        lambda *a, **k: pd.DataFrame())
    _pdb_cached = __import__("WY.api.docking", fromlist=["_pdb_candidates_cached"])
    _pdb_cached._pdb_candidates_cached.cache_clear()
    body = client.post(f"/api/docking/{sid}/receptor/candidates",
                       json={"gene": "TP53"}).json()
    assert body["rows"] == [] and isinstance(body["af_enabled"], bool)


def test_docking_downstream_guards_without_receptor(client, sid):
    """受体未就绪时,向导后续每一步都必须 400 拒绝(而非 500)。"""
    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53"})
    assert client.post(f"/api/docking/{sid}/box",
                       json={"infer": False, "center": [0, 0, 0],
                             "size": [1, 1, 1]}).status_code == 400
    assert client.post(f"/api/docking/{sid}/box",
                       json={"infer": False}).status_code == 400
    assert client.post(f"/api/docking/{sid}/receptor/prepare",
                       json={"gene": "EGFR", "pdb_id": "1CRN"}).status_code == 400
    assert client.get(f"/api/docking/{sid}/box-3d").status_code == 400
    assert client.post(f"/api/docking/{sid}/run", json={}).status_code == 400
    assert client.post(f"/api/docking/{sid}/save",
                       json={"pose_mode": 1}).status_code == 400
    assert client.post(f"/api/docking/{sid}/star",
                       json={"on": True}).status_code == 400
    assert client.get(f"/api/docking/{sid}/view3d",
                      params={"pose": 1}).status_code == 400
    assert client.get(f"/api/docking/{sid}/interactions",
                      params={"pose": 1}).status_code == 400
    assert client.post(f"/api/docking/{sid}/save3d",
                       json={"pose": 1}).status_code == 400
    assert client.get(f"/api/docking/{sid}/zip").status_code == 400


# ======== 自带受体上传(receptor/upload)========


def _protein_pdb_text() -> bytes:
    """小蛋白 PDB 文本:三个标准残基原子,无水无配体(上传体检零警告路径)。"""
    from conftest import _atom_line

    return "".join([
        _atom_line("ATOM", 1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0),
        _atom_line("ATOM", 2, "CA", "GLY", "A", 2, 1.5, 0.0, 0.0),
        _atom_line("ATOM", 3, "CA", "VAL", "A", 3, 3.0, 0.0, 0.0),
    ]).encode("utf-8")


def _upload_session(client, sid) -> dict:
    """手动基因会话 + 预置 gene(与 receptor/prepare 系列测试的夹具同款)。"""
    from WY.core import docking_session

    client.post(f"/api/docking/{sid}/source",
                json={"mode": "manual", "manual_genes": "TP53,EGFR"})
    dock = docking_session.get(sid)
    dock["gene"] = "TP53"
    dock["genes"] = ["TP53", "EGFR"]
    return dock


def test_docking_receptor_upload_ok(client, sid, monkeypatch):
    """上传→体检→转换全链路:会话键齐(receptor_source=upload、pdb_id 带 upload:
    前缀、upload_meta 含 sha256),体检报告透传给 job 结果供前端展示。"""
    import WY.core.docking as docking
    from WY.core import docking_session

    _upload_session(client, sid)
    monkeypatch.setattr(docking, "prepare_receptor_pdbqt", lambda p: "fake.pdbqt")

    r = client.post(f"/api/docking/{sid}/receptor/upload",
                    params={"gene": "TP53", "name": "my model.pdb"},
                    content=_protein_pdb_text(),
                    headers={"Content-Type": "application/octet-stream"})
    assert r.status_code == 200, r.text
    body = _wait_job(client, r.json()["job_id"])
    assert body["status"] == "done", body
    res = body["result"]
    assert res["receptor_source"] == "upload"
    assert res["pdb_id"].startswith("upload:") and "my_model" in res["pdb_id"]
    assert res["report"]["n_protein"] == 3 and res["report"]["warnings"] == []

    d = docking_session.get(sid)
    assert d["receptor_source"] == "upload" and d["rec_pdbqt"] == "fake.pdbqt"
    assert d["pdb_path"] == res["pdb_path"]
    assert d["pdb_sel"] == d["pdb_id"]
    assert len(d["upload_meta"]["sha256"]) == 64
    assert d["upload_meta"]["original_name"].endswith(".pdb")
    assert "result" not in d


def test_docking_receptor_upload_guards(client, sid, monkeypatch):
    """上传防呆:gene 不在会话/非法扩展名/无扩展名/空文件/无 ATOM 内容/纯核酸
    一律 400 且 detail 可读;超限 413(上限 monkeypatch 缩小)。"""
    from conftest import _atom_line

    from WY import config as _config

    _upload_session(client, sid)
    url = f"/api/docking/{sid}/receptor/upload"

    r = client.post(url, params={"gene": "MMGT1", "name": "a.pdb"}, content=b"ATOM")
    assert r.status_code == 400 and "not in confirmed genes" in r.json()["detail"]

    r = client.post(url, params={"gene": "TP53", "name": "a.zip"}, content=b"PK")
    assert r.status_code == 400 and "structure files supported" in r.json()["detail"]

    r = client.post(url, params={"gene": "TP53", "name": "noext"}, content=b"x")
    assert r.status_code == 400 and "structure files supported" in r.json()["detail"]

    r = client.post(url, params={"gene": "TP53", "name": "empty.pdb"}, content=b"")
    assert r.status_code == 400

    r = client.post(url, params={"gene": "TP53", "name": "garbage.pdb"},
                    content=b"not a structure at all\n")
    assert r.status_code == 400 and "ATOM" in r.json()["detail"]

    dna = "".join([
        _atom_line("ATOM", 1, "P", "DA", "A", 1, 0.0, 0.0, 0.0),
        _atom_line("ATOM", 2, "O5'", "DT", "A", 2, 1.0, 0.0, 0.0),
    ]).encode("utf-8")
    r = client.post(url, params={"gene": "TP53", "name": "dna.pdb"}, content=dna)
    assert r.status_code == 400 and "纯核酸" in r.json()["detail"]

    monkeypatch.setattr(_config, "DOCKING_MAX_UPLOAD_BYTES", 8)
    r = client.post(url, params={"gene": "TP53", "name": "big.pdb"},
                    content=b"x" * 100)
    assert r.status_code == 413


def test_docking_receptor_upload_stale_discard(client, sid, monkeypatch):
    """上传转换窗口内换基因:stale=True 且会话零写入(键集差分,与 prepare 系列同口径)。"""
    import WY.core.docking as docking
    from WY.core import docking_session

    dock = _upload_session(client, sid)

    def slow_prepare(path):
        time.sleep(2)
        return "fake.pdbqt"

    monkeypatch.setattr(docking, "prepare_receptor_pdbqt", slow_prepare)

    before = set(docking_session.get(sid))
    job = client.post(f"/api/docking/{sid}/receptor/upload",
                      params={"gene": "TP53", "name": "m.pdb"},
                      content=_protein_pdb_text()).json()["job_id"]
    dock["gene"] = "EGFR"  # 提交后立刻换基因,必落在转换窗口内
    body = _wait_job(client, job)
    assert body["status"] == "done" and body["result"].get("stale") is True, body
    leaked = set(docking_session.get(sid)) - before
    assert not leaked, f"stale 上传任务不得向会话写入任何键,实际新增: {sorted(leaked)}"


def test_docking_upload_state_cleared_on_gene_switch(client, sid, monkeypatch):
    """换基因的失效清单必须覆盖上传态:upload_report/upload_meta 一并弹出。"""
    import WY.api.docking as api_docking
    import WY.core.docking as docking
    from WY.core import docking_session

    _upload_session(client, sid)
    monkeypatch.setattr(docking, "prepare_receptor_pdbqt", lambda p: "fake.pdbqt")
    monkeypatch.setattr(api_docking, "_pdb_candidates_cached",
                        lambda gene, _allow_af: pd.DataFrame())

    r = client.post(f"/api/docking/{sid}/receptor/upload",
                    params={"gene": "TP53", "name": "m.pdb"},
                    content=_protein_pdb_text())
    assert _wait_job(client, r.json()["job_id"])["status"] == "done"
    d = docking_session.get(sid)
    assert "upload_report" in d and "upload_meta" in d

    assert client.post(f"/api/docking/{sid}/receptor/candidates",
                       json={"gene": "EGFR"}).status_code == 200
    d = docking_session.get(sid)
    assert d["gene"] == "EGFR"
    assert "upload_report" not in d and "upload_meta" not in d


def test_docking_box_upload_without_ligand_clamped(client, sid, monkeypatch):
    """无共晶配体的上传结构:盒子退化为全蛋白范围,超限时按 AlphaFold 同款钳制;
    同一结构标回 experiment 来源则不钳制(条件只对 upload 且无配体生效)。"""
    from conftest import _atom_line

    import WY.core.docking as docking
    from WY.core import docking_session

    _upload_session(client, sid)
    monkeypatch.setattr(docking, "prepare_receptor_pdbqt", lambda p: "fake.pdbqt")
    wide = "".join([
        _atom_line("ATOM", 1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0),
        _atom_line("ATOM", 2, "CA", "GLY", "A", 2, 60.0, 0.0, 0.0),
    ]).encode("utf-8")
    r = client.post(f"/api/docking/{sid}/receptor/upload",
                    params={"gene": "TP53", "name": "wide.pdb"}, content=wide)
    assert _wait_job(client, r.json()["job_id"])["status"] == "done"

    body = client.post(f"/api/docking/{sid}/box", json={"infer": True}).json()
    assert body["clamped"] is True, body

    docking_session.get(sid)["receptor_source"] = "experiment"
    body = client.post(f"/api/docking/{sid}/box", json={"infer": True}).json()
    assert body["clamped"] is False, body


def test_docking_candidates_gene_set_before_fetch(client, sid, monkeypatch):
    """RCSB 检索失败也必须完成基因切换(切换先于检索落地):否则后续上传/准备
    的 stale 守卫仍对着旧基因,报错会变成莫名其妙的「基因已切换为旧值」;
    且换基因失效清单照常执行,旧基因受体不得残留。"""
    import WY.api.docking as api_docking
    from WY.core import docking_session

    dock = _upload_session(client, sid)
    dock["rec_pdbqt"] = "old_gene_receptor.pdbqt"  # 旧基因残留受体

    def boom(gene, _allow_af):
        raise RuntimeError("network down")

    monkeypatch.setattr(api_docking, "_pdb_candidates_cached", boom)
    r = client.post(f"/api/docking/{sid}/receptor/candidates", json={"gene": "EGFR"})
    assert r.status_code == 200 and "RCSB search failed" in r.json()["error"]
    d = docking_session.get(sid)
    assert d["gene"] == "EGFR", "检索失败时基因也必须切过去"
    assert "rec_pdbqt" not in d, "换基因必须失效旧受体"


# ======== GEO 表达谱 + ML 筛选页 ========

def test_ml_diseases_empty(client):
    assert client.get("/api/ml/diseases").json() == {"diseases": [], "drugs": []}


def test_ml_search_validation_and_stub(client, monkeypatch):
    assert client.post("/api/ml/search", json={"disease": " "}).status_code == 400
    monkeypatch.setattr("WY.core.geo.search_geo_datasets",
                        lambda *a, **k: pd.DataFrame())
    body = client.post("/api/ml/search", json={"disease": "cancer"}).json()
    assert body == {"results": [], "disease": "cancer"}


def test_ml_probe_validation_and_metadata_path(client, monkeypatch):
    assert client.post("/api/ml/probe", json={"gse": " "}).status_code == 400
    monkeypatch.setattr("WY.core.geo.probe_series_matrix",
                        lambda gse: {"size_bytes": 10})
    body = client.post("/api/ml/probe", json={"gse": "gsex"}).json()
    assert body["gse"] == "GSEX" and body["err"] == ""
    assert body["assess"]["matrix_empty"] is True
    assert isinstance(body["assess"]["counts_available"], bool)


def test_ml_probe_batch(client, monkeypatch):
    """批量体检:单检同款判定归纳为四态徽章;空 rows/超限 → 400;
    series matrix 404 = 确定性事实(无 counts → 红),不留灰态。"""
    def _fake_probe(gse):
        if gse == "GSE404":
            raise RuntimeError("404 Client Error: Not Found for url: .../GSE404_series_matrix.txt.gz")
        return {"size_bytes": 10}           # 其余走 <20KB 空表分支
    monkeypatch.setattr("WY.core.geo.probe_series_matrix", _fake_probe)
    monkeypatch.setattr("WY.core.geo.has_counts_supplement",
                        lambda gse: gse == "GSEOK")
    r = client.post("/api/ml/probe-batch", json={"rows": []})
    assert r.status_code == 400
    r = client.post("/api/ml/probe-batch",
                    json={"rows": [{"gse": f"G{i}", "platform": "", "type": ""}
                                   for i in range(51)]})
    assert r.status_code == 400   # 超检索上限(50)才拒;50 行合法
    body = client.post("/api/ml/probe-batch", json={"rows": [
        {"gse": "gseok", "platform": "", "type": ""},
        {"gse": "gseno", "platform": "", "type": ""},
        {"gse": "gse404", "platform": "", "type": ""},
    ]}).json()
    by = {x["gse"]: x for x in body["results"]}
    assert by["GSEOK"]["status"] == "ok" and by["GSEOK"]["assess"]["counts_available"] is True
    assert by["GSENO"]["status"] == "unusable"
    # 404:assess 走空矩阵分支(counts 无 → 红),err 保留供详情展示
    assert by["GSE404"]["status"] == "unusable"
    assert by["GSE404"]["assess"]["matrix_empty"] is True
    assert by["GSE404"]["assess"]["counts_available"] is False
    assert "404" in by["GSE404"]["err"]
    assert by["GSEOK"]["counts_confirmed"] is None   # 未落盘,文件名级判定不实锤


def test_ml_overview_job_flow(client, monkeypatch):
    samples = pd.DataFrame({
        "title": [f"S{i}" for i in range(9)],
        "characteristics_ch1_1": (["disease state: obese T2DM and dyslipidemia"] * 6
                                  + ["disease state: control"] * 3),
        "characteristics_ch1_2": ["control"] * 5 + ["control group"] * 4,   # 子串重叠对
        "gender": ["male"] * 9,           # deny 名单 → 不进选择器
    })
    fake_ds = SimpleNamespace(issues=[], table=pd.DataFrame(), samples=samples)
    monkeypatch.setattr("WY.core.geo.fetch_geo_dataset", lambda gse, **k: fake_ds)
    monkeypatch.setattr("WY.core.geo.group_fields_overview",
                        lambda ds: pd.DataFrame())
    monkeypatch.setattr("WY.core.expression.assess_expression_dataset",
                    lambda ds: {"usable": True})
    r = client.post("/api/ml/overview", json={"gse": "gsex"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    assert job["result"]["overview"] == [] and job["result"]["issues"] == []
    # 分组选择器 payload:字段/取值/整行命中数/重叠对/方向建议
    gp = job["result"]["group_picker"]
    by_name = {f["name"]: f for f in gp["fields"]}
    assert set(by_name) == {"characteristics_ch1_1", "characteristics_ch1_2"}  # gender 被 deny
    f1 = by_name["characteristics_ch1_1"]
    assert f1["label"] == "disease state"
    assert f1["suggest_control"] == "disease state: control"
    assert f1["suggest_case"] == "disease state: obese T2DM and dyslipidemia"
    n_map = {v["value"]: v["n"] for v in f1["values"]}
    assert n_map["disease state: control"] == 3
    assert n_map["disease state: obese T2DM and dyslipidemia"] == 6
    # 子串重叠:整行包含语义下 "control" 也命中 "control group" 行(9+4=9?——5+4=9)
    f2 = by_name["characteristics_ch1_2"]
    assert {v["value"]: v["n"] for v in f2["values"]} == {"control": 9, "control group": 4}
    assert {"a": "control", "b": "control group", "n": 4} in f2["overlaps"]


def test_ml_overview_counts_picker(client, monkeypatch):
    """counts 模式选择器:按字段取值分组 counts 列,建议=组内列名公共前缀;
    非样本列(gene_Dbxref)不入组;取值无对照词时不给方向建议。"""
    samples = pd.DataFrame({
        "title": [f"D5_20_{i}" for i in range(1, 4)] + [f"D5_CTL_{i}" for i in range(1, 4)],
        "characteristics_ch1_3": (["treatment: HGF increased"] * 3
                                  + ["treatment: medium only"] * 3),
        "gender": ["male"] * 6,
    })
    fake_ds = SimpleNamespace(issues=["series matrix empty"], table=pd.DataFrame(),
                              samples=samples)
    monkeypatch.setattr("WY.core.geo.fetch_geo_dataset", lambda gse, **k: fake_ds)
    monkeypatch.setattr("WY.core.geo.group_fields_overview", lambda ds: pd.DataFrame())
    monkeypatch.setattr("WY.core.expression.assess_expression_dataset",
                        lambda ds: {"usable": True, "matrix_empty": True})
    cnt = pd.DataFrame({c: [1] for c in
                        ["D5_20_1", "D5_20_2", "D5_20_3",
                         "D5_CTL_1", "D5_CTL_2", "D5_CTL_3", "gene_Dbxref"]})
    monkeypatch.setattr("WY.core.geo.fetch_gse_count_matrix",
                        lambda gse, _prefer=None: {"counts": cnt})
    r = client.post("/api/ml/overview", json={"gse": "gsex"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    cp = job["result"]["counts_picker"]
    f = cp["fields"][0]
    assert f["label"] == "treatment"
    assert f["suggest_case"] is None and f["suggest_control"] is None
    groups = {g["value"]: g for g in f["groups"]}
    assert groups["treatment: HGF increased"]["suggest"] == "D5_20_"
    assert groups["treatment: HGF increased"]["columns"] == ["D5_20_1", "D5_20_2", "D5_20_3"]
    assert groups["treatment: medium only"]["columns"] == ["D5_CTL_1", "D5_CTL_2", "D5_CTL_3"]
    assert all("gene_Dbxref" not in g["columns"] for g in f["groups"])


def test_ml_ranked_empty(client):
    assert client.post("/api/ml/ranked", json={}).json() == {"files": []}


def test_ml_run_validation(client):
    assert client.post("/api/ml/run", json={"mode": "wat"}).status_code == 400
    assert client.post("/api/ml/run", json={"mode": "gse", "gse": "G"}).status_code == 400
    assert client.post("/api/ml/run", json={"mode": "local"}).status_code == 400
    assert client.post("/api/ml/run",
                       json={"mode": "local", "expr": "a.csv", "labels": "b.csv",
                             "ranked_labels": ["ghost"]}).status_code == 400


def test_ml_run_local_job_flow(client, monkeypatch):
    # 生产中 GEO 结果目录在 downloads 之下(_rel_downloads 以它为根);沙箱里两者
    # 是兄弟目录,测试里对齐父子关系,顺带验证产物相对路径映射。
    geo_root = os.path.join(config.DOWNLOADS_DIR, "GEO_results")
    monkeypatch.setattr(config, "GEO_RESULT_DIR", geo_root)
    out_dir = os.path.join(geo_root, "GSEX_20260101_000000")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "summary.json"), "w", encoding="utf-8") as f:
        f.write("{}")

    def fake_chain(**kwargs):
        return {"gse": None, "tag": "GSEX", "out_dir": out_dir,
                "summary": {"elapsed_total_s": 1.0, "geo_cache_fallback": False,
                            "geo_cache_date": ""},
                "meta": {},
                "funnel": pd.DataFrame([{"stage": "s", "n": 1, "note": "",
                                         "dropped_genes": ""}]),
                # consensus 以 gene 为索引(API 侧 rename_axis+reset_index 还原成列)
                "consensus": pd.DataFrame({"consensus_score": [1.0]},
                                          index=pd.Index(["TP53"], name="gene")),
                "shortlist": pd.DataFrame([{"gene": "TP53", "in_shortlist": True}]),
                "deg": pd.DataFrame([{"gene": "TP53"}]), "roc_png": ""}

    monkeypatch.setattr("WY.api.ml.run_screen_chain", fake_chain)
    r = client.post("/api/ml/run",
                    json={"mode": "local", "expr": "expr.csv", "labels": "labels.csv"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    body = job["result"]
    assert body["tag"] == "GSEX" and body["consensus_total"] == 1
    assert body["shortlist_count"] == 1
    assert "summary.json" in body["artifacts"] and body["artifacts"]["summary.json"]


def test_ml_history_and_runs_empty(client):
    assert client.get("/api/ml/history").json() == {"runs": []}
    assert client.get("/api/ml/runs").json() == {"runs": []}


def test_ml_runs_delete_rejects_outside_root(client):
    r = client.post("/api/ml/runs/delete", json={"paths": ["C:/Windows/temp"]})
    assert r.status_code == 200 and r.json()["deleted"] == []


def test_ml_runs_zip_empty_ok(client):
    r = client.post("/api/ml/runs/zip", json={"paths": []})
    assert r.status_code == 200 and r.headers["content-type"] == "application/zip"


def test_ml_runs_zip_rejects_outside_root(client, tmp_path):
    """回归测试(P1-B):zip 端点不得打包登记结果根之外的目录。

    缺陷:zip_ml_runs 只查 os.path.isdir,POST /api/ml/runs/zip 传任意存在的
    目录即整树打包返回(任意读)。对照 delete_ml_runs 早有「登记根包含 +
    summary.json 存在」双重校验,zip 漏配。
    复现要点:在登记结果根之外造一个含已知内容的目录,POST 其绝对路径;
    修复前 200 且 zip 内含该文件(任意读),修复后 400 且 detail 带被拒路径。
    顺带保绿:登记根下合法 run 仍 200,空列表仍 200(空目录包)。
    """
    import io as _io
    import zipfile as _zipfile

    outside = tmp_path / "outside_secret"
    outside.mkdir()
    (outside / "secret.txt").write_text("TOP-SECRET", encoding="utf-8")

    r = client.post("/api/ml/runs/zip", json={"paths": [str(outside)]})
    assert r.status_code == 400, f"登记根外目录必须 400,实际 {r.status_code}"
    assert "outside_secret" in (r.json().get("detail") or "")

    # 保绿:登记根下的合法 run 仍 200;根外目录不会出现在任何包里
    run_dir = os.path.join(config.GEO_RESULT_DIR, "GSEX_20260101_000000")
    os.makedirs(run_dir, exist_ok=True)
    with open(os.path.join(run_dir, "summary.json"), "w", encoding="utf-8") as f:
        f.write("{}")
    r = client.post("/api/ml/runs/zip", json={"paths": [run_dir]})
    assert r.status_code == 200
    with _zipfile.ZipFile(_io.BytesIO(r.content)) as z:
        assert "secret.txt" not in "".join(z.namelist())

    # 保绿:空列表仍 200
    assert client.post("/api/ml/runs/zip", json={"paths": []}).status_code == 200


def test_ml_runs_cleanup_empty(client):
    assert client.post("/api/ml/runs/cleanup",
                       json={"keep": 3}).json() == {"deleted": []}


def test_ml_force_refresh_flow(client, monkeypatch):
    assert client.post("/api/ml/force-refresh", json={"gse": " "}).status_code == 400
    monkeypatch.setattr("WY.core.geo.fetch_geo_dataset", lambda gse, **k: None)
    r = client.post("/api/ml/force-refresh", json={"gse": "gsex"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done" and job["result"] == {"ok": True}


# ======== 前端静态托管(SPA fallback) ========

def test_spa_root_and_fallback(client):
    r = client.get("/")
    assert r.status_code == 200
    text = r.text
    if text.lstrip().startswith("<"):
        assert "html" in text[:200].lower()
        deep = client.get("/data/network")
        assert deep.status_code == 200 and deep.text.lstrip().startswith("<")
    else:
        # dist 未构建的兜底分支
        assert "前端未构建" in text


def test_spa_wildcard_blocks_drive_traversal(client, monkeypatch, tmp_path):
    """回归测试(P1-A):SPA 通配路由必须挡住 Windows 盘符绝对路径穿越。

    缺陷:旧实现仅以 `if ".." in full_path` 防穿越;Windows 下
    os.path.join(_DIST, "C:/...") 会整段丢弃 dist 前缀,
    GET /C:/... 可读任意盘任意文件(2026-11-08 实测确认)。
    复现要点:沙箱 dist 外放一个已知内容的文件,请求其盘符绝对路径;
    修复前返回 200 且内容命中(任意读),修复后 404。
    修复:与 /api/artifacts 同款 realpath 包含校验;正常资产与 SPA 回退
    (index.html + no-cache)响应形态不变。
    CI 教训:盘符断言仅 Windows 可执行——POSIX 下 as_posix() 以 / 开头,
    f"/{path}" 拼出的双斜杠 URL 会被客户端规范化剥成相对名(2026-11 CI
    ubuntu runner 实测:请求落回 SPA 回退 200),故按 os.name 守卫。
    """
    import WY.api as api_mod

    dist = tmp_path / "dist"
    (dist / "assets").mkdir(parents=True)
    (dist / "index.html").write_text("<html>spa-ok</html>", encoding="utf-8")
    (dist / "app.js").write_text("console.log(1)", encoding="utf-8")
    monkeypatch.setattr(api_mod, "_DIST", str(dist))

    # 盘符绝对路径(Windows 特有:join 丢前缀)→ 修复前 200 且命中内容,修复后 404
    if os.name == "nt":
        secret = tmp_path / "secret.txt"
        secret.write_text("TOP-SECRET-OUTSIDE-DIST", encoding="utf-8")
        r = client.get(f"/{secret.as_posix()}")
        assert r.status_code == 404, f"盘符绝对路径必须 404,实际 {r.status_code}"
        assert "TOP-SECRET" not in r.text
    # URL 编码穿越 → 404(编码段不被客户端规范化,可到达服务端;裸 ../ 会被
    # httpx 规范化,TestClient 层测不到,不设断言)
    assert client.get("/..%2f..%2f/etc/passwd").status_code == 404
    # dist 内正常文件仍 200
    r = client.get("/app.js")
    assert r.status_code == 200 and "console.log" in r.text
    # SPA 回退仍 200 + index.html + no-cache(R3:响应形态零变更)
    r = client.get("/some/deep/route")
    assert r.status_code == 200 and "spa-ok" in r.text
    assert r.headers.get("cache-control") == "no-cache"


# ======== 数据迁移:导出 job / 下载端点 / 两段式导入 ========

def _mk_analysis_dir(name: str = "aspirin_cancer_data") -> None:
    d = os.path.join(config.DOWNLOADS_DIR, "ppi-results", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "nodes.csv"), "w", encoding="utf-8") as f:
        f.write("gene\nTP53\n")


def test_transfer_export_job_and_download(client):
    """导出:提交 job → 打包 done → 下载端点取回 zip;空范围/未知范围 400。"""
    assert client.post("/api/transfer/export",
                       json={"scopes": ["ppi"]}).status_code == 400  # 空库
    assert client.post("/api/transfer/export",
                       json={"scopes": ["md"]}).status_code == 400  # 未知范围
    assert client.post("/api/transfer/export",
                       json={"scopes": []}).status_code == 400

    _mk_analysis_dir()
    r = client.post("/api/transfer/export", json={"scopes": ["ppi", "ui_settings"]})
    assert r.status_code == 200
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    result = job["result"]
    assert result["counts"]["ppi"] == 1
    filename = result["filename"]

    z = client.get(f"/api/transfer/export/{filename}")
    assert z.status_code == 200 and z.content[:2] == b"PK"
    # 下载端点防线:固定命名形态之外一律 400,未知文件 404
    # (含 ../ 的多段路径在 httpx 侧已被归一,到不了本端点,测的是单段坏名)
    assert client.get("/api/transfer/export/evil.zip").status_code == 400
    assert client.get("/api/transfer/export/npap_export_20260101_000000.zip").status_code == 404
    assert client.get("/api/transfer/export/npap_export_20260101_0000_extra.zip").status_code == 400


def test_transfer_import_two_stage_flow(client):
    """导入两段式:上传有效包 → 预览报告 → commit 全 skip → 会话自动销毁。"""

    _mk_analysis_dir()
    export = client.post("/api/transfer/export", json={"scopes": ["ppi"]})
    job = _wait_job(client, export.json()["job_id"])
    zip_path = os.path.join(config.TRANSFER_DIR, job["result"]["filename"])
    with open(zip_path, "rb") as f:
        zip_bytes = f.read()

    up = client.post("/api/transfer/import", content=zip_bytes,
                     headers={"Content-Type": "application/zip"})
    assert up.status_code == 200
    body = up.json()
    sid, report = body["sid"], body["report"]
    assert report["items"][0]["name"] == "aspirin_cancer_data"
    assert report["items"][0]["conflict"] is True  # 本机原件还在

    commit = client.post(f"/api/transfer/import/{sid}/commit", json={
        "decisions": [{"kind": "ppi", "name": "aspirin_cancer_data",
                       "action": "skip"}]})
    assert commit.status_code == 200
    assert commit.json()["report"]["skipped"] == [
        {"kind": "ppi", "name": "aspirin_cancer_data"}]
    # 无失败项 → 会话已销毁;再 commit 404
    assert client.post(f"/api/transfer/import/{sid}/commit", json={
        "decisions": []}).status_code == 404
    assert client.delete(f"/api/transfer/import/{sid}").status_code == 404


def test_transfer_import_rejects_bad_bundles(client, tmp_path):
    """导入防线:非 zip / 缺 manifest 的包 400;空上传 400;未知会话 404。"""
    assert client.post("/api/transfer/import", content=b"",
                       headers={"Content-Type": "application/zip"}).status_code == 400
    assert client.post("/api/transfer/import", content=b"not a zip",
                       headers={"Content-Type": "application/zip"}).status_code == 400

    import zipfile

    nomanifest = tmp_path / "nomanifest.zip"
    with zipfile.ZipFile(nomanifest, "w") as zf:
        zf.writestr("evil.txt", "x")
    r = client.post("/api/transfer/import", content=nomanifest.read_bytes(),
                    headers={"Content-Type": "application/zip"})
    assert r.status_code == 400 and "manifest" in r.json()["detail"]

    assert client.post("/api/transfer/import/nosid/commit",
                       json={"decisions": []}).status_code == 404
    assert client.delete("/api/transfer/import/nosid").status_code == 404


def test_transfer_import_commit_failure_keeps_session(client):
    """commit 有失败项时保留会话,用户可调整决策重试。"""
    from WY.core import transfer as tr

    _mk_analysis_dir()
    export = client.post("/api/transfer/export", json={"scopes": ["ppi"]})
    job = _wait_job(client, export.json()["job_id"])
    zip_path = os.path.join(config.TRANSFER_DIR, job["result"]["filename"])
    with open(zip_path, "rb") as f:
        zip_bytes = f.read()
    sid = client.post("/api/transfer/import", content=zip_bytes,
                      headers={"Content-Type": "application/zip"}).json()["sid"]

    # rename 撞现有名 → failed,会话保留
    r = client.post(f"/api/transfer/import/{sid}/commit", json={
        "decisions": [{"kind": "ppi", "name": "aspirin_cancer_data",
                       "action": "rename", "new_name": "aspirin_cancer_data"}]})
    assert r.status_code == 200 and r.json()["report"]["failed"]
    assert tr.get_import_session(sid) is not None

    # 改用 overwrite → 成功,会话销毁
    r2 = client.post(f"/api/transfer/import/{sid}/commit", json={
        "decisions": [{"kind": "ppi", "name": "aspirin_cancer_data",
                       "action": "overwrite"}]})
    assert r2.json()["report"]["applied"] == [
        {"kind": "ppi", "name": "aspirin_cancer_data"}]
    assert tr.get_import_session(sid) is None


def test_settings_ui_stats_sources_and_gsea_pair(client):
    """新参数面板:快照含全部新字段;SOURCES 取值表校验(空集/非法 400);
    数值范围双保险;GSEA 规模窗成对校验(min<max,含单改一边与当前值比对)。"""
    body = client.get("/api/settings").json()
    for key in ("rwr_alpha", "gsea_permutation_num", "proximity_n_perm",
                "rwr_null_perms", "gsea_set_min_size", "gsea_set_max_size",
                "gsea_fdr_screen", "enrichment_sources", "exhaustiveness",
                "docking_cpu"):
        assert key in body, f"设置快照缺 {key}"

    originals = {k: getattr(config, k) for k in
                 ("RWR_ALPHA", "GSEA_PERMUTATION_NUM", "ENRICHMENT_SOURCES",
                  "GSEA_SET_MIN_SIZE", "GSEA_SET_MAX_SIZE", "EXHAUSTIVENESS")}
    try:
        r = client.post("/api/settings/ui", json={"changes": {
            "ENRICHMENT_SOURCES": ["kegg", "GO:CC"], "RWR_ALPHA": 0.85,
            "EXHAUSTIVENESS": 16}})
        assert r.status_code == 200
        snap = r.json()["snapshot"]
        assert snap["enrichment_sources"] == ["KEGG", "GO:CC"]  # 归一:大写、去重、保序
        assert snap["rwr_alpha"] == 0.85 and snap["exhaustiveness"] == 16
        assert config.ENRICHMENT_SOURCES == ("KEGG", "GO:CC")  # 运行时为元组,下游迭代安全

        for bad in ({"ENRICHMENT_SOURCES": []},                    # 空集
                    {"ENRICHMENT_SOURCES": ["bogus"]},             # 全非法
                    {"ENRICHMENT_SOURCES": "KEGG"},                # 非列表
                    {"RWR_ALPHA": 2},                              # 范围外(α 退化区)
                    {"EXHAUSTIVENESS": 99},                        # 范围外
                    {"DOCKING_CPU": -1},                           # 范围外
                    {"GSEA_SET_MIN_SIZE": 1000}):                  # 单改下限撞当前上限
            assert client.post("/api/settings/ui",
                               json={"changes": bad}).status_code == 400, bad
        # 成对修改仍倒挂 → 400;合法配对 → 200
        assert client.post("/api/settings/ui", json={"changes": {
            "GSEA_SET_MIN_SIZE": 600, "GSEA_SET_MAX_SIZE": 100}}).status_code == 400
        assert client.post("/api/settings/ui", json={"changes": {
            "GSEA_SET_MIN_SIZE": 20, "GSEA_SET_MAX_SIZE": 600}}).status_code == 200
    finally:
        client.post("/api/settings/ui", json={"changes": {
            "RWR_ALPHA": originals["RWR_ALPHA"],
            "GSEA_PERMUTATION_NUM": originals["GSEA_PERMUTATION_NUM"],
            "ENRICHMENT_SOURCES": list(originals["ENRICHMENT_SOURCES"]),
            "GSEA_SET_MIN_SIZE": originals["GSEA_SET_MIN_SIZE"],
            "GSEA_SET_MAX_SIZE": originals["GSEA_SET_MAX_SIZE"],
            "EXHAUSTIVENESS": originals["EXHAUSTIVENESS"]}})


def test_settings_snapshot_docking_params(client):
    """快照携带对接参数行所需的实时值:num_modes 常量与随深度放宽的有效超时。"""
    body = client.get("/api/settings").json()
    assert body["num_modes"] == config.NUM_MODES
    expected = max(config.DOCKING_TIMEOUT,
                   config.DOCKING_TIMEOUT * config.EXHAUSTIVENESS // 8)
    assert body["docking_timeout"] == expected


# ======== 二期:分离度协同预测 /api/synergy/analyze ========


def _synergy_df(n: int, pchembl: float = 8.0) -> pd.DataFrame:
    return pd.DataFrame({"approvedSymbol": [f"G{i}" for i in range(n)],
                         "score_pchembl": [pchembl] * n,
                         "score_dgidb": [None] * n})


def test_synergy_analyze_validation(client):
    """提交前同步校验:必填名/参数域。"""
    assert client.post("/api/synergy/analyze",
                       json={"drug_a": "", "drug_b": "B"}).status_code == 400
    assert client.post("/api/synergy/analyze",
                       json={"drug_a": "A", "drug_b": "B", "top_n": 0}).status_code == 400
    assert client.post("/api/synergy/analyze",
                       json={"drug_a": "A", "drug_b": "B", "n_perm": 5}).status_code == 400


def test_synergy_analyze_job_pipeline(client, monkeypatch):
    """提交→轮询→done 管线(任务体内命名空间打桩):切片/页级参数透传/结果原样返回/归档落盘。"""
    import json as _json

    from WY.api import synergy as syn
    captured: dict = {}

    def fake_pair(ga, gb, d_genes, *, drug_a="", drug_b="", **kw):
        captured["sizes"] = (len(ga), len(gb), len(d_genes))
        captured.update(kw)
        return {"schema": "synergy.v1.3", "geometry_label": "overlap",
                "synergy_bench_version": config.SYNERGY_BENCH_VERSION}

    monkeypatch.setattr(syn, "get_drug_targets_merged", lambda name: _synergy_df(6))
    monkeypatch.setattr(syn, "get_disease_targets_merged", lambda name: _synergy_df(9))
    monkeypatch.setattr(syn, "analyze_pair", fake_pair)
    r = client.post("/api/synergy/analyze",
                    json={"drug_a": "Aspirin", "drug_b": "Ibuprofen",
                          "disease": "T2D", "top_n": 50, "n_perm": 40})
    assert r.status_code == 200
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    assert job["result"]["geometry_label"] == "overlap"
    # v1.3 算法版本戳随契约原样返回(参数快照,存档溯源用)
    assert job["result"]["synergy_bench_version"] == config.SYNERGY_BENCH_VERSION
    assert captured["sizes"] == (6, 6, 9)
    assert captured["top_n"] == 50 and captured["proximity_n_perm"] == 40
    assert captured["sort_rule"] == syn.SORT_RULE
    assert captured["progress"] is not None

    # 归档:契约 JSON 原样落在 synergy-results/(协同分析结果页专管),带 directory_rel
    rel = job["result"]["directory_rel"]
    assert rel.startswith("synergy_Aspirin_x_Ibuprofen_")
    archived = os.path.join(config.DOWNLOADS_DIR, "synergy-results", rel, "result.json")
    assert os.path.isfile(archived)
    with open(archived, encoding="utf-8") as f:
        assert _json.load(f)["geometry_label"] == "overlap"
    # 归档目录不出现在 downloads 清单(2026-11-18 聚合:synergy-results 由协同
    # 分析结果页专管,分析产物目录页只管 PPI 运行目录)
    items = client.get("/api/collections/downloads").json()["items"]
    assert not any(it["name"].startswith("synergy") for it in items)


def test_synergy_analyze_precheck_token(client, monkeypatch):
    """E3 拒绝透传稳定令牌:SynergyPrecheckError + reason 可被前端匹配。"""
    from WY.api import synergy as syn
    from WY.core.synergy import SynergyPrecheckError

    monkeypatch.setattr(syn, "get_drug_targets_merged", lambda name: _synergy_df(6))
    monkeypatch.setattr(syn, "get_disease_targets_merged", lambda name: _synergy_df(6))

    def boom(*a, **k):
        raise SynergyPrecheckError("too_few_targets_a", "入网 3 < 5")

    monkeypatch.setattr(syn, "analyze_pair", boom)
    r = client.post("/api/synergy/analyze", json={"drug_a": "A", "drug_b": "B"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "error"
    assert "SynergyPrecheckError: too_few_targets_a" in job["error"]


def test_synergy_no_targets_token(client, monkeypatch):
    """四库无数据 → SynergyNoTargetsError 稳定令牌。"""
    from WY.api import synergy as syn
    monkeypatch.setattr(syn, "get_drug_targets_merged", lambda name: pd.DataFrame())
    r = client.post("/api/synergy/analyze", json={"drug_a": "NoSuchDrug", "drug_b": "B"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "error"
    assert "synergy:no_targets_a" in job["error"]


# ======== 二期:downloads 目录归类聚合(ppi-results / synergy-results) ========


def test_results_layout_migration(client, monkeypatch, tmp_path):
    """启动迁移器:顶层 *_data 移入 ppi-results/、synergy_* 移入 synergy-results/;
    GEOresult/未知目录保守不动;幂等(重跑不再变化)。
    DOWNLOADS_DIR 顶替为 tmp_path:此前直接写真实数据区,夹具(GEOresult/nested 等)
    测后不清理,向用户数据泄漏过残留目录。"""
    from WY.core.files import migrate_results_layout

    dl = str(tmp_path)
    monkeypatch.setattr(config, "DOWNLOADS_DIR", dl)
    os.makedirs(os.path.join(dl, "pairA_data"), exist_ok=True)
    os.makedirs(os.path.join(dl, "synergy_old"), exist_ok=True)
    os.makedirs(os.path.join(dl, "GEOresult", "nested"), exist_ok=True)
    os.makedirs(os.path.join(dl, "mystery"), exist_ok=True)

    migrate_results_layout()
    assert os.path.isdir(os.path.join(dl, "ppi-results", "pairA_data"))
    assert not os.path.exists(os.path.join(dl, "pairA_data"))
    assert os.path.isdir(os.path.join(dl, "synergy-results", "synergy_old"))
    assert os.path.isdir(os.path.join(dl, "GEOresult", "nested"))      # 专管目录不动
    assert os.path.isdir(os.path.join(dl, "mystery"))                  # 未知目录保守不搬

    marker = os.path.join(dl, "ppi-results", "pairA_data", "m.txt")
    open(marker, "w").close()
    migrate_results_layout()
    assert os.path.isfile(marker)                                      # 幂等,不覆盖不丢内容


def test_downloads_listing_walks_ppi_and_excludes_synergy(client):
    """分析产物目录清单:走进 ppi-results/ 按 run 列出(带类别前缀);
    synergy-results/GEOresult 整类排除(协同分析/ML 结果页专管,2026-11-18 聚合口径)。"""
    from WY.core.files import list_download_dirs

    dl = config.DOWNLOADS_DIR
    os.makedirs(os.path.join(dl, "ppi-results", "pairB_data"), exist_ok=True)
    os.makedirs(os.path.join(dl, "synergy-results", "synergy_run1"), exist_ok=True)
    os.makedirs(os.path.join(dl, "GEOresult"), exist_ok=True)
    names = set(list_download_dirs()["Directory"].tolist())
    assert "ppi-results/pairB_data" in names
    assert "GEOresult" not in names
    assert not any(n.startswith("synergy-results") for n in names)


def test_artifact_route_supports_nested_rel(client):
    """/api/artifacts 的 rel 支持聚合层嵌套路径(ppi-results/<pair>/file)。"""
    dl = config.DOWNLOADS_DIR
    os.makedirs(os.path.join(dl, "ppi-results", "pairC_data"), exist_ok=True)
    with open(os.path.join(dl, "ppi-results", "pairC_data", "report.csv"), "w") as f:
        f.write("gene\nTP53\n")
    r = client.get("/api/artifacts",
                   params={"rel": "ppi-results/pairC_data/report.csv"})
    assert r.status_code == 200
    assert "TP53" in r.text


def test_docking_sources_names_stay_bare(client):
    """聚合后对接页来源清单:name 仍为裸目录名(来源名校验要求纯文件名)。"""
    dl = config.DOWNLOADS_DIR
    pair_dir = os.path.join(dl, "ppi-results", "aspirin_cancer_data")
    os.makedirs(pair_dir, exist_ok=True)
    with open(os.path.join(pair_dir, "report.html"), "w") as f:
        f.write("<html></html>")
    body = client.get("/api/docking/sources").json()
    names = [d["name"] for d in body["ppi_dirs"]]
    assert "aspirin_cancer_data" in names
    assert not any("/" in n for n in names)


# ======== 二期:协同分析结果管理 /api/synergy/results* ========


def _seed_synergy_run(run: str) -> None:
    import json as _json

    d = os.path.join(config.DOWNLOADS_DIR, "synergy-results", run)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "result.json"), "w", encoding="utf-8") as f:
        _json.dump({"schema": "synergy.v1.3",
                    "synergy_bench_version": 1,
                    "pair": {"drug_a": "Metformin", "drug_b": "Aspirin"},
                    "disease": {"name": "type 2 diabetes", "n_targets": 10,
                                "source": "t"},
                    "inputs": {"coverage": {}, "n_overlap_ab": 1,
                               "power_limited": False, "interactome": {}},
                    "separation": {"s_ab": -0.1, "d_aa": 2.0, "d_bb": 2.0,
                                   "d_ab": 1.9, "null": {"mean": 0.0, "sd": 0.1,
                                                         "z": -1.0, "p_lower": 0.2,
                                                         "n_perm": 50}},
                    "proximity": {"z_a": None, "z_b": None, "z_ab": None},
                    "geometry_label": "overlap", "label_basis": "s_ab < 0",
                    "ranks": None,
                    "reachability": {
                        "drug_a": {"schema": "reachability.v1", "drug": "Metformin",
                                   "substance_sid": "metformin", "tier": "reachable",
                                   "r_primary": 3536.16, "unknown_reason": None,
                                   "exposure": {"cmax_molar_M": 1.226e-5,
                                                "cmax_interventions": "MET1000",
                                                "n_cmax_obs": 10, "fub_value": 1.0,
                                                "fub_imputed": True},
                                   "n_targets": 172, "n_computed": 3,
                                   "detail_file": "reachability_Metformin.csv"},
                        "drug_b": {"schema": "reachability.v1", "drug": "Aspirin",
                                   "substance_sid": "aspirin", "tier": "unknown",
                                   "r_primary": None, "unknown_reason": "no_exposure",
                                   "exposure": {"cmax_molar_M": None,
                                                "cmax_interventions": "",
                                                "n_cmax_obs": 0, "fub_value": 1.0,
                                                "fub_imputed": True},
                                   "n_targets": 141, "n_computed": 0,
                                   "detail_file": None},
                        "high_confidence": False, "sort_key": 0.97,
                        "sort_key_note": None},
                    "meta": {"computed_at": "2026-11-18T00:00:00+00:00",
                             "engine": "synergy.py",
                             "run": {"top_n": 30, "sort": "dual_source_max_norm",
                                     "proximity_n_perm": 50}}}, f)


def test_synergy_job_status_endpoint(client, monkeypatch):
    """在途任务登记与状态查询:running→done 全程可查(页面重进恢复进度用)。"""
    import time as _time

    from WY.api import synergy as syn

    def slow_pair(*a, **k):
        _time.sleep(1.2)
        return {"schema": "synergy.v1.3", "geometry_label": "overlap"}

    monkeypatch.setattr(syn, "get_drug_targets_merged", lambda name: _synergy_df(6))
    monkeypatch.setattr(syn, "get_disease_targets_merged", lambda name: _synergy_df(6))
    monkeypatch.setattr(syn, "analyze_pair", slow_pair)
    job_id = client.post("/api/synergy/analyze",
                         json={"drug_a": "A", "drug_b": "B"}).json()["job_id"]
    st = client.get("/api/synergy/job").json()
    assert st["running"] is True and st["job_id"] == job_id
    assert "stage" in st["progress"]          # 阶段码透传,前端映射文案
    job = _wait_job(client, job_id)
    assert job["status"] == "done"
    assert client.get("/api/synergy/job").json()["running"] is False


def test_synergy_results_lifecycle(client):
    """结果管理四端点:清单摘要/详情/ZIP/删除,含越权名 400 与不存在 400。"""
    run = "synergy_metformin_x_aspirin_20261118_120000"
    _seed_synergy_run(run)
    rows = client.get("/api/synergy/results").json()["runs"]
    row = [r for r in rows if r["run"] == run][0]
    assert row["ok"] and row["drug_a"] == "Metformin"
    assert row["geometry_label"] == "overlap" and row["s_ab"] == pytest.approx(-0.1)
    # v1.2 E6 行摘要:分档两列/高置信/排序键随行;未知档独立如实透传
    assert row["r_tier_a"] == "reachable" and row["r_tier_b"] == "unknown"
    assert row["r_high_conf"] is False
    assert row["r_sort_key"] == pytest.approx(0.97)
    assert row["r_sort_key_note"] is None

    detail = client.get("/api/synergy/results/detail", params={"run": run}).json()
    assert detail["schema"] == "synergy.v1.3"
    # 详情读回存档里存的版本戳原值,不拿当前 config 顶替(旧档溯源靠它)
    assert detail["synergy_bench_version"] == 1
    assert client.get("/api/synergy/results/detail",
                      params={"run": "../escape"}).status_code == 400
    assert client.get("/api/synergy/results/detail",
                      params={"run": "synergy_missing"}).status_code == 400

    zr = client.post("/api/synergy/results/zip", json={"runs": [run]})
    assert zr.status_code == 200 and zr.content[:2] == b"PK"
    assert client.post("/api/synergy/results/zip",
                       json={"runs": ["nope"]}).status_code == 400

    d = client.post("/api/synergy/results/delete", json={"runs": [run]}).json()
    assert d["deleted"] == [run]
    assert not os.path.isdir(os.path.join(config.DOWNLOADS_DIR,
                                          "synergy-results", run))


# ======== A 方案:进度文案词典化(双语渲染兜底) ========
# 这些键是后端 job 进度的人言出口(serve 跟随 UI_LANG):缺键会静默回退英文、
# 占位符错配会让进度回调 KeyError 直接把任务打失败,故逐一双语渲染兜底。
# 新增进度键请同步在 CASES 里登记样例参数;键本体在 WY/i18n/translations_{zh,en}.py。

import WY.i18n as _i18n_mod
from WY.i18n import TEXT_EN as _TEXT_EN, TEXT_ZH as _TEXT_ZH, t as _t

_PROG_CASES = {
    "dock.prog.rcsb_batch": {},
    "dock.prog.receptor_download": {},
    "dock.prog.receptor_pdbqt": {},
    "dock.prog.vina_running": {"e": 16, "timeout": 480},
    "dock.prog.parse_poses": {},
    "itx.prog.download_links": {},
    "itx.prog.download_info": {},
    "itx.prog.mirror_skip": {},
    "itx.prog.fallback": {},
    "itx.prog.processing": {},
    "itx.prog.writing": {},
    "itx.prog.cached_suffix": {},
    "ml.prog.stage": {"idx": 1, "total": 7, "name": "获取数据集"},
    "ml.stage.fetch": {},
    "ml.stage.group": {},
    "ml.stage.preprocess": {},
    "ml.stage.deg": {},
    "ml.stage.ml": {},
    "ml.stage.shortlist": {},
    "ml.stage.save": {},
    "ml.prog.dataset": {},
    "ml.prog.group_overview": {},
    "ml.prog.force_redownload": {"gse": "GSE123"},
    "retrieve.prog.progress": {"done": 2, "total": 4},
    "pk.prog.index": {"n": 10, "pages": 3},
    "pk.prog.mapping": {"n": 5},
    "pk.prog.mapping_short": {},
    "pk.prog.skip_existing": {"done": 1, "total": 803, "sid": "PKDB000001"},
    "pk.prog.retry_round": {"round_no": 1, "n": 3},
    "pk.prog.batch_main": {},
    "pk.prog.retry_batch": {"round_no": 1},
    "pk.prog.done_summary": {"built": 2, "skipped": 100},
    "pk.prog.done_failures": {"n": 1},
    "pk.prog.done_missing": {"n": 1},
    # 对接页错误/stale 文案(api/docking.py 的 HTTP detail 与任务 error 值)
    "dock.err.name_not_basename": {},
    "dock.err.name_escapes": {},
    "dock.err.meta_no_genes": {"safe": "foo_data"},
    "dock.err.lig_no_source": {},
    "dock.err.lig_manual_cid": {},
    "dock.err.pubchem_unavailable": {"exc": "timeout"},
    "dock.err.pubchem_not_found": {"query": "aspirin"},
    "dock.err.lig_fetch_failed": {"exc": "timeout"},
    "dock.err.cid_no_3d": {"cid": "2244"},
    "dock.stale.source_ligand": {},
    "dock.err.lig_prep_failed": {"exc": "boom"},
    "dock.err.no_smiles": {},
    "dock.err.lig_generate_failed": {"exc": "boom"},
    "dock.err.rcsb_search_failed": {"exc": "timeout"},
    "dock.stale.gene_receptor": {"gene": "TP53"},
    "dock.err.gene_not_confirmed": {"gene": "TP53"},
    "dock.err.ext_unsupported": {"exts": ".pdb / .cif", "received": ".txt"},
    "dock.err.upload_too_large": {"mb": 20},
    "dock.err.empty_file": {},
    "dock.misc.empty_tag": {},
    "dock.misc.no_ext": {},
}


def test_progress_keys_bilingual_parity_and_render(monkeypatch):
    """双语同键集 + 逐键渲染:缺键/占位符错配在测试期暴露,不到浏览器。"""
    assert set(_TEXT_ZH) & set(_PROG_CASES) == set(_PROG_CASES), "进度键必须双语登记进词典"
    assert set(_TEXT_ZH) == set(_TEXT_EN), "core 词典 zh/en 键集必须一致"
    for lang in ("zh", "en"):
        monkeypatch.setattr(_i18n_mod, "_lang_provider", lambda lang=lang: lang)
        for key, kwargs in _PROG_CASES.items():
            rendered = _t(key, **kwargs)
            assert rendered != key, f"{lang} 缺键:{key}"
            assert "{" not in rendered and "}" not in rendered, \
                f"{lang} 占位符残留:{key} → {rendered}"


# ======== 疾病模块多方法一致性(模块C,/api/modules/consensus)========

def _fake_consensus_result():
    """consensus_targets 的替身返回:小共识表,含 NaN 秩(非成员)以验证 NaN→null 序列化。"""
    df = pd.DataFrame([
        {"gene": "GENA", "rwr_rank": 1.0, "diamond_rank": 1.0, "neighbor_rank": float("nan"),
         "n_methods": 2, "consensus_score": 1.0, "consistent": True, "is_seed": True},
        {"gene": "GENB", "rwr_rank": 2.0, "diamond_rank": float("nan"), "neighbor_rank": 1.0,
         "n_methods": 2, "consensus_score": 1.5, "consistent": True, "is_seed": False},
        {"gene": "GENC", "rwr_rank": float("nan"), "diamond_rank": 2.0, "neighbor_rank": float("nan"),
         "n_methods": 1, "consensus_score": 2.0, "consistent": False, "is_seed": False},
    ])
    return {"schema": "consensus.v1", "ok": True, "error": None,
            "modules": {"rwr": ["GENA", "GENB"], "diamond": ["GENA", "GENC"],
                        "neighbor": ["GENB"]},
            "module_sizes": {"rwr": 2, "diamond": 2, "neighbor": 1},
            "consensus": df,
            "coverage": {"seeds_in_lcc": 2, "seeds_total": 2, "seeds_out_of_lcc": ["GENX"]},
            "k": 2}


def test_modules_consensus_names_mode_flow(client, monkeypatch):
    """names 模式全链路:疾病侧 merged 缓存 → 种子大写归一 → 任务完成 → NaN 秩
    序列化为 null → 产物 CSV 落运行目录(进 files_written)。"""
    d = os.path.join(config.DOWNLOADS_DIR, "consensus_demo_data")
    os.makedirs(d, exist_ok=True)
    monkeypatch.setattr("WY.core.interactome.is_built", lambda: True)
    monkeypatch.setattr("WY.core.network_algorithms._lcc_context", lambda species: None)
    captured = {}

    def _fake_consensus_targets(ctx, seeds, n=None, k=None, step_progress=None,
                                k_add=None):
        captured.update(seeds=list(seeds), n=n, k_add=k_add, k=k)
        return _fake_consensus_result()

    monkeypatch.setattr("WY.core.disease_modules.consensus_targets", _fake_consensus_targets)
    monkeypatch.setattr("WY.core.targets.get_disease_targets_merged",
                        lambda name: pd.DataFrame({"approvedSymbol": ["GENA", "GENB", "genx"]}))
    r = client.post("/api/modules/consensus",
                    json={"directory_rel": "consensus_demo_data", "prefix": "demo",
                          "mode": "names", "drug": "x", "disease": "cancer",
                          "k_add": 30, "k": 2, "n_perms": 0})
    assert r.status_code == 200
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    body = job["result"]
    assert body["ok"] is True and body["schema"] == "consensus.v1"
    assert captured["seeds"] == ["GENA", "GENB", "GENX"]  # 大写归一 + 去重 + 字母序
    assert captured["k_add"] == 30 and captured["n"] is None and captured["k"] == 2
    rows = body["rows"]
    # 完整表(种子在前),不截断:界面长度由前端内部滚动框控制,不靠截断行数
    assert [row["gene"] for row in rows] == ["GENA", "GENB", "GENC"]
    # NaN 秩 → JSON null(Starlette allow_nan=False,NaN 直传会 500);秩取整
    assert rows[0]["neighbor_rank"] is None and rows[0]["rwr_rank"] == 1
    assert rows[0]["is_seed"] is True and rows[0]["consistent"] is True
    assert rows[1]["diamond_rank"] is None and rows[1]["is_seed"] is False
    assert rows[2]["rwr_rank"] is None and rows[2]["consistent"] is False
    assert body["coverage"]["seeds_out_of_lcc"] == ["GENX"]
    assert body["params"] == {"k_add": 30, "k": 2, "n_perms": None}
    assert body["added_total"] == 2 and body["consistent_added"] == 1
    # 一致子集含种子(填入分析输入后种子仍在输入里);退化态随 N 口径一并移除
    assert body["consistent_genes"] == 2 and body["consistent_list"] == ["GENA", "GENB"]
    assert "degenerate" not in body and "rows_total" not in body
    assert body["files_written"] == ["demo_consensus_targets.csv", "demo_consensus_methods.csv"]
    assert os.path.isfile(os.path.join(d, "demo_consensus_targets.csv"))
    assert os.path.isfile(os.path.join(d, "demo_consensus_methods.csv"))


def test_modules_consensus_genes_mode_reads_query_genes(client, monkeypatch):
    """genes 模式种子以运行目录 {prefix}_query_genes.csv 为准(与本次分析同一份,
    表单文本不可信),csv 缺失才兜底解析 genes_text——此处验证主路径。"""
    d = os.path.join(config.DOWNLOADS_DIR, "consensus_genes_data")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "m_query_genes.csv"), "w", encoding="utf-8-sig") as f:
        f.write("# cache key\ngene,source,rwr_score\nGENQ1,seed,1.0\nGENQ2,seed,0.5\n")
    monkeypatch.setattr("WY.core.interactome.is_built", lambda: True)
    monkeypatch.setattr("WY.core.network_algorithms._lcc_context", lambda species: None)
    captured = {}

    def _fake(ctx, seeds, n=None, k=None, step_progress=None, k_add=None):
        captured.update(seeds=list(seeds))
        return _fake_consensus_result()

    monkeypatch.setattr("WY.core.disease_modules.consensus_targets", _fake)
    r = client.post("/api/modules/consensus",
                    json={"directory_rel": "consensus_genes_data", "prefix": "m",
                          "mode": "genes", "genes_text": "SHOULD_NOT_BE_USED", "n_perms": 0})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done" and job["result"]["ok"] is True
    assert captured["seeds"] == ["GENQ1", "GENQ2"]


def test_modules_consensus_guards_and_failures(client, monkeypatch):
    """请求形态错误走 400/404;数据侧失败走 {"ok": False, "reason": 枚举}(i18n
    由前端映射),不抛 500。"""
    assert client.post("/api/modules/consensus",
                       json={"directory_rel": "x", "prefix": "p", "mode": "bad"}).status_code == 400
    assert client.post("/api/modules/consensus",
                       json={"directory_rel": "x", "prefix": "p", "mode": "genes",
                             "n": 5}).status_code == 400      # 已废弃的 n:传了即 400
    assert client.post("/api/modules/consensus",
                       json={"directory_rel": "x", "prefix": "p", "mode": "genes",
                             "k_add": 0}).status_code == 400
    assert client.post("/api/modules/consensus",
                       json={"directory_rel": "../outside", "prefix": "p",
                             "mode": "genes"}).status_code == 404
    d = os.path.join(config.DOWNLOADS_DIR, "consensus_fail_data")
    os.makedirs(d, exist_ok=True)
    monkeypatch.setattr("WY.core.interactome.is_built", lambda: False)
    r = client.post("/api/modules/consensus",
                    json={"directory_rel": "consensus_fail_data", "prefix": "p",
                          "mode": "genes", "genes_text": "A,B"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["status"] == "done"
    assert job["result"] == {"ok": False, "reason": "interactome_not_built"}
    monkeypatch.setattr("WY.core.interactome.is_built", lambda: True)
    monkeypatch.setattr("WY.core.network_algorithms._lcc_context", lambda species: None)
    monkeypatch.setattr("WY.core.disease_modules.consensus_targets",
                        lambda *a, **k: {"ok": False, "error": "rwr_failed"})
    r = client.post("/api/modules/consensus",
                    json={"directory_rel": "consensus_fail_data", "prefix": "p",
                          "mode": "genes", "genes_text": "A,B"})
    job = _wait_job(client, r.json()["job_id"])
    assert job["result"] == {"ok": False, "reason": "rwr_failed"}


def test_modules_consensus_k_add_contract(client, monkeypatch):
    """K 口径契约(2026-12-13,台账 B16):k_add 不传走默认 100(config 与方案定稿值
    一致,经 _module_k);下限 1 可用;可新增基因不足走稳定枚举 k_add_unavailable。"""
    d = os.path.join(config.DOWNLOADS_DIR, "consensus_k_data")
    os.makedirs(d, exist_ok=True)
    monkeypatch.setattr("WY.core.interactome.is_built", lambda: True)
    monkeypatch.setattr("WY.core.network_algorithms._lcc_context", lambda species: None)
    captured = {}

    def _fake(ctx, seeds, n=None, k=None, step_progress=None, k_add=None):
        captured.update(n=n, k_add=k_add)
        return _fake_consensus_result()

    monkeypatch.setattr("WY.core.disease_modules.consensus_targets", _fake)
    body = {"directory_rel": "consensus_k_data", "prefix": "p", "mode": "genes",
            "genes_text": "A,B"}
    for bad in (-1, 301):
        assert client.post("/api/modules/consensus",
                           json={**body, "k_add": bad}).status_code == 400
    job = _wait_job(client, client.post("/api/modules/consensus", json=body).json()["job_id"])
    assert job["result"]["ok"] is True
    assert captured == {"n": None, "k_add": 100}          # 只走 K 口径,不回落到 n
    assert job["result"]["params"]["k_add"] == 100
    job = _wait_job(client, client.post("/api/modules/consensus",
                                         json={**body, "k_add": 1}).json()["job_id"])
    assert job["result"]["params"]["k_add"] == 1
    monkeypatch.setattr("WY.core.disease_modules.consensus_targets",
                        lambda *a, **k: {"ok": False, "error": "k_add_unavailable"})
    job = _wait_job(client, client.post("/api/modules/consensus", json=body).json()["job_id"])
    assert job["result"] == {"ok": False, "reason": "k_add_unavailable"}


def test_diamond_step_progress_counts_added_not_module_size():
    """进度条按"已新增 / K"走:大靶点集疾病种子占了模块的九成以上,按模块大小
    算会让第一步就跳到 90% 以上。"""
    from WY.api.modules import _diamond_step_progress as step

    assert step(1452, 1551, 100) == (pytest.approx(0.154), 1)      # 肝癌 1451 种子的第一步
    assert step(1551, 1551, 100) == (pytest.approx(0.55), 100)     # 收尾恰到 0.55
    assert step(3, 32, 30) == (pytest.approx(0.15 + 0.4 / 30), 1)  # 小种子集同一个式子
    assert step(0, 32, 30) == (pytest.approx(0.15), 0)             # 两端钳位
    assert step(999, 32, 30) == (pytest.approx(0.55), 30)


def test_modules_consensus_returns_full_table_untruncated(client, monkeypatch):
    """完整表不截断(2026-12-13 负责人定:界面长度由前端内部滚动框控制):肝癌量级
    ——1451 个种子 + 177 个新增基因一行不少,种子在前。旧实现在 200 行处截断,
    这类疾病拿到的全是种子行。"""
    d = os.path.join(config.DOWNLOADS_DIR, "consensus_full_data")
    os.makedirs(d, exist_ok=True)
    monkeypatch.setattr("WY.core.interactome.is_built", lambda: True)
    monkeypatch.setattr("WY.core.network_algorithms._lcc_context", lambda species: None)
    n_seeds, n_added = 1451, 177
    rows = [
        {"gene": f"S{i:04d}", "rwr_rank": i + 1, "diamond_rank": i + 1,
         "neighbor_rank": i + 1, "n_methods": 3, "consensus_score": float(i + 1),
         "consistent": True, "is_seed": True}
        for i in range(n_seeds)]
    for j in range(n_added):
        rank = n_seeds + j + 1
        if j % 2:      # 单法:只被 RWR 捞到
            rows.append({"gene": f"A{j:04d}", "rwr_rank": rank, "diamond_rank": None,
                         "neighbor_rank": None, "n_methods": 1,
                         "consensus_score": float(rank), "consistent": False,
                         "is_seed": False})
        else:          # 三法:共识分略高于秩,保证新增基因按 j 递增排在种子之后
            rows.append({"gene": f"A{j:04d}", "rwr_rank": rank, "diamond_rank": rank + 1,
                         "neighbor_rank": rank, "n_methods": 3,
                         "consensus_score": float(rank) + 1 / 3, "consistent": True,
                         "is_seed": False})
    df = pd.DataFrame(rows).sort_values("consensus_score").reset_index(drop=True)
    monkeypatch.setattr("WY.core.disease_modules.consensus_targets",
                        lambda *a, **k: {"schema": "consensus.v1", "ok": True, "error": None,
                                         "modules": {"rwr": [], "diamond": [], "neighbor": []},
                                         "module_sizes": {"rwr": n_seeds + 100,
                                                          "diamond": n_seeds + 100,
                                                          "neighbor": n_seeds + 100},
                                         "consensus": df,
                                         "coverage": {"seeds_in_lcc": n_seeds,
                                                      "seeds_total": n_seeds,
                                                      "seeds_out_of_lcc": []},
                                         "k": 2, "k_add": 100})
    r = client.post("/api/modules/consensus",
                    json={"directory_rel": "consensus_full_data", "prefix": "full",
                          "mode": "genes", "genes_text": "A,B"})
    body = _wait_job(client, r.json()["job_id"])["result"]
    got = body["rows"]
    assert len(got) == n_seeds + n_added                       # 一行不少
    assert got[0]["gene"] == "S0000" and got[0]["is_seed"] is True
    assert [x["gene"] for x in got[n_seeds:]] == [f"A{j:04d}" for j in range(n_added)]
    assert got[n_seeds + 1]["diamond_rank"] is None            # 单法基因的空秩 → null
    n_cons_added = sum(1 for j in range(n_added) if not j % 2)
    assert body["added_total"] == n_added
    assert body["consistent_added"] == n_cons_added
    assert body["consistent_genes"] == n_seeds + n_cons_added




def test_synergy_library_unions_ledger(client):
    """选择器数据源两路并集(2026-11-28 ledger 方案):merged 缓存命中名 ∪
    查询历史台账名。台账缓存被 purge 清空后历史仍在——下拉不缩水。"""
    from WY.core import query_history as qh

    qh.record("drug", "Sorafenib")
    qh.record("disease", "cancer")
    r = client.get("/api/synergy/library")
    assert r.status_code == 200
    body = r.json()
    assert "Sorafenib" in body["drugs"] and "cancer" in body["diseases"]
