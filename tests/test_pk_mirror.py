"""core.pk_mirror 的测试:不打真实网络,用假响应验证搬运语义——

- 逐字保存(单位/数值保持原始字符串,不做任何换算——分层红线,见 §0.3);
- licence/access 保留;非文本文件(png)记入 skipped 不丢弃;
- 断点续传:已存在的 sid 跳过(force=False),不发起该研究的任何请求;
- 单研究失败不断批(失败进 _meta.json);研究级 404 归 missing,不算失败不进补试;
- 确定性截断的源表靠 Range 断点续传拿全(2026-11-17 定案 Fix A);
- 状态读取(读目录 + _meta.json,不联网)。

打桩手法仿 tests/test_dgidb.py(monkeypatch 模块的 request_with_retry);
conftest 的沙箱夹具会把 CACHE_DIR 指到临时目录,故本测试不触真实 Static/。
"""
import json
import os

import WY.core.pk_mirror as pk_mirror
from WY import config


def _tsv(rows: list[list[str]]) -> str:
    return "\n".join("\t".join(r) for r in rows) + "\n"


# 仿 PK-DB 真实返回结构捏造的假数据(双层 data 分页信封别简化掉)。
_STUDY_SUMMARIES = {
    "PKDB000001": {"sid": "PKDB000001", "name": "StudyOne", "licence": "closed",
                   "access": "public", "date": "2024-01-01",
                   "substances": ["drug1"], "reference_pmid": "111",
                   "reference_title": "title one"},
    "PKDB000002": {"sid": "PKDB000002", "name": "StudyTwo", "licence": "open",
                   "access": "public", "date": "2024-02-02",
                   "substances": ["drug2"], "reference_pmid": "222",
                   "reference_title": "title two"},
}

_INDEX = {"current_page": 1, "last_page": 1, "next_page_url": None,
          "data": {"count": 2, "data": list(_STUDY_SUMMARIES.values())}}

# Tab 表即药代参数表(measurement_type=cmax 行),数值/单位保持原始字符串形态
_TAB_ROWS = [
    ["study", "group", "count", "intervention", "measurement_type", "substance",
     "tissue", "method", "mean", "sd", "unit", "comments"],
    ["PKDB000001", "g1", "5.0", "D1", "cmax", "drug1", "serum", "HPLC",
     "359.2", "98.3", "ng/ml", "NA"],
]

_INTERVENTIONS = [
    ["study", "name", "route", "substance", "value", "unit"],
    ["PKDB000001", "D1", "oral", "drug1", "3.0", "mg"],
]

_TSV_TEXTS = {
    # PK-DB 约定:点前缀 = 策展解析后的表(与真实 _datafiles URL 一致)
    ".PKDB000001_Tab1.tsv": _tsv(_TAB_ROWS),
    ".PKDB000001_TabInterventions.tsv": _tsv(_INTERVENTIONS),
    ".PKDB000002_Tab1.tsv": _tsv([_TAB_ROWS[0],
                                  ["PKDB000002", "g1", "4.0", "D2", "cmax",
                                   "drug2", "serum", "LCMS", "120.0", "30.0",
                                   "ng/ml", "NA"]]),
}


class _FakeResp:
    """比 conftest._FakeResp 多 text/content/status_code:镜像层要下载 TSV 文本,
    并模拟 404(上游文件缺失)与网络重试语义。"""

    def __init__(self, payload=None, text=None, status_code=200):
        self._payload = payload
        self.text = text
        self.status_code = status_code
        self.content = text.encode("utf-8") if text is not None else b""

    def json(self):
        if self._payload is None:
            raise ValueError("no json payload")
        return self._payload


# 每研究的文件清单(png 是非文本 → skipped;两研究 deliberately 不同构)
_STUDY_FILES = {
    "PKDB000001": [".PKDB000001_Tab1.tsv", ".PKDB000001_TabInterventions.tsv",
                   "PKDB000001_Fig1.png"],
    "PKDB000002": [".PKDB000002_Tab1.tsv", "PKDB000002_Fig1.png"],
}


def _mk_fake(calls: list, fail_sids: tuple = ()):
    """按 URL 分发假响应;fail_sids 中的研究在 _studies 步抛错(模拟远端故障)。"""

    def fake(url, **kwargs):
        calls.append(url)
        if "/pkdata/studies/" in url and url.endswith("/pkdata/studies/"):
            return _FakeResp(payload=_INDEX)
        if "/info_nodes/" in url:
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 1, "data": [
                                          {"sid": "drug1", "ntype": "substance",
                                           "synonyms": ["metformin"]}]}})
        if "/_studies/" in url:
            sid = url.rstrip("/").rsplit("/", 1)[-1]
            if sid in fail_sids:
                raise OSError("boom")
            base = "https://pk-db.com/media/data/"
            return _FakeResp(payload={"files": [base + f for f in _STUDY_FILES[sid]]})
        if "/pkdata/studies/" in url:
            sid = url.rstrip("/").rsplit("/", 1)[-1]
            return _FakeResp(payload=_STUDY_SUMMARIES[sid])
        if "/media/data/" in url:
            name = url.rsplit("/", 1)[-1]
            if name in _TSV_TEXTS:
                return _FakeResp(text=_TSV_TEXTS[name])
            # 未收录的 .tsv 视为上游 404(模拟引用悬空文件)
            return _FakeResp(payload=None, text=None, status_code=404)
        raise AssertionError(f"假响应未覆盖的 URL: {url}")

    return fake


def _load(sid: str) -> dict:
    path = os.path.join(config.CACHE_DIR, config.PKDB_CACHE_SUBDIR, f"{sid}.json")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def test_build_writes_verbatim_payload(monkeypatch):
    """搬运语义:数值/单位逐字保存字符串、licence/access 保留、png 记入 skipped、
    meta 落盘。全程无任何换算(分层红线)。"""
    calls: list = []
    monkeypatch.setattr(pk_mirror, "request_with_retry", lambda u, **k: _mk_fake(calls)(u, **k))
    meta = pk_mirror.build_mirror()
    assert meta["studies_built"] == 2 and meta["studies_failed"] == 0
    payload = _load("PKDB000001")
    assert payload["licence"] == "closed" and payload["access"] == "public"
    assert payload["reference_pmid"] == "111"
    # 逐字保存:cmax 行的数值与单位保持原始字符串,不做摩尔换算
    tab = next(t for t in payload["tsv"] if t["file"].endswith("Tab1.tsv"))
    row = tab["rows"][1]
    assert row[8] == "359.2" and row[10] == "ng/ml"
    # png 记入 skipped(不静默丢弃)
    assert any("Fig1.png" in s["file"] for s in payload["skipped"])
    # 物质映射落盘(归一化层对齐 ChEMBL 的桥)
    smeta = os.path.join(config.CACHE_DIR, config.PKDB_CACHE_SUBDIR, "substance_map.json")
    with open(smeta, encoding="utf-8") as f:
        assert json.load(f)["nodes"][0]["sid"] == "drug1"


def test_resume_skips_existing(monkeypatch):
    """断点续传:已存在的 sid 在 force=False 下跳过,不发起该研究的任何请求。"""
    calls: list = []
    monkeypatch.setattr(pk_mirror, "request_with_retry", lambda u, **k: _mk_fake(calls)(u, **k))
    pk_mirror.build_mirror()
    media_calls_first = sum(1 for u in calls if "/media/data/" in u)
    meta = pk_mirror.build_mirror()
    assert meta["studies_skipped_existing"] == 2 and meta["studies_built"] == 0
    media_calls_second = sum(1 for u in calls if "/media/data/" in u) - media_calls_first
    assert media_calls_second == 0   # 续传路径零下载


def test_failed_study_continues_batch(monkeypatch):
    """单研究远端故障:不断批,失败计入 _meta.json,其余研究照常落盘。"""
    calls: list = []
    monkeypatch.setattr(pk_mirror, "request_with_retry",
                        lambda u, **k: _mk_fake(calls, fail_sids=("PKDB000002",))(u, **k))
    meta = pk_mirror.build_mirror()
    assert meta["studies_failed"] == 1
    assert meta["failures"][0]["sid"] == "PKDB000002"
    assert os.path.exists(os.path.join(config.CACHE_DIR, config.PKDB_CACHE_SUBDIR,
                                       "PKDB000001.json"))


def test_status_reads_local_state(monkeypatch):
    """状态查询只读本地目录与 _meta.json(built/studies/ttl),不联网。"""
    calls: list = []
    monkeypatch.setattr(pk_mirror, "request_with_retry", lambda u, **k: _mk_fake(calls)(u, **k))
    before = pk_mirror.mirror_status()
    assert before["built"] is False
    pk_mirror.build_mirror()
    status = pk_mirror.mirror_status()
    assert status["built"] is True and status["studies"] == 2
    assert status["ttl_days"] == 180 and status["stale"] is False


def test_status_counts_all_sid_naming_schemes():
    """研究数不得按前缀猜(台账 B4,2026-12-13 修复):PK-DB 的 sid 三种命名并存——
    PKDB000001 / 纯数字 10381807 / 作者年份 Caraco1999。此前只数 PKDB* 前缀,
    本机镜像报 645、实为 802(漏 157 个研究)。镜像层自写的 _meta.json /
    substance_map.json 与原子写的 .tmp 残片不是研究,不得计入。"""
    raw = os.path.join(config.CACHE_DIR, config.PKDB_CACHE_SUBDIR)
    os.makedirs(raw)
    for name in ("PKDB000001.json", "10381807.json", "Caraco1999.json",
                 "_meta.json", "substance_map.json", "10381807.json.tmp"):
        with open(os.path.join(raw, name), "w", encoding="utf-8") as f:
            json.dump({"sid": name}, f)
    status = pk_mirror.mirror_status()
    assert status["built"] is True and status["studies"] == 3
    # 无 built_at 的 _meta.json → 回退取最新研究文件的修改时间,仍能算出建库时间
    assert status["built_at"] and status["age"] is not None


def test_index_failure_aborts(monkeypatch):
    """研究清单拉取失败 → MirrorIndexError(整批终止,不产出半个镜像)。
    模拟真实行为:request_with_retry 重试耗尽后返回 None,不抛异常。"""
    def fail_index(url, **kwargs):
        if url.endswith("/pkdata/studies/"):
            return None
        raise AssertionError("清单失败后不应有后续请求")

    monkeypatch.setattr(pk_mirror, "request_with_retry", fail_index)
    try:
        pk_mirror.build_mirror()
        raise AssertionError("应抛 MirrorIndexError")
    except pk_mirror.MirrorIndexError:
        pass


def test_404_tsv_recorded_as_missing(monkeypatch):
    """上游 404 的源表:记入 skipped(缺失)、不算研究失败,且不重试(404 只请求一次)。"""
    calls: list = []

    def fake(url, **kwargs):
        calls.append(url)
        if url.endswith("/pkdata/studies/"):
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 1, "data": [
                                          {"sid": "PKDB00900", "name": "S",
                                           "licence": "open", "access": "public",
                                           "date": "", "substances": [],
                                           "reference_pmid": "", "reference_title": ""}]}})
        if "/_studies/" in url:
            return _FakeResp(payload={"files": [
                "https://pk-db.com/media/data/.PKDB00900_Tab1.tsv",
                "https://pk-db.com/media/data/.PKDB00900_Gone.tsv",   # 上游 404
            ]})
        if "/pkdata/studies/" in url:
            return _FakeResp(payload={"sid": "PKDB00900", "name": "S", "licence": "open",
                                      "access": "public", "date": "", "substances": [],
                                      "reference_pmid": "", "reference_title": ""})
        if "/media/data/" in url:
            name = url.rsplit("/", 1)[-1]
            if name == ".PKDB00900_Gone.tsv":
                calls.append("404:" + name)     # 计数:验证 404 不重试
                return _FakeResp(payload=None, text=None, status_code=404)
            return _FakeResp(text=_tsv([["a", "b"], ["1", "2"]]))
        if "/info_nodes/" in url:
            # 物质映射(2026-11-17 审查后 studies_failed 会把映射失败计入,
            # 不 mock 会让与断言无关的映射失败污染 studies_failed 计数)
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 0, "data": []}})
        raise AssertionError(f"假响应未覆盖的 URL: {url}")

    monkeypatch.setattr(pk_mirror, "request_with_retry", fake)
    meta = pk_mirror.build_mirror(max_studies=1)
    assert meta["studies_failed"] == 0 and meta["studies_built"] == 1
    assert sum(1 for c in calls if c.startswith("404:")) == 1   # 404 无重试
    payload = _load("PKDB00900")
    assert any("404" in s["reason"] for s in payload["skipped"])


def test_retry_pass_recovers_transient_failure(monkeypatch):
    """瞬时故障:主循环失败一轮、补试成功 → 最终 failed=0 且计入 built。"""
    calls: list = []
    hits = {"PKDB000002": 0}

    def fake(url, **kwargs):
        calls.append(url)
        if "/_studies/" in url:
            sid = url.rstrip("/").rsplit("/", 1)[-1]
            if sid == "PKDB000002":
                hits[sid] += 1
                if hits[sid] == 1:
                    raise OSError("transient")   # 首次失败,补试即恢复
            base = "https://pk-db.com/media/data/"
            return _FakeResp(payload={"files": [base + f".{sid}_Tab1.tsv"]})
        if url.endswith("/pkdata/studies/"):
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 2, "data": [
                                          {"sid": "PKDB000001", "name": "A", "licence": "open",
                                           "access": "public", "date": "", "substances": [],
                                           "reference_pmid": "", "reference_title": ""},
                                          {"sid": "PKDB000002", "name": "B", "licence": "open",
                                           "access": "public", "date": "", "substances": [],
                                           "reference_pmid": "", "reference_title": ""}]}})
        if "/pkdata/studies/" in url:
            sid = url.rstrip("/").rsplit("/", 1)[-1]
            return _FakeResp(payload={"sid": sid, "name": sid, "licence": "open",
                                      "access": "public", "date": "", "substances": [],
                                      "reference_pmid": "", "reference_title": ""})
        if "/info_nodes/" in url:
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 0, "data": []}})
        if "/media/data/" in url:
            return _FakeResp(text=_tsv([["a"], ["1"]]))
        raise AssertionError(f"假响应未覆盖的 URL: {url}")

    monkeypatch.setattr(pk_mirror, "request_with_retry", fake)
    meta = pk_mirror.build_mirror()
    assert meta["studies_failed"] == 0 and meta["studies_built"] == 2
    assert meta["retry_passes"] == 1


def test_study_404_recorded_as_missing(monkeypatch):
    """研究级 404(索引有名字、文件集未发布的悬空引用,如真实 PKDB00965):归
    missing 立账,不算失败、不进补试(retry_passes=0),也不落 sid.json——
    下次构建仍会探测,上游补发布即自动收入。"""
    calls: list = []

    def fake(url, **kwargs):
        calls.append(url)
        if url.endswith("/pkdata/studies/"):
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 1, "data": [
                                          {"sid": "PKDB00965", "name": "Dangling",
                                           "licence": "open", "access": "public",
                                           "date": "", "substances": [],
                                           "reference_pmid": "",
                                           "reference_title": ""}]}})
        if "/pkdata/studies/" in url:
            return _FakeResp(payload={"sid": "PKDB00965", "name": "Dangling",
                                      "licence": "open", "access": "public",
                                      "date": "", "substances": [],
                                      "reference_pmid": "", "reference_title": ""})
        if "/_studies/" in url:
            return _FakeResp(payload=None, text=None, status_code=404)  # 文件集 404
        if "/info_nodes/" in url:
            return _FakeResp(payload={"current_page": 1, "last_page": 1,
                                      "next_page_url": None,
                                      "data": {"count": 0, "data": []}})
        raise AssertionError(f"假响应未覆盖的 URL: {url}")

    monkeypatch.setattr(pk_mirror, "request_with_retry", fake)
    meta = pk_mirror.build_mirror()
    assert meta["studies_failed"] == 0 and meta["studies_missing"] == 1
    assert meta["failures"] == [] and meta["missing"][0]["sid"] == "PKDB00965"
    assert meta["retry_passes"] == 0   # 缺失是永久状态,不烧补试
    assert not os.path.exists(os.path.join(config.CACHE_DIR, config.PKDB_CACHE_SUBDIR,
                                           "PKDB00965.json"))


def test_truncated_tsv_recovers_via_range_resume(monkeypatch):
    """确定性截断的源表(实测上游恒断于固定字节,重试永不过关):缓存路径耗尽后
    转 Range 断点续传拼接拿全,研究照常落盘(2026-11-17 定案 Fix A)。
    假服务端按 urllib3 真实语义掐断:iter_content 只给整块,不足一块的断前
    尾部随 IncompleteRead 一起丢弃——首版续传正是栽在这上面(截断点 65269 <
    64KB 首块 ⇒ 每轮零进展空转),自适应缩块(16384→…→1)是唯一活路。"""
    import requests

    calls: list = []
    ranges_used: list = []
    base = _mk_fake(calls)

    # 造 ~210KB TSV(2 万行,必须大于断点,否则服务端"断点"永远落不到流中间)
    rows = [["col_a", "col_b"]] + [[str(i), str(i * 7)] for i in range(1, 20000)]
    whole = _tsv(rows).encode("utf-8")
    break_at = 65269

    def fake_rwr(url, **kwargs):
        if "/media/data/" in url and url.lower().endswith(".tsv"):
            return None   # 模拟全量 GET 重试耗尽(IncompleteRead 五连)
        return base(url, **kwargs)

    class _TruncResp:
        """stream=True 假响应:按块给数,截断段的不足一块尾部被丢弃(真实语义)。"""

        def __init__(self, data, broken, status_code):
            self.status_code = status_code
            self._data = data
            self._broken = broken

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def iter_content(self, chunk_size=1):
            data = self._data
            pos = 0
            while len(data) - pos >= chunk_size:
                yield data[pos:pos + chunk_size]
                pos += chunk_size
            if self._broken:
                raise OSError("IncompleteRead")       # 不足一块的断前尾部:丢弃
            if len(data) - pos > 0:
                yield data[pos:]                       # 未截断段的正常 EOF 尾块

    def fake_stream_get(url, headers=None, timeout=None, stream=False):
        rng = (headers or {}).get("Range")
        start = 0
        if rng:
            start = int(rng.split("=")[1].split("-")[0])
        ranges_used.append(rng)
        view = whole[start:]
        limit = max(0, break_at - start)   # 服务端只肯给绝对偏移 break_at 之前的数据
        broken = 0 < limit < len(view)     # 截断点落在本段中间才断;越过断点一路到 EOF
        return _TruncResp(view[:limit] if broken else view, broken,
                          206 if rng else 200)

    monkeypatch.setattr(pk_mirror, "request_with_retry", fake_rwr)
    monkeypatch.setattr(requests, "get", fake_stream_get)
    meta = pk_mirror.build_mirror(max_studies=1)
    assert meta["studies_built"] == 1 and meta["studies_failed"] == 0
    assert ranges_used[0] is None and any(ranges_used)          # 先全量后 Range 续传
    payload = _load("PKDB000001")
    tab = next(t for t in payload["tsv"] if t["file"].endswith("Tab1.tsv"))
    assert len(tab["rows"]) == 20000                             # 表头 + 19999 行,拼接全文无损
    assert tab["rows"][1][0] == "1" and tab["rows"][-1][0] == "19999"


def test_api_pk_mirror_status_mounted():
    """路由已挂载:GET /api/pk-mirror 在沙箱下返回未构建状态(不联网)。"""
    from fastapi.testclient import TestClient

    from WY.api import app
    client = TestClient(app)
    r = client.get("/api/pk-mirror")
    assert r.status_code == 200
    body = r.json()
    assert body["built"] is False and body["stale"] is True
