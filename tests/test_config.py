"""WY.config 的测试:STRING 版本号校验归一、UI 设置覆盖加载(白名单与坏值防线)。

阶段三第 3 批新写。UI_SETTINGS_FILE 由 conftest 沙箱接管;覆盖函数会原地改写
config 模块常量,测试自行快照并恢复。
"""
import json

from WY import config


def test_normalized_string_version():
    """版本号校验归一:漏 v 补 v、统一小写、允许字母后缀;非法格式返回 None。"""
    assert config.normalized_string_version("v12.0") == "v12.0"
    assert config.normalized_string_version("12.0") == "v12.0"      # 漏 v 自动补
    assert config.normalized_string_version("V10.0A") == "v10.0a"   # 大写归小写
    assert config.normalized_string_version("v10") == "v10"
    assert config.normalized_string_version(12.0) == "v12.0"        # 数字输入
    assert config.normalized_string_version("v12.0.1") is None      # 多段非法
    assert config.normalized_string_version("abc") is None
    assert config.normalized_string_version("") is None
    assert config.normalized_string_version("v") is None


def test_apply_ui_settings_overrides_whitelist_and_guards():
    """设置覆盖加载:白名单数值/合法版本/合法日志级/合法语言生效;白名单外键与非法
    版本拒收;黑名单列表按字符串列表套用。函数原地改写 config 常量,测试快照恢复。"""
    saved = {k: getattr(config, k) for k in
             ("OT_TOP_N", "STRING_VERSION", "LOG_LEVEL", "CHEMBL_TARGET_BLACKLIST",
              "UI_LANG")}
    try:
        with open(config.UI_SETTINGS_FILE, "w", encoding="utf-8") as f:
            json.dump({
                "OT_TOP_N": 555,
                "STRING_VERSION": "11.5",            # 经 normalized_string_version 归一
                "LOG_LEVEL": "debug",                # 字符串枚举统一大写
                "CHEMBL_TARGET_BLACKLIST": ["alb", "spike ", ""],
                "UI_LANG": "EN",                     # 语言枚举统一小写
                "BOGUS_KEY": 42,                     # 白名单外 → 忽略
            }, f)
        config.apply_ui_settings_overrides()
        assert config.OT_TOP_N == 555
        assert config.STRING_VERSION == "v11.5"
        assert config.LOG_LEVEL == "DEBUG"
        assert config.UI_LANG == "en"
        # 加载侧原样套用(列表即真值);归一化在保存侧 save_ui_settings 完成
        assert config.CHEMBL_TARGET_BLACKLIST == ("alb", "spike ", "")
    finally:
        for k, v in saved.items():
            setattr(config, k, v)


def test_apply_ui_settings_overrides_rejects_bad_values():
    """坏值防线:非法版本号、超界日志级与非法语言一律不套用(按内置默认运行)。"""
    saved = {k: getattr(config, k) for k in ("STRING_VERSION", "LOG_LEVEL", "UI_LANG")}
    try:
        with open(config.UI_SETTINGS_FILE, "w", encoding="utf-8") as f:
            json.dump({"STRING_VERSION": "12.0.1", "LOG_LEVEL": "LOUD",
                       "UI_LANG": "fr"}, f)
        config.apply_ui_settings_overrides()
        assert config.STRING_VERSION == saved["STRING_VERSION"]
        assert config.LOG_LEVEL == saved["LOG_LEVEL"]
        assert config.UI_LANG == saved["UI_LANG"]
    finally:
        for k, v in saved.items():
            setattr(config, k, v)


def test_apply_ui_settings_overrides_missing_file_is_noop(tmp_path, monkeypatch):
    """设置文件不存在:函数直接返回,不改任何常量。"""
    monkeypatch.setattr(config, "UI_SETTINGS_FILE", str(tmp_path / "nope.json"))
    before = config.OT_TOP_N
    config.apply_ui_settings_overrides()
    assert config.OT_TOP_N == before


def test_merged_prefixes_are_versioned():
    """merged 缓存前缀带过滤规则版本号(降噪规则变更后旧缓存自动失效的关键)。"""
    assert config.MERGED_DRUG_PREFIX.endswith("_") and "drug" in config.MERGED_DRUG_PREFIX
    assert config.MERGED_DISEASE_PREFIX.endswith("_") and "disease" in config.MERGED_DISEASE_PREFIX
    assert config.MERGED_DRUG_PREFIX != config.MERGED_DISEASE_PREFIX


def test_default_blacklist_pins_artifact_targets():
    """B3 治理(2026-12-12):LMNA/GMNN 为数据集级伪影靶点(CHEMBL1293235/1293278,
    对亲水药报出纳摩尔级"Potency"——lisinopril–LMNA 1.0nM 等),出厂默认黑名单
    必须含两者(设置面板可运行时移除,出厂默认不可缺)。
    断言对象是 config 源码里的出厂默认字面量(ast 读取),不是运行时生效值:
    生效值在 import 时已被本机 ui_settings.json 整体覆盖(config 模块末尾
    apply_ui_settings_overrides),随开发机保存过的面板状态而变——断言生效值
    会让存过旧名单的机器无端变红(2026-12-12 首跑即在本机踩中)。"""
    import ast

    default = None
    with open(config.__file__, encoding="utf-8") as f:
        for node in ast.parse(f.read()).body:
            if isinstance(node, ast.Assign) and any(
                    isinstance(t, ast.Name) and t.id == "CHEMBL_TARGET_BLACKLIST"
                    for t in node.targets):
                default = ast.literal_eval(node.value)
    assert default is not None, "config 源码中未找到 CHEMBL_TARGET_BLACKLIST 默认字面量"
    assert {"LMNA", "GMNN"} <= set(default)
    assert {"LMNA", "GMNN"} <= set(config.CHEMBL_BLACKLIST_OPTIONS)
    assert config.TARGET_FILTER_VERSION >= 8


def test_bench_version_and_sensitivity_bounds_defaults():
    """提案 B 剩余常量合入(2026-12-13,台账 B9):
    - SYNERGY_BENCH_VERSION:协同算法版本戳,正整数,随每次运行进 result.json
      (清单 §5.3-1 版本递增纪律;初版 1);
    - R_SENSITIVITY_BOUNDS:边界敏感性对照的备选可达边界,即方案 §3.2 两档
      R≥3(75% 占据)/ R≥9(90% 占据)。清单与旧注释里的"R≥3/≥10"是"经验倍数"
      旧措辞,方案 2026-11-04 已改占据语义——钉住出厂值,防两处口径再分叉。
    两个常量都不在设置面板白名单内,运行时值不受本机 ui_settings 影响。"""
    assert isinstance(config.SYNERGY_BENCH_VERSION, int)
    assert config.SYNERGY_BENCH_VERSION >= 1
    assert tuple(config.R_SENSITIVITY_BOUNDS) == (3.0, 9.0)
    for name in ("SYNERGY_BENCH_VERSION", "R_SENSITIVITY_BOUNDS"):
        assert name not in config.UI_SETTINGS_KEYS
