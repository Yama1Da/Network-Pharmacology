简体中文 | [EN](README_EN.md)

# 网络药理学分析平台（NPAP）

[![CI](https://github.com/Yama1Da/Network-Pharmacology/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/Yama1Da/Network-Pharmacology/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/Python-%E2%89%A53.13%2C%20%3C3.14-blue)](https://www.python.org/downloads/)
[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23981877.svg)](https://doi.org/10.5281/zenodo.23981877)

一站式网络药理学分析平台：输入药物与疾病名称，自动完成
「靶点获取 → 靶点整合 → PPI 网络构建 → 富集分析 → 分子对接」完整流程，
并可结合 GEO 表达谱与多算法机器学习共识，收缩值得湿实验验证的靶点清单。
本项目主服务于网络药理学科研人员与本科生。
网页端全流程可视化，CLI 支持批量出表，不包含出图片。

## 功能特性

- **疾病/药物靶点获取**：接入 DisGeNET、DGIdb、Open Targets、ChEMBL 四个数据源，
  自动整合去重，并过滤非特异性结合蛋白（白蛋白、CYP 代谢酶等）降噪，过滤条件可调。
- **PPI 网络**：基于 STRING 构建蛋白互作网络（默认 v12.0，设置中可切换数据版本），
  拓扑分析给出 MCC 核心靶点，可选 Louvain 模块检测（附模块富集，默认关闭），
  支持多种可视化风格。
- **靶点优先级**：本地缓存 STRING 全网络作背景互作组，支撑邻近度 Z-score 与
  RWR 全网络排序；「背景数据库」页一键构建，镜像/官方双源自动回退 + 分段并发下载。
- **富集分析**：GO / KEGG 过表达分析，g:Profiler 失败自动切换 Enrichr；双源均带
  熔断降级与自动恢复，都不可用时页面提示"约 X 分钟后自动重试"。另支持 GSEA
  排序富集（prerank）：以药物 / 疾病两侧的打分排序基因检验通路整体偏移，
  基因集取自 Enrichr 本地 GMT（MSigDB Hallmark / KEGG，首次联网下载后离线复用）。
- **分子对接**：集成 AutoDock Vina，RDKit + Meeko 自动完成配体准备，
  内置 3D 结果查看与聚焦口袋（虚化周边）展示；对接结果可收藏，在
  「收藏的对接结果」页统一管理与整体打包下载。
- **表达谱与 ML 共识筛选**：检索并下载 GEO 疾病表达数据集，自动完成差异表达
  分析（DEG）后，用 LASSO / Elastic Net / Ridge / SVM-RFE / 随机森林+Boruta /
  XGBoost 六算法交叉筛选，共识打分 + CV-ROC 评估，再与平台排序靶点取交集，
  输出湿实验优先级清单（shortlist）。
- **网络分离度协同预测**：输入两药与疾病，Menche 2015 网络分离度
  s_AB 判定两药靶点模块"重叠（同区作用）/分离（互补作用）"，度匹配置换检验
  给出显著性，重叠型/互补型各自分层 Top-K 排序；成对结果附带两药暴露可达性
  分档与高置信标记。
- **靶点浓度可达性**：镜像开放药代数据库 PK-DB，归一化后以
  R = 游离 Cmax ÷ 靶点活性 三档分箱（可达 / 部分可达 / 不可达），
  "暴露量未知"显式标注永不并入不可达；w(R) 分档权重修正靶点优先级排序，
  输出"暴露约束前 vs 后"对比。
- **疾病模块多算法一致性**：RWR / DIAMOnD / 近邻度扩张三方法并行
  扩张，Borda 平均秩共识 + "被 ≥k 种方法捞入"一致性标记，各方法与共识
  均附度匹配置换检验显著性；配套留一法回测基准。
- **后台任务与任务中心**：分钟级长任务（数据源刷新、背景互作组构建等）
  后台线程执行并可视化进度；悬浮任务中心实时
  显示进行中 / 待查看数量，完成弹通知，结果保留 10 分钟，点「查看结果」
  回到对应页面自动回填。
- **查询历史台账**：双源整合成功过的药物 / 疾病查询名自动入账，分析页、
  协同页、ML 筛选页输入框下拉复用；可随数据迁移导出导入，按名字合并。
- **数据迁移**：设置页一键导出 zip（分析产物、对接收藏、GEO 筛选结果、
  界面设置、查询历史），两段式导入——先解析校验再逐条决策覆盖 / 跳过 /
  改名；密钥绝不进包。
- **工程化**：请求级缓存、DisGeNET 本地限流（学术配额内）、富集双源熔断降级、
  中英双语界面、每日滚动日志、靶点数据管理页面、主页页脚的本机缓存数据规模实数统计。

## 环境要求

Python 依赖无需手动安装：启动脚本（Windows 双击 `start_npap.bat`，Linux/macOS
执行 `./start_npap.sh`）首次运行会自动创建虚拟环境并安装。最低要求：

- Python 3.13（精确版本范围见顶部 Python 徽章）
- [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina/releases) 与
  [Open Babel](https://openbabel.org/)：仅「分子对接」功能需要。装完在 PATH 即被
  自动发现，也可在设置页或 `WY/API.env` 中指定 `VINA_DIR` / `OBABEL_DIR`
- [DisGeNET](https://www.disgenet.org/) API Key：疾病–基因关联数据库，疾病靶点
  来源之一，学术账号免费申请。在网页「设置」页填入即可，保存后自动写入
  `WY/API.env`；不填也能用本项目，仅 DisGeNET 靶点表为空，其余数据源不受影响
- [NCBI](https://www.ncbi.nlm.nih.gov/account/) API Key（可选）：GEO 检索走
  E-utilities，无 key 限 3 次/秒，注册免费 key 后 10 次/秒。同样在「设置」页
  填入即可；不填不影响功能，仅检索慢一档

## 快速开始

第 1、2 步是必需的，完成后即可在网页跑通主流程；第 3、4 步按需。

### 1. 安装 Python 3.13

Windows 从 [python.org](https://www.python.org/downloads/) 安装，勾选
"Add python.exe to PATH"；macOS / Linux：

```bash
brew install python@3.13                       # macOS
sudo apt install python3.13 python3.13-venv    # Debian/Ubuntu
sudo dnf install python3.13                    # Fedora
```

### 2. 一键启动

Windows 双击 `start_npap.bat`（停止双击 `stop_npap.bat`）；
Linux/macOS 执行：
```bash
./start_npap.sh    # 停止: ./stop_npap.sh
```

首次运行自动创建虚拟环境并安装依赖（需几分钟，默认走清华 PyPI 镜像，
置空 `NPAP_PIP_INDEX` 环境变量可改用官方源），完成后自动打开浏览器
`http://127.0.0.1:8000`，没有打开就手动访问。

### 3. 安装分子对接工具（仅「分子对接」功能需要）

Windows 按「环境要求」里的链接下载安装包；
Linux/macOS：

```bash
conda install -c conda-forge vina openbabel
```

### 4. （可选）命令行批量分析

启动脚本已完成可编辑安装，激活虚拟环境后 `npap` 即全局可用：

```bash
source .venv/bin/activate   # Windows: .venv\Scripts\activate
npap --help                 # 详见下方「命令行批量分析（CLI）」一节
```

## 升级

所有个人数据都存放在程序文件夹内：`WY/Static/`（缓存与分析产物）和
`WY/API.env`（密钥）。因此升级只需替换代码、保留数据——**在新版本确认
一切正常之前，不要删除旧文件夹**。从 Release 下载新版压缩包，先停止旧
服务（`stop_npap.bat` / `stop_npap.sh`），再按下面任一方式操作：

### 方式一（推荐）：原地覆盖解压

把新版压缩包直接解压到旧版目录覆盖（解压只增改文件、不会删除已有数据），
然后照常运行启动脚本。启动脚本会自动检测并补装依赖；首次启动会把旧版
顶层的结果目录自动归入 `ppi-results/`、`synergy-results/` 子目录
（同名跳过、绝不覆盖），其余数据原样保留。

个别缓存请按需自动重建，不影响已有结果：

- 旧版靶点整合缓存（文件名含旧版 `vN` 过滤版本号）保留在原处，管理页
  标记为「旧版」，新分析按新版本号重建；确认不再需要后在管理页手动清理；
- 旧版 GEO / ML 筛选结果保留在磁盘并标记为「陈旧」，不删除。

此外建议升级完成后，在管理页把四个数据源（Open Targets / DisGeNET /
DGIdb / ChEMBL）的拉取缓存各点一次「更新」强制重拉一遍，排除旧版抓取
逻辑遗留的数据问题。

### 方式二：解压到新文件夹

新文件夹是全新空白环境，需手动迁移一次数据：

1. 解压新版到新文件夹（先不要运行）；
2. 把旧文件夹的 `WY/Static/` 整个目录和 `WY/API.env` 复制到新文件夹的
   相同位置；
3. 运行 `start_npap.bat` / `start_npap.sh`；
4. 确认新版本能正常打开旧结果后，再删除旧文件夹。

也可以用设置页「数据迁移」导出 / 导入代替第 2 步，但它只含分析产物、
界面设置与查询历史，不含原始缓存与密钥，追求完整迁移请用上面的复制方式。

**请勿绕过启动脚本、手动 `pip install .` 等非可编辑方式安装运行**：
那样缓存、结果与密钥会写进 Python 的 site-packages，升级或卸载时会连同
数据一起被删除。始终用 Release 压缩包 + 启动脚本运行即可。

## 使用流程

1. **首页发起分析**：输入药物名与疾病名（默认示例 metformin 与
   Type 2 diabetes mellitus，暂仅支持英文疾病名），点击「开始分析」，
   程序并发请求四个数据源；跑过的查询名自动入台账，之后在各页输入框
   下拉直接复用。
2. **查看靶点概览**：分析完成后展示药物/疾病/交集靶点数与韦恩图，
   展开折叠面板可查看各数据源靶点明细表（按来源数与打分排序）。
3. **靶点信息管理**：顶部「信息来源管理」菜单下的药物 / 疾病靶点信息管理页，
   查看、增删或修正抓取到的靶点；「背景数据库」页可一键构建背景互作组
   （邻近度 / RWR 分析的前置）。
4. **数据网络药理学分析**：基于整合后的靶点构建 STRING 互作网络（可选多种
   可视化风格与 Louvain 模块检测），执行 GO / KEGG 富集与 GSEA 排序富集，
   并给出邻近度 / RWR 排序、暴露约束前后对比与疾病模块多方法一致性。
5. **分子对接**：选择核心靶点进行 AutoDock Vina 对接，在线查看 3D 结合
   构象与聚焦口袋效果。
6. **表达谱与 ML 共识筛选**（可选）：检索并选定 GEO 数据集（或上传本地
   表达矩阵），自动完成 DEG 与六算法共识筛选，下载 shortlist 作为湿实验
   优先级参考。
7. **日志与设置**：右上角切换中/英文界面并查看运行日志；左下角齿轮调整
   分析参数（如靶点过滤阈值）与 STRING 数据版本——官方发新版后在设置里
   改版本号并重建背景网络即可，无需更新程序；同一页面还有「数据迁移」
   板块，一键导出 / 导入全部个人数据。

所有中间结果自动缓存（见 `WY/config.py`）：四个靶点数据库的拉取缓存统一
60 天（上游发版周期约一季到两年半不等，不漏新版又把配额消耗压到最低），
整合表、PPI、富集等分析缓存默认 7 天。需要立即刷新时在管理页点「更新」
强制重新联网拉取。

## 命令行批量分析（CLI）

`WY/cli.py` 是 core 之上的薄封装，与网页共享全部缓存与设置：网页跑过的
分析 CLI 秒回，网页改过的阈值 CLI 自动沿用。CLI 面向批量出表，不绘图、
不对接，论文用图走网页端。

快速感受：

```bash
cd WY
source .venv/bin/activate   # Windows: .venv\Scripts\activate（启动脚本已建好环境）
python cli.py analyze --drug aspirin --disease "colorectal cancer"   # 单对全流程
python cli.py batch --pairs pairs.csv --out results --resume         # 批量 + 断点续跑
python cli.py modules --genes BRCA1,TP53,PTEN --out results          # 疾病模块三方法一致性
python cli.py synergy --input pairs.csv --out results                # 协同预测批量
```

**完整命令手册见独立文档：[documents/CLI_Manual_zh.md](documents/CLI_Manual_zh.md)**

## 配置说明

| 文件           | 用途                                                                                      |
|----------------|-------------------------------------------------------------------------------------------|
| `WY/API.env`   | 密钥与本机路径（`DisGeNET_API_KEY`、`NCBI_API_KEY`、`VINA_DIR`、`OBABEL_DIR`、`CLI_RESULTS_DIR`），不入库 |
| `WY/config.py` | 数据源地址、限流/重试、熔断冷却阶梯、缓存 TTL、靶点过滤阈值、STRING 版本与下载并发        |

改行为看 `WY/config.py`，填密钥看 `WY/API.env`。

## 常见问题

- **DisGeNET 返回 429？** 程序已在学术配额（50 次/分）内本地限流，触发时稍等即可；
  配额为每天 25,000 次，正常单次分析仅消耗 1 次请求。本项目做了10%的余量配置，所以实际为45 次/分，每天20,000次。
  其他等级配额请自行调整 `WY/config.py` 的 `DISGENET_RATE_LIMIT_PER_MINUTE` / `_PER_DAY` / `_PER_MONTH`。
- **富集分析没结果？** g:Profiler 连续失败会自动熔断并改用 Enrichr；两源都不可用
  时页面提示"约 X 分钟后自动重试"。冷却阶梯见 `GPROFILER_CIRCUIT_COOLDOWN_LADDER`
  / `ENRICHR_CIRCUIT_COOLDOWN_LADDER`。
- **改了过滤阈值后结果没变？** 需同步递增 `TARGET_FILTER_VERSION`，旧整合缓存
  会自动失效重建。
- **背景互作组下载慢？** 国内镜像通常只同步最新版本，其它版本自动回退官方站；
  可调大 `WY/config.py` 的 `INTERACTOME_DOWNLOAD_CONCURRENCY`（默认 6）多段并行
  提速（官方站按连接限速），或先用镜像已同步的版本。
- **分子对接找不到 Vina / obabel？** 确认可执行文件已加入 PATH，或在 `WY/API.env`
  中将 `VINA_DIR` / `OBABEL_DIR` 指向相应目录（也可填可执行文件全路径）。
- **命令行结果没落在预期目录？** 落点优先级为 `--out` > `CLI_RESULTS_DIR`
  （`WY/API.env` 或同名系统环境变量）> 当前目录的 `results`；`--out` 可单次覆盖。
- **无法下载CancerMine的cancermine_collated.tsv文件？** 国内Zenodo网址的DNS遭污染，很容易无法访问，所以请
   自己手动通过中转服务/代理/国内镜像/修改host文件来进行访问和下载cancermine_collated.tsv。
- **升级后找不到旧的分析结果？** 数据都在程序文件夹的 `WY/Static/` 内，
  升级方法见上方「升级」一节：解压到新文件夹时需手动复制旧 `WY/Static/`
  与 `WY/API.env`，并确认新版能打开旧结果后再删除旧文件夹。

## 项目结构

```
WY/
├── api/                    # FastAPI 入口：/api 端点按页拆分（__init__ 装配 + 各页路由模块）+ 托管 web/dist
├── cli.py                  # CLI 入口：serve / targets / ppi / enrich / proximity / rwr / analyze /batch/ modules / synergy（手册见 documents/）
├── config.py               # 全部可调参数（路径、限流/重试、缓存 TTL、过滤阈值、STRING 版本）
├── env_discovery.py        # Vina / Open Babel 可执行文件探测
├── API.env                 # 密钥与本机路径（不入库；设置页首次保存后自动生成）
├── core/                   # 领域与编排层，不依赖任何 UI 框架
│   ├── targets / sources / chembl / dgidb / disgenet / opentargets
│   │                       #   四数据源抓取与靶点整合降噪、查询历史台账
│   ├── ppi / enrichment / enrichment_gsea / disease_modules
│   │                       #   STRING 网络、GO/KEGG 富集（双源熔断）、GSEA、疾病模块
│   ├── interactome / network_algorithms    #   背景互作组、邻近度 / RWR
│   ├── docking / docking_session / docking_3d / docking_interactions
│   │                       #   AutoDock Vina 对接、3D 视图、相互作用分析
│   ├── geo / expression / ml_screening / ml_pipeline / ml_results
│   │                       #   GEO 表达谱 + ML 共识筛选
│   ├── synergy / pk_mirror / reachability / reach_compare
│   │                       #   分离度协同预测、PK-DB 镜像、暴露可达性及前后对比
│   ├── management / jobs / analysis / files / transfer / query_history
│   │                       #  数据管理编排、后台任务、结果文件、数据迁移
│   └── http_client / caching / logging_setup / text_utils  # 基础设施
├── web/                    # TS + Vue 3 前端源码（Vite 构建，产物 dist/ 由 api/ 托管）
├── i18n/                   # 中英文案词典与取词 API
├── tools/                  # 独立工具：build_interactome / geo_ml_screen / net_block /
│                           #   export_i18n_json / build_pancancer_module / dailymed_curate
├── benchmark/              # 基准验证：LIT-PCBA / DrugComb / 疾病模块留一法 / 可达性标定 /
│                           #   shortlist 疾病相关性 / ML 规模与消融 / 跨数据集稳健性 / 恢复性
└── Static/                 # 运行时产生的缓存与分析结果
```

依赖严格单向：`web(TS+Vue) / api.py → core/ → i18n、config`。`core/` 不依赖
任何 UI 框架，可在无界面环境下导入、复用与测试；`cli.py` 只依赖 `core/` 与
`config`，与网页共享缓存与设置。

## 开发与测试

```bash
pytest                            # 全套测试，纯本地，外部请求全部打桩
pytest --cov --cov-report=html    # 覆盖率报告（生成 htmlcov/，浏览器打开逐行红绿图）
pytest -p WY.tools.net_block      # 封网审计：拦截非回环连接，证明零外网依赖
```

- 覆盖率口径见 `pyproject.toml`：统计 `WY` 包（不含 `tools/`、
  `benchmark/`、`web/`、`Static/`），低于 75% 直接判失败，本地与 CI 同一口径。
- ML 相关测试默认瘦身档，设 `NPAP_ML_TEST_FULL=1` 切全参。
- CI（`.github/workflows/ci.yml`）：每次 push / PR 自动从零装依赖并跑全套测试；
  每周一另跑一次全参定时档，兜住依赖升级带来的统计行为漂移。
- 外部数据源（DGIdb / DisGeNET / ChEMBL / Open Targets / STRING / g:Profiler /
  Enrichr / GEO）一律打桩，写盘由 `tests/conftest.py` 沙箱接管：不消耗 API
  配额、不触碰真实 `Static/` 缓存。
- 背景互作组构建：优先在「背景数据库」页点「一键构建」，或运行
  `WY/tools/build_interactome.py`。
- 基准验证脚本集中在 `WY/benchmark/`：分子对接（LIT-PCBA）、协同预测
  （DrugComb）、疾病模块（留一法）、可达性标定等。

## 免责声明

本项目仅供科研用途，分析结果请以官方数据库与实验验证为准。
使用数据时请遵循各数据源（STRING、DisGeNET、ChEMBL、DGIdb、Open Targets、GEO）
的引用要求。第三方组件许可清单见 [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)。
若本项目有任何问题，请联系项目作者。
`NPAP` 为本项目自用缩写，与任何第三方机构、项目或商标无关。