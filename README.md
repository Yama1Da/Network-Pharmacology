EN | [简体中文](README_ZH.md)

# Network Pharmacology Analysis Platform (NPAP)

[![CI](https://github.com/Yama1Da/Network-Pharmacology/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/Yama1Da/Network-Pharmacology/actions/workflows/ci.yml)
[![Python](https://img.shields.io/badge/Python-%E2%89%A53.13%2C%20%3C3.14-blue)](https://www.python.org/downloads/)
[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23981877.svg)](https://doi.org/10.5281/zenodo.23981877)

A one-stop network pharmacology platform: enter a drug and disease name and it
automatically runs the full pipeline of
"target acquisition → target integration → PPI network construction → enrichment analysis → molecular docking",
and can combine GEO expression profiles with multi-algorithm machine-learning consensus
to narrow the target list worth wet-lab validation. The project mainly serves network
pharmacology researchers and undergraduates. The web UI visualizes the whole workflow;
the CLI supports batch tabulation, but does not produce figures.

## Features

- **Disease/drug target acquisition**: integrates four data sources — DisGeNET, DGIdb,
  Open Targets, and ChEMBL — with automatic deduplication, and filters out
  non-specific binding proteins (albumin, CYP metabolic enzymes, etc.) to reduce noise;
  the filter conditions are user-adjustable.
- **PPI network**: builds protein–protein interaction networks based on STRING
  (v12.0 by default; the data version is switchable in Settings), with topology analysis
  identifying MCC core targets, optional Louvain module detection (with module
  enrichment, off by default), and multiple visualization styles.
- **Target prioritization**: caches the full STRING network locally as a background
  interactome, supporting proximity Z-score and network-wide RWR ranking; one-click build
  on the Background Databases page, with mirror/official dual-source fallback and
  segmented concurrent downloads.
- **Enrichment analysis**: GO / KEGG over-representation analysis; automatically falls
  back to Enrichr when g:Profiler fails. Both sources have circuit-breaker degradation
  and automatic recovery, and when both are unavailable the page shows an
  "automatic retry in about X minutes" notice. GSEA ranked enrichment (prerank) is also
  supported: ranked, scored gene lists from the drug / disease sides test for an overall
  pathway shift, with gene sets from local Enrichr GMT files (MSigDB Hallmark / KEGG;
  downloaded once online, then reused offline).
- **Molecular docking**: integrates AutoDock Vina, with RDKit + Meeko for automatic
  ligand preparation, built-in 3D result viewing, and focused-pocket display
  (surroundings dimmed); docking results can be starred and managed on the
  "Starred Docking Results" page with whole-directory packaging for download.
- **Expression profiles and ML consensus screening**: searches and downloads GEO disease
  expression datasets, automatically performs differential expression analysis (DEG),
  then cross-screens with six algorithms — LASSO / Elastic Net / Ridge / SVM-RFE /
  Random Forest + Boruta / XGBoost — with consensus scoring + CV-ROC evaluation, and
  intersects the result with the platform-ranked targets to output a wet-lab priority
  shortlist.
- **Network-separation synergy prediction**: takes two drugs plus a
  disease; the Menche 2015 network separation score s_AB classifies the two
  drug target modules as "overlapping (co-located) / separated (complementary)",
  with degree-matched permutation significance, and stratified Top-K rankings
  for each type. Pair results carry per-drug exposure-reachability tiers and a
  high-confidence flag.
- **Target concentration reachability**: mirrors the open
  pharmacokinetics database PK-DB and computes R = free Cmax ÷ target activity
  in three tiers (reachable / partially reachable / unreachable); "exposure
  unknown" is always labeled explicitly and never merged into unreachable.
  Tier weights w(R) adjust target priority rankings, with a
  "before vs after exposure constraint" comparison.
- **Disease module multi-algorithm consistency**: RWR / DIAMOnD /
  neighbor expansion run in parallel, with Borda average-rank consensus and a
  "captured by ≥k methods" consistency flag; permutation-test significance is
  attached to every method and the consensus, backed by a leave-one-out
  back-test benchmark.
- **Background tasks and task center**: minute-scale long tasks (source refreshes,
  background interactome builds, etc.) run in background threads with visualized
  progress; a floating task center shows running / pending-review counts in real time,
  pops a notification on completion, keeps results for 10 minutes, and "View result"
  returns to the page and backfills automatically.
- **Query history ledger**: drug / disease query names that once succeeded in dual-source
  integration are recorded automatically and reused in the input dropdowns of the
  analysis, synergy, and ML screening pages; exportable / importable via data transfer,
  merged by name.
- **Data transfer**: one-click zip export on the Settings page (analysis products,
  docking stars, GEO screening results, UI settings, query history); two-phase import —
  parse and validate first, then decide overwrite / skip / rename item by item; secrets
  never go into the package.
- **Engineering**: request-level caching, local DisGeNET rate limiting (within the
  academic quota), enrichment dual-source circuit breaking, bilingual Chinese/English UI,
  daily rolling logs, a target data management page, and real local-cache data-scale
  statistics in the home-page footer.

## Requirements

Python dependencies need no manual installation: the launcher scripts (double-click
`start_npap.bat` on Windows, run `./start_npap.sh` on Linux/macOS) create the virtual
environment and install them on first run. Minimum requirements:

- Python 3.13 (exact version range in the Python badge above)
- [AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina/releases) and
  [Open Babel](https://openbabel.org/): only the "Molecular Docking" feature needs them.
  They are discovered automatically once on PATH, or can be specified via
  `VINA_DIR` / `OBABEL_DIR` on the web Settings page or in `WY/API.env`
- A [DisGeNET](https://www.disgenet.org/) API key for DisGeNET, a disease–gene association
  database and one of the disease target sources; academic accounts can apply for free.
  Fill it in on the web Settings page and it is saved to `WY/API.env` automatically.
  The project also works without it — only the DisGeNET target table stays empty, all
  other data sources are unaffected
- An [NCBI](https://www.ncbi.nlm.nih.gov/account/) API key (optional): GEO searches go
  through E-utilities — 3 requests/s without a key, 10 requests/s with the free
  registered key. Fill it in on the Settings page the same way; without it nothing
  breaks, searches are just one notch slower

## Quick Start

Steps 1 and 2 are required; once they are done the main workflow runs in the browser.
Steps 3 and 4 are optional.

### 1. Install Python 3.13

On Windows, install from [python.org](https://www.python.org/downloads/) and tick
"Add python.exe to PATH"; on macOS / Linux:

```bash
brew install python@3.13                       # macOS
sudo apt install python3.13 python3.13-venv    # Debian/Ubuntu
sudo dnf install python3.13                    # Fedora
```

### 2. One-click launch

On Windows, double-click `start_npap.bat` (to stop, double-click `stop_npap.bat`);
on Linux/macOS run:

```bash
./start_npap.sh    # stop: ./stop_npap.sh
```

The first run creates the virtual environment and installs dependencies automatically
(a few minutes; the Tsinghua PyPI mirror is used by default — clear the `NPAP_PIP_INDEX`
environment variable to switch to the official source). When done it opens
`http://127.0.0.1:8000` in your browser automatically; open that address manually if
it does not.

### 3. Install the molecular docking tools (only the "Molecular Docking" feature needs them)

On Windows, download the installers from the links in "Requirements";
on Linux/macOS:

```bash
conda install -c conda-forge vina openbabel
```

### 4. (Optional) command-line batch analysis

The launcher has already installed the project in editable mode, so once the virtual
environment is activated, `npap` is available everywhere:

```bash
source .venv/bin/activate   # Windows: .venv\Scripts\activate
npap --help                 # see "Command-Line Batch Analysis (CLI)" below
```

## Upgrading

All personal data lives inside the program folder: `WY/Static/` (caches and
analysis results) and `WY/API.env` (secrets). Upgrading therefore only replaces
code and keeps the data — **do not delete the old folder before the new version
has been confirmed to work**. Download the new release archive, stop the old
server first (`stop_npap.bat` / `stop_npap.sh`), then pick one of the two ways
below:

### Option 1 (recommended): extract over the old folder in place

Extract the new archive directly over the old directory (extraction only adds
and overwrites files; it never deletes existing data), then run the launcher as
usual. The launcher detects and repairs dependencies automatically; on first
start, top-level result directories from the old version are moved into the
`ppi-results/` and `synergy-results/` subdirectories automatically (same-name
destinations are skipped, never overwritten), and everything else is kept
as-is.

A few caches are rebuilt on demand; existing results are unaffected:

- Old integrated target caches (file names carrying an old `vN` filter version
  number) stay where they are and are marked "Legacy" on the management page;
  new analyses rebuild under the new version number. Clean them up manually on
  the management page once you no longer need them.
- Old GEO / ML screening results stay on disk and are marked "Stale"; nothing
  is deleted.

After upgrading, it is also recommended to click "Update" once on the
management page for each of the four data sources (Open Targets / DisGeNET /
DGIdb / ChEMBL) to force a full re-download, clearing out any data issues left
behind by the old fetch logic (ChEMBL caches have changed format anyway and
are re-downloaded automatically the next time the corresponding drug is
queried).

### Option 2: extract into a new folder

A new folder is a brand-new empty environment; migrate the data manually once:

1. Extract the new version into a new folder (do not run it yet);
2. Copy the old folder's `WY/Static/` directory as a whole, plus `WY/API.env`,
   to the same locations inside the new folder;
3. Run `start_npap.bat` / `start_npap.sh`;
4. Only after confirming the new version opens the old results, delete the
   old folder.

You can also use the "Data transfer" export / import on the Settings page
instead of step 2, but it only carries analysis results, UI settings and query
history — not raw caches or secrets — so for a complete migration prefer
copying as above.

**Do not bypass the launcher by installing manually with `pip install .` or
another non-editable install**: that way caches, results and secrets are
written into Python's site-packages, and upgrading or uninstalling deletes
them along with the package. Always run the project from the release archive
plus the launcher.

## Usage Workflow

1. **Start an analysis on the home page**: enter a drug name and a disease name
   (the default example is metformin and Type 2 diabetes mellitus; only English disease
   names are supported for now), then click "Analyze". The program queries the four
   data sources concurrently; queried names enter the ledger automatically and can then
   be reused directly from the input dropdowns on every page.
2. **Review the target overview**: once the analysis finishes, the page shows the number
   of drug / disease / shared targets along with a Venn diagram. Expand the collapsible
   panels to view per-source target detail tables (sorted by source count and score).
3. **Target information management**: on the Drug / Disease Target Information
   Management pages under the "Source Information Management" menu, view, add, remove,
   or correct the fetched targets; the "Background Databases" page builds the background
   interactome in one click (a prerequisite for proximity / RWR analyses).
4. **Data Network Pharmacology Analysis**: build a STRING interaction network from the
   integrated targets (multiple visualization styles and optional Louvain module
   detection), run GO / KEGG enrichment and GSEA ranked enrichment, and produce
   proximity / RWR rankings, before-vs-after exposure constraint comparisons, and
   disease module multi-method consensus.
5. **Molecular docking**: select core targets for AutoDock Vina docking and inspect the
   3D binding poses and focused-pocket view online.
6. **Expression profiles and ML consensus screening** (optional): search and select a
   GEO dataset (or upload a local expression matrix), automatically run DEG and
   six-algorithm consensus screening, and download the shortlist as a wet-lab priority
   reference.
7. **Logs and settings**: switch between Chinese/English and view run logs at the
   top-right; the gear button at the bottom-left adjusts analysis parameters (e.g.,
   target filter thresholds) and the STRING data version — when STRING releases a new
   version, just change the version number in Settings and rebuild the background
   network, with no program update needed. The same page hosts the "Data transfer"
   section for one-click export / import of all personal data.

All intermediate results are cached automatically (see `WY/config.py`): target pulls from
the four databases share a unified 60-day cache (upstream release cycles range from about
a quarter to two and a half years, so 60 days never misses a new release while keeping
quota consumption to a minimum), and integrated tables, PPI, enrichment and other analysis
caches default to 7 days. For an immediate refresh, click "Update" on a management page
to force a fresh download.

## Command-Line Batch Analysis (CLI)

`WY/cli.py` is a thin wrapper over `core/` and shares all caches and settings with the
web UI: analyses the web has already run return instantly in the CLI, and thresholds
changed in the web UI apply to the CLI automatically. The CLI targets batch tabulation;
it does not plot and does not dock — paper figures come from the web UI.

Quick taste:

```bash
cd WY
source .venv/bin/activate   # Windows: .venv\Scripts\activate (the launcher created the env)
python cli.py analyze --drug aspirin --disease "colorectal cancer"   # full pipeline, one pair
python cli.py batch --pairs pairs.csv --out results --resume         # many pairs + resume
python cli.py modules --genes BRCA1,TP53,PTEN --out results          # disease module three-method consensus
python cli.py synergy --input pairs.csv --out results                # synergy batch
```

**Full command reference — see the dedicated manual:
[documents/CLI_Manual_en.md](documents/CLI_Manual_en.md)**

## Configuration

| File           | Purpose                                                                                                                                               |
|----------------|-------------------------------------------------------------------------------------------------------------------------------------------------------|
| `WY/API.env`   | Secrets and local machine paths (`DisGeNET_API_KEY`, `NCBI_API_KEY`, `VINA_DIR`, `OBABEL_DIR`, `CLI_RESULTS_DIR`); not committed to git                                  |
| `WY/config.py` | Data source URLs, rate limits/retries, circuit-breaker cooldown ladders, cache TTL, target filter thresholds, STRING version and download concurrency |

For behavior changes see `WY/config.py`; for secrets see `WY/API.env`.

## FAQ

- **DisGeNET returns 429?** The app already applies local rate limiting within the academic
  quota (50 requests/min); if it still triggers, just wait a moment. The quota is
  25,000 requests/day, and a normal single analysis consumes only 1 request. The project
  keeps a 10% margin, so the effective limits are 45 requests/min and 20,000 requests/day.
  If your account has a different tier's quota, adjust `DISGENET_RATE_LIMIT_PER_MINUTE`,
  `_PER_DAY`, and `_PER_MONTH` in `WY/config.py` yourself.
- **No enrichment results?** Repeated g:Profiler failures trip a circuit breaker and switch
  to Enrichr; when both sources are down the page shows an "automatic retry in about
  X minutes" notice. The cooldown ladders are configured in
  `GPROFILER_CIRCUIT_COOLDOWN_LADDER` / `ENRICHR_CIRCUIT_COOLDOWN_LADDER`.
- **Changed the filter thresholds but results look the same?** Increment
  `TARGET_FILTER_VERSION` accordingly; old integrated caches then expire automatically
  and are rebuilt.
- **Background interactome downloads slowly?** The CN mirror usually carries only the
  latest release; other versions automatically fall back to the official site. Raise
  `INTERACTOME_DOWNLOAD_CONCURRENCY` (default 6) in `WY/config.py` for more parallel
  segments (the official site throttles per connection), or use a version the mirror
  already carries.
- **Molecular docking can't find Vina / obabel?** Make sure the executable is on PATH, or
  point `VINA_DIR` / `OBABEL_DIR` in `WY/API.env` to the corresponding directory (a full
  path to the executable also works).
- **CLI results not where you expected?** The output location priority is
  `--out` > `CLI_RESULTS_DIR` (in `WY/API.env` or a system environment variable of the
  same name) > the `results` folder in the current directory; `--out` still overrides for
  a single run.
- **Can't find your old analysis results after an upgrade?** All data lives in the
  program folder under `WY/Static/`; see the "Upgrading" section above. When extracting
  into a new folder, copy the old `WY/Static/` and `WY/API.env` over manually, and only
  delete the old folder after confirming the new version opens the old results.

## Project Structure

```
WY/
├── api/                    # FastAPI entry: /api endpoints split per page (__init__ assembly + route modules) + hosts web/dist
├── cli.py                  # CLI entry: serve / targets / ppi / enrich / proximity / rwr / analyze / batch / modules / synergy (manual in documents/)
├── config.py               # All tunable parameters (paths, rate limits/retries, cache TTL, filter thresholds, STRING version)
├── env_discovery.py        # Vina / Open Babel executable discovery
├── API.env                 # Secrets and local paths (not committed; auto-created on first save in Settings)
├── core/                   # Domain and orchestration layer, no UI framework dependencies
│   ├── targets / sources / chembl / dgidb / disgenet / opentargets
│   │                       #   four-source fetching, integrated noise reduction, query history ledger
│   ├── ppi / enrichment / enrichment_gsea / disease_modules
│   │                       #   STRING network, GO/KEGG enrichment (dual-source circuit breaking), GSEA, disease modules
│   ├── interactome / network_algorithms    #   background interactome, proximity / RWR
│   ├── docking / docking_session / docking_3d / docking_interactions
│   │                       #   AutoDock Vina docking, 3D views, interaction analysis
│   ├── geo / expression / ml_screening / ml_pipeline / ml_results
│   │                       #   GEO expression profiles + ML consensus screening
│   ├── synergy / pk_mirror / reachability / reach_compare
│   │                       #   separation-based synergy prediction, PK-DB mirror, exposure reachability and before/after comparison
│   ├── management / jobs / analysis / files / transfer / query_history
│   │                       #   data-management orchestration, background jobs, result files, data transfer
│   └── http_client / caching / logging_setup / text_utils  # infrastructure
├── web/                    # TS + Vue 3 frontend source (Vite build; dist/ hosted by api/)
├── i18n/                   # Chinese/English dictionaries and lookup API
├── tools/                  # Standalone tools: build_interactome / geo_ml_screen / net_block /
│                           #   export_i18n_json / build_pancancer_module / dailymed_curate
├── benchmark/              # Benchmarks: LIT-PCBA / DrugComb / disease-module leave-one-out /
│                           #   reachability calibration / shortlist disease relevance /
│                           #   ML scale and ablation / cross-dataset robustness / recovery
└── Static/                 # Runtime caches and analysis results
```

Dependencies are strictly one-way: `web(TS+Vue) / api/ → core/ → i18n, config`.
`core/` does not depend on any UI framework and can be imported, reused, and tested
headlessly; `cli.py` depends only on `core/` and `config`, sharing caches and settings
with the web UI.

## Development & Tests

```bash
pytest                            # full test suite, purely local, all external requests stubbed
pytest --cov --cov-report=html    # coverage report (writes htmlcov/; open it for a line-by-line view)
pytest -p WY.tools.net_block      # network-blocking audit: blocks non-loopback connections, proving zero external dependency
```

- Coverage policy lives in `pyproject.toml`: measures the `WY` package (excluding `tools/`,
  `benchmark/`, `web/`, `Static/`); **the suite fails below 75% coverage** (identical
  policy locally and in CI).
- ML-related tests run a slim configuration by default; set `NPAP_ML_TEST_FULL=1` for the
  full parameter set.
- CI (`.github/workflows/ci.yml`): every push / PR installs dependencies from scratch and
  runs the full suite; a full-parameter scheduled run also executes every Monday to catch
  statistical behavior drift from dependency upgrades.
- External data sources (DGIdb / DisGeNET / ChEMBL / Open Targets / STRING / g:Profiler /
  Enrichr / GEO) are all stubbed, and writes are sandboxed by `tests/conftest.py`: no API
  quota is consumed and the real `Static/` caches are untouched.
- Background interactome build: prefer the one-click build on the Background Databases
  page, or run `WY/tools/build_interactome.py`.
- Benchmark scripts live in `WY/benchmark/`: docking (LIT-PCBA), synergy prediction
  (DrugComb), disease modules (leave-one-out), reachability calibration, and more.

## Disclaimer

This project is for research purposes only; analysis results should be verified against
the official databases and experimental validation. When using the data, please follow
the citation requirements of each data source (STRING, DisGeNET, ChEMBL, DGIdb,
Open Targets, GEO). The third-party component license list is in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). If you have any questions about this
project, please contact the project author.
`NPAP` is this project's own abbreviation and is not affiliated with any third-party
organisation, project or trademark.
