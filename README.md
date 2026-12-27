# SPARK analysis

This repository reproduces every result, figure and supplementary check of our manuscript on SPARK from RR-interval recordings (the times between heartbeats). SPARK reconstructs two latent autonomic "drives" from a single RR series: a fast, vagal-like drive and a slow, sympathetic-like drive. We wrote this README for a reader who has not seen the project before, a reviewer in particular. It explains what the repository contains, how to check our claims, and what the analysis can and cannot show.

The version cited in the article is the release **v1.1.1** (`git checkout v1.1.1`). It fixes the code and configuration at a dated commit, and carries the result files whose checksums are listed in `results/MANIFEST.csv`. An earlier release, v1.0.0, accompanies the preprint and is never moved.

## For reviewers: how to check what we claim

1. **Reproduce the numbers.** `make data`, then `make run`, then `make render` rebuild every table, figure and number in the manuscript from the raw data (Quick start below). The manuscript's descriptive sentences are generated from the results (`R/report/manuscript_text.R`), so text and numbers cannot drift apart.
2. **Confirm that a run matches ours.**
   - Each run leaves a record in `results/`: `provenance.txt` (git commit, package versions, seed, checksums of configuration, engine and data) and `MANIFEST.csv` (checksums of every result and figure).
   - `Rscript tools/checks/compare_results.R <results_a> <results_b>` compares two runs numerically.
3. **Read the model itself.**
   - The estimation engine `engine/model_engine.R` is the reference implementation, about one file. Its fingerprint is in `tests/fixtures/engine.md5`, and the tests check it.
   - `manuscript/model_code.R` is the copy deposited with the article.
   - Since 2026-11-04 the fit runs BFGS from three starting points in prior-whitened coordinates, instead of one. The likelihood, priors and filter are unchanged; see `experiments/parametrization`.
4. **See what else we tried.** `experiments/` documents more than 30 exploratory analyses: alternatives we considered, checks we ran, and the many that failed. [`experiments/README.md`](experiments/README.md) introduces the model and its terms, and lists every experiment with its answer.
5. **Test the code.** `Rscript tests/run_tests.R` (see Tests). Synthetic data exercise the code; they are not results.

## The model in brief

Heart rate is written as ν(t) = ν0 − x_p(t) + x_s(t), where:
- ν0 is a baseline rate;
- x_p is the vagal-like drive (fast, time constant τ_p with a prior centred on 3–6 s);
- x_s is the sympathetic-like drive (slow, τ_s with a prior centred on 100–300 s).

Each drive is an Ornstein–Uhlenbeck process, and beats follow an integrate-and-fire rule. The variance ratio of the two drives is not well determined by the data. The reported model, **M3**, fixes it with a *spectral anchor* taken from each recording's wavelet spectrum.

The drives are model-conditional reconstructions defined by their time scales, not measurements of nerve activity. The manuscript states the limits of their interpretation, and several experiments test them (`experiments/blockade`, `saipai`, `xs_level`).

**Model specifications** (`R/model/model_variants.R`):

| Specification | Constraints | Role |
|---|---|---|
| M0 | structural constraints only; λ_P free | nested specification for the identifiability analysis |
| M1 | + time-scale and separation priors; λ_P free | nested specification for the identifiability analysis |
| M2 | + spectral anchor only | nested specification for the identifiability analysis |
| **M3** | time-scale + separation + anchor + jitter prior | **the reported model**: every analysis, table and figure uses M3 |

The engine's defaults are the pipeline's, notably `lower_lf_vagal_fraction = 0.25`. `tests/suites/test_pipeline.R` checks three things:
- the engine's byte content (`tests/fixtures/engine.md5`);
- recorded reference values (`tests/fixtures/golden_m3.rds`);
- the compiled filter (`engine/fast_filter.cpp`) against the R filter.

## Quick start

```bash
Rscript tools/checks/check_env.R   # packages, C++ compiler, Python wfdb, Quarto: what is installed and what is missing
Rscript tools/download-data.R      # once: Fantasia and PRCP from PhysioNet into data-raw/ (checksum-verified; `make download`)
Rscript tools/prep-data.R          # once: raw WFDB / text files in data-raw/ -> data/<dataset>/<id>.csv (+ prep_qc.csv, prcp_events.csv)
Rscript tools/prep/blockade.R      # optional, once: the Lancaster blockade data (zip downloaded by hand into data-raw/blockade/) -> data/blockade/
Rscript tools/run_all.R            # the whole analysis: results/*.rds and manuscript/figures/
Rscript tests/run_tests.R          # checks (--quick: a few minutes; --e2e: also the full pipeline on synthetic data)
quarto render manuscript           # manuscript.qmd and supplementary.qmd read results/ and manuscript/figures/
```

`make help` lists the same commands as targets. All settings (data folders, windows, workload, figures) are in `config.R`. The steps, and what each reads and writes, are in `pipeline.R`.

## Workflow

```
data-raw/  --tools/prep-data.R-->  data/*.csv  --analysis/01 ... 17-->  results/*.rds + manuscript/figures/  --quarto-->  manuscript
```

| Command | What it does |
| :-- | :-- |
| `Rscript tools/run_all.R --list` | the 17 steps with what each reads and writes (no run) |
| `Rscript tools/run_all.R --status` | which steps are `fresh`, `stale` (an input is newer than an output) or `missing` |
| `Rscript tools/run_all.R --stale` | runs only the steps that are stale or missing |
| `Rscript tools/run_all.R --only=05,13` | only those steps (also `--from=05`, `--to=09`, `--skip=02`, `--dry-run`) |
| `make submission` | renders the LaTeX route and gathers `submission/`: `manuscript.tex` and `supplementary.tex` (pdfLaTeX), `Figure_N.pdf` / `FigureS_N.pdf`, `highlights.docx`, `manuscript.pdf` and `supplementary.pdf` (both from Typst) |

Each step is a script in `analysis/` that can also be run on its own once the results it reads exist, e.g. `Rscript analysis/datasets/05_prcp.R`. After each step, `run_all.R` checks that the outputs declared in `pipeline.R` exist and were written by that run. A run leaves in `results/`:
- `run_log.csv`: status, seconds and time of the last run of every step;
- `provenance.txt`: git commit and whether the code changed since it, R and package versions, seed, and the md5 of `config.R`, of the engine and of the data files;
- `MANIFEST.csv`: size and md5 of every file in `results/` and `manuscript/figures/`;
- `sessionInfo.txt`.

## Layout

```
config.R      every setting, in numbered sections (what is analysed and how)
pipeline.R    the 17 steps as data: script, reads, writes (what runs, in which order, from what to what)
engine/       model_engine.R (the model), fast_filter.cpp (verified C++ port of its filter)
analysis/     one short script per result, numbered in run order (00_setup.R is sourced by all); each reads, calls R/steps, saves
  model/        01-04: fit, recovery under known truth, identifiability, sensitivity
  datasets/     05, 06, 09, 14, 15: PRCP, Fantasia, exercise cohort, partial pooling, pharmacological blockade
  validation/   07, 08, 10-13, 16: benchmarks, event detection, HRV comparators, checks, identifiability boundary, state descriptors
  17_figures.R  all figures from results/
R/            functions only, in layers (load.R loads them in this order):
  core/         logging, results store, CSV loader, statistics
  model/        model specifications M0-M3, fits, identifiability, simulator, synthetic recordings
  signals/      events, physiology, HRV, state summaries, landscapes
  steps/        the per-recording steps of each analysis script
  report/       notation, plots, figures, manuscript text
tools/        prep-data.R, download-data.R, run_all.R, make_docs.R, make_submission.R
  prep/         blockade.R and its Python readers (Lancaster blockade data)
  checks/       check_env.R, figure checks, compare_results.R, benchmark_cleaning_gate.R
tests/        run_tests.R
  suites/       the test suites
  fixtures/     test config, recorded reference values, synthetic-data generators
docs/         DATAFLOW.md: scripts, reads/writes and a function index (generated: Rscript tools/make_docs.R); USER_GUIDE.md: how to compare recordings
experiments/  exploratory analyses, not part of the pipeline unless stated (see experiments/README.md)
manuscript/   manuscript.qmd, supplementary.qmd, model_code.R, figures/
  templates/    Typst and LaTeX templates
  support/      citations.bib, highlights.md
data-raw/  data/  results/     inputs and outputs
```

A layer may use the layers before it, not those after it. Every `analysis/<group>/NN_*.R` script has the same four parts (**Load**, **Analyse every recording**, **Combine and summarise**, **Save**) and calls named functions of `R/steps/`, so a script reads as a recipe. We suggest starting with `docs/DATAFLOW.md`.

## Data

- **What the repository holds:** the code, plus the one non-public input, the exercise cohort (`data-raw/tmst/`: RR series of 263 recordings without identifiers, from the open-access study cited in the manuscript).
- **What is not versioned:** the public datasets and every output.
  - `make download` (`Rscript tools/download-data.R`) fetches Fantasia (doi:10.13026/C2RG61) and PRCP (doi:10.13026/C2PC7R) from PhysioNet into `data-raw/fantasia/` and `data-raw/prcp/`. It verifies each file against PhysioNet's SHA-256 list; re-run it to resume, or use `--check` to verify only.
  - `make data` does that and the preparation.
  - `data/`, `results/*.rds`, the figures and `manuscript/_site/` are rebuilt by `make data`, `make run` and `make render`.
  - `results/MANIFEST.csv`, `provenance.txt` and `sessionInfo.txt` are the versioned record of a run.

**Preparing by hand.**
1. Put the raw WFDB / text files in `data-raw/` (`fantasia/`, `prcp/`, `tmst/`).
2. Run `Rscript tools/prep-data.R`. It needs Python's `wfdb` through `reticulate`: `python3 -m venv .venv && .venv/bin/pip install -r requirements.txt`; reticulate uses `.venv` automatically.
3. Check `config.R` afterwards: data folders, the Fantasia group regexes `y<number>` / `o<number>`, analysis windows, workload.

The preparation writes `data/<dataset>/<id>.csv` plus `data/prep_qc.csv`. CSV columns: `time` (s, end of the interval), `rri` (s), and, when available, `systolic`, `diastolic`, `map`, `resp`, `angle`.

**Pharmacological blockade data (optional).**
- **Source:** the blockade analysis (`analysis/datasets/15_blockade.R`, Figure 5) uses the public "Blocker data" of Lancaster University (doi:10.17635/lancaster/researchdata/280; 7 volunteers; saline, atropine, propranolol; Creative Commons Attribution-NonCommercial).
- **Download by hand:** its server refuses scripted downloads behind a browser challenge, which we do not try to bypass. Download `BlockerData.zip` (about 515 MB) into `data-raw/blockade/` and run `make prep` (or `Rscript tools/prep/blockade.R`).
- **What the preparation does:** it reads the zip without extracting it, using Python with numpy, pandas and scipy (the project's `.venv`, or `SPARK_PYTHON`). It writes to `data/blockade/`:
  - the segment table and maneuver times from the experiment logs;
  - R peaks from the ECG;
  - 1-s means of the integrated nerve signal.
- **Without the zip:** the step records that the data are absent, the blockade figure is skipped, and the manuscript prints `[PENDING]` where its numbers go.

## What the analysis cannot show

We state these limits so that a reader can judge our claims against them:

- **The latent drives are reconstructions conditional on the model.**
  - Their separation rests on the difference in time scales.
  - Their split of variance rests on the spectral anchor.
  - How a sustained change in heart rate divides between them is not identified from RR alone (`experiments/conditioning`, `experiments/xs_level`).
- **Event timing is not independent evidence everywhere.** Tilt angle exists only for PRCP subjects that have it. Elsewhere, and for the exercise cohort, events are detected from heart rate, so timing relative to them is not independent of the RR series. We validate the RR-based detection against the angle where both exist.
- **The model uses only RR.** Blood pressure and respiration exist only for some subjects, and serve only as external comparators. Every analysis reports how many recordings entered.
- **No association analyses.** There are no subject covariates except young / older in Fantasia, and no clinical outcomes.
- **Some benchmarks are simulation-based.** The recovery-definition benchmark and the event-detection validation rely on simulated profiles.

## Tests

`Rscript tests/run_tests.R` runs the suites below (`--quick`: the first three only; `--e2e`: also the full pipeline on synthetic data).

| Suite | What it checks |
| :-- | :-- |
| `tests/suites/test_workflow.R` | structure and bookkeeping: R/ follows the layers of `R/load.R` and no name is defined twice; `pipeline.R` lists every script and its reads / writes match the `read_result()` / `write_result()` calls in the code; `docs/DATAFLOW.md` is what the code generates; files named in the docs exist; the engine is byte-identical to `tests/fixtures/engine.md5` and to `manuscript/model_code.R` |
| `tests/suites/test_narrative.R` | the text generators: wording follows the outcome in both directions, degrades to [PENDING], no NA/Inf leaks |
| `tests/suites/test_pipeline.R` | unit checks (C++ filter vs engine, recorded reference values `golden_m3.rds`, objective equality, simulator, events, recovery definitions, HRV, covariate estimators, loader, landscapes, example selection); with `SPARK_E2E=1` also every script and figure on synthetic data (about 10 min) |
| `tests/suites/test_prep.R` | runs the real `tools/prep-data.R` on synthetic WFDB records with known truth (needs Python `wfdb`) |
| `tests/suites/test_edge_cases.R` | scripts on datasets with absent covariates (no blood pressure, single-step tilt, no angle, no events) and the R chunks of the manuscript |
| `tools/checks/compare_results.R <dir_a> <dir_b>` | not a suite: numerical comparison (tolerance 1e-8) of two `results/` folders, used to verify refactors |

`tools/checks/benchmark_cleaning_gate.R` is the benchmark behind the cleaning-gate setting of `tools/prep-data.R`.

## Requirements

`Rscript tools/checks/check_env.R` lists them.
- **Required:** `data.table`, `ggplot2`, `patchwork`, `ggtext`, `biwavelet`, `numDeriv`, `MASS`, `Rcpp`, `survival`, `Matrix`, `scales`, `viridisLite`.
- **Recommended:**
  - `ragg`, `systemfonts` and `svglite`, for anti-aliased PNG with full Unicode (Greek letters, sub- and superscripts);
  - `ggrepel`, for non-overlapping recording labels in Figure 2.
- **Only for preparation and the manuscript:** Python `wfdb` and Quarto.
- **Locale:** use a UTF-8 locale.
- **C++ compiler:** optional. Without it, the multi-start analyses use the engine's R filter, with the same results but slower. On macOS the compiler must be Apple's clang: `.Renviron` puts `/usr/bin` first in `PATH`, because a Homebrew LLVM ahead of it mixes its libc++ headers with the SDK and the build fails.

## Figures and manuscript text

- **Figures.** `Rscript analysis/17_figures.R` regenerates all figures from `results/` in seconds.
  - Time series that share an axis are facets of one plot, and plots are combined with patchwork, so panels stay aligned (`R/report/plots.R`).
  - Their look is set in `config.R`, section 6 (`cfg$figures`): file format and dpi, font and size, every palette, and the density-landscape settings.
- **Which recording to showcase.** `cfg$figures$example$prcp` and `$exercise` take `"largest"` (largest standardised response, the default), `"median"`, or a recording id such as `"prcp02"`. The choice is recorded in `results/figure_info.rds` and quoted in the figure captions.
- **State-space landscapes.** `R/signals/landscape.R` turns the filtered states into a density, a quasi-potential U = −ln(p / p_max), basins and a flow field (supplementary figure S6). It is a descriptive map of where the states lie, not a fitted potential.
- **Vector figures.**
  - Every figure is also written as PDF (`cfg$figures$vector_format`, Cairo, fonts embedded) next to its PNG.
  - The axis text of every figure is checked at the narrower of the journal width (`journal_width_in`, 190 mm) and the text width of the PDF (`text_width_in`). `17_figures.R` reports figures whose text would be smaller than `min_text_pt`.
- **Notation.** Symbols in figures are written LaTeX-style and rendered by ggtext. `tex("$x_p$ and $\\tau_s$ (s)")` gives italic variables, upright subscripts and Greek letters (`R/report/symbols.R`; unsupported commands raise an error). Variable names of the result tables map to labels through `SYMBOL_TEX`, `sym()` (figures) and `sym_tex()` (LaTeX for `knitr::kable` headers).
- **Repeated tilts.** A PRCP recording can hold several tilts. `tilt_events()` (angle) and `detect_events()` (heart rate) return every one. Each is analysed against its own baseline (`tilt_windows()`; settings in `cfg$tilt`), and the between-recording statistics use the median over a recording's tilts.
- **Manuscript text.** Descriptive sentences of the Results, Discussion, abstract and conclusion are generated from the results by `R/report/manuscript_text.R` (rules and thresholds in `NARRATIVE`), so the wording follows the outcome. Only the literature-citation placeholders remain manual.

**Figure fonts and symbols.**
- **Font choice.** Symbols in figure labels (Greek letters, true minus, operators) must come from a font that contains them. `figure_font()` (`R/report/symbols.R`) takes the first installed family that has every symbol of `figure_glyphs()`: `cfg$figures$font` first, then Arial, Helvetica, Liberation Sans, DejaVu Sans, and so on. It skips families that lack some symbols and says so.
- **What each candidate lacks:** `Rscript tools/checks/check_figure_fonts.R` lists it.
- **Why a complete font matters most for the PDFs:** PNG figures are drawn with ragg and vector PDFs with Cairo, where a missing glyph shows as an empty box.
- **Rendering check:** `Rscript tools/checks/check_figure_rendering.R` checks, in the R installation at hand, that symbols in axis titles, tick labels, facet strips, legends and titles are drawn as formatted text (also inside a patchwork) and not as literal markup.

## PRCP protocol annotations

Besides the beat annotations, the PRCP records contain protocol annotations (`.anI`): start and end of every slow and rapid tilt, stand-up from supine, and return to supine.
- **Parsing.** `tools/prep-data.R` parses them into `data/prcp_events.csv`, one row per maneuver (`id, kind, onset_s, onset_end_s, return_s, return_end_s, label`; kinds `slow tilt`, `rapid tilt`, `stand-up`). It reports any labels it does not recognise.
- **Analysis.** `analysis/datasets/05_prcp.R` then:
  - keeps the tilts from the tilt angle (labelled slow or rapid from the annotations), uses the annotated times for recordings without a usable angle, and adds the stand-ups, which the table angle cannot show, as events;
  - analyses every maneuver against its own baseline, and lets every maneuver, not only tilts, space the next baseline (`tilt_windows()`);
  - pools the tilts, and reports the responses by kind (`by_kind`, `kind_contrasts`; Table `tbl-prcp-kinds`, supplementary figure S7).

**Switching the annotations off.** `cfg$tilt$use_annotations = FALSE` (or no `prcp_events.csv`) restores the earlier behaviour: events from the tilt angle and heart rate only.

**Protection from the cleaning gate.** RR intervals between 0.3 and 2 s within 5 s before to 30 s after a maneuver boundary are not replaced by the cleaning gate (`PREP_SETTINGS$events`; set `extension = NULL` to disable the annotations altogether). After changing any of these, rerun `tools/prep-data.R`, `analysis/model/01_fit_all.R`, `analysis/datasets/05_prcp.R` and `analysis/17_figures.R`.

## License and citation

- **Licence and citation metadata:** the code is released under the MIT licence (`LICENSE`); `CITATION.cff` gives the citation metadata.
- **Releases:** tagged `vX.Y.Z` on GitHub. The article cites v1.1.1, with the result files attached (checksums in `results/MANIFEST.csv`); v1.0.0 accompanies the preprint.
- **Public datasets:** the PRCP and Fantasia recordings are not redistributed here. They are downloaded from PhysioNet under their own licence (Open Data Commons Attribution 1.0).
- **Exercise cohort:** the RR series in `data-raw/tmst` come from the open-access study cited in the manuscript.
- **Citation style:** `manuscript/support/elsevier-vancouver.csl` is the Elsevier numeric style (CC BY-SA 3.0, Citation Style Language project).
