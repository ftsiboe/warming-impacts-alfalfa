<!-- README.md is generated from README.Rmd. Please edit that file, then knit. -->

# Climate Warming, Alfalfa Yields, and the Geographic Exposure of United States Cattle Production

Replication project for a study quantifying how warming temperatures affect
county-level alfalfa (and other hay) yields across the contiguous United States,
and how projected warming is likely to shift the geographic distribution of
alfalfa production.

**Authors:** Francis Tsiboe, Agricultural Risk Policy Center, North Dakota State
University; Hannah Shear and Walker Davis (walker.davis@okstate.edu; corresponding),
Department of Agricultural Economics, Oklahoma State University; and Jesse Tack, Department of
Agricultural Economics, Kansas State University.

## What the study does

Using a county-level unbalanced panel (1950–2024; 2,561 counties) built from USDA
NASS alfalfa/hay production and livestock inventory data merged with PRISM daily
weather, the analysis estimates a piecewise linear degree-day yield-response model
(lower threshold fixed at 10°C; upper threshold and slopes estimated together by
constrained nonlinear least squares). It then simulates uniform
warming scenarios (+0.5°C to +3.0°C) to produce county-level yield-shock maps and
assess regional shifts relative to livestock-dense areas.

## Project layout

```
data/          Inputs: processed NASS .rds panels, spatial representation, and
               raw PRISM climate/weather .rds (one file per year, 1950–2024).
scripts/       Numbered analysis pipeline (000–009, 100, 101, 200) + article layer (300–302,
               run_article.R) + HPC .sbatch job files.
  helpers/     Reusable R functions (panel construction, knot estimator, figure
               theme and export, NASS download, environment setup).
narrative/     Manuscript: section .Rmd files under sections/, the master
               article_warming_effects_alfalfa.Rmd, references.bib, reference.docx,
               and the generated article_objects.json.
output/        Generated results: exhibits/ (figures + figure_data), summary/,
               releases/, and top-level model objects.
fastscratch/   Pipeline scratch (all intermediates; git-ignored, disposable).
```

`data/`, `output/`, and `fastscratch/` are **git-ignored**: research data and
generated outputs are distributed via GitHub Releases (piggyback), not committed.

## Analysis pipeline (`scripts/`)

Sourced from the repository root, in order:

- `000_initialize_WarmingImpactsAlfalfa.R`: sources helpers, creates the output
  tree, sets options/seed.
- `001_WarmingImpactsAlfalfa_data_nass.R`: assemble NASS production & inventory.
- `002_WarmingImpactsAlfalfa_data_prism_weather.R`: county PRISM weather panel.
- `003_WarmingImpactsAlfalfa_data_prism_climate.R`: degree days by county under each warming level.
- `004_WarmingImpactsAlfalfa_knots.R`: national upper threshold and slopes by constrained NLS, for each
  season length (5–10 months).
- `005_WarmingImpactsAlfalfa_knots_cluster.R`: agro-climatic clusters; the same NLS for each cluster.
- `006_WarmingImpactsAlfalfa_boots_cluster.R`: bootstrap estimation of yield impacts,
  re-estimating the upper threshold and slopes in every draw.
- `007_WarmingImpactsAlfalfa_availability_associations.R`: geographically weighted
  cattle-forage availability & associations, computed once (boot-invariant).
- `008_WarmingImpactsAlfalfa_summary.R`: summary objects for the yield-side
  quantities + associations pass-through (`output/summary/`).
- `009_WarmingImpactsAlfalfa_availability_warming.R`: warming-scenario alfalfa
  availability & cattle shifts, applying the fixed neighbourhood lag to every
  boot's impacts outside the loop (`output/summary/summary_availability.rds`,
  `summary_cattle.rds`).
- `100_WarmingImpactsAlfalfa_exhibits.R`: figures & tables (`output/exhibits/`).
- `101_WarmingImpactsAlfalfa_cattle_exposure.R`: cattle exposure to yield losses, Figure 6.
- `200_WarmingImpactsAlfalfa_study_releases.R`: packaged release archive.

The constrained NLS estimator, `estimate_piecewise_degree_days()`, is in the
rAgroClimate package. Scripts `004`, `005`, `006` and `100` load it
from a local copy: beside the project folder on Beocat, in the GitHub packages folder on the PC.

## Reproducing

Scripts run in number order. The heavy steps run on an HPC/SLURM cluster. After `001`,
`bash scripts/run_beocat.sh` submits them all, each waiting for what it needs:

| Job file | Runs | Waits for |
|---|---|---|
| `job002_weather.sbatch` | `002` | `001` |
| `job003_climate.sbatch` | `003` | `001` |
| `job004_knots.sbatch` | `004`, `005` | weather |
| `job006_estimation.sbatch` | `006` | climate, knots |

`002` and `003` make one file per year and state, then combine them. If any county is missing, the
combine step stops and the later jobs are cancelled; run `run_beocat.sh` again to make only the
missing files. `007` onward runs on a PC
through `run_article.R`.

Scripts `001`, `002`, and `003` build the processed panels / climate scenarios
from **external raw source archives** (NASS Quick Stats, PRISM, gSSURGO) and are not required
when the processed `data/` is present.

## Manuscript (article layer)

Every number quoted inline is computed once from the analysis outputs and read into
the prose from a single JSON file, so nothing is hard-coded:

- `scripts/300_article_helpers.R`: paths, constants, formatting helpers.
- `scripts/301_article_objects.R`: builds `narrative/article_objects.json`.
- `scripts/302_render_article.R`: knits the master to `.docx` + `.html`.
- `scripts/run_article.R`: runs 300 → 301 → 302; toggles at the top re-run `004`–`009`,
  `100` and `101` first.

Prose is split into `narrative/sections/*.Rmd` (`00_abstract`, `00a_acknowledgment`,
`01_introduction`, `02_data`, `03_methods`, `04_results`, `05_discussion_conclusions`,
`98_tables_and_figures`), stitched by
`narrative/article_warming_effects_alfalfa.Rmd`, with citations in
`narrative/references.bib`. Build with:

```r
source("scripts/run_article.R")
```

## Open issues

- Kemper et al. (2012): the 70 percent pastureland and $100 per cow figures are not verified against
  the report.
- The 10°C lower threshold has no citation.
- IPCC (1994): page support for the 19th-century baseline sentence in Section 4.2 is not located.
- Hay-cover classes "36 and 37" in Section 2 are not checked against commodity code 332, which `002` uses.
- `007` takes logs as log(x + 1e-9), so counties with zero production or cattle enter as extreme
  values; the paper does not say so.
- "Less than 0.1 percent of baseline alfalfa acreage" in Section 3.1 is typed by hand.
- The upper thresholds of the Southern and Desert clusters are imprecise.
- Reference metadata is only partly verified.
- The GitHub repository is public and shows the title and authors; double-blind review needs it private.

## Acknowledgments

We gratefully acknowledge USDA NASS, the PRISM Climate Group, Professor Wolfram
Schlenker, NRCS, and the Beocat HPC cluster at Kansas State University. The views
expressed are solely those of the authors and do not reflect the official
positions or policies of their affiliated institutions.
