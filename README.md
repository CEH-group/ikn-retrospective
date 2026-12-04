# Structured INLA pipeline: Malaria & dengue retrospective study in East Kalimantan

> 🇮🇩 [Bahasa version](README.id.md)

A Quarto **book** with 11 chapters (one per step), one shared set of R functions,
and RDS outputs between steps. A single source produces two books — malaria and
dengue — via Quarto profiles.


```
inla_pipeline/
├── _quarto.yml                   ← book configuration (chapter order, format, parts)
├── _quarto-malaria.yml           ← profile: title + output folder, malaria book (Indonesian)
├── _quarto-dengue.yml            ← profile: title + output folder, dengue book (Indonesian)
├── _quarto-en-malaria.yml        ← profile: English malaria book
├── _quarto-en-dengue.yml         ← profile: English dengue book
├── _environment-malaria          ← PIPELINE_DISEASE=malaria
├── _environment-dengue           ← PIPELINE_DISEASE=dengue
├── _environment-en-malaria       ← PIPELINE_DISEASE=malaria (English profile)
├── _environment-en-dengue        ← PIPELINE_DISEASE=dengue (English profile)
├── _lang-switcher.html           ← JS id/en page-preserving switcher (injected after body)
├── index.qmd                     Introduction (flow, how to render, principles)
├── 01_eksplorasi_outcome.qmd     Step 1   ┐ Part I — Data & hypotheses
├── 01b_visualisasi_kovariat.qmd  Step 1b  ┘
├── 02_likelihood.qmd             Step 2   ┐
├── 03_temporal_re.qmd            Step 3   │ Part II — Likelihood & random effects
├── 04_spatial_re.qmd             Step 4   │
├── 05_spatiotemporal_re.qmd      Step 5   ┘
├── 06_kovariat_univariat.qmd     Step 6   ┐
├── 07_kovariat_lag.qmd           Step 7   │ Part III — Covariate selection
├── 08_multivariat.qmd            Step 8   ┘
├── 09_kovariat_plus_re.qmd       Step 9   ┐ Part IV — Final model & IKN
├── 10_efek_ikn.qmd               Step 10  ┘
├── A1_rekomendasi.qmd            Appendix A — recommendations & verification checklist
├── A2_referensi_fungsi.qmd       Appendix B — function catalogue (auto-generated from R/)
├── en/                           ← English translations of every qmd above (same filenames)
├── styles.css
├── R/
│   ├── 00_config.R               ← THE ONLY place to set columns, paths, candidates, thresholds
│   ├── fn_data.R                 ← validation, lag/MA, master frame, graph, get_disease()
│   ├── fn_explore.R              ← association decomposition, lag profile, descriptive DiD (Step 1b)
│   ├── fn_inla.R                 ← random-effect library, fit + cache, metrics, selection, backward elimination
│   ├── fn_plots.R                ← ΔIC plot, time series, random effects, forest, PIT, obs-vs-fit
│   └── load_all.R
├── run_all.R                     ← build both books
├── data/                         ← CSV, GeoPackage/shapefile, hipotesis_<disease>.csv
├── outputs/<disease>/            ← stepXX_*.rds, tables/*.csv, cache/
└── _book/<disease>/index.html    ← rendered book
```

## How to run

1. Copy the data into `data/` and **check `R/00_config.R`**: `cfg$paths`, `cfg$cols`,
   `cfg$disease`, `cfg$covariates`, `cfg$lag_vars`, `cfg$boundary_key`.
2. Build the book from the project folder:
   ```bash
   quarto render                         # Indonesian malaria → _book/malaria/index.html
   quarto render --profile dengue        # Indonesian dengue  → _book/dengue/index.html
   quarto render --profile en-malaria    # English malaria    → _book/en-malaria/index.html
   quarto render --profile en-dengue     # English dengue     → _book/en-dengue/index.html
   # or all of them:
   Rscript run_all.R
   ```
   Chapters are rendered sequentially per `project: render` in `_quarto.yml`.
3. A single chapter (after the previous chapter has been run):
   ```bash
   quarto render 06_kovariat_univariat.qmd -P disease:dengue
   ```
   The `-P disease:` parameter overrides the profile; without it, the chapter
   uses the active profile (default is malaria). The logic lives in `get_disease()`.
4. **A priori hypotheses (Step 1b):** copy
   `outputs/<disease>/tables/step01b_hypothesis_template.csv` to
   `data/hipotesis_<disease>.csv`, fill in `expected_direction` (+ / − / 0),
   `expected_lag`, `rationale`, `reference`, then re-render. Best filled in
   from the literature **before** reading the Step 1b results.
5. Change any automatic choice at any time via `cfg$override` and re-render —
   models already fit are reused from the cache.

> Do not enable `freeze` in `_quarto.yml`: freeze does not distinguish profiles,
> so the dengue book would reuse frozen malaria results.

## Dependency flow

```
L1 ── L1b ─┬─ L2 ─┬─ L3 ─┐
           │      ├─ L4 ─┴─ L5 ──────────────┐
           │      ├─ L6 ─┐                   ├─ L9 ── L10
           │      └─ L7 ─┴─ L8 ──────────────┘
           └········ hypotheses → L6, L7, L10
```

| Step | Reads | Saves (main) |
|---|---|---|
| 1 | CSV, shapefile | `step01_data.rds`: master frame, candidates, graph |
| 1b | L1 (+ `data/hipotesis_<disease>.csv` if present) | `step01b_hypotheses.rds`: association, lag profile, descriptive DiD, hypothesis table |
| 2 | L1 | `best_family` |
| 3 | L1, L2 | `best_random` temporal |
| 4 | L1, L2 | `best_random` spatial |
| 5 | L1–L4 | `final_random` |
| 6 | L1, L2 (+ L1b for direction comparison) | `selected` non-lag covariates |
| 7 | L1, L2 | `lag_terms`, `term_of` |
| 8 | L1, L2, L6, L7 | `selected_terms` |
| 9 | L1, L2, L5, L7, L8 | final model + `step09_final_inla_fit.rds` |
| 10 | L1, L7, L9 | IKN effect table, *event study* |

## Step 1b — covariate visualization as a basis for hypotheses

Descriptive, no modeling. For each covariate:

- **Annual trend** per district, IKN districts highlighted, 2022– period shaded.
- **Scatter vs log incidence** with LOESS (hints at non-linear shape).
- **Correlation decomposition**: raw, between-district, within-district, and
  anomaly (de-seasonalized). This anticipates which covariates will be absorbed
  by the random effects.
- **Lag profile 0–6** and seasonal phase for climate variables.
- **Descriptive DiD** pre/post 2022, IKN vs non-IKN → candidate mediators.
- **Hypothesis table**: observed direction, peak lag, DiD, and (if filled in)
  the direction expected from the literature along with its agreement.

## Design decisions you should know

1. **Single master frame (Step 1).** Every step uses the same rows
   (outcome + all candidate covariates + all complete lags) so that DIC/WAIC are
   comparable across steps. Consequence: without pre-2015 climate data,
   Jan–Jun 2015 is discarded because of the 6-month lag.
2. **Automatic selection rule** = the model with the smallest p_WAIC among those
   within ΔWAIC ≤ 2 of the minimum. The threshold of 2 is a convention, not a
   statistical test. All tables are saved so that you can pick manually
   (`cfg$override`).
3. **Screening vs final.** Steps 2–8 use `int.strategy = "eb"` (fast); Steps
   9–10 use the INLA default. WAIC across the two groups is not compared.
4. **Priors.** PC prior P(σ > 1) = 0.01 for every precision; BYM2 φ: P(φ < 0.5) = 2/3.
   These are common choices, not the only valid ones.
5. **Standardized covariates** (`z_<var>`) → RR is reported per 1 SD increase.
   Mean/SD are stored in `step01_data.rds$scaling` for *back-transform*.

## Not yet verified (please check in your environment)

I could not run R-INLA in my working environment (the INLA server was not
reachable). The pipeline was tested end-to-end for both diseases with
**synthetic data and a mock INLA replacement**, which validated the data flow,
formulae, cache, tables, and selection — **not** actual INLA behavior. Things
to check on the first real run:

- Column names in the latest dataset version (automatic validation will stop
  the process or issue a warning).
- Availability of the `gpoisson` likelihood and the definition of
  *zero-inflated* types 0/1/2: `INLA::inla.doc("zeroinflated")`,
  `INLA::inla.models()$likelihood`.
- The `besagproper2` model (treated here as Leroux-type):
  `INLA::inla.doc("besagproper2")`.
- Hyperparameter names `prec.unstruct`/`prec.spatial` for `bym` and
  `prec`/`phi` for `bym2`.
- `control.group = list(model = "besag", graph = ...)` for type-III interactions.
- Elements of the `inla()` result object that are extracted (`$dic$dic`,
  `$waic$waic`, `$cpo$cpo`, `$cpo$pit`, `$cpo$failure`, `$mode$mode.status`,
  `$cpu.used`).
- `dlnm::crossbasis()` with the lag matrix input (only if
  `cfg$lag_dlnm$run = TRUE`).

---

## Step 12 — Recommendations: what might have been missed

### High priority (affects validity of conclusions)

1. **IKN covariates confounded with random effects.** `is_ikn` varies only in
   space and `period` only in time, so both are absorbed by the spatial/temporal
   random effects (*spatial confounding*). The main interpretation should rest
   on `ikn_post_interact` and the *event study* (already in Step 10). Consider
   *restricted spatial regression* if you want to interpret `is_ikn` itself.
2. **Environmental covariates as mediators.** Deforestation, urbanization, NTL
   are plausibly on the IKN → disease pathway. Report both the total IKN effect
   (without environmental covariates) and the direct effect (with covariates) —
   Step 10 provides both.
3. **Post-selection inference.** Choosing a model with WAIC and then reporting
   the CrI on the same data makes the uncertainty look smaller. Options: cross
   validation *leave-one-year-out* or *rolling origin* (12-month-ahead
   prediction), and/or LGOCV (`INLA::inla.group.cv`, available in more recent
   INLA versions — check your version).
4. **COVID-19 period (2020–2021).** Malaria/dengue surveillance was likely
   disrupted (reporting, access to services). `cfg$covid_indicator <- TRUE` adds
   a 2020–2021 dummy in Steps 9–10; another option is a sensitivity analysis
   without 2020–2021.
5. **Pre-2015 data for the lag.** Extract CHIRPS, temperature, ONI, DMI for
   July–December 2014 so that the first 6 months are not discarded.
6. **Dynamic yearly population.** Step 1 checks whether population is constant;
   the supervisor requested annual data from the health office.

### Medium priority

7. **Likelihood re-checked after random effects enter** — already in Step 9,
   because overdispersion in the intercept-only model is largely unmodeled
   space-time heterogeneity.
8. **Prior sensitivity.** Rerun the final model with alternative PC priors
   (e.g. U = 0.5 and U = 2) and a different BYM2 φ prior; with 10 districts,
   φ is prior-sensitive.
9. **Identifiability constraints on space-time interactions.** If a type II–IV
   interaction is selected in Step 5, implement the Goicoa et al. (2018)
   constraints before interpreting the main effects.
10. **Non-linear effects.** Step 6 tests `rw2(inla.group(x))`; if a covariate
    has a strongly negative ΔWAIC(non-linear − linear), carry that non-linear
    form into Steps 8–9 (or use DLNM for a lagged variable).
11. **Covariate aggregation metric** (mean/median/min/max to the district
    level) requested by the supervisor: add as separate covariate rows in
    `cfg$covariates` with the same `group`; Step 6 and collinearity pruning
    will pick one.
12. **Data quality**: verify Paser 2023 (monthly total ≠ annual total); run a
    sensitivity analysis without that observation.
13. **Predictive evaluation per district**: the residual table in Step 9 is
    indicative only; for the manuscript, add PIT/CRPS per district or per year.

### Optional

14. Joint modeling of malaria–dengue (*shared component* model or dual
    likelihood with shared random effects) to test transition hypotheses
    directly, rather than from two separate models.
15. Reproducibility report: `sessionInfo()`, INLA version, and seeds (INLA is
    deterministic for the fit, but `inla.posterior.sample` requires a seed).
