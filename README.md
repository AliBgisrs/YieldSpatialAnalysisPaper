# Paper 1 — Unified Analysis Application

One script replaces the four you were running separately, and adds the three
results that were missing from the manuscript.

```
paper1_unified_app.R      <- the whole pipeline
00_check_setup.R          <- run this first if packages report missing
run_unified_app.bat       <- optional launcher (RStudio is more reliable)
```

## What it replaces

| Old script | Now |
|---|---|
| `paper1_spats_*.R` | **Module A** — Model 1, SpATS spatial-only, per site-year |
| *(never existed)* | **Module B** — Model 2, SpATS + four-direction IGE, per site-year |
| `paper1_efficiency.R` | **Module C** — blocking efficiency, per trial |
| `paper1_blup_plots.R` | **Module D** — BLUP visualisations |
| `paper1_spde_pooled_GUI.R` | **Module E** — SPDE, **off by default** (different paper) |

## What is new — the three gaps

**1. Residual Moran's I, everywhere.** Computed for Model 1, Model 2, and for
*both* models in the efficiency test, with row-standardised inverse-distance
weights and a 999-permutation empirical p-value. Having it for the efficiency
baseline *and* the spatial fit is the point: a drop in residual variance can now
be checked against an actual removal of spatial structure rather than assumed to
represent one. Set `MORAN_WEIGHTS <- "rook"` for lattice adjacency instead.

**2. Four directions, estimated separately.** `add_neighbours()` builds N, S, E
and W neighbour-genotype factors from the (Rng, Pas) lattice — North = row − 1,
South = row + 1, East = col + 1, West = col − 1, exactly as section 2.3.2
specifies — with a single `BORDER` pseudo-level for lattice edges. The model
fits five independent genetic terms, so `Table4_ige_four_direction.csv` carries
`pct_IGE_N`, `pct_IGE_S`, `pct_IGE_E`, `pct_IGE_W` **and** the pooled N–S / E–W
columns, so nothing already written is lost.

**3. Top-20% selection overlap.** `selection_overlap()` computes the
Czekanowski coincidence index of Equation (5) between Model 1 and Model 2 BLUPs,
restricted to genotypes present in both, plus Spearman rank correlation and a
named list of genotypes that enter or leave the selected set
(`TableB_selection_movers.csv`). That movers list is the breeder-facing
sentence the discussion needs: not just *how much* selection changed, but
*which lines* moved.

## Running it

**Open `paper1_unified_app.R` in RStudio and press Source.** A file picker asks
for the `.xlsx`, a folder picker asks where to write. For a headless run set
`USE_GUI <- FALSE` and fill in `DATA_PATH` and `OUT_ROOT`.

Only five packages are required:

```r
install.packages(c("SpATS","lme4","data.table","readxl","ggplot2"))
```

### If it says packages are missing

Run **`00_check_setup.R`** first. It uses nothing but base R, so it always
runs, and it prints the R version, the R home, and every library path with the
package count in each.

If it reports *everything* missing — including `data.table` and `ggplot2`,
which you obviously have — the problem is not packages. It is that the script
is running under a **different R installation** from the one holding your
library. That is what a `.bat` launcher does when it finds an older R on the
PATH. The fix is to run from RStudio, not to install anything.

`00_check_setup.R` distinguishes the two cases and tells you which one you are
in. The app now does the same check and refuses to offer an install when the R
installation itself is wrong, because installing into the wrong library only
deepens the mess.

## The model ladder — comparing against the raw data

Every trial and every site-year is now analysed at four nested rungs on the
same plots, so each layer of error control can be priced separately:

| Rung | Model | What it represents |
|---|---|---|
| 1 | `y ~ 1 + (1\|geno)` | **Raw** — the field layout ignored entirely |
| 2 | `y ~ rep + (1\|geno)` | replicates only (RCBD) |
| 3 | `y ~ rep + (1\|rep:iblk) + (1\|geno)` | the planted alpha-lattice |
| 4 | rung 3 + `PSANOVA(col, row)` | + the 2-D P-spline |

Each rung reports genotype variance, residual variance, genotype-mean PEV,
Cullis H², RMSE, MAE, R² and residual Moran's I, plus everything expressed
against rung 1.

That yields a clean multiplicative decomposition of the total efficiency gain:

```
RE_total  =  RE_blocking  x  RE_spatial
           (raw -> design)  (design -> spline)
```

`RE_blocking` is what the planted design bought you relative to no design at
all — the classical Patterson–Williams question. `RE_spatial` is Equation (10),
what the spline adds *on top of* the design. Section 2.5.2 already warns these
two must not be confused; now you can report both and show they multiply out.
Heritability decomposes the same way into `dH2_blocking` and `dH2_spatial`.

**One caution about RMSE.** The rungs are nested, so RMSE falls and R² rises
automatically as terms are added — each extra term can only improve the
plot-level fit. RMSE therefore measures *how much plot variation each layer
absorbs*, not which model is better, and it cannot go the "wrong" way. Any
claim about precision must rest on H² and PEV, which are on the genotype-mean
scale and genuinely can move in either direction. Trial 2116 is the existing
example: residual variance fell while H² and PEV got worse.

Residual Moran's I is the useful companion here, because unlike RMSE it *can*
move the wrong way: if it stays high after the spline, the fit improved without
the spatial structure actually being removed.

## Output layout

```
<output>/
  A_model1_spats/        blups_*.csv, varcomp_*.csv, scatter_*.png,
                         trend_*.png, spats_diag_*.png,
                         ladder_*.csv, ladder_*.png       <- raw -> SpATS
                         TableA_model1_metrics.csv        <- + Moran's I,
                                                             + H2_raw/H2_design,
                                                             + RMSE_raw/RMSE_design,
                                                             + RE_blocking/spatial/total
                         TableA_model_ladder.csv
  B_model2_ige/          blups_model2_*.csv, varpart4_*.png,
                         TableB_ige_four_direction.csv    <- N/S/E/W separate
                         TableB_selection_overlap.csv     <- the missing metric
                         TableB_selection_movers.csv      <- which lines moved
                         selection_overlap.png
  C_efficiency/          TableC_summary_efficiency.csv    <- + Moran's I both models
                         TableC_skipped_trials.csv
                         TableC_model_ladder.csv          <- 4 rungs xtrial
                         TableC_efficiency_decomposition.csv
                         efficiency_by_year/, variance_allocation/,
                         spatial_surface/, model_ladder/
  D_blup_plots/          01_blup_histograms.png, 02_blup_density_overlay.png,
                         03_top20_genotypes_per_site_year.csv
  MANUSCRIPT_TABLES/     Table3_model1_fit.csv
                         Table3b_ladder_by_site_year.csv
                         Table4_ige_four_direction.csv
                         Table5_blocking_efficiency.csv
                         Table6_selection_overlap.csv
                         Table7_efficiency_decomposition.csv
  RUN_MANIFEST.csv       settings, versions, counts — paste into Methods
```

`MANUSCRIPT_TABLES/` is named to match the table numbers in the current draft,
so Tables 3–5 drop straight in and Table 6 fills section 3.4.

## Two decisions you need to confirm

**IGE engine.** `IGE_ENGINE <- "lme4"` by default. Because section 2.3.2
deliberately uses identity covariance for all five genetic terms (no genomic
relationship matrix), lme4 and sommer specify the *same* model — but lme4 keeps
PEV and H² on the same basis as the efficiency module and does not break across
sommer versions. **Section 2.3.2 and section 2.7 currently name sommer.** Either
set `IGE_ENGINE <- "sommer"` or change those two sentences. Do not leave them
disagreeing.

**Two-step construction.** Step 1 forms the spatially adjusted phenotype as

```
y* = grand mean + ĝ(plot) + e(plot)
```

which removes the fitted spatial surface *and* the replicate and
incomplete-block effects while keeping the direct genotype signal and plot
noise. This is the standard two-stage construction and it depends only on
fitted values, residuals and genotype coefficients — not on SpATS internals
that shift between versions. The manuscript currently describes step 1 as
subtracting the fitted smooth from observed yield; that wording should be
updated to match, and step 2 no longer needs `REP` and `IBLK` terms because
they are already removed.

## Notes

- Unreplicated trials are skipped by Module C on *observed* replication
  (no genotype with more than one plot), which correctly catches trial 2506
  — two replicate labels, but every genotype in a single plot.
- Trials 2218 and 2412 previously failed with a rank-deficient fixed-effect
  matrix. They will still be reported in `TableC_skipped_trials.csv` with the
  reason; the count of fitted trials belongs in section 3.5.
- Moran's I subsamples above `MORAN_MAXN` (default 4000 plots) to keep the
  permutation test tractable; the number actually used is reported as
  `moran_n` so it can be stated in the Methods.
- Module E is off. If you turn it on, do not report it beside Models 1 and 2
  unless the Methods section is extended to define the SPDE model.

---

# Module R — reviewer-response analyses (added after peer review)

`RUN_MODULE_R <- TRUE` (default). Writes to `R_reviewer_response/`.
Each routine answers one numbered reviewer comment.

| Comment | Level | What the code now does | Output |
|---|---|---|---|
| **R4-C03** | CRITICAL | Likelihood-ratio test for each of the 4 directional variance components against the **50:50 chi-squared mixture null of Stram & Lee (1994)** — the boundary-correct reference distribution the paper cited but never used. Reports LRT statistic, boundary p, naive p, and a boundary flag. Adds profile-likelihood 95% intervals. | `R4C03_boundary_LRT.csv`, `R4C03_profileCI_<sy>.csv` |
| **R4-C02** | CRITICAL | Simulates data on the **real lattice** with known genotype and IGE variances (target IGE = 0, 2, 5, 10%), pushes them through the **identical two-step pipeline**, and compares recovered IGE share against truth. Also refits one joint **single-stage** model (fixed tensor B-spline + 5 random genetic terms) for direct comparison. | `R4C02_twostep_bias_simulation.csv`, `R4C02_joint_onestage_comparison.csv` |
| **R4-J02** | MAJOR | Nonparametric bootstrap **over genotypes** (preserves neighbour structure) for IGE variance shares, and for trial-level RE, ΔH² and residual reduction. Percentile 95% intervals. | `R4J02_bootstrap_IGE_shares.csv`, `R4J02_bootstrap_efficiency.csv` |
| **R3-N01** | MINOR | Refits each site-year at segment fractions 1/5, 1/4, 1/3, 1/2 and reports H², RMSE, Moran's I **and the resulting IGE share**, since the reviewer's concern is the leverage of smoothness on the competition result. | `R3N01_nseg_sensitivity.csv` |
| **R3-J03** | MAJOR | Refits Model 2 **with replicate and block terms retained** so the design-effect variances that adequacy criterion (ii) promised can actually be reported. Also settles the Equation (2) ambiguity in R3-C01: if y* truly removed them, they return at ≈ 0. | `R3J03_model2_design_variances.csv` |
| **R5-S01** | SUGGESTION | Top-20% selection-set overlap between the **unadjusted (rung 1)** and **spatially corrected** BLUPs — the comparison the paper admitted omitting. | `R5S01_overlap_raw_vs_spatial.csv` |
| **R3-J02** | MAJOR | Names every trial behind each market-class median. | `R3J02_marketclass_membership.csv` |
| **R4-J01** | MAJOR | Reports the trial-level median and the plot-weighted pooled aggregation **side by side**, so the apparent sign disagreement can be explained rather than hidden. | `R4J01_aggregation_comparison.csv` |
| **R6-J01** | MAJOR | Adds a zoomed IGE-only panel with boundary estimates marked distinctly. | `B_model2_ige/varpart4_IGE_zoom.png` |
| **R6-N01** | MINOR | Rung 2 renamed "2 Replicate" everywhere (was "RCBD" on the axis, "replicate" in the text). | ladder figures/tables |

## Comments that are text fixes, not code

**R3-C01** (Equation 2 lists rep/block that step 1 already removed), **R3-C02**
(sommer vs lme4), **R3-C03** (R 4.6.0 vs 4.5.2), **R7-N02** / **R8-J02**
(placeholders, data deposit), **R8-J01** (funding, CoI, CRediT), **R2-J01**
(2023–2026 literature update), **R2-J02** (Piepho on heritability), **R2-J03**
(re-verify every citation), **R3-J01** (trial-numbering convention). The run
manifest now records the **actual** R version, platform, SpATS and lme4
versions, and the IGE engine actually used, so R3-C02 and R3-C03 can be
settled from the output rather than from memory.

## Runtime

Module R is by far the slowest part: roughly 40–90 min at defaults
(`REV_NBOOT = 400`, `REV_NSIM = 200`). For a fast structural check first, set
`REV_NBOOT <- 50` and `REV_NSIM <- 20` — same columns, wider intervals.
