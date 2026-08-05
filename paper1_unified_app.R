# =============================================================================
# PAPER 1 — UNIFIED ANALYSIS APPLICATION
# Dry bean yield trials: spatial correction, four-direction indirect genetic
# effects, blocking efficiency, and selection-set consequence.
# =============================================================================
# Replaces and consolidates:
#   paper1_spats_*.R        -> Module A  (Model 1: SpATS spatial-only)
#   (previously missing)    -> Module B  (Model 2: SpATS + 4-direction IGE)
#   paper1_efficiency.R     -> Module C  (blocking efficiency, with/without spline)
#   paper1_blup_plots.R     -> Module D  (BLUP visualisations)
#   paper1_spde_pooled_GUI.R-> Module E  (optional SPDE, different paper — OFF)
#
# NEW in this version (the three gaps in the results):
#   1. Residual Moran's I with a permutation test, for every fitted model
#      (Model 1, Model 2, and both efficiency baselines).       -> Modules A/B/C
#   2. Four-direction IGE (N, S, E, W estimated separately) instead of the
#      pooled N-S / E-W pair.                                   -> Module B
#   3. Top-20% selection-set overlap between Model 1 and Model 2 BLUPs,
#      plus rank correlation and a movers list.                 -> Module B
#
# HOW TO RUN
#   Open in RStudio and press "Source". A file picker asks for the .xlsx and a
#   folder picker asks where to write results. To run without dialogues, set
#   USE_GUI <- FALSE below and fill in DATA_PATH / OUT_ROOT.
#
# ONE-TIME INSTALL
#   install.packages(c("SpATS","lme4","data.table","readxl","ggplot2"))
#   # If ALL of these report missing, you are running the WRONG R.
#   # Open this file in RStudio and press Source. See 00_check_setup.R.
#   # optional, only if IGE_ENGINE = "sommer":  install.packages("sommer")
#   # optional, only if RUN_MODULE_E = TRUE:
#   #   install.packages("INLA",
#   #     repos = c(getOption("repos"),
#   #               INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
# =============================================================================


# =============================================================================
# 1. CONFIGURATION
# =============================================================================

USE_GUI    <- TRUE                 # FALSE = use the two paths below, no dialogues
DATA_PATH  <- ""                   # e.g. "C:/work/newpaperXY_updated.xlsx"
OUT_ROOT   <- ""                   # e.g. "C:/work/paper1_outputs"

RUN_MODULE_A <- TRUE               # Model 1: SpATS spatial-only, per site-year
RUN_MODULE_B <- TRUE               # Model 2: SpATS + 4-direction IGE, per site-year
RUN_MODULE_C <- TRUE               # Blocking efficiency, per trial
RUN_MODULE_D <- TRUE               # BLUP visualisations
RUN_MODULE_E <- FALSE              # SPDE (Paper 1 Method 2) — needs INLA
RUN_MODULE_R <- TRUE               # Reviewer-response analyses (see MODULE R)

# --- IGE engine --------------------------------------------------------------
# "lme4"   : default. All five genetic terms are iid with identity covariance,
#            so this is statistically equivalent to the sommer specification and
#            keeps PEV/H2 on the same basis as the efficiency module.
# "sommer" : matches the engine named in the manuscript. Requires sommer and is
#            more sensitive to package version.
# NOTE: whichever you choose, make sure sections 2.3.2 and 2.7 of the
#       manuscript name the same engine.
IGE_ENGINE <- "lme4"

# --- Selection-set overlap ---------------------------------------------------
SEL_TOP_FRAC <- 0.20               # top 20%, per objective (iii) / Equation (5)

# --- Moran's I ---------------------------------------------------------------
MORAN_WEIGHTS <- "invdist"         # "invdist" (inverse distance) or "rook"
MORAN_CUTOFF  <- NA                # numeric distance cutoff for invdist; NA = none
MORAN_NPERM   <- 999               # permutations for the empirical p-value
MORAN_MAXN    <- 4000              # above this many plots, subsample for the test

# --- Column names (edit only if your file differs) ---------------------------
DEF <- list(resp  = "field yield", geno = "genotype", rep = "REP",
            iblk  = "IBLK",        row  = "Rng",      col = "Pas",
            trial = "TrialName",   year = "Year",     loc = "Location",
            tn    = "TN",          x    = "xx",       y   = "yy")

VC_COLS <- c(Genotype = "#2C5F2D", Block = "#5AA9E6",
             Spatial  = "#F4A259", Residual = "#B0B0B0")
IGE_COLS <- c(Genotype = "#2C5F2D", `IGE-N` = "#1F78B4", `IGE-S` = "#A6CEE3",
              `IGE-E`  = "#FF7F00", `IGE-W` = "#FDBF6F", Residual = "#B0B0B0")

SEED <- 42
set.seed(SEED)


# =============================================================================
# 2. PACKAGES
# =============================================================================

# Only five packages are genuinely required. viridis and patchwork are NOT
# used anywhere (scale_*_viridis_* is native to ggplot2 >= 3.0 and no
# patchwork layout is built); scales is replaced by pct_lab() below.
.need <- c("SpATS", "lme4", "data.table", "readxl", "ggplot2")
if (identical(IGE_ENGINE, "sommer")) .need <- c(.need, "sommer")
if (isTRUE(RUN_MODULE_E))            .need <- c(.need, "INLA")

.have <- vapply(.need, requireNamespace, logical(1), quietly = TRUE)
.miss <- .need[!.have]

if (length(.miss)) {
  # If EVERY required package looks missing, the likely cause is not that
  # nothing is installed - it is that this script is running under a different
  # R installation from the one holding your library. That is the classic
  # symptom of launching from a .bat file instead of RStudio.
  wrong_r <- length(.miss) == length(.need)
  diag <- paste0(
    "R in use : ", R.version.string, "\n",
    "R home   : ", R.home(), "\n",
    "Libraries searched:\n  ", paste(.libPaths(), collapse = "\n  "), "\n")

  msg <- if (wrong_r) paste0(
    "WRONG R INSTALLATION (almost certainly).\n\n",
    "Every required package reports as missing, including ones you already\n",
    "use daily. This R cannot see your library.\n\n", diag, "\n",
    "FIX: open paper1_unified_app.R in RStudio and press Source.\n",
    "Do not use the .bat launcher unless RStudio reports the same R home.\n\n",
    "To confirm, run in the RStudio console:\n",
    "  R.version.string ; .libPaths() ; requireNamespace('SpATS')\n\n",
    "Or run 00_check_setup.R, which prints a full diagnosis.\n")
  else paste0(
    "Missing R packages: ", paste(.miss, collapse = ", "), "\n\n",
    "Run once in RStudio:\n  install.packages(c(",
    paste0("'", setdiff(.miss, "INLA"), "'", collapse = ", "), "))\n\n",
    if ("INLA" %in% .miss)
      paste0("INLA is not on CRAN:\n  install.packages('INLA', repos = ",
             "c(getOption('repos'), INLA = ",
             "'https://inla.r-inla-download.org/R/stable'), dep = TRUE)\n\n")
    else "", diag)

  cat("\n", msg, "\n", sep = "")

  # Offer to install only for a genuine shortfall in an interactive session.
  # Never offer when the R installation itself is the problem - installing
  # into the wrong library would make the mess worse.
  fixed <- FALSE
  if (!wrong_r && interactive() && length(setdiff(.miss, "INLA"))) {
    ans <- readline(paste0("Install ",
             paste(setdiff(.miss, "INLA"), collapse = ", "), " now? [y/N]: "))
    if (tolower(substr(ans, 1, 1)) == "y") {
      utils::install.packages(setdiff(.miss, "INLA"))
      fixed <- all(vapply(setdiff(.need, "INLA"), requireNamespace,
                          logical(1), quietly = TRUE))
    }
  }
  if (!fixed) {
    if (requireNamespace("tcltk", quietly = TRUE))
      try(tcltk::tkmessageBox(
        title = if (wrong_r) "Wrong R installation" else "Setup needed",
        message = msg, icon = "error"), silent = TRUE)
    stop(msg)
  }
}

suppressPackageStartupMessages({
  library(SpATS); library(lme4); library(data.table); library(readxl)
  library(ggplot2)
})

# replaces scales::percent
pct_lab <- function(v) paste0(formatC(100 * v, format = "f", digits = 0), "%")

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || all(is.na(a))) b else a

say <- function(...) cat(..., "\n", sep = "")
hr  <- function(ch = "-") say(strrep(ch, 78))


# =============================================================================
# 3. UTILITIES
# =============================================================================

# ---- 3.1 Moran's I with a permutation test ----------------------------------
# Row-standardised weights. With row standardisation sum(W) = n, so the leading
# n/sum(W) factor is 1; it is retained for transparency. Returns the observed
# statistic, its expectation under no autocorrelation, an empirical two-sided
# p-value, and the number of plots actually used.
morans_I <- function(resid, x, y, weights = MORAN_WEIGHTS,
                     cutoff = MORAN_CUTOFF, nperm = MORAN_NPERM,
                     maxn = MORAN_MAXN, seed = SEED) {
  ok <- is.finite(resid) & is.finite(x) & is.finite(y)
  resid <- resid[ok]; x <- x[ok]; y <- y[ok]
  n <- length(resid)
  if (n < 10) return(list(I = NA_real_, EI = NA_real_, p = NA_real_, n = n))

  set.seed(seed)
  if (n > maxn) {
    idx <- sort(sample.int(n, maxn))
    resid <- resid[idx]; x <- x[idx]; y <- y[idx]; n <- maxn
  }

  if (identical(weights, "rook")) {
    # lattice adjacency: neighbours are plots one step away in row or column
    rx <- as.integer(as.factor(round(x, 6)))
    ry <- as.integer(as.factor(round(y, 6)))
    W <- outer(rx, rx, function(a, b) abs(a - b)) +
         outer(ry, ry, function(a, b) abs(a - b))
    W <- ifelse(W == 1, 1, 0)
  } else {
    D <- as.matrix(stats::dist(cbind(x, y)))
    W <- 1 / D                                 # Inf on the diagonal and for any
    W[!is.finite(W)] <- 0                      # coincident plots -> set to 0
    if (is.finite(cutoff)) W[D > cutoff] <- 0  # D never holds NA, so this is safe
  }
  diag(W) <- 0
  rs <- rowSums(W)
  keep <- rs > 0
  if (sum(keep) < 10) return(list(I = NA_real_, EI = NA_real_, p = NA_real_, n = n))
  W <- W[keep, keep, drop = FALSE]
  resid <- resid[keep]
  n <- length(resid)
  W <- W / rowSums(W)                          # row-standardise

  Istat <- function(z) {
    z <- z - mean(z)
    den <- sum(z^2)
    if (den <= 0) return(NA_real_)
    (n / sum(W)) * sum(W * outer(z, z)) / den
  }

  I_obs <- Istat(resid)
  EI    <- -1 / (n - 1)
  p_val <- NA_real_
  if (is.finite(I_obs) && nperm > 0) {
    perm <- vapply(seq_len(nperm), function(i) Istat(sample(resid)), numeric(1))
    perm <- perm[is.finite(perm)]
    if (length(perm) > 0)
      p_val <- (1 + sum(abs(perm - EI) >= abs(I_obs - EI))) / (length(perm) + 1)
  }
  list(I = I_obs, EI = EI, p = p_val, n = n)
}

# ---- 3.2 top-fraction selection-set overlap ---------------------------------
# Czekanowski-style coincidence index between two BLUP rankings, restricted to
# genotypes present in both. Also returns Spearman rank correlation and the
# genotypes that enter or leave the selected set.
selection_overlap <- function(b1, b2, top_frac = SEL_TOP_FRAC) {
  b1 <- as.data.frame(b1); b2 <- as.data.frame(b2)
  b1 <- b1[is.finite(b1$blup), c("geno", "blup")]
  b2 <- b2[is.finite(b2$blup), c("geno", "blup")]
  b1$geno <- as.character(b1$geno); b2$geno <- as.character(b2$geno)
  m  <- merge(b1, b2, by = "geno", suffixes = c("_m1", "_m2"))
  n  <- nrow(m)
  if (n < 5)
    return(list(overlap = NA_real_, k = NA_integer_, n = n,
                spearman = NA_real_, dropped = character(0),
                added = character(0)))
  k  <- max(1L, ceiling(top_frac * n))
  s1 <- m$geno[order(-m$blup_m1)][seq_len(k)]
  s2 <- m$geno[order(-m$blup_m2)][seq_len(k)]
  list(overlap  = length(intersect(s1, s2)) / k,
       k        = k,
       n        = n,
       spearman = suppressWarnings(stats::cor(m$blup_m1, m$blup_m2,
                                              method = "spearman")),
       dropped  = setdiff(s1, s2),      # selected by Model 1, not by Model 2
       added    = setdiff(s2, s1))      # selected by Model 2, not by Model 1
}

# ---- 3.3 Cullis generalised heritability from an lme4 fit -------------------
cullis_h2_lmer <- function(m, term = "geno") {
  vc <- as.data.frame(lme4::VarCorr(m))
  Vg <- vc$vcov[vc$grp == term]
  Vg <- if (length(Vg)) Vg[1] else 0
  pv <- attr(lme4::ranef(m, condVar = TRUE)[[term]], "postVar")
  mp <- mean(pv[1, 1, ], na.rm = TRUE)
  list(Vg = Vg, meanPEV = mp, H2 = if (Vg > 0) 1 - mp / Vg else NA_real_)
}

# ---- 3.4 four-direction neighbour genotypes ---------------------------------
# North = row - 1, South = row + 1, East = col + 1, West = col - 1, matching
# section 2.3.2. Missing neighbours at the lattice edge take a single "BORDER"
# pseudo-level rather than being imputed or deleted.
add_neighbours <- function(D) {
  key <- paste(D$row, D$col, sep = "_")
  lut <- stats::setNames(as.character(D$geno), key)
  grab <- function(r, c) {
    v <- unname(lut[paste(r, c, sep = "_")])
    v[is.na(v)] <- "BORDER"
    v
  }
  D$genoN <- grab(D$row - 1, D$col)
  D$genoS <- grab(D$row + 1, D$col)
  D$genoE <- grab(D$row,     D$col + 1)
  D$genoW <- grab(D$row,     D$col - 1)
  lv <- sort(unique(c(as.character(D$geno), "BORDER")))
  for (nm in c("genoN", "genoS", "genoE", "genoW"))
    D[[nm]] <- factor(D[[nm]], levels = lv)
  D
}

# ---- 3.5 misc ---------------------------------------------------------------
safe_save <- function(p, path, w = 9, h = 6, dpi = 340) {
  try(ggplot2::ggsave(path, p, width = w, height = h, dpi = dpi,
                      limitsize = FALSE), silent = TRUE)
}

fit_stats <- function(obs, fit) {
  ok <- is.finite(obs) & is.finite(fit)
  o <- obs[ok]; f <- fit[ok]
  list(RMSE = sqrt(mean((o - f)^2)),
       MAE  = mean(abs(o - f)),
       R2   = 1 - sum((o - f)^2) / sum((o - mean(o))^2))
}

# =============================================================================
# 4. INPUT / OUTPUT
# =============================================================================

pick_inputs <- function() {
  path <- DATA_PATH
  root <- OUT_ROOT
  if (isTRUE(USE_GUI)) {
    if (!nzchar(path) || !file.exists(path)) {
      cand <- file.path(getwd(), "newpaperXY_updated.xlsx")
      if (file.exists(cand)) {
        path <- cand
        say("Found data file next to the script: ", path)
      } else if (requireNamespace("tcltk", quietly = TRUE)) {
        say("Opening file picker — choose your trial .xlsx ...")
        path <- tcltk::tk_choose.files(
          caption = "Select trial data (.xlsx)",
          filters = matrix(c("Excel", ".xlsx", "Excel", ".xls"),
                           2, 2, byrow = TRUE),
          multi = FALSE)
      }
    }
    if (!nzchar(root)) {
      if (requireNamespace("tcltk", quietly = TRUE)) {
        say("Choose an output folder ...")
        root <- tcltk::tk_choose.dir(
          caption = "Select a folder for the results")
      }
      if (is.null(root) || is.na(root) || !nzchar(root))
        root <- file.path(dirname(path), "paper1_outputs")
    }
  }
  if (is.null(path) || length(path) == 0 || !nzchar(path) || !file.exists(path))
    stop("No data file selected.")
  if (is.null(root) || is.na(root) || !nzchar(root))
    root <- file.path(dirname(path), "paper1_outputs")
  list(path = path, root = root)
}

load_data <- function(path) {
  dt <- as.data.table(readxl::read_excel(path))
  need <- unlist(DEF[c("resp", "geno", "rep", "iblk", "row", "col",
                       "trial", "year")])
  miss <- setdiff(need, names(dt))
  if (length(miss))
    stop("Missing expected columns: ", paste(miss, collapse = ", "),
         "\nEdit the DEF list at the top of the script to match your file.")

  dt[[DEF$resp]] <- suppressWarnings(as.numeric(dt[[DEF$resp]]))
  dt <- dt[is.finite(dt[[DEF$resp]])]

  loc <- if (DEF$loc %in% names(dt)) as.character(dt[[DEF$loc]]) else "SITE"
  yrv <- as.character(dt[[DEF$year]])
  dt[, sy := paste(loc, yrv, sep = "_")]
  dt
}

# Build the per-site-year modelling frame used by Modules A and B.
build_frame <- function(dd) {
  D <- data.frame(
    y    = suppressWarnings(as.numeric(dd[[DEF$resp]])),
    geno = factor(as.character(dd[[DEF$geno]])),
    rep  = factor(as.character(dd[[DEF$rep]])),
    iblk = factor(as.character(dd[[DEF$iblk]])),
    col  = suppressWarnings(as.numeric(dd[[DEF$col]])),
    row  = suppressWarnings(as.numeric(dd[[DEF$row]])),
    stringsAsFactors = FALSE)
  D$xx <- if (DEF$x %in% names(dd)) suppressWarnings(as.numeric(dd[[DEF$x]])) else D$col
  D$yy <- if (DEF$y %in% names(dd)) suppressWarnings(as.numeric(dd[[DEF$y]])) else D$row
  D <- D[stats::complete.cases(D[, c("y", "geno", "col", "row")]), ]
  # local coordinates: rigid translation, preserves all spatial relationships
  D$xx <- D$xx - min(D$xx, na.rm = TRUE)
  D$yy <- D$yy - min(D$yy, na.rm = TRUE)
  D$repblk <- droplevels(interaction(D$rep, D$iblk, sep = "_"))
  droplevels(D)
}

has_blocks <- function(D) {
  k <- suppressWarnings(max(tapply(D$iblk, D$rep,
        function(z) nlevels(droplevels(factor(z)))), na.rm = TRUE))
  is.finite(k) && k > 1
}


# =============================================================================
# 5. MODULE A — Model 1: SpATS spatial-only baseline, per site-year
# =============================================================================

module_A <- function(dt, out) {
  hr("="); say("MODULE A — Model 1: SpATS spatial-only baseline"); hr("=")
  d_A <- file.path(out, "A_model1_spats")
  dir.create(d_A, showWarnings = FALSE, recursive = TRUE)

  sys <- sort(unique(dt$sy))
  metrics <- list(); blups <- list(); fits <- list(); ladders <- list()

  for (s in sys) {
    say("  [", s, "] fitting ...")
    D <- build_frame(dt[sy == s])
    if (nrow(D) < 20 || nlevels(D$geno) < 5) {
      say("     skipped (too few plots or genotypes)"); next
    }
    hb <- has_blocks(D)
    fit <- tryCatch(
      SpATS::SpATS(response = "y", genotype = "geno",
                   genotype.as.random = TRUE,
                   spatial = ~ PSANOVA(col, row),
                   fixed   = ~ rep,
                   random  = if (hb) ~ repblk else NULL,
                   data    = D,
                   control = list(tolerance = 1e-03, monitoring = 0,
                                  maxit = 250)),
      error = function(e) { say("     SpATS failed: ", conditionMessage(e)); NULL })
    if (is.null(fit)) next

    fitted_v <- as.numeric(stats::fitted(fit))
    resid_v  <- D$y - fitted_v
    fs <- fit_stats(D$y, fitted_v)
    H2 <- tryCatch(as.numeric(SpATS::getHeritability(fit)),
                   error = function(e) NA_real_)
    mi <- morans_I(resid_v, D$xx, D$yy)

    # genotype BLUPs
    ge <- fit$coeff[names(fit$coeff) %in% levels(D$geno)]
    bl <- data.table(geno = names(ge), blup = as.numeric(ge))
    bl[, sy := s]
    grand <- mean(D$y, na.rm = TRUE)
    bl[, blup_kgha := blup + grand]
    fwrite(bl, file.path(d_A, paste0("blups_", s, ".csv")))
    blups[[s]] <- bl

    # variance components
    vc <- fit$var.comp
    vdt <- data.table(component = names(vc), Variance = as.numeric(vc))
    vdt <- rbind(vdt, data.table(component = "Residual",
                                 Variance = as.numeric(fit$psi[1])))
    fwrite(vdt, file.path(d_A, paste0("varcomp_", s, ".csv")))

    # ladder at site-year level, so Table 3 can show "before" as well as "after"
    L_s <- tryCatch(fit_ladder(D, hb, sp_fit = fit), error = function(e) NULL)
    if (!is.null(L_s)) {
      fwrite(L_s, file.path(d_A, paste0("ladder_", s, ".csv")))
      ladders[[s]] <- cbind(data.table(sy_name = s), L_s)
      safe_save(plot_ladder(L_s, paste0("Model ladder \u2014 ", s)),
                file.path(d_A, paste0("ladder_", s, ".png")), 8, 6)
    }
    Dc_s <- if (!is.null(L_s)) ladder_decompose(L_s) else NULL

    metrics[[s]] <- data.table(
      sy_name = s, n_plots = nrow(D), n_geno = nlevels(D$geno),
      H2_raw    = if (!is.null(Dc_s)) round(Dc_s$H2_raw, 3)    else NA_real_,
      H2_design = if (!is.null(Dc_s)) round(Dc_s$H2_design, 3) else NA_real_,
      heritability = round(H2, 3),
      dH2_spatial_vs_raw = if (!is.null(Dc_s)) round(Dc_s$dH2_total, 3) else NA_real_,
      RMSE_raw    = if (!is.null(Dc_s)) round(Dc_s$RMSE_raw, 1)    else NA_real_,
      RMSE_design = if (!is.null(Dc_s)) round(Dc_s$RMSE_design, 1) else NA_real_,
      RE_blocking = if (!is.null(Dc_s)) round(Dc_s$RE_blocking, 3) else NA_real_,
      RE_spatial  = if (!is.null(Dc_s)) round(Dc_s$RE_spatial, 3)  else NA_real_,
      RE_total    = if (!is.null(Dc_s)) round(Dc_s$RE_total, 3)    else NA_real_,
      moranI_raw  = if (!is.null(Dc_s)) round(Dc_s$moranI_raw, 4)  else NA_real_,
      RMSE = round(fs$RMSE, 1), MAE = round(fs$MAE, 1), R2 = round(fs$R2, 3),
      blup_min = round(min(bl$blup_kgha), 1),
      blup_max = round(max(bl$blup_kgha), 1),
      blup_sd  = round(stats::sd(bl$blup), 1),
      moran_I  = round(mi$I, 4), moran_EI = round(mi$EI, 5),
      moran_p  = round(mi$p, 4), moran_n = mi$n)
    fits[[s]] <- list(fit = fit, D = D, resid = resid_v, fitted = fitted_v)

    say(sprintf("     H2=%.2f  R2=%.3f  RMSE=%.1f  Moran I=%.4f (p=%.3f)",
                H2, fs$R2, fs$RMSE, mi$I %||% NA_real_, mi$p %||% NA_real_))

    # observed vs fitted
    sc <- data.table(obs = D$y, fit = fitted_v)
    p1 <- ggplot(sc, aes(fit, obs)) +
      geom_point(alpha = 0.45, size = 1.1, colour = "#2C5F2D") +
      geom_abline(slope = 1, intercept = 0, colour = "red", linewidth = 0.5) +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                  colour = "#1F78B4", linewidth = 0.6) +
      labs(title = paste0("Observed vs fitted — ", s),
           subtitle = sprintf("R2 = %.3f   RMSE = %.1f kg/ha", fs$R2, fs$RMSE),
           x = "Fitted yield (kg/ha)", y = "Observed yield (kg/ha)") +
      theme_minimal(base_size = 12)
    safe_save(p1, file.path(d_A, paste0("scatter_", s, ".png")), 7, 7)

    # fitted spatial trend
    tr <- tryCatch({
      pr <- stats::predict(fit, which = c("col", "row"))
      data.table(col = pr$col, row = pr$row, z = pr$predicted.values)
    }, error = function(e) NULL)
    if (!is.null(tr)) {
      p2 <- ggplot(tr, aes(col, row, fill = z)) + geom_raster(interpolate = TRUE) +
        scale_fill_viridis_c(name = "kg/ha") + coord_equal() +
        labs(title = paste0("Fitted spatial trend — ", s),
             x = "Pas (column)", y = "Rng (range)") +
        theme_minimal(base_size = 12)
      safe_save(p2, file.path(d_A, paste0("trend_", s, ".png")), 8, 6)
    }

    png(file.path(d_A, paste0("spats_diag_", s, ".png")),
        width = 1400, height = 1000, res = 130)
    try(plot(fit), silent = TRUE); grDevices::dev.off()
  }

  if (!length(metrics)) { say("  MODULE A produced nothing."); return(NULL) }
  M <- rbindlist(metrics)
  fwrite(M, file.path(d_A, "TableA_model1_metrics.csv"))
  say("  -> ", file.path(d_A, "TableA_model1_metrics.csv"))
  LA <- if (length(ladders)) rbindlist(ladders, fill = TRUE) else data.table()
  if (nrow(LA)) {
    fwrite(LA, file.path(d_A, "TableA_model_ladder.csv"))
    say("  -> ", file.path(d_A, "TableA_model_ladder.csv"))

    # ---- pooled ladder across all site-years -------------------------------
    # Plot-weighted means, so the combined panel reflects the whole dataset
    # rather than giving a 234-plot site-year the same weight as a 1,666-plot
    # one. This fills what would otherwise be an empty sixth panel and gives a
    # single dataset-level summary of the four rungs.
    np_ <- M[, .(sy_name, n_plots)]
    LAW <- merge(LA, np_, by = "sy_name", all.x = TRUE)
    LAW[is.na(n_plots), n_plots := 1]
    wm <- function(v, w) sum(v * w, na.rm = TRUE) / sum(w[is.finite(v)], na.rm = TRUE)
    POOL <- LAW[, .(Vg = wm(Vg, n_plots), Vres = wm(Vres, n_plots),
                    meanPEV = wm(meanPEV, n_plots), H2 = wm(H2, n_plots),
                    RMSE = wm(RMSE, n_plots), MAE = wm(MAE, n_plots),
                    R2 = wm(R2, n_plots), moran_I = wm(moran_I, n_plots),
                    moran_p = NA_real_), by = rung]
    POOL[, sy_name := "All site-years (pooled)"]
    fwrite(POOL, file.path(d_A, "ladder_ALL_site_years.csv"))
    safe_save(plot_ladder(POOL, "Model ladder \u2014 all site-years (pooled)"),
              file.path(d_A, "ladder_ALL_site_years.png"), 8, 6)

    # combined six-panel figure: five site-years plus the pooled summary
    BOTH <- rbind(LA[, names(POOL)[names(POOL) %in% names(LA)], with = FALSE],
                  POOL[, names(POOL)[names(POOL) %in% names(LA)], with = FALSE],
                  fill = TRUE)
    BOTH[, sy_name := factor(sy_name,
         levels = c(sort(unique(LA$sy_name)), "All site-years (pooled)"))]
    mlong <- melt(BOTH[, .(sy_name, rung, `Heritability (H2)` = H2,
                           `RMSE (kg/ha)` = RMSE,
                           `Genotype-mean PEV` = meanPEV,
                           `Residual Moran's I` = moran_I)],
                  id.vars = c("sy_name", "rung"),
                  variable.name = "metric", value.name = "value")
    p6 <- ggplot(mlong, aes(rung, value, group = 1)) +
      geom_line(colour = "grey55", linewidth = 0.6) +
      geom_point(size = 2.4, colour = "#2C5F2D") +
      facet_grid(sy_name ~ metric, scales = "free_y", switch = "y") +
      labs(x = NULL, y = NULL,
           title = "Model ladder: raw -> replicate -> alpha-lattice -> SpATS",
           subtitle = paste0("RMSE falls automatically as terms are added ",
                             "(nested models); judge precision by H2, PEV and ",
                             "residual Moran's I")) +
      theme_minimal(base_size = 11) +
      theme(plot.title = element_text(face = "bold"),
            strip.text = element_text(face = "bold"),
            axis.text.x = element_text(angle = 30, hjust = 1, size = 8))
    safe_save(p6, file.path(d_A, "ladder_ALL_panels.png"), 13, 16, dpi = 340)
    say("  -> ", file.path(d_A, "ladder_ALL_panels.png"),
        "  (5 site-years + pooled)")
  }
  list(metrics = M, blups = blups, fits = fits, ladder = LA, dir = d_A)
}

# =============================================================================
# 6. MODULE B — Model 2: SpATS + four-direction IGE, per site-year
# =============================================================================
# Two-step procedure (section 2.3.2 of the manuscript).
#
# STEP 1  Fit the SpATS spatial-only model and form a spatially adjusted
#         phenotype by adding the genotype effect back onto the residual:
#
#             y*  =  grand mean  +  g_hat(plot)  +  e(plot)
#
#         This removes the fitted spatial surface AND the replicate and
#         incomplete-block effects, while retaining the direct genotype signal
#         and the plot-level noise that the neighbour terms must explain. It is
#         computed only from fitted values, residuals, and the genotype
#         coefficients, so it does not depend on SpATS internals that change
#         between package versions.
#
# STEP 2  Fit direct plus four directional neighbour-genotype random effects on
#         y*.  All five genetic terms are independent with identity covariance,
#         so lme4 and sommer give the same specification; see IGE_ENGINE.
#
#             y* = mu + g + g_N + g_S + g_E + g_W + e
#
# Reports the FOUR directions separately (N, S, E, W) — not the pooled N-S /
# E-W pair — and adds residual Moran's I and the top-20% selection overlap
# against Model 1.
# =============================================================================

fit_ige_lme4 <- function(D) {
  form <- ystar ~ 1 + (1 | geno) + (1 | genoN) + (1 | genoS) +
                      (1 | genoE) + (1 | genoW)
  m <- lme4::lmer(form, data = D, REML = TRUE,
                  control = lme4::lmerControl(
                    check.conv.singular = "ignore", calc.derivs = FALSE))
  vc <- as.data.frame(lme4::VarCorr(m))
  gv <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v[1] else 0 }
  bl <- lme4::ranef(m)$geno
  list(V = c(Genotype = gv("geno"), N = gv("genoN"), S = gv("genoS"),
             E = gv("genoE"), W = gv("genoW"), Residual = gv("Residual")),
       blup = data.table(geno = rownames(bl), blup = bl[[1]]),
       resid = as.numeric(stats::residuals(m)),
       fitted = as.numeric(stats::fitted(m)),
       engine = "lme4")
}

fit_ige_sommer <- function(D) {
  m <- sommer::mmer(ystar ~ 1,
                    random = ~ geno + genoN + genoS + genoE + genoW,
                    rcov = ~ units, data = D, verbose = FALSE)
  vv <- unlist(m$sigma)
  pick <- function(tag) {
    i <- grep(tag, names(vv), fixed = TRUE)
    if (length(i)) as.numeric(vv[i[1]]) else 0
  }
  u <- m$U$geno$ystar
  list(V = c(Genotype = pick("geno."), N = pick("genoN"), S = pick("genoS"),
             E = pick("genoE"), W = pick("genoW"), Residual = pick("units")),
       blup = data.table(geno = names(u), blup = as.numeric(u)),
       resid = as.numeric(m$residuals),
       fitted = as.numeric(m$fitted),
       engine = "sommer")
}

module_B <- function(dt, out, A = NULL) {
  hr("="); say("MODULE B — Model 2: SpATS + four-direction IGE"); hr("=")
  d_B <- file.path(out, "B_model2_ige")
  dir.create(d_B, showWarnings = FALSE, recursive = TRUE)

  sys <- sort(unique(dt$sy))
  part <- list(); ovl <- list(); movers <- list()

  for (s in sys) {
    say("  [", s, "] two-step IGE ...")
    D <- build_frame(dt[sy == s])
    if (nrow(D) < 20 || nlevels(D$geno) < 5) { say("     skipped"); next }
    hb <- has_blocks(D)

    # ---- STEP 1 -------------------------------------------------------------
    sp <- NULL
    if (!is.null(A) && !is.null(A$fits[[s]])) {
      sp <- A$fits[[s]]$fit
      D  <- A$fits[[s]]$D                     # reuse Module A's frame exactly
    } else {
      sp <- tryCatch(
        SpATS::SpATS(response = "y", genotype = "geno",
                     genotype.as.random = TRUE,
                     spatial = ~ PSANOVA(col, row), fixed = ~ rep,
                     random = if (hb) ~ repblk else NULL, data = D,
                     control = list(tolerance = 1e-03, monitoring = 0,
                                    maxit = 250)),
        error = function(e) { say("     SpATS failed: ",
                                  conditionMessage(e)); NULL })
    }
    if (is.null(sp)) next

    resid1 <- D$y - as.numeric(stats::fitted(sp))
    gco    <- sp$coeff[names(sp$coeff) %in% levels(D$geno)]
    geff   <- unname(gco[as.character(D$geno)])
    geff[is.na(geff)] <- 0
    D$ystar <- mean(D$y, na.rm = TRUE) + geff + resid1

    # ---- STEP 2 -------------------------------------------------------------
    D <- add_neighbours(D)
    r2 <- tryCatch(
      if (identical(IGE_ENGINE, "sommer")) fit_ige_sommer(D) else fit_ige_lme4(D),
      error = function(e) { say("     IGE fit failed: ",
                                conditionMessage(e)); NULL })
    if (is.null(r2)) next

    V   <- r2$V
    tot <- sum(V, na.rm = TRUE)
    if (!is.finite(tot) || tot <= 0) { say("     degenerate variances"); next }
    pct <- 100 * V / tot
    mi  <- morans_I(r2$resid, D$xx, D$yy)

    part[[s]] <- data.table(
      sy_name = s, n_plots = nrow(D), n_geno = nlevels(D$geno),
      engine = r2$engine,
      pct_geno = round(pct[["Genotype"]], 2),
      pct_IGE_N = round(pct[["N"]], 2), pct_IGE_S = round(pct[["S"]], 2),
      pct_IGE_E = round(pct[["E"]], 2), pct_IGE_W = round(pct[["W"]], 2),
      pct_IGE_NS = round(pct[["N"]] + pct[["S"]], 2),
      pct_IGE_EW = round(pct[["E"]] + pct[["W"]], 2),
      pct_IGE_total = round(pct[["N"]] + pct[["S"]] +
                            pct[["E"]] + pct[["W"]], 2),
      pct_residual = round(pct[["Residual"]], 2),
      V_geno = V[["Genotype"]], V_N = V[["N"]], V_S = V[["S"]],
      V_E = V[["E"]], V_W = V[["W"]], V_res = V[["Residual"]],
      moran_I = round(mi$I, 4), moran_p = round(mi$p, 4), moran_n = mi$n)

    fwrite(r2$blup, file.path(d_B, paste0("blups_model2_", s, ".csv")))

    # ---- selection-set overlap against Model 1 ------------------------------
    b1 <- if (!is.null(A) && !is.null(A$blups[[s]]))
            as.data.frame(A$blups[[s]][, .(geno, blup)]) else NULL
    if (is.null(b1)) {
      gc1 <- sp$coeff[names(sp$coeff) %in% levels(D$geno)]
      b1  <- data.frame(geno = names(gc1), blup = as.numeric(gc1))
    }
    ov <- selection_overlap(b1, as.data.frame(r2$blup), SEL_TOP_FRAC)
    ovl[[s]] <- data.table(
      sy_name = s, n_geno_common = ov$n, top_frac = SEL_TOP_FRAC,
      n_selected = ov$k, overlap_top20 = round(ov$overlap, 3),
      spearman_rank = round(ov$spearman, 3),
      n_dropped = length(ov$dropped), n_added = length(ov$added))
    if (length(ov$dropped) || length(ov$added))
      movers[[s]] <- rbindlist(list(
        if (length(ov$dropped))
          data.table(sy_name = s, genotype = ov$dropped,
                     movement = "dropped by Model 2") else NULL,
        if (length(ov$added))
          data.table(sy_name = s, genotype = ov$added,
                     movement = "added by Model 2") else NULL))

    say(sprintf(paste0("     geno=%.1f%%  N=%.1f S=%.1f E=%.1f W=%.1f  ",
                       "resid=%.1f%%  overlap=%.3f  Moran I=%.4f"),
                pct[["Genotype"]], pct[["N"]], pct[["S"]], pct[["E"]],
                pct[["W"]], pct[["Residual"]],
                ov$overlap %||% NA_real_, mi$I %||% NA_real_))

    # ---- four-direction variance partition figure ---------------------------
    pd <- data.table(
      comp = factor(c("Genotype", "IGE-N", "IGE-S", "IGE-E", "IGE-W",
                      "Residual"), levels = names(IGE_COLS)),
      pct  = c(pct[["Genotype"]], pct[["N"]], pct[["S"]], pct[["E"]],
               pct[["W"]], pct[["Residual"]]))
    p <- ggplot(pd, aes(x = "", y = pct, fill = comp)) +
      geom_col(width = 0.55, colour = "white", linewidth = 0.3) +
      geom_text(aes(label = ifelse(pct >= 2, sprintf("%.1f%%", pct), "")),
                position = position_stack(vjust = 0.5), size = 3.6,
                colour = "white") +
      scale_fill_manual(values = IGE_COLS, name = "Component") +
      coord_flip() +
      labs(title = paste0("Variance partition, Model 2 — ", s),
           subtitle = paste0("Four directions estimated separately; ",
                             "N/S along range, E/W across pass"),
           x = NULL, y = "Share of total variance (%)") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold"),
            legend.position = "bottom")
    safe_save(p, file.path(d_B, paste0("varpart4_", s, ".png")), 9, 3.6)
  }

  if (!length(part)) { say("  MODULE B produced nothing."); return(NULL) }
  P <- rbindlist(part, fill = TRUE)
  O <- if (length(ovl)) rbindlist(ovl, fill = TRUE) else data.table()
  fwrite(P, file.path(d_B, "TableB_ige_four_direction.csv"))
  if (nrow(O)) fwrite(O, file.path(d_B, "TableB_selection_overlap.csv"))
  if (length(movers))
    fwrite(rbindlist(movers, fill = TRUE),
           file.path(d_B, "TableB_selection_movers.csv"))

  # combined four-direction figure across site-years
  long <- melt(P[, .(sy_name, Genotype = pct_geno, `IGE-N` = pct_IGE_N,
                     `IGE-S` = pct_IGE_S, `IGE-E` = pct_IGE_E,
                     `IGE-W` = pct_IGE_W, Residual = pct_residual)],
               id.vars = "sy_name", variable.name = "comp", value.name = "pct")
  long[, comp := factor(comp, levels = names(IGE_COLS))]
  pall <- ggplot(long, aes(sy_name, pct, fill = comp)) +
    geom_col(width = 0.65, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = IGE_COLS, name = "Component") +
    labs(title = "Variance partition, Model 2, all site-years",
         subtitle = "Four directional IGE components estimated separately",
         x = NULL, y = "Share of total variance (%)") +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = "bottom",
          axis.text.x = element_text(angle = 30, hjust = 1))
  safe_save(pall, file.path(d_B, "varpart4_all_site_years.png"), 10, 6)

  # ---- R6-J01: the stacked 0-100% bar cannot resolve components spanning
  # 0.2-4.8%, so a zoomed panel restricted to the IGE terms is added, with
  # boundary estimates marked distinctly from small non-zero ones.
  ige_long <- melt(P[, .(sy_name, `IGE-N` = pct_IGE_N, `IGE-S` = pct_IGE_S,
                         `IGE-E` = pct_IGE_E, `IGE-W` = pct_IGE_W)],
                   id.vars = "sy_name", variable.name = "comp",
                   value.name = "pct")
  vraw <- melt(P[, .(sy_name, `IGE-N` = V_N, `IGE-S` = V_S,
                     `IGE-E` = V_E, `IGE-W` = V_W)],
               id.vars = "sy_name", variable.name = "comp", value.name = "V")
  ige_long <- merge(ige_long, vraw, by = c("sy_name", "comp"))
  ige_long[, status := ifelse(V < 1, "at boundary (not estimable)",
                              "estimated > 0")]
  pz <- ggplot(ige_long, aes(comp, pct, fill = status)) +
    geom_col(width = 0.7, colour = "grey30", linewidth = 0.25) +
    geom_point(data = ige_long[status != "estimated > 0"],
               aes(comp, 0), shape = 4, size = 2.6, colour = "#B2182B",
               inherit.aes = FALSE) +
    facet_wrap(~ sy_name, nrow = 1) +
    scale_fill_manual(values = c("at boundary (not estimable)" = "#E8E8E8",
                                 "estimated > 0" = "#2C5F2D"), name = NULL) +
    labs(title = "Directional IGE components, zoomed",
         subtitle = paste0("Same estimates as the stacked figure, on a scale ",
                           "that resolves them; crosses mark boundary values"),
         x = NULL, y = "Share of total variance (%)") +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = "bottom",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
  safe_save(pz, file.path(d_B, "varpart4_IGE_zoom.png"), 11, 4.4)

  if (nrow(O)) {
    po <- ggplot(O, aes(sy_name, overlap_top20)) +
      geom_col(width = 0.6, fill = "#2C5F2D") +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "grey30") +
      geom_text(aes(label = sprintf("%.2f", overlap_top20)),
                vjust = -0.4, size = 3.4) +
      scale_y_continuous(limits = c(0, 1.08)) +
      labs(title = "Top-20% selection-set overlap, Model 1 vs Model 2",
           subtitle = paste0("1.00 = the IGE correction changes no selection ",
                             "decision; lower = genotypes move in or out"),
           x = NULL, y = "Overlap") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold"),
            axis.text.x = element_text(angle = 30, hjust = 1))
    safe_save(po, file.path(d_B, "selection_overlap.png"), 9, 5.5)
  }

  say("  -> ", file.path(d_B, "TableB_ige_four_direction.csv"))
  say("  -> ", file.path(d_B, "TableB_selection_overlap.csv"))
  list(partition = P, overlap = O, dir = d_B)
}

# =============================================================================
# 7. MODULE C — Blocking efficiency, per trial (with vs without the spline)
# =============================================================================
# Baseline (design-only, lme4):  y ~ rep + (1|rep:iblk) + (1|geno)
# Spatial  (SpATS)            :  same terms + PSANOVA(col, row)
#
# PEV is computed the SAME way for both models, as Vg * (1 - H2). Do NOT read
# SpATS PEV from predict()$standard.errors: those carry intercept and spline
# projection uncertainty and are on a different basis from lme4's random-effect
# conditional variance, which makes the two models non-comparable and wrongly
# makes the spline look harmful.
#
# NEW: residual Moran's I for BOTH models, so a drop in residual variance can be
# checked against an actual removal of spatial structure.
# =============================================================================

# =============================================================================
# 6b. MODEL LADDER — raw -> replicate -> alpha-lattice -> SpATS
# =============================================================================
# Four nested analyses of the SAME plots, so every layer of error control can be
# priced separately:
#
#   1 Raw            y ~ 1 + (1|geno)                    no design, no spatial
#   2 Replicate      y ~ rep + (1|geno)                  replicates only
#   3 Alpha-lattice  y ~ rep + (1|rep:iblk) + (1|geno)   the planted design
#   4 SpATS          rung 3 + PSANOVA(col, row)          + 2-D P-spline
#
# Rung 1 is the "raw data" reference: the analysis you would get by ignoring the
# field layout entirely. Rung 3 is the baseline of Equation (6). Rung 4 is
# Equation (7).
#
# READ RMSE WITH CARE. The rungs are nested, so RMSE and R2 are monotonically
# non-increasing / non-decreasing by construction: each added term can only
# improve the plot-level fit. They measure how much plot variation each layer
# absorbs, NOT which model is better. Precision claims must rest on H2 and PEV,
# which are on the genotype-mean scale and can and do move in either direction.
# =============================================================================

ladder_row <- function(name, D, Vg, Vres, meanPEV, H2, fitted_v) {
  fs <- fit_stats(D$y, fitted_v)
  mi <- morans_I(D$y - fitted_v, D$xx, D$yy)
  data.table(rung = name, Vg = Vg, Vres = Vres, meanPEV = meanPEV, H2 = H2,
             RMSE = fs$RMSE, MAE = fs$MAE, R2 = fs$R2,
             moran_I = mi$I, moran_p = mi$p)
}

fit_ladder <- function(D, hb, sp_fit = NULL) {
  n_rep <- nlevels(D$rep)
  rows <- list()
  lmer_rung <- function(nm, form) {
    tryCatch({
      m <- lme4::lmer(form, data = D, REML = TRUE,
                      control = lme4::lmerControl(
                        check.conv.singular = "ignore", calc.derivs = FALSE))
      vc <- as.data.frame(lme4::VarCorr(m))
      Vres <- { v <- vc$vcov[vc$grp == "Residual"]; if (length(v)) v[1] else NA_real_ }
      h <- cullis_h2_lmer(m, "geno")
      ladder_row(nm, D, h$Vg, Vres, h$meanPEV, h$H2,
                 as.numeric(stats::fitted(m)))
    }, error = function(e) NULL)
  }

  rows[["raw"]] <- lmer_rung("1 Raw", y ~ 1 + (1 | geno))
  if (n_rep >= 2)
    rows[["rcbd"]] <- lmer_rung("2 Replicate", y ~ rep + (1 | geno))
  if (isTRUE(hb) && n_rep >= 2)
    rows[["alpha"]] <- lmer_rung("3 Alpha-lattice",
                                 y ~ rep + (1 | repblk) + (1 | geno))

  if (is.null(sp_fit))
    sp_fit <- tryCatch(
      SpATS::SpATS(response = "y", genotype = "geno",
                   genotype.as.random = TRUE,
                   spatial = ~ PSANOVA(col, row), fixed = ~ rep,
                   random = if (isTRUE(hb)) ~ repblk else NULL, data = D,
                   control = list(tolerance = 1e-03, monitoring = 0,
                                  maxit = 250)),
      error = function(e) NULL)
  if (!is.null(sp_fit)) {
    vc1 <- sp_fit$var.comp
    Vg1 <- if ("geno" %in% names(vc1)) as.numeric(vc1["geno"]) else 0
    Vres1 <- as.numeric(sp_fit$psi[1])
    H2_1 <- tryCatch(as.numeric(SpATS::getHeritability(sp_fit)),
                     error = function(e) NA_real_)
    pev1 <- if (isTRUE(Vg1 > 0) && is.finite(H2_1)) Vg1 * (1 - H2_1) else NA_real_
    rows[["spats"]] <- ladder_row("4 SpATS", D, Vg1, Vres1,
                                  pev1, H2_1,
                                  as.numeric(stats::fitted(sp_fit)))
  }

  L <- rbindlist(Filter(Negate(is.null), rows), fill = TRUE)
  if (!nrow(L)) return(NULL)

  # everything expressed against rung 1, the unadjusted analysis
  ref <- L[rung == "1 Raw"]
  if (nrow(ref)) {
    L[, RE_vs_raw   := ref$meanPEV[1] / meanPEV]
    L[, dH2_vs_raw  := H2 - ref$H2[1]]
    L[, RMSE_drop_pct_vs_raw := 100 * (ref$RMSE[1] - RMSE) / ref$RMSE[1]]
    L[, Vres_drop_pct_vs_raw := 100 * (ref$Vres[1] - Vres) / ref$Vres[1]]
  }
  L[]
}

# Decompose the total gain into the part the planted design earned and the part
# the spline added on top:   RE_total = RE_blocking * RE_spatial
ladder_decompose <- function(L) {
  gv <- function(nm, col) {
    r <- L[rung == nm]
    if (nrow(r)) as.numeric(r[[col]][1]) else NA_real_
  }
  raw_p <- gv("1 Raw", "meanPEV")
  des_p <- gv("3 Alpha-lattice", "meanPEV")
  if (!is.finite(des_p)) des_p <- gv("2 Replicate", "meanPEV")
  sp_p  <- gv("4 SpATS", "meanPEV")
  raw_h <- gv("1 Raw", "H2")
  des_h <- gv("3 Alpha-lattice", "H2")
  if (!is.finite(des_h)) des_h <- gv("2 Replicate", "H2")
  sp_h  <- gv("4 SpATS", "H2")
  data.table(
    H2_raw = raw_h, H2_design = des_h, H2_spats = sp_h,
    RMSE_raw   = gv("1 Raw", "RMSE"),
    RMSE_design = { r <- gv("3 Alpha-lattice", "RMSE")
                    if (is.finite(r)) r else gv("2 Replicate", "RMSE") },
    RMSE_spats = gv("4 SpATS", "RMSE"),
    moranI_raw = gv("1 Raw", "moran_I"),
    moranI_design = { r <- gv("3 Alpha-lattice", "moran_I")
                      if (is.finite(r)) r else gv("2 Replicate", "moran_I") },
    moranI_spats = gv("4 SpATS", "moran_I"),
    RE_blocking = raw_p / des_p,     # what the planted design bought
    RE_spatial  = des_p / sp_p,      # what the spline added (Equation 10)
    RE_total    = raw_p / sp_p,      # raw -> full model
    dH2_blocking = des_h - raw_h,
    dH2_spatial  = sp_h - des_h,
    dH2_total    = sp_h - raw_h)
}

plot_ladder <- function(L, title) {
  m <- melt(L[, .(rung, `Heritability (H2)` = H2,
                  `RMSE (kg/ha)` = RMSE,
                  `Genotype-mean PEV` = meanPEV,
                  `Residual Moran's I` = moran_I)],
            id.vars = "rung", variable.name = "metric", value.name = "value")
  ggplot(m, aes(rung, value, group = 1)) +
    geom_line(colour = "grey55", linewidth = 0.6) +
    geom_point(size = 2.6, colour = "#2C5F2D") +
    facet_wrap(~ metric, scales = "free_y", ncol = 2) +
    labs(x = NULL, y = NULL, title = title,
         subtitle = paste0("RMSE falls automatically as terms are added ",
                           "(nested models); judge precision by H2 and PEV")) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold"),
          strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 25, hjust = 1, size = 8))
}

fit_one_trial <- function(dd) {
  out <- list(ok = FALSE, note = "")
  D <- build_frame(dd)
  n_rep <- nlevels(D$rep); n_geno <- nlevels(D$geno)
  rep_frac <- mean(table(D$geno) >= 2)
  if (n_rep < 2 || rep_frac < 0.5 || n_geno < 5) {
    out$note <- sprintf("unreplicated: %d reps, %.0f%% of genotypes replicated",
                        n_rep, 100 * rep_frac)
    return(out)
  }
  hb <- has_blocks(D)
  design <- if (hb) "alpha-lattice" else "RCBD"

  base <- tryCatch({
    f0 <- if (hb) y ~ rep + (1 | repblk) + (1 | geno) else y ~ rep + (1 | geno)
    m0 <- lme4::lmer(f0, data = D, REML = TRUE,
                     control = lme4::lmerControl(
                       check.conv.singular = "ignore", calc.derivs = FALSE))
    vc0 <- as.data.frame(lme4::VarCorr(m0))
    gv <- function(g) { v <- vc0$vcov[vc0$grp == g]; if (length(v)) v[1] else 0 }
    h <- cullis_h2_lmer(m0, "geno")
    list(Vg = h$Vg, Vblk = gv("repblk"), Vres = gv("Residual"),
         meanPEV = h$meanPEV, H2 = h$H2,
         resid = as.numeric(stats::residuals(m0)))
  }, error = function(e) { out$note <<- paste("baseline failed:",
                                              conditionMessage(e)); NULL })
  if (is.null(base)) return(out)

  spf <- tryCatch(
    SpATS::SpATS(response = "y", genotype = "geno", genotype.as.random = TRUE,
                 spatial = ~ PSANOVA(col, row), fixed = ~ rep,
                 random = if (hb) ~ repblk else NULL, data = D,
                 control = list(tolerance = 1e-03, monitoring = 0, maxit = 250)),
    error = function(e) { out$note <<- paste("SpATS failed:",
                                             conditionMessage(e)); NULL })
  if (is.null(spf)) return(out)

  vc1 <- spf$var.comp
  gv1 <- function(g) if (g %in% names(vc1)) as.numeric(vc1[g]) else 0
  Vg1 <- gv1("geno"); Vblk1 <- gv1("repblk")
  Vspat1 <- sum(as.numeric(vc1[setdiff(names(vc1), c("geno", "repblk"))]),
                na.rm = TRUE)
  Vres1 <- as.numeric(spf$psi[1])
  H2_1  <- tryCatch(as.numeric(SpATS::getHeritability(spf)),
                    error = function(e) NA_real_)
  meanPEV1 <- if (isTRUE(Vg1 > 0) && is.finite(H2_1)) Vg1 * (1 - H2_1) else NA_real_
  resid1 <- D$y - as.numeric(stats::fitted(spf))

  mi0 <- morans_I(base$resid, D$xx, D$yy)
  mi1 <- morans_I(resid1,     D$xx, D$yy)

  # full ladder, reusing the SpATS fit so nothing is refitted
  out$ladder <- tryCatch(fit_ladder(D, hb, sp_fit = spf),
                         error = function(e) NULL)
  out$decomp <- if (!is.null(out$ladder)) ladder_decompose(out$ladder) else NULL

  out$ok <- TRUE; out$design <- design; out$sp_fit <- spf
  out$n_plot <- nrow(D); out$n_geno <- n_geno; out$n_rep <- n_rep
  out$metrics <- data.table(
    RE = if (is.finite(meanPEV1) && meanPEV1 > 0) base$meanPEV / meanPEV1 else NA_real_,
    dH2 = if (is.finite(H2_1) && is.finite(base$H2)) H2_1 - base$H2 else NA_real_,
    res_red = if (base$Vres > 0) 100 * (base$Vres - Vres1) / base$Vres else NA_real_,
    H2_base = base$H2, H2_spats = H2_1,
    Vg_base = base$Vg, Vblk_base = base$Vblk, Vres_base = base$Vres,
    Vg_sp = Vg1, Vblk_sp = Vblk1, Vspat_sp = Vspat1, Vres_sp = Vres1,
    meanPEV_base = base$meanPEV, meanPEV_sp = meanPEV1,
    moranI_base = mi0$I, moranP_base = mi0$p,
    moranI_spats = mi1$I, moranP_spats = mi1$p)
  out$vc_long <- rbindlist(list(
    data.table(model = "Baseline\n(no SpATS)", comp = "Genotype", var = base$Vg),
    data.table(model = "Baseline\n(no SpATS)", comp = "Block",    var = base$Vblk),
    data.table(model = "Baseline\n(no SpATS)", comp = "Residual", var = base$Vres),
    data.table(model = "With SpATS", comp = "Genotype", var = Vg1),
    data.table(model = "With SpATS", comp = "Block",    var = Vblk1),
    data.table(model = "With SpATS", comp = "Spatial",  var = Vspat1),
    data.table(model = "With SpATS", comp = "Residual", var = Vres1)))
  out$vc_long[, prop := var / sum(var), by = model]
  out
}

plot_efficiency_year <- function(s, yr = "") {
  s <- copy(s); s[, lab := paste0(Trial, "\n", Class)]
  setorder(s, Trial); s[, lab := factor(lab, levels = unique(lab))]
  m <- rbindlist(list(
    data.table(lab = s$lab, metric = "Relative efficiency (RE, PEV ratio)",
               value = s$RE, helped = s$RE > 1),
    data.table(lab = s$lab, metric = "Heritability gain (\u0394H\u00b2)",
               value = s$dH2, helped = s$dH2 > 0),
    data.table(lab = s$lab, metric = "Residual variance reduction (%)",
               value = s$res_red, helped = s$res_red > 0)))
  m[, metric := factor(metric, levels = c(
    "Relative efficiency (RE, PEV ratio)",
    "Heritability gain (\u0394H\u00b2)",
    "Residual variance reduction (%)"))]
  ref <- data.table(metric = factor(levels(m$metric), levels = levels(m$metric)),
                    yint = c(1, 0, 0))
  ggplot(m, aes(lab, value, fill = helped)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.2,
             show.legend = FALSE) +
    geom_hline(data = ref, aes(yintercept = yint), linetype = "dashed",
               linewidth = 0.4, colour = "grey30") +
    facet_wrap(~ metric, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c(`TRUE` = "#2C5F2D", `FALSE` = "#B2182B")) +
    labs(x = NULL, y = NULL,
         title = paste0("Does SpATS improve on the established design?  \u2014  ",
                        yr, " trials"),
         subtitle = "Planted alpha-lattice fit with vs without the SpATS spline") +
    theme_minimal(base_size = 13) +
    theme(strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          panel.grid.major.x = element_blank())
}

module_C <- function(dt, out) {
  hr("="); say("MODULE C — Blocking efficiency (with vs without SpATS)"); hr("=")
  d_C <- file.path(out, "C_efficiency")
  d_eff <- file.path(d_C, "efficiency_by_year")
  d_al  <- file.path(d_C, "variance_allocation")
  d_sp  <- file.path(d_C, "spatial_surface")
  d_lad <- file.path(d_C, "model_ladder")
  for (p in c(d_C, d_eff, d_al, d_sp, d_lad))
    dir.create(p, showWarnings = FALSE, recursive = TRUE)

  trials <- unique(dt[[DEF$trial]])
  summ <- list(); skipped <- list(); fits <- list()
  lad <- list(); dec <- list()
  for (i in seq_along(trials)) {
    tn <- trials[i]
    di <- dt[dt[[DEF$trial]] == tn, ]
    yr <- di[[DEF$year]][1]
    lc <- if (DEF$loc %in% names(di)) di[[DEF$loc]][1] else NA
    cl <- if (DEF$tn  %in% names(di)) di[[DEF$tn]][1]  else NA
    cat(sprintf("  [%2d/%2d] Trial %-6s (%s %s) ... ", i, length(trials),
                as.character(tn), as.character(yr), as.character(cl)))
    r <- tryCatch(fit_one_trial(as.data.frame(di)),
                  error = function(e) list(ok = FALSE,
                                           note = conditionMessage(e)))
    if (isTRUE(r$ok)) {
      fits[[as.character(tn)]] <- r
      summ[[length(summ) + 1]] <- cbind(
        data.table(Trial = as.character(tn), Year = yr, Location = lc,
                   Class = cl, Design = r$design, Plots = r$n_plot,
                   Genotypes = r$n_geno, Reps = r$n_rep), r$metrics)
      if (!is.null(r$ladder)) {
        lad[[length(lad) + 1]] <- cbind(
          data.table(Trial = as.character(tn), Year = yr, Class = cl),
          r$ladder)
        safe_save(plot_ladder(r$ladder,
                    paste0("Model ladder \u2014 trial ", tn, "  (", cl, ")")),
                  file.path(d_lad, paste0("ladder_", tn, ".png")), 8, 6)
      }
      if (!is.null(r$decomp))
        dec[[length(dec) + 1]] <- cbind(
          data.table(Trial = as.character(tn), Year = yr, Class = cl),
          r$decomp)
      cat(sprintf("done (RE=%.2f, dH2=%+.3f, res-red=%.0f%%, MoranI %.3f->%.3f)\n",
                  r$metrics$RE, r$metrics$dH2, r$metrics$res_red,
                  r$metrics$moranI_base, r$metrics$moranI_spats))
      pa <- ggplot(r$vc_long, aes(model, prop, fill = comp)) +
        geom_col(width = 0.6, colour = "white", linewidth = 0.3) +
        scale_fill_manual(values = VC_COLS, name = "Component") +
        scale_y_continuous(labels = pct_lab) +
        labs(x = NULL, y = "Share of total variance",
             title = paste0("Variance allocation — trial ", tn),
             caption = paste0("SpATS spatial variance is on the ",
                              "spline-coefficient scale; read qualitatively.")) +
        theme_minimal(base_size = 12) + theme(legend.position = "top")
      safe_save(pa, file.path(d_al, paste0("alloc_", tn, ".png")), 6, 6)
      png(file.path(d_sp, paste0("spatial_", tn, ".png")),
          width = 1400, height = 900, res = 130)
      try(plot(r$sp_fit), silent = TRUE); grDevices::dev.off()
    } else {
      skipped[[length(skipped) + 1]] <- data.table(
        Trial = as.character(tn), Year = yr, Class = cl, Reason = r$note)
      cat("SKIP (", r$note, ")\n", sep = "")
    }
  }

  S <- if (length(summ)) rbindlist(summ, fill = TRUE) else data.table()
  K <- if (length(skipped)) rbindlist(skipped, fill = TRUE) else data.table()
  L <- if (length(lad)) rbindlist(lad, fill = TRUE) else data.table()
  Dc <- if (length(dec)) rbindlist(dec, fill = TRUE) else data.table()
  if (nrow(S)) fwrite(S, file.path(d_C, "TableC_summary_efficiency.csv"))
  if (nrow(K)) fwrite(K, file.path(d_C, "TableC_skipped_trials.csv"))
  if (nrow(L)) fwrite(L, file.path(d_C, "TableC_model_ladder.csv"))
  if (nrow(Dc)) fwrite(Dc, file.path(d_C, "TableC_efficiency_decomposition.csv"))

  # mean ladder across trials, per year
  if (nrow(L)) for (yr in sort(unique(L$Year))) {
    Ly <- L[Year == yr, .(H2 = mean(H2, na.rm = TRUE),
                          RMSE = mean(RMSE, na.rm = TRUE),
                          meanPEV = mean(meanPEV, na.rm = TRUE),
                          moran_I = mean(moran_I, na.rm = TRUE)),
            by = rung]
    setorder(Ly, rung)
    safe_save(plot_ladder(Ly, paste0("Mean model ladder \u2014 ", yr,
                                     " trials")),
              file.path(d_lad, paste0("ladder_mean_", yr, ".png")), 8, 6)
  }
  if (nrow(S)) for (yr in sort(unique(S$Year)))
    safe_save(plot_efficiency_year(S[Year == yr], yr),
              file.path(d_eff, paste0("efficiency_", yr, ".png")),
              max(7, 0.6 * nrow(S[Year == yr]) + 4), 9)

  say("  fitted: ", nrow(S), " trials | skipped: ", nrow(K))
  say("  -> ", file.path(d_C, "TableC_summary_efficiency.csv"))
  if (nrow(Dc)) {
    say("  -> ", file.path(d_C, "TableC_efficiency_decomposition.csv"))
    say(sprintf(paste0("     median RE: blocking %.2f  x  spatial %.2f  ",
                       "=  total %.2f"),
                stats::median(Dc$RE_blocking, na.rm = TRUE),
                stats::median(Dc$RE_spatial,  na.rm = TRUE),
                stats::median(Dc$RE_total,    na.rm = TRUE)))
  }
  list(summary = S, skipped = K, ladder = L, decomp = Dc, dir = d_C)
}


# =============================================================================
# 8. MODULE D — BLUP visualisations
# =============================================================================

module_D <- function(out, A = NULL) {
  hr("="); say("MODULE D — BLUP visualisations"); hr("=")
  d_D <- file.path(out, "D_blup_plots")
  dir.create(d_D, showWarnings = FALSE, recursive = TRUE)

  src <- file.path(out, "A_model1_spats")
  fs <- list.files(src, pattern = "^blups_.*\\.csv$", full.names = TRUE)
  if (!length(fs)) { say("  no blups_*.csv found — run Module A first."); return(NULL) }
  B <- rbindlist(lapply(fs, function(f) {
    d <- fread(f)
    if (!"sy" %in% names(d)) d[, sy := sub("^blups_(.+)\\.csv$", "\\1", basename(f))]
    d
  }), fill = TRUE)
  if (!"blup" %in% names(B)) { say("  no 'blup' column."); return(NULL) }
  B <- B[is.finite(blup)]

  ph <- ggplot(B, aes(blup, fill = sy)) +
    geom_histogram(bins = 30, alpha = 0.85, colour = "white", linewidth = 0.2) +
    facet_wrap(~ sy, scales = "free", ncol = 3) +
    scale_fill_viridis_d(guide = "none") +
    labs(title = "Genotype BLUP distribution per site-year",
         x = "BLUP (kg/ha deviation from the trial mean)",
         y = "Number of genotypes") +
    theme_minimal(base_size = 12) +
    theme(strip.text = element_text(face = "bold"))
  safe_save(ph, file.path(d_D, "01_blup_histograms.png"), 11, 7)

  pd <- ggplot(B, aes(blup, colour = sy, fill = sy)) +
    geom_density(alpha = 0.18, linewidth = 0.7) +
    scale_colour_viridis_d(name = NULL) + scale_fill_viridis_d(name = NULL) +
    labs(title = "Genotype BLUP density, all site-years",
         x = "BLUP (kg/ha deviation from the trial mean)", y = "Density") +
    theme_minimal(base_size = 12) + theme(legend.position = "bottom")
  safe_save(pd, file.path(d_D, "02_blup_density_overlay.png"), 9, 6)

  top <- B[order(sy, -blup), head(.SD, 20), by = sy]
  fwrite(top, file.path(d_D, "03_top20_genotypes_per_site_year.csv"))
  say("  -> ", d_D)
  list(dir = d_D)
}


# =============================================================================
# 9. MODULE E — SPDE (Paper 1 Method 2). OFF by default.
# =============================================================================
# This model is not part of the SpATS + IGE manuscript. It is retained so the
# pipeline is complete, but it must not be reported alongside Models 1 and 2
# unless the Methods section is extended to define it.
# =============================================================================

module_E <- function(dt, out) {
  hr("="); say("MODULE E — SPDE (optional, separate paper)"); hr("=")
  if (!requireNamespace("INLA", quietly = TRUE)) {
    say("  INLA not installed — skipping."); return(NULL)
  }
  d_E <- file.path(out, "E_spde")
  dir.create(d_E, showWarnings = FALSE, recursive = TRUE)
  res <- list()
  for (s in sort(unique(dt$sy))) {
    say("  [", s, "] SPDE ...")
    D <- build_frame(dt[sy == s])
    if (nrow(D) < 30) next
    co <- as.matrix(D[, c("xx", "yy")])
    span <- max(diff(range(co[, 1])), diff(range(co[, 2])))
    if (!is.finite(span) || span <= 0) next
    r <- tryCatch({
      mesh <- INLA::inla.mesh.2d(loc = co,
                                 max.edge = c(span / 30, span / 10),
                                 cutoff = span / 60,
                                 offset = c(span / 20, span / 6))
      spde <- INLA::inla.spde2.pcmatern(
        mesh = mesh, prior.range = c(span / 3, 0.5),
        prior.sigma = c(stats::sd(D$y), 0.05))
      Amat <- INLA::inla.spde.make.A(mesh = mesh, loc = co)
      stk <- INLA::inla.stack(
        data = list(yv = D$y), A = list(Amat, 1),
        effects = list(list(spatial = 1:spde$n.spde),
                       data.frame(intercept = 1,
                                  geno = as.integer(D$geno),
                                  rep  = as.integer(D$rep),
                                  iblk = as.integer(D$iblk))),
        tag = "est")
      f <- yv ~ -1 + intercept + f(spatial, model = spde) +
             f(geno, model = "iid") + f(rep, model = "iid") +
             f(iblk, model = "iid")
      INLA::inla(f, data = INLA::inla.stack.data(stk),
                 control.predictor = list(A = INLA::inla.stack.A(stk),
                                          compute = TRUE),
                 control.compute = list(dic = TRUE, waic = TRUE))
    }, error = function(e) { say("     failed: ", conditionMessage(e)); NULL })
    if (is.null(r)) next
    fv <- r$summary.fitted.values$mean[seq_len(nrow(D))]
    mi <- morans_I(D$y - fv, D$xx, D$yy)
    res[[s]] <- data.table(sy_name = s, n_plots = nrow(D),
                           waic = r$waic$waic, dic = r$dic$dic,
                           moran_I = round(mi$I, 4), moran_p = round(mi$p, 4))
  }
  if (!length(res)) return(NULL)
  R <- rbindlist(res, fill = TRUE)
  fwrite(R, file.path(d_E, "TableE_spde_summary.csv"))
  list(summary = R, dir = d_E)
}


# =============================================================================
# MODULE R — REVIEWER-RESPONSE ANALYSES
# =============================================================================
# Each block below answers a specific numbered reviewer comment. Nothing here
# changes an existing result; every routine adds evidence that the reviewers
# asked for and that the first submission did not supply.
#
#   R4-C03  boundary-corrected LRT for every directional variance component,
#           using the 50:50 chi-squared mixture of Stram and Lee (1994),
#           plus profile-likelihood intervals.                -> reviewer_R4C03
#   R4-C02  simulation showing whether the two-step construction of y*
#           biases the genotype-to-IGE ratio, plus a joint single-stage
#           refit for comparison.                             -> reviewer_R4C02
#   R4-J02  bootstrap intervals for variance shares, RE, dH2 and H2.
#                                                             -> reviewer_R4J02
#   R3-N01  sensitivity of the headline results to the spline segment rule.
#                                                             -> reviewer_R3N01
#   R3-J03  design-effect variances under Model 2.            -> reviewer_R3J03
#   R5-S01  selection-set overlap, unadjusted vs spatial.     -> reviewer_R5S01
#   R3-J02  trial membership behind every market-class median.-> reviewer_R3J02
#   R4-J01  both aggregations of the ladder, side by side.    -> reviewer_R4J01
# =============================================================================

# RUNTIME: Module R refits models thousands of times and is by far the slowest
# part of the pipeline. Expect roughly 40-90 min on a typical laptop at these
# defaults. For a fast structural check first, set REV_NBOOT <- 50 and
# REV_NSIM <- 20; the outputs will have the same columns but wider intervals.
REV_NBOOT   <- 400      # bootstrap replicates (set 0 to skip R4-J02)
REV_NSIM    <- 200      # simulation replicates per scenario, split over 4 (R4-C02)
REV_NSEG    <- c(1/5, 1/4, 1/3, 1/2)   # segment fractions tested (R3-N01)
REV_JOINT   <- TRUE     # attempt the joint single-stage fit (R4-C02)
REV_SEED    <- 42

# -----------------------------------------------------------------------------
# R4-C03  Boundary-corrected likelihood-ratio tests
# -----------------------------------------------------------------------------
# A variance component is bounded below by zero, so under H0: sigma^2 = 0 the
# parameter lies on the boundary of the parameter space and the usual chi^2_1
# null is wrong. Stram and Lee (1994) show the correct reference distribution
# is an equal mixture of chi^2_0 and chi^2_1, so the p-value is half what the
# naive test returns. Ten of our twenty components sit at the boundary, which
# is exactly the situation this test exists for.
lrt_boundary <- function(D, drop = NULL) {
  terms <- c("geno", "genoN", "genoS", "genoE", "genoW")
  keep  <- setdiff(terms, drop)
  form  <- stats::as.formula(
    paste("ystar ~ 1 +", paste(sprintf("(1 | %s)", keep), collapse = " + ")))
  tryCatch(
    lme4::lmer(form, data = D, REML = TRUE,
               control = lme4::lmerControl(check.conv.singular = "ignore",
                                           calc.derivs = FALSE)),
    error = function(e) NULL)
}

reviewer_R4C03 <- function(D, sy, out_dir) {
  full <- lrt_boundary(D, drop = NULL)
  if (is.null(full)) return(NULL)
  ll_f <- as.numeric(stats::logLik(full))
  rows <- list()
  for (d in c("genoN", "genoS", "genoE", "genoW")) {
    red <- lrt_boundary(D, drop = d)
    if (is.null(red)) next
    ll_r <- as.numeric(stats::logLik(red))
    stat <- max(0, 2 * (ll_f - ll_r))
    # 50:50 mixture of chi2_0 and chi2_1 (Stram & Lee 1994)
    p_bnd   <- 0.5 * stats::pchisq(stat, df = 1, lower.tail = FALSE)
    p_naive <- stats::pchisq(stat, df = 1, lower.tail = FALSE)
    vc <- as.data.frame(lme4::VarCorr(full))
    v  <- vc$vcov[vc$grp == d]; v <- if (length(v)) v[1] else 0
    rows[[d]] <- data.table(
      sy_name = sy, direction = sub("geno", "", d), variance = v,
      logLik_full = ll_f, logLik_reduced = ll_r, LRT = stat,
      p_boundary = p_bnd, p_naive_chisq1 = p_naive,
      at_boundary = v < 1,
      signif_05 = is.finite(p_bnd) && p_bnd < 0.05)
  }
  if (!length(rows)) return(NULL)
  R <- rbindlist(rows)

  # profile-likelihood intervals on the standard-deviation scale, where the
  # boundary is a hard zero and the profile is well behaved
  prof <- tryCatch({
    ci <- suppressWarnings(stats::confint(full, method = "profile",
                                          oldNames = FALSE, level = 0.95))
    ci <- as.data.frame(ci); ci$par <- rownames(ci); as.data.table(ci)
  }, error = function(e) NULL)
  if (!is.null(prof)) {
    setnames(prof, c("lwr", "upr", "par"))
    prof[, sy_name := sy]
    fwrite(prof, file.path(out_dir, paste0("R4C03_profileCI_", sy, ".csv")))
  }
  R
}

# -----------------------------------------------------------------------------
# R4-C02  Is the genotype-to-IGE ratio an artefact of the two-step y*?
# -----------------------------------------------------------------------------
# The reviewer's concern is specific and fair: y* = mean + g_hat + e mixes a
# SHRUNKEN genotype prediction with an UNSHRUNKEN residual, and Equation (2)
# then re-estimates a genotype variance from that mixture. If shrinkage
# inflates the apparent genotype share relative to the IGE share, the finding
# that competition is negligible would be partly manufactured by the method.
#
# We test this directly. Data are simulated on the REAL lattice with KNOWN
# genotype and IGE variances, passed through the IDENTICAL two-step pipeline,
# and the recovered IGE share compared with the share that was simulated. If
# the pipeline is unbiased the two agree; if the reviewer is right, recovered
# shares fall systematically below the truth.
simulate_twostep_once <- function(D0, true_ige_pct, Vg = 3e5, Vres = 1.5e5,
                                  spatial_amp = 400) {
  n   <- nrow(D0)
  gl  <- levels(D0$geno); ng <- length(gl)
  Vtot_gr <- Vg + Vres
  Vige <- (true_ige_pct / 100) * Vtot_gr / max(1e-9, (1 - true_ige_pct / 100))
  g   <- stats::setNames(stats::rnorm(ng, 0, sqrt(Vg)), gl)
  gN  <- stats::setNames(stats::rnorm(ng, 0, sqrt(Vige / 4)), gl)
  gS  <- stats::setNames(stats::rnorm(ng, 0, sqrt(Vige / 4)), gl)
  gE  <- stats::setNames(stats::rnorm(ng, 0, sqrt(Vige / 4)), gl)
  gW  <- stats::setNames(stats::rnorm(ng, 0, sqrt(Vige / 4)), gl)
  pick <- function(v, f) { z <- v[as.character(f)]; z[is.na(z)] <- 0; unname(z) }
  xs <- scale(D0$col)[, 1]; ys <- scale(D0$row)[, 1]
  spat <- spatial_amp * (sin(xs * 1.1) + cos(ys * 0.9))
  D <- copy(D0)
  D$y <- 2500 + spat + pick(g, D$geno) +
         pick(gN, D$genoN) + pick(gS, D$genoS) +
         pick(gE, D$genoE) + pick(gW, D$genoW) +
         stats::rnorm(n, 0, sqrt(Vres))
  true_share <- 100 * Vige / (Vg + Vige + Vres)
  list(D = D, true_pct = true_share)
}

reviewer_R4C02 <- function(D_real, sy, out_dir, nsim = REV_NSIM) {
  set.seed(REV_SEED)
  hb <- has_blocks(D_real)
  res <- list()
  for (tp in c(0, 2, 5, 10)) {
    for (i in seq_len(max(1, nsim %/% 4))) {
      s <- simulate_twostep_once(D_real, tp)
      Ds <- s$D
      sp <- tryCatch(
        SpATS::SpATS(response = "y", genotype = "geno",
                     genotype.as.random = TRUE,
                     spatial = ~ PSANOVA(col, row), fixed = ~ rep,
                     random = if (hb) ~ repblk else NULL, data = Ds,
                     control = list(tolerance = 1e-03, monitoring = 0,
                                    maxit = 200)),
        error = function(e) NULL)
      if (is.null(sp)) next
      r1  <- Ds$y - as.numeric(stats::fitted(sp))
      gco <- sp$coeff[names(sp$coeff) %in% levels(Ds$geno)]
      ge  <- unname(gco[as.character(Ds$geno)]); ge[is.na(ge)] <- 0
      Ds$ystar <- mean(Ds$y, na.rm = TRUE) + ge + r1
      fit <- tryCatch(fit_ige_lme4(Ds), error = function(e) NULL)
      if (is.null(fit)) next
      V <- fit$V; tot <- sum(V, na.rm = TRUE)
      if (!is.finite(tot) || tot <= 0) next
      res[[length(res) + 1]] <- data.table(
        sy_name = sy, true_pct = s$true_pct, target_pct = tp,
        est_pct = 100 * sum(V[c("N", "S", "E", "W")]) / tot,
        est_geno_pct = 100 * V[["Genotype"]] / tot)
    }
  }
  if (!length(res)) return(NULL)
  S <- rbindlist(res)
  out <- S[, .(n_sim = .N,
               true_IGE_pct = mean(true_pct),
               est_IGE_pct_mean = mean(est_pct),
               est_IGE_pct_sd = stats::sd(est_pct),
               bias = mean(est_pct) - mean(true_pct),
               relative_bias_pct = 100 * (mean(est_pct) - mean(true_pct)) /
                                   pmax(1e-9, mean(true_pct)),
               est_geno_pct_mean = mean(est_geno_pct)),
           by = target_pct]
  fwrite(S,   file.path(out_dir, paste0("R4C02_sim_raw_", sy, ".csv")))
  fwrite(out, file.path(out_dir, paste0("R4C02_sim_summary_", sy, ".csv")))
  out[, sy_name := sy]
  out[]
}

# Joint single-stage fit: spline as a fixed tensor-product B-spline basis,
# genotype and the four neighbour effects as random, all estimated together.
# This is the model the two-step procedure approximates, fitted directly.
reviewer_R4C02_joint <- function(D, sy, out_dir, nseg = 6) {
  if (!requireNamespace("splines", quietly = TRUE)) return(NULL)
  ok <- tryCatch({
    bx <- splines::bs(D$col, df = max(4, nseg), intercept = FALSE)
    by <- splines::bs(D$row, df = max(4, nseg), intercept = FALSE)
    TT <- do.call(cbind, lapply(seq_len(ncol(bx)),
                                function(j) bx[, j] * by))
    colnames(TT) <- paste0("sp", seq_len(ncol(TT)))
    Dj <- cbind(D, as.data.frame(TT))
    f  <- stats::as.formula(paste(
      "y ~", paste(colnames(TT), collapse = " + "),
      "+ (1|geno) + (1|genoN) + (1|genoS) + (1|genoE) + (1|genoW)"))
    m <- lme4::lmer(f, data = Dj, REML = TRUE,
                    control = lme4::lmerControl(check.conv.singular = "ignore",
                                                calc.derivs = FALSE))
    vc <- as.data.frame(lme4::VarCorr(m))
    gv <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v[1] else 0 }
    V <- c(Genotype = gv("geno"), N = gv("genoN"), S = gv("genoS"),
           E = gv("genoE"), W = gv("genoW"), Residual = gv("Residual"))
    tot <- sum(V)
    data.table(sy_name = sy, engine = "joint one-stage (lme4 + fixed tensor B-spline)",
               pct_geno = 100 * V[["Genotype"]] / tot,
               pct_IGE_N = 100 * V[["N"]] / tot, pct_IGE_S = 100 * V[["S"]] / tot,
               pct_IGE_E = 100 * V[["E"]] / tot, pct_IGE_W = 100 * V[["W"]] / tot,
               pct_IGE_total = 100 * sum(V[c("N","S","E","W")]) / tot,
               pct_residual = 100 * V[["Residual"]] / tot)
  }, error = function(e) { say("     joint fit failed: ", conditionMessage(e)); NULL })
  ok
}

# -----------------------------------------------------------------------------
# R4-J02  Bootstrap intervals
# -----------------------------------------------------------------------------
# Nonparametric bootstrap over GENOTYPES (the unit that carries the genetic
# signal), refitting the second step each time. Percentile intervals are
# reported. Genotype resampling, rather than plot resampling, preserves the
# neighbour structure within a resampled genotype's plots.
reviewer_R4J02_ige <- function(D, sy, nboot = REV_NBOOT) {
  if (nboot < 20) return(NULL)
  set.seed(REV_SEED)
  gl <- levels(D$geno); ng <- length(gl)
  keep <- c("Genotype", "N", "S", "E", "W", "Residual")
  B <- matrix(NA_real_, nrow = nboot, ncol = length(keep),
              dimnames = list(NULL, keep))
  for (b in seq_len(nboot)) {
    gs <- sample(gl, ng, replace = TRUE)
    idx <- unlist(lapply(gs, function(g) which(D$geno == g)))
    Db <- D[idx, , drop = FALSE]
    if (nrow(Db) < 20) next
    Db$geno <- factor(as.character(Db$geno))
    fit <- tryCatch(fit_ige_lme4(Db), error = function(e) NULL)
    if (is.null(fit)) next
    V <- fit$V; tot <- sum(V, na.rm = TRUE)
    if (!is.finite(tot) || tot <= 0) next
    B[b, ] <- 100 * V[keep] / tot
  }
  B <- B[stats::complete.cases(B), , drop = FALSE]
  if (!nrow(B)) return(NULL)
  data.table(sy_name = sy, component = keep, n_boot = nrow(B),
             mean = apply(B, 2, mean),
             lwr95 = apply(B, 2, stats::quantile, 0.025),
             upr95 = apply(B, 2, stats::quantile, 0.975))
}

# Bootstrap intervals for the trial-level efficiency metrics
reviewer_R4J02_eff <- function(dd, nboot = max(60, REV_NBOOT %/% 4)) {
  set.seed(REV_SEED)
  D <- build_frame(dd)
  gl <- levels(D$geno); ng <- length(gl)
  out <- matrix(NA_real_, nrow = nboot, ncol = 3,
                dimnames = list(NULL, c("RE", "dH2", "res_red")))
  for (b in seq_len(nboot)) {
    gs <- sample(gl, ng, replace = TRUE)
    idx <- unlist(lapply(gs, function(g) which(D$geno == g)))
    Db <- droplevels(D[idx, , drop = FALSE])
    r <- tryCatch(fit_one_trial(Db), error = function(e) list(ok = FALSE))
    if (!isTRUE(r$ok)) next
    out[b, ] <- c(r$metrics$RE, r$metrics$dH2, r$metrics$res_red)
  }
  out <- out[stats::complete.cases(out), , drop = FALSE]
  if (!nrow(out)) return(NULL)
  data.table(metric = colnames(out), n_boot = nrow(out),
             mean = apply(out, 2, mean),
             lwr95 = apply(out, 2, stats::quantile, 0.025),
             upr95 = apply(out, 2, stats::quantile, 0.975))
}

# -----------------------------------------------------------------------------
# R3-N01  Sensitivity to the spline segment rule
# -----------------------------------------------------------------------------
reviewer_R3N01 <- function(D, sy, out_dir, fracs = REV_NSEG) {
  hb <- has_blocks(D); rows <- list()
  for (fr in fracs) {
    nx <- max(4, 2 * ceiling(fr * length(unique(D$col)) / 2))
    ny <- max(4, 2 * ceiling(fr * length(unique(D$row)) / 2))
    sp <- tryCatch(
      SpATS::SpATS(response = "y", genotype = "geno",
                   genotype.as.random = TRUE,
                   spatial = ~ PSANOVA(col, row, nseg = c(nx, ny)),
                   fixed = ~ rep, random = if (hb) ~ repblk else NULL,
                   data = D,
                   control = list(tolerance = 1e-03, monitoring = 0,
                                  maxit = 200)),
      error = function(e) NULL)
    if (is.null(sp)) next
    H2 <- tryCatch(as.numeric(SpATS::getHeritability(sp)),
                   error = function(e) NA_real_)
    rv <- D$y - as.numeric(stats::fitted(sp))
    mi <- morans_I(rv, D$xx, D$yy, nperm = 199)
    fs <- fit_stats(D$y, as.numeric(stats::fitted(sp)))
    # rerun the two-step IGE at this smoothness to show its leverage on the
    # competition estimate, which is the reviewer's actual concern
    gco <- sp$coeff[names(sp$coeff) %in% levels(D$geno)]
    ge  <- unname(gco[as.character(D$geno)]); ge[is.na(ge)] <- 0
    D2 <- copy(D); D2$ystar <- mean(D$y, na.rm = TRUE) + ge + rv
    D2 <- add_neighbours(D2)
    ig <- tryCatch(fit_ige_lme4(D2), error = function(e) NULL)
    pct_ige <- if (is.null(ig)) NA_real_ else
      100 * sum(ig$V[c("N","S","E","W")]) / sum(ig$V)
    rows[[length(rows) + 1]] <- data.table(
      sy_name = sy, seg_fraction = fr, nseg_col = nx, nseg_row = ny,
      H2 = H2, RMSE = fs$RMSE, R2 = fs$R2,
      moran_I = mi$I, moran_p = mi$p, pct_IGE_total = pct_ige)
  }
  if (!length(rows)) return(NULL)
  S <- rbindlist(rows)
  fwrite(S, file.path(out_dir, paste0("R3N01_nseg_sensitivity_", sy, ".csv")))
  S
}

# -----------------------------------------------------------------------------
# R3-J03  Design-effect variances under Model 2
# -----------------------------------------------------------------------------
# Adequacy criterion (ii) claims the IGE terms do not inflate the design
# variances. That claim needs the design variances, so Model 2 is refitted
# WITH replicate and block terms retained. If y* has genuinely removed them
# they should return at or near zero, which is itself the evidence for
# criterion (ii) and also settles the Equation (2) ambiguity raised in R3-C01.
reviewer_R3J03 <- function(D, sy) {
  f <- ystar ~ 1 + (1|geno) + (1|genoN) + (1|genoS) + (1|genoE) + (1|genoW) +
       (1|rep) + (1|repblk)
  m <- tryCatch(
    lme4::lmer(f, data = D, REML = TRUE,
               control = lme4::lmerControl(check.conv.singular = "ignore",
                                           calc.derivs = FALSE)),
    error = function(e) NULL)
  if (is.null(m)) return(NULL)
  vc <- as.data.frame(lme4::VarCorr(m))
  gv <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v[1] else 0 }
  V <- c(Genotype = gv("geno"), N = gv("genoN"), S = gv("genoS"),
         E = gv("genoE"), W = gv("genoW"),
         Replicate = gv("rep"), Block = gv("repblk"), Residual = gv("Residual"))
  tot <- sum(V)
  data.table(sy_name = sy, component = names(V), variance = as.numeric(V),
             pct_of_total = 100 * as.numeric(V) / tot,
             at_boundary = as.numeric(V) < 1)
}

# -----------------------------------------------------------------------------
# R5-S01  Selection-set overlap, unadjusted vs spatially corrected
# -----------------------------------------------------------------------------
reviewer_R5S01 <- function(D, sy, blup_spatial) {
  m0 <- tryCatch(
    lme4::lmer(y ~ 1 + (1 | geno), data = D, REML = TRUE,
               control = lme4::lmerControl(check.conv.singular = "ignore",
                                           calc.derivs = FALSE)),
    error = function(e) NULL)
  if (is.null(m0)) return(NULL)
  br <- lme4::ranef(m0)$geno
  b_raw <- data.frame(geno = rownames(br), blup = br[[1]])
  ov <- selection_overlap(b_raw, blup_spatial, SEL_TOP_FRAC)
  data.table(sy_name = sy, comparison = "unadjusted (rung 1) vs SpATS (Model 1)",
             n_geno_common = ov$n, n_selected = ov$k,
             overlap_top20 = ov$overlap, spearman_rank = ov$spearman,
             n_dropped = length(ov$dropped), n_added = length(ov$added),
             dropped = paste(ov$dropped, collapse = ";"),
             added = paste(ov$added, collapse = ";"))
}

# -----------------------------------------------------------------------------
# R3-J02 / R4-J01  Aggregation transparency
# -----------------------------------------------------------------------------
reviewer_R3J02 <- function(S) {
  if (!nrow(S)) return(NULL)
  S[, .(n_trials = .N,
        trials = paste(sort(as.character(Trial)), collapse = ", "),
        median_RE = stats::median(RE, na.rm = TRUE),
        min_RE = min(RE, na.rm = TRUE), max_RE = max(RE, na.rm = TRUE),
        median_dH2 = stats::median(dH2, na.rm = TRUE)), by = Class]
}

reviewer_R4J01 <- function(L, dec, M) {
  # (a) trial-level medians, the basis of the "3.5 times" statement
  a <- data.table(
    aggregation = "trial-level median (n = 21 trials)",
    RE_blocking = stats::median(dec$RE_blocking, na.rm = TRUE),
    RE_spatial  = stats::median(dec$RE_spatial,  na.rm = TRUE),
    RE_total    = stats::median(dec$RE_total,    na.rm = TRUE),
    dH2_blocking = stats::median(dec$dH2_blocking, na.rm = TRUE),
    dH2_spatial  = stats::median(dec$dH2_spatial,  na.rm = TRUE))
  # (b) plot-weighted pooled ladder, the basis of the pooled row of Figure 3
  np <- M[, .(sy_name, n_plots)]
  LW <- merge(L, np, by = "sy_name", all.x = TRUE)
  LW[is.na(n_plots), n_plots := 1]
  wm <- function(v, w) sum(v * w, na.rm = TRUE) / sum(w[is.finite(v)], na.rm = TRUE)
  P <- LW[, .(H2 = wm(H2, n_plots), PEV = wm(meanPEV, n_plots)), by = rung]
  setorder(P, rung)
  g <- function(i, col) as.numeric(P[[col]][i])
  b <- data.table(
    aggregation = "plot-weighted pooled across site-years",
    RE_blocking = g(1, "PEV") / g(3, "PEV"),
    RE_spatial  = g(3, "PEV") / g(4, "PEV"),
    RE_total    = g(1, "PEV") / g(4, "PEV"),
    dH2_blocking = g(3, "H2") - g(1, "H2"),
    dH2_spatial  = g(4, "H2") - g(3, "H2"))
  rbind(a, b)
}

# -----------------------------------------------------------------------------
# Driver
# -----------------------------------------------------------------------------
module_R <- function(dt, out, A = NULL, B = NULL, C = NULL) {
  hr("="); say("MODULE R — reviewer-response analyses"); hr("=")
  d_R <- file.path(out, "R_reviewer_response")
  dir.create(d_R, showWarnings = FALSE, recursive = TRUE)

  sys <- sort(unique(dt$sy))
  lrt <- list(); sim <- list(); jnt <- list(); bts <- list()
  sen <- list(); dsg <- list(); ovr <- list()

  for (s in sys) {
    say("  [", s, "]")
    D <- build_frame(dt[sy == s])
    if (nrow(D) < 20 || nlevels(D$geno) < 5) next
    hb <- has_blocks(D)

    sp <- if (!is.null(A) && !is.null(A$fits[[s]])) A$fits[[s]]$fit else
      tryCatch(SpATS::SpATS(response = "y", genotype = "geno",
                 genotype.as.random = TRUE, spatial = ~ PSANOVA(col, row),
                 fixed = ~ rep, random = if (hb) ~ repblk else NULL, data = D,
                 control = list(tolerance = 1e-03, monitoring = 0, maxit = 250)),
               error = function(e) NULL)
    if (is.null(sp)) next
    if (!is.null(A) && !is.null(A$fits[[s]])) D <- A$fits[[s]]$D

    r1  <- D$y - as.numeric(stats::fitted(sp))
    gco <- sp$coeff[names(sp$coeff) %in% levels(D$geno)]
    ge  <- unname(gco[as.character(D$geno)]); ge[is.na(ge)] <- 0
    D$ystar <- mean(D$y, na.rm = TRUE) + ge + r1
    D <- add_neighbours(D)

    say("    R4-C03 boundary LRTs ...")
    lrt[[s]] <- reviewer_R4C03(D, s, d_R)
    say("    R3-J03 design variances under Model 2 ...")
    dsg[[s]] <- reviewer_R3J03(D, s)
    say("    R4-J02 bootstrap intervals ...")
    bts[[s]] <- reviewer_R4J02_ige(D, s)
    say("    R3-N01 spline-smoothness sensitivity ...")
    sen[[s]] <- reviewer_R3N01(D, s, d_R)
    say("    R5-S01 unadjusted-vs-spatial selection overlap ...")
    b1 <- if (!is.null(A) && !is.null(A$blups[[s]]))
            as.data.frame(A$blups[[s]][, .(geno, blup)]) else
            data.frame(geno = names(gco), blup = as.numeric(gco))
    ovr[[s]] <- reviewer_R5S01(D, s, b1)
    say("    R4-C02 two-step bias simulation ...")
    sim[[s]] <- reviewer_R4C02(D, s, d_R)
    if (isTRUE(REV_JOINT)) {
      say("    R4-C02 joint single-stage refit ...")
      jnt[[s]] <- reviewer_R4C02_joint(D, s, d_R)
    }
  }

  wr <- function(l, nm) {
    if (!length(l)) return(invisible(NULL))
    X <- rbindlist(Filter(Negate(is.null), l), fill = TRUE)
    if (nrow(X)) { fwrite(X, file.path(d_R, nm)); say("  -> ", nm) }
    X
  }
  LRT <- wr(lrt, "R4C03_boundary_LRT.csv")
  DSG <- wr(dsg, "R3J03_model2_design_variances.csv")
  BTS <- wr(bts, "R4J02_bootstrap_IGE_shares.csv")
  SEN <- wr(sen, "R3N01_nseg_sensitivity.csv")
  OVR <- wr(ovr, "R5S01_overlap_raw_vs_spatial.csv")
  SIM <- wr(sim, "R4C02_twostep_bias_simulation.csv")
  JNT <- wr(jnt, "R4C02_joint_onestage_comparison.csv")

  # trial-level bootstrap intervals for the efficiency metrics
  if (!is.null(C) && !is.null(C$summary) && nrow(C$summary) && REV_NBOOT >= 20) {
    say("    R4-J02 trial-level efficiency intervals ...")
    eb <- list()
    for (tn in C$summary$Trial) {
      di <- dt[dt[[DEF$trial]] == tn, ]
      r <- tryCatch(reviewer_R4J02_eff(as.data.frame(di)),
                    error = function(e) NULL)
      if (!is.null(r)) { r[, Trial := tn]; eb[[as.character(tn)]] <- r }
    }
    wr(eb, "R4J02_bootstrap_efficiency.csv")
  }

  # aggregation transparency
  if (!is.null(C) && !is.null(C$summary) && nrow(C$summary)) {
    mc <- reviewer_R3J02(C$summary)
    if (!is.null(mc)) { fwrite(mc, file.path(d_R, "R3J02_marketclass_membership.csv"))
                        say("  -> R3J02_marketclass_membership.csv") }
  }
  if (!is.null(A) && !is.null(A$ladder) && nrow(A$ladder) &&
      !is.null(C) && !is.null(C$decomp) && nrow(C$decomp)) {
    ag <- reviewer_R4J01(A$ladder, C$decomp, A$metrics)
    fwrite(ag, file.path(d_R, "R4J01_aggregation_comparison.csv"))
    say("  -> R4J01_aggregation_comparison.csv")
    print(ag)
  }

  say("\n  Reviewer-response outputs written to: ", d_R)
  list(lrt = LRT, design = DSG, boot = BTS, nseg = SEN,
       overlap_raw = OVR, sim = SIM, joint = JNT, dir = d_R)
}


# =============================================================================
# 10. RUNNER
# =============================================================================

main <- function() {
  t0 <- Sys.time()
  hr("="); say("PAPER 1 — UNIFIED ANALYSIS APPLICATION"); hr("=")

  io <- pick_inputs()
  out <- io$root
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  say("Data  : ", io$path)
  say("Output: ", out)

  dt <- load_data(io$path)
  say("Loaded ", nrow(dt), " plots | ", length(unique(dt$sy)),
      " site-years | ", length(unique(dt[[DEF$trial]])), " trials")

  A <- NULL; B <- NULL; C <- NULL; D <- NULL; E <- NULL
  if (isTRUE(RUN_MODULE_A)) A <- tryCatch(module_A(dt, out),
    error = function(e) { say("MODULE A error: ", conditionMessage(e)); NULL })
  if (isTRUE(RUN_MODULE_B)) B <- tryCatch(module_B(dt, out, A),
    error = function(e) { say("MODULE B error: ", conditionMessage(e)); NULL })
  if (isTRUE(RUN_MODULE_C)) C <- tryCatch(module_C(dt, out),
    error = function(e) { say("MODULE C error: ", conditionMessage(e)); NULL })
  if (isTRUE(RUN_MODULE_D)) D <- tryCatch(module_D(out, A),
    error = function(e) { say("MODULE D error: ", conditionMessage(e)); NULL })
  if (isTRUE(RUN_MODULE_E)) E <- tryCatch(module_E(dt, out),
    error = function(e) { say("MODULE E error: ", conditionMessage(e)); NULL })
  RV <- NULL
  if (isTRUE(RUN_MODULE_R)) RV <- tryCatch(module_R(dt, out, A, B, C),
    error = function(e) { say("MODULE R error: ", conditionMessage(e)); NULL })

  # ---- manuscript-ready combined tables --------------------------------------
  d_MS <- file.path(out, "MANUSCRIPT_TABLES")
  dir.create(d_MS, showWarnings = FALSE, recursive = TRUE)
  if (!is.null(A)) {
    fwrite(A$metrics, file.path(d_MS, "Table3_model1_fit.csv"))
    if (!is.null(A$ladder) && nrow(A$ladder))
      fwrite(A$ladder, file.path(d_MS, "Table3b_ladder_by_site_year.csv"))
  }
  if (!is.null(B)) {
    fwrite(B$partition, file.path(d_MS, "Table4_ige_four_direction.csv"))
    if (nrow(B$overlap))
      fwrite(B$overlap, file.path(d_MS, "Table6_selection_overlap.csv"))
  }
  if (!is.null(C) && nrow(C$summary))
    fwrite(C$summary, file.path(d_MS, "Table5_blocking_efficiency.csv"))
  if (!is.null(C) && !is.null(C$decomp) && nrow(C$decomp))
    fwrite(C$decomp, file.path(d_MS, "Table7_efficiency_decomposition.csv"))

  # ---- run manifest ----------------------------------------------------------
  man <- data.table(
    item = c("run_time", "data_file", "output_root", "R_version",
             "platform", "SpATS_version", "lme4_version",
             "IGE_engine_ACTUALLY_USED", "moran_weights", "moran_nperm",
             "selection_top_frac", "boot_replicates", "sim_replicates",
             "site_years", "trials",
             "moduleA", "moduleB", "moduleC", "moduleD", "moduleE", "moduleR"),
    value = c(format(Sys.time()), io$path, out, R.version.string,
              R.version$platform,
              as.character(utils::packageVersion("SpATS")),
              as.character(utils::packageVersion("lme4")),
              IGE_ENGINE, MORAN_WEIGHTS, as.character(MORAN_NPERM),
              as.character(SEL_TOP_FRAC), as.character(REV_NBOOT),
              as.character(REV_NSIM),
              as.character(length(unique(dt$sy))),
              as.character(length(unique(dt[[DEF$trial]]))),
              if (is.null(A)) "not run" else paste(nrow(A$metrics), "site-years"),
              if (is.null(B)) "not run" else paste(nrow(B$partition), "site-years"),
              if (is.null(C)) "not run" else paste(nrow(C$summary), "trials fitted"),
              if (is.null(D)) "not run" else "ok",
              if (is.null(E)) "not run" else "ok",
              if (is.null(RV)) "not run" else "ok"))
  fwrite(man, file.path(out, "RUN_MANIFEST.csv"))

  hr("="); say("DONE in ", round(as.numeric(difftime(Sys.time(), t0,
                                                     units = "mins")), 1),
               " min")
  say("Manuscript tables: ", d_MS)
  hr("=")
  if (requireNamespace("tcltk", quietly = TRUE))
    try(tcltk::tkmessageBox(title = "Analysis complete",
          message = paste0("All modules finished.\n\nResults:\n", out)),
        silent = TRUE)
  invisible(list(A = A, B = B, C = C, D = D, E = E, R = RV))
}

RESULTS <- main()
