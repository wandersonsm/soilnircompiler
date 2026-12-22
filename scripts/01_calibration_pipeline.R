# =============================================================================
# Calibration transfer from a low-cost NIR sensor (NIRVascan, 900-1700 nm) to a
# reference vis-NIR spectrometer (ASD FieldSpec 4, 350-2500 nm) for predicting
# soil total carbon, total nitrogen, pH (H2O) and plant-available P (P-DL).
#
# Accompanies: Mendes et al., European Journal of Soil Science (revised 2026).
# Data:        https://doi.org/10.5281/zenodo.25522683
#
# Validation:  leave-profile-out split (cLHS on profile-mean PCA scores,
#              stratified by ecosystem); no profile in both cal and val.
# Indices:     1 = DS, 2 = CF global, 3 = CF band-wise (Lucky Bay), 4 = PDS,
#              5 = band-wise affine + low-rank PLS-DS, 6 = RBR
#              (Regularised Band-wise Regression)
# Models:      PLSR (one-standard-error rule) and Cubist; P-DL on sqrt scale
# Extras:      bootstrap CIs, per-ecosystem metrics, native NIRVascan model,
#              SNV / first-derivative baselines, EPO, OSSL v1.3 case study (TC)
# Outputs:     results/tables, results/figs, models/
# =============================================================================


# =============================================================================
# SECTION 0 - CONFIGURATION (edit this block only)
# =============================================================================

# Run from RStudio (the script's folder is detected automatically) or from the
# command line inside the scripts/ folder:  cd scripts && Rscript 01_calibration_pipeline.R
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable() &&
    nzchar(rstudioapi::getActiveDocumentContext()$path)) {
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
}
setwd("../")
cat("Working directory set to:", getwd(), "\n\n")

cfg <- list(
  dir_root    = getwd(),
  wl_min      = 950,
  wl_max      = 1650,
  wl_step     = 5,
  asd_splice  = c(1000, 1800),
  asd_interp  = 10,
  sg_m        = 0,
  sg_p        = 2,
  sg_w        = 11,
  lb_lambda   = 1400,
  cal_frac    = 0.80,
  clhs_iter   = 500,
  random_seed = 42,
  pls_ncomp   = 15,
  cub_folds   = 10,
  cub_repeats = 10,
  n_cores     = NULL,
  # RBR (Index 6) parameters
  rbr_lambda  = NULL    # NULL = auto-select via LOO-CV per band; or set a fixed value e.g. 0.01
)

cfg$dir_data    <- file.path(cfg$dir_root, "data")
cfg$dir_results <- file.path(cfg$dir_root, "results")
cfg$dir_figs    <- file.path(cfg$dir_root, "results", "figs")
cfg$dir_models  <- file.path(cfg$dir_root, "models")
cfg$dir_tables  <- file.path(cfg$dir_root, "results", "tables")

for (d in c(cfg$dir_data, cfg$dir_results, cfg$dir_figs,
            cfg$dir_models, cfg$dir_tables)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

#load(file.path(cfg$dir_root, "scripts", "calibration_pipeline_grouped.RData"))

# =============================================================================
# SECTION 1 - PACKAGES
# =============================================================================

pkgs <- c("dplyr", "tidyr", "readr", "stringr", "tibble",
          "prospectr", "pls", "Cubist", "caret",
          "clhs", "e1071", "cowplot", "gtable",
          "ggplot2", "patchwork", "beepr",
          "parallel", "doParallel", "purrr", "gt", "moments",
          "xfun")

invisible(lapply(pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

n_cores <- if (is.null(cfg$n_cores)) max(1, parallel::detectCores() - 2) else cfg$n_cores
message(sprintf("Using %d parallel cores.", n_cores))


# =============================================================================
# SECTION 2 - HELPER FUNCTIONS
# =============================================================================

# 2.1  Goodness-of-fit ----------------------------------------------------------
goof <- function(observed, predicted, type = "spec") {
  fit  <- lm(observed ~ predicted)
  MEC  <- summary(fit)$adj.r.squared
  RMSE <- sqrt(mean((observed - predicted)^2))
  bias <- mean(predicted) - mean(observed)
  RPD  <- sd(observed) / RMSE
  IQ   <- as.numeric(quantile(observed, 0.75) - quantile(observed, 0.25))
  RPIQ <- IQ / RMSE
  mx <- mean(observed); my <- mean(predicted)
  s2x <- var(observed); s2y <- var(predicted)
  sxy <- mean((observed - mx) * (predicted - my))
  CCC <- 2 * sxy / (s2x + s2y + (mx - my)^2)
  data.frame(MEC  = round(MEC,  3), CCC  = round(CCC,  3),
             RMSE = round(RMSE, 3), bias = round(bias, 3),
             RPD  = round(RPD,  3), RPIQ = round(RPIQ, 3))
}

# 2.2  Publication theme --------------------------------------------------------
theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor  = element_blank(),
      panel.grid.major  = element_line(colour = "grey92", linewidth = 0.3),
      panel.border      = element_rect(colour = "grey40"),
      axis.title        = element_text(size = base_size, colour = "black"),
      axis.text         = element_text(size = base_size - 1, colour = "black"),
      plot.title        = element_text(size = base_size, face = "bold",
                                       hjust = 0, margin = margin(b = 4)),
      legend.background = element_rect(fill = "white", colour = NA),
      legend.key.size   = unit(0.4, "cm"),
      legend.text       = element_text(size = base_size - 1),
      strip.background  = element_rect(fill = "grey95"),
      strip.text        = element_text(size = base_size - 1, face = "bold")
    )
}

# 2.3  Obs vs pred plot ---------------------------------------------------------
obs_pred_plot <- function(pred, obs, title = "", unit = "%", axis_lim = NULL) {
  metrics  <- goof(observed = obs, predicted = pred)
  if (is.null(axis_lim)) {
    rng      <- range(c(obs, pred), na.rm = TRUE)
    axis_lim <- c(floor(rng[1] * 0.95), ceiling(rng[2] * 1.05))
  }
  ax <- axis_lim[1] + 0.05 * diff(axis_lim)
  ay <- axis_lim[2];  dy <- 0.07 * diff(axis_lim)
  ann <- data.frame(
    x = ax, y = ay - (0:4) * dy,
    label = c(sprintf("RMSE = %.3f", metrics$RMSE),
              sprintf("MEC  = %.3f", metrics$MEC),
              sprintf("CCC  = %.3f", metrics$CCC),
              sprintf("bias = %.3f", metrics$bias),
              sprintf("RPIQ = %.3f", metrics$RPIQ))
  )
  ggplot(data.frame(pred = pred, obs = obs), aes(x = pred, y = obs)) +
    geom_point(shape = 16, size = 1.8, colour = "grey30", alpha = 0.75) +
    geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.6) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                colour = "#D62728", linewidth = 0.7, linetype = "dashed") +
    geom_text(data = ann, aes(x = x, y = y, label = label),
              hjust = 0, vjust = 1, size = 2.8, family = "mono") +
    scale_x_continuous(limits = axis_lim, expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = axis_lim, expand = expansion(mult = 0.01)) +
    labs(title = title,
         x = bquote("Predicted (" * .(unit) * ")"),
         y = bquote("Observed ("  * .(unit) * ")")) +
    theme_pub()
}

# 2.4  Spectral pre-processing --------------------------------------------------
preprocess_asd <- function(df, wl, splice = c(1000, 1800), interp = 10,
                            sg_m = 0, sg_p = 2, sg_w = 11) {
  mat <- as.matrix(df[, -1]);  rownames(mat) <- df[[1]]
  mat <- apply(mat, 2, as.numeric);  rownames(mat) <- df[[1]]
  mat_spl <- prospectr::spliceCorrection(mat, wl, splice = splice,
                                          interpol.bands = interp)
  mat_sg  <- prospectr::savitzkyGolay(mat_spl, m = sg_m, p = sg_p, w = sg_w)
  list(orig = data.frame(id = df[[1]], as.data.frame(mat_spl)),
       sg   = data.frame(id = df[[1]], as.data.frame(mat_sg)))
}

preprocess_nirvascan <- function(df, sg_m = 0, sg_p = 2, sg_w = 11) {
  mat <- apply(as.matrix(df[, -1]), 2, as.numeric)
  rownames(mat) <- df[[1]]
  mat_sg <- prospectr::savitzkyGolay(mat, m = sg_m, p = sg_p, w = sg_w)
  list(orig = df,
       sg   = data.frame(id = df[[1]], as.data.frame(mat_sg)))
}

resample_spectra <- function(df, wl_from, wl_to) {
  mat <- apply(as.matrix(df[, -1]), 2, as.numeric)
  colnames(mat) <- wl_from
  mat_rs <- prospectr::resample(mat, wl_from, wl_to, interpol = "spline")
  out <- data.frame(id = df[[1]], as.data.frame(mat_rs))
  colnames(out)[-1] <- as.character(wl_to)
  out
}

# 2.5  Spectral standardisation functions (Indices 1–6) -----------------------

## Index 1: Direct Standardisation (DS)
perform_ds <- function(target_mat, source_mat, intercept = TRUE) {
  X <- if (intercept) cbind(1, source_mat) else source_mat
  B <- qr.solve(X, target_mat)
  list(B = B, intercept = intercept)
}
apply_ds <- function(source_mat, ds_obj) {
  X <- if (ds_obj$intercept) cbind(1, source_mat) else source_mat
  X %*% ds_obj$B
}

## Index 2: Global CF at lambda_ref
perform_cf_global <- function(target_mat, source_mat, wl, lambda_ref = 1400,
                               eps = 1e-8, robust = TRUE) {
  idx        <- which.min(abs(wl - lambda_ref))
  target_ref <- target_mat[, idx];  source_ref <- source_mat[, idx]
  num <- if (robust) median(target_ref, na.rm = TRUE) else mean(target_ref, na.rm = TRUE)
  den <- if (robust) median(source_ref, na.rm = TRUE) else mean(source_ref, na.rm = TRUE)
  if (is.na(den) || abs(den) < eps) stop("CF denominator too small.")
  list(cf = num / den, lambda_ref = lambda_ref, idx = idx, robust = robust)
}
apply_cf_global <- function(source_mat, cf_obj) source_mat * cf_obj$cf

## Index 3: Band-wise CF using Lucky Bay standard
perform_cf_lb <- function(target_lb_vec, source_lb_vec, eps = 1e-8) {
  list(cf_vec = target_lb_vec / pmax(source_lb_vec, eps))
}
apply_cf_lb <- function(source_mat, cf_obj) sweep(source_mat, 2, cf_obj$cf_vec, "*")

## Index 4: Piecewise DS (PDS)
perform_pds <- function(target, source, MWsize = 2, Ncomp = 2) {
  i <- MWsize;  k <- i - 1
  P <- matrix(0, nrow = ncol(target), ncol = ncol(target) - 2 * i + 2)
  Intercept <- numeric(0)
  while (i <= (ncol(target) - k)) {
    fit    <- pls::plsr(target[, i] ~ as.matrix(source[, (i-k):(i+k)]),
                        ncomp = Ncomp, scale = FALSE, method = "oscorespls")
    coef_r <- as.numeric(coef(fit, ncomp = Ncomp, intercept = TRUE))
    Intercept <- c(Intercept, coef_r[1])
    P[(i-k):(i+k), i-k] <- coef_r[-1]
    i <- i + 1
  }
  cat("\n")
  P_full <- cbind(matrix(0, ncol(target), k), P, matrix(0, ncol(target), k))
  Intercept_full <- c(rep(0, k), Intercept, rep(0, k))
  list(P = P_full, Intercept = Intercept_full)
}
apply_pds <- function(source_mat, pds_obj) {
  res <- source_mat %*% pds_obj$P
  sweep(res, 2, pds_obj$Intercept, "+")
}

## Index 5 (revised): Band-wise affine correction + low-rank PLS-DS
# Stage 1 - per-band affine match (removes per-band offset AND gain):
#   S_tilde[,j] = alpha_j + beta_j * S[,j], fit on the paired calibration set.
# Stage 2 - DS fitted by PLS with k << p components (k from calibration CV),
#   applied to the pre-corrected source. Unlike a full-rank OLS DS, a low-rank
#   PLS-DS does NOT absorb the stage-1 correction, so the two stages do
#   complementary work and the free parameters drop from ~p^2 to k*p.
perform_bandwise_affine <- function(target_mat, source_mat) {
  p <- ncol(source_mat); alpha <- numeric(p); beta <- numeric(p)
  for (j in seq_len(p)) {
    xc <- source_mat[, j] - mean(source_mat[, j])
    yc <- target_mat[, j] - mean(target_mat[, j])
    b  <- if (sum(xc^2) > 0) sum(xc * yc) / sum(xc^2) else 0
    beta[j]  <- b
    alpha[j] <- mean(target_mat[, j]) - b * mean(source_mat[, j])
  }
  list(alpha = alpha, beta = beta)
}
apply_bandwise_affine <- function(source_mat, aff)
  sweep(sweep(source_mat, 2, aff$beta, "*"), 2, aff$alpha, "+")

# Low-rank PLS direct standardisation (multivariate target). Components chosen by
# a one-standard-error rule on the mean cross-validated PRESS across response
# bands; falls back to the PRESS minimum.
perform_pls_ds <- function(target_mat, source_corr, ncomp_max = 15) {
  ncomp_max <- max(1L, min(ncomp_max, nrow(source_corr) - 2L, ncol(source_corr)))
  m     <- pls::plsr(target_mat ~ source_corr, ncomp = ncomp_max,
                     validation = "CV", scale = FALSE)
  press <- m$validation$PRESS                 # [n_response x ncomp]
  mp    <- colMeans(press); kmin <- which.min(mp)
  se    <- sd(press[, kmin]) / sqrt(nrow(press))
  k     <- suppressWarnings(min(which(mp <= mp[kmin] + se)))
  if (!is.finite(k) || k < 1) k <- kmin
  list(model = m, ncomp = as.integer(k))
}
apply_pls_ds <- function(source_corr, obj) {
  pr <- stats::predict(obj$model, newdata = source_corr, ncomp = obj$ncomp)
  matrix(as.numeric(pr), nrow = nrow(source_corr))
}

## Index 6: Regularised Band-wise Regression (RBR) — novel method
# Rationale: DS fits ~20,000 parameters simultaneously → massive overfitting.
# RBR fits one Ridge regression per spectral band independently (1 intercept +
# 1 slope each), with Ridge shrinkage controlled by lambda. This gives only
# 282 effective parameters, is sample-specific unlike CF methods, and
# generalises far better than full DS on small paired calibration sets.
# Lambda is selected automatically via leave-one-out CV if not provided.
perform_rbr <- function(target_mat, source_mat, lambda = NULL) {
  
  n_bands <- ncol(target_mat)
  coefs   <- matrix(NA, nrow = 2, ncol = n_bands)  # row 1 = intercept, row 2 = slope
  lambda_used <- numeric(n_bands)
  
  # For a single predictor, Ridge solution is analytic:
  # slope     = sum((x - x_mean)(y - y_mean)) / (sum((x - x_mean)^2) + lambda)
  # intercept = y_mean - slope * x_mean
  # lambda = 0 recovers OLS; larger lambda shrinks slope toward 0.
  
  # Auto-select lambda via LOO-CV on first band if not provided
  if (is.null(lambda)) {
    message("  RBR: selecting lambda via LOO-CV on band 1...")
    y_cv <- target_mat[, 1]
    x_cv <- source_mat[, 1]
    lambdas  <- 10^seq(-4, 1, length.out = 30)
    rmse_cv  <- sapply(lambdas, function(lam) {
      n     <- length(y_cv)
      xc    <- x_cv - mean(x_cv);  yc <- y_cv - mean(y_cv)
      denom <- sum(xc^2) + lam
      # LOO residuals via hat matrix shortcut
      h     <- xc^2 / denom
      slope <- sum(xc * yc) / denom
      resid <- yc - slope * xc
      sqrt(mean((resid / (1 - h))^2))
    })
    lambda <- lambdas[which.min(rmse_cv)]
    message(sprintf("  RBR: optimal lambda = %.5f", lambda))
  }
  
  for (j in seq_len(n_bands)) {
    y      <- target_mat[, j]
    x      <- source_mat[, j]
    xc     <- x - mean(x);  yc <- y - mean(y)
    slope  <- sum(xc * yc) / (sum(xc^2) + lambda)
    interc <- mean(y) - slope * mean(x)
    coefs[1, j]    <- interc
    coefs[2, j]    <- slope
    lambda_used[j] <- lambda
    if (j %% 20 == 0 || j == n_bands)
      cat("\r  RBR progress:", round(j / n_bands * 100), "%")
  }
  cat("\n")
  
  list(coefs       = coefs,
       lambda_used = lambda_used,
       lambda_mean = mean(lambda_used))
}

apply_rbr <- function(source_mat, rbr_obj) {
  # Apply band-wise: corrected[i,j] = intercept[j] + slope[j] * source[i,j]
  out <- sweep(source_mat, 2, rbr_obj$coefs[2, ], "*")   # multiply by slopes
  out <- sweep(out,        2, rbr_obj$coefs[1, ], "+")   # add intercepts
  out
}

## RBR diagnostic plot: fitted slopes and intercepts per band
plot_rbr_coefs <- function(rbr_obj, wl) {
  data.frame(
    wavelength = wl,
    Intercept  = rbr_obj$coefs[1, ],
    Slope      = rbr_obj$coefs[2, ],
    Lambda     = rbr_obj$lambda_used
  ) %>%
    tidyr::pivot_longer(-wavelength, names_to = "parameter", values_to = "value") %>%
    mutate(parameter = factor(parameter, levels = c("Slope", "Intercept", "Lambda"))) %>%
    ggplot(aes(x = wavelength, y = value)) +
    geom_line(colour = "#C0392B", linewidth = 0.6) +
    geom_hline(data = data.frame(parameter = factor(c("Slope","Intercept","Lambda"),
                                                     levels = c("Slope","Intercept","Lambda")),
                                  yint = c(1, 0, NA)),
               aes(yintercept = yint), colour = "grey50",
               linetype = "dotted", linewidth = 0.4, na.rm = TRUE) +
    facet_wrap(~parameter, scales = "free_y", ncol = 1) +
    scale_x_continuous(breaks = seq(950, 1650, 100),
                       expand = expansion(mult = 0.01)) +
    labs(x = "Wavelength (nm)", y = "Value",
         title    = "Index 6 – RBR: band-wise Ridge regression coefficients",
         subtitle = sprintf("Mean lambda = %.4f | Slope ~1 and Intercept ~0 = good alignment",
                            rbr_obj$lambda_mean)) +
    theme_pub(base_size = 10) +
    theme(strip.text = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1))
}

# 2.6  Model fitting ------------------------------------------------------------
fit_plsr <- function(x_cal, y_cal, ncomp = 15, n_cores = 1) {
  df  <- data.frame(y = y_cal, x_cal)
  cl  <- parallel::makeCluster(n_cores, type = "PSOCK")
  pls::pls.options(parallel = cl)
  m   <- pls::plsr(y ~ ., ncomp = ncomp, data = df,
                   validation = "CV", scale = FALSE)
  parallel::stopCluster(cl)
  # C16: parsimonious one-standard-error component selection (fallback: min PRESS)
  ncomp_opt <- tryCatch(pls::selectNcomp(m, method = "onesigma", validation = "CV"),
                        error = function(e) NA_integer_)
  if (is.na(ncomp_opt) || ncomp_opt < 1) ncomp_opt <- which.min(m$validation$PRESS[1, ])
  list(model = m, ncomp_opt = ncomp_opt)
}
predict_plsr <- function(fit_obj, x_new) {
  as.numeric(stats::predict(fit_obj$model, newdata = x_new,
                            ncomp = fit_obj$ncomp_opt)[, 1, 1])
}
fit_cubist <- function(x_cal, y_cal, folds = 10, repeats = 10) {
  ctrl <- caret::trainControl(method = "repeatedcv",
                              number = folds, repeats = repeats)
  grid <- expand.grid(committees = c(1, 5, 10, 20, 50, 100),
                      neighbors  = c(0, 1, 5, 9))
  caret::train(x = as.data.frame(x_cal), y = y_cal, method = "cubist",
               trControl = ctrl, tuneGrid = grid)
}
predict_cubist <- function(fit_obj, x_new) {
  as.numeric(stats::predict(fit_obj, newdata = as.data.frame(x_new)))
}


# =============================================================================
# SECTION 3 - DATA IMPORT
# =============================================================================

soil <- read.csv(file.path(cfg$dir_data, "db_soil_analysis_all.csv"),
                 stringsAsFactors = FALSE) %>%
  dplyr::mutate(across(c(country, landuse), as.factor))
message(sprintf("  Soil data: %d observations, %d variables", nrow(soil), ncol(soil)))

summary(soil)

# Exporting table for publication
vars_to_summarise <- c("tc.perc", "tn.perc", "ph.water", "p.dl.mg_100g_ok")

var_labels <- c(
  tc.perc      = "Total carbon (%)",
  tn.perc      = "Total nitrogen (%)",
  ph.water     = "pH (H\u2082O)",
  p.dl.mg_100g_ok = "Available P (mg 100 g\u207B\u00B9, DL)"
)

compute_stats <- function(x) {
  x <- x[!is.na(x)]
  n <- length(x)
  # Shapiro-Wilk requires 3–5000 obs; guard against edge cases
  sw_p <- if (n >= 3 && n <= 5000) shapiro.test(x)$p.value else NA_real_
  tibble(
    n        = n,
    mean     = mean(x),
    sd       = sd(x),
    median   = median(x),
    min      = min(x),
    max      = max(x),
    iqr      = IQR(x),
    cv_pct   = 100 * sd(x) / mean(x),
    skewness = moments::skewness(x),
    kurtosis = moments::kurtosis(x),   # note: this is NOT excess kurtosis (normal = 3, not 0)
    shapiro_p = sw_p
  )
}

desc_stats <- soil %>%
  select(landuse, all_of(vars_to_summarise)) %>%
  pivot_longer(-landuse, names_to = "variable", values_to = "value") %>%
  group_by(landuse, variable) %>%
  summarise(compute_stats(value), .groups = "drop") %>%
  mutate(variable = factor(variable, levels = vars_to_summarise, labels = var_labels[vars_to_summarise])) %>%
  arrange(variable, landuse)

overall_stats <- soil %>%
  select(all_of(vars_to_summarise)) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "value") %>%
  group_by(variable) %>%
  summarise(compute_stats(value), .groups = "drop") %>%
  mutate(
    landuse  = "Overall",
    variable = factor(variable, levels = vars_to_summarise, labels = var_labels[vars_to_summarise])
  ) %>%
  relocate(landuse, .before = variable)

table_data <- bind_rows(desc_stats, overall_stats) %>%
  arrange(variable, factor(landuse, levels = c("grasslands", "peatlands", "Overall")))

# Build the gt table
gt_table <- table_data %>%
  group_by(variable) %>%
  gt(rowname_col = "landuse") %>%
  fmt_number(columns = c(mean, sd, median, min, max, iqr), decimals = 2) %>%
  fmt_number(columns = c(cv_pct), decimals = 1) %>%
  fmt_number(columns = c(skewness, kurtosis), decimals = 2) %>%
  fmt(columns = shapiro_p, fns = function(x) ifelse(x < 0.001, "<0.001", sprintf("%.3f", x))) %>%
  fmt_number(columns = n, decimals = 0) %>%
  cols_label(
    n         = "n",
    mean      = "Mean",
    sd        = "SD",
    median    = "Median",
    min       = "Min",
    max       = "Max",
    iqr       = "IQR",
    cv_pct    = "CV (%)",
    skewness  = "Skewness",
    kurtosis  = "Kurtosis",
    shapiro_p = "Shapiro-Wilk p"
  ) %>%
  cols_align(align = "center", columns = everything()) %>%
  tab_stubhead(label = "Land use") %>%
  tab_header(title = "Descriptive statistics of soil properties by land use") %>%
  tab_source_note(
    source_note = "TC = total carbon; TN = total nitrogen; P (DL) = plant-available phosphorus by Double Lactate extraction. IQR = interquartile range; CV = coefficient of variation. Kurtosis reported as the raw (Pearson) statistic, where 3 indicates a mesokurtic (normal-like) distribution. Shapiro-Wilk p < 0.05 indicates significant departure from normality. Reference analyses performed at the ZALF Central Laboratory, M\u00fcncheberg, Germany."
  ) %>%
  tab_options(table.font.size = px(11), heading.align = "center")

gt_table

class(gt_table)

# Export to Word
gtsave(gt_table, file.path(cfg$dir_tables, "soil_table.docx"))

# End of this part
asd_raw <- read.csv(file.path(cfg$dir_data, "asd_vnir_raw_all.csv"),
                    stringsAsFactors = FALSE)
colnames(asd_raw)[1] <- "id"
colnames(asd_raw)     <- gsub("X", "", colnames(asd_raw))
asd_raw$id            <- as.numeric(gsub("sample_|\\.asd", "", asd_raw$id))
asd_wl                <- as.numeric(colnames(asd_raw)[-1])
message(sprintf("  ASD: %d samples, %d bands (%.0f–%.0f nm)",
                nrow(asd_raw), length(asd_wl), min(asd_wl), max(asd_wl)))

nirv_raw <- read.csv(file.path(cfg$dir_data, "isc_nir_raw_all.csv"),
                     stringsAsFactors = FALSE)
colnames(nirv_raw) <- gsub("X", "", colnames(nirv_raw))
nirv_wl            <- as.numeric(colnames(nirv_raw)[-1])
message(sprintf("  NIRVascan: %d samples, %d bands (%.0f–%.0f nm)",
                nrow(nirv_raw), length(nirv_wl), min(nirv_wl), max(nirv_wl)))


# =============================================================================
# SECTION 4 - SPECTRAL PRE-PROCESSING
# =============================================================================

wl_target <- seq(cfg$wl_min, cfg$wl_max, by = cfg$wl_step)

asd_pp    <- preprocess_asd(asd_raw, asd_wl, splice = cfg$asd_splice,
                             interp = cfg$asd_interp,
                             sg_m = cfg$sg_m, sg_p = cfg$sg_p, sg_w = cfg$sg_w)

asd_nir_orig <- resample_spectra(asd_pp$orig, asd_wl, wl_target)
wl_sg_asd    <- as.numeric(gsub("X", "", colnames(asd_pp$sg)[-1]))
asd_nir_sg   <- resample_spectra(asd_pp$sg, wl_sg_asd, wl_target)

nirv_pp      <- preprocess_nirvascan(nirv_raw, sg_m = cfg$sg_m,
                                      sg_p = cfg$sg_p, sg_w = cfg$sg_w)
nirv_nir_orig <- resample_spectra(nirv_pp$orig, nirv_wl, wl_target)
lb_id <- min(nirv_nir_orig$id)   # Lucky Bay standard id — define once, used throughout
wl_sg_nirv    <- as.numeric(gsub("X", "", colnames(nirv_pp$sg)[-1]))
nirv_nir_sg   <- resample_spectra(nirv_pp$sg, wl_sg_nirv, wl_target)

message("  Pre-processing complete.")

# --- Spectral plots (Section 4) ---
ggsave(file.path(cfg$dir_figs, "asd_spectra.png"),
  bind_rows(
    asd_pp$orig %>% filter(!is.na(id)) %>% mutate(pp = "Original (splice corrected)"),
    asd_pp$sg   %>% filter(!is.na(id)) %>% mutate(pp = "Savitzky-Golay smoothed")
  ) %>%
    pivot_longer(-c(id, pp), names_to = "wl", values_to = "ref") %>%
    mutate(wl = as.numeric(gsub("X", "", wl))) %>% filter(!is.na(wl)) %>%
    group_by(pp, wl) %>%
    summarise(mn = mean(ref, na.rm=T), lo = min(ref, na.rm=T),
              hi = max(ref, na.rm=T), .groups="drop") %>%
    mutate(pp = factor(pp, levels = c("Original (splice corrected)",
                                      "Savitzky-Golay smoothed"))) %>%
    ggplot(aes(x = wl)) +
    geom_ribbon(aes(ymin=lo, ymax=hi), fill="grey60", alpha=0.25) +
    geom_line(aes(y=mn), colour="black", linewidth=0.55) +
    facet_wrap(~pp, ncol=2, scales="free_y") +
    scale_x_continuous(breaks=seq(400,2500,200), expand=expansion(mult=0.01)) +
    labs(x="Wavelength (nm)", y="Reflectance Factor",
         title="ASD vis-NIR spectra (400\u20132450 nm)",
         subtitle="Mean (solid line) \u00b1 full range (shaded ribbon); n = 253 soil samples") +
    theme_pub(11) + theme(axis.text.x=element_text(angle=45, hjust=1)),
  width=10, height=5, dpi=300, units="in")

ggsave(file.path(cfg$dir_figs, "asd_vs_nirvascan_spectra.png"),
  bind_rows(
    asd_nir_orig  %>% filter(!is.na(id)) %>% mutate(instrument="ASD",       pp="No pre-processing"),
    nirv_nir_orig %>% filter(!is.na(id)) %>% mutate(instrument="NIRVascan", pp="No pre-processing"),
    asd_nir_sg    %>% filter(!is.na(id)) %>% mutate(instrument="ASD",       pp="Savitzky-Golay"),
    nirv_nir_sg   %>% filter(!is.na(id)) %>% mutate(instrument="NIRVascan", pp="Savitzky-Golay")
  ) %>%
    pivot_longer(-c(id,instrument,pp), names_to="wl", values_to="ref") %>%
    mutate(wl=as.numeric(gsub("X","",wl))) %>% filter(!is.na(wl)) %>%
    mutate(instrument=factor(instrument,levels=c("ASD","NIRVascan")),
           pp=factor(pp,levels=c("No pre-processing","Savitzky-Golay"))) %>%
    group_by(instrument,pp,wl) %>%
    summarise(mn=mean(ref,na.rm=T), lo=min(ref,na.rm=T),
              hi=max(ref,na.rm=T), .groups="drop") %>%
    ggplot(aes(x=wl)) +
    geom_ribbon(aes(ymin=lo,ymax=hi), fill="grey60", alpha=0.25) +
    geom_line(aes(y=mn), colour="black", linewidth=0.55) +
    facet_grid(pp~instrument, scales="free_y") +
    scale_x_continuous(breaks=seq(950,1650,100), expand=expansion(mult=0.01)) +
    labs(x="Wavelength (nm)", y="Reflectance Factor",
         title="Resampled NIR spectra: ASD vs. NIRVascan (950\u20131650 nm, 5 nm)",
         subtitle="Mean (solid line) \u00b1 full range (shaded ribbon); n = 254") +
    theme_pub(11) + theme(axis.text.x=element_text(angle=45, hjust=1)),
  width=10, height=5, dpi=300, units="in")

message("  Section 4 plots saved.")

# ---- Helper: summarise — filter NAs that cause ribbon gaps -----------------
# (a) asd_pp$orig    → still has 350-399 & 2451-2500 nm noise → ADD wl filter
# (b) asd_pp$sg      → same issue → ADD wl filter
# (c) nirv_pp$orig   → still has 900-949 & 1651-1700 nm noise → use nirv_nir_orig
# (d) nirv_pp$sg     → same issue → use nirv_nir_sg
# (e) asd_nir_orig   → already 950-1650 nm, 5 nm ✓
# (f) asd_nir_sg     → already 950-1650 nm, 5 nm ✓

# Updated spec_to_long with optional wavelength range filter
spec_to_long <- function(df, wl_min = -Inf, wl_max = Inf) {
  df %>%
    dplyr::filter(!is.na(id), id != lb_id) %>%
    tidyr::pivot_longer(-id, names_to = "wl", values_to = "ref") %>%
    dplyr::mutate(wl = as.numeric(gsub("X", "", wl))) %>%
    dplyr::filter(!is.na(wl), !is.na(ref),
                  wl >= wl_min, wl <= wl_max) %>%   # <-- trim noisy edges
    dplyr::group_by(wl) %>%
    dplyr::summarise(mn = mean(ref, na.rm = TRUE),
                     lo = min(ref,  na.rm = TRUE),
                     hi = max(ref,  na.rm = TRUE),
                     .groups = "drop") %>%
    dplyr::filter(is.finite(mn), is.finite(lo), is.finite(hi))
}

# (a) ASD splice corrected — trim to 400-2450 nm
s_asd_orig   <- spec_to_long(asd_pp$orig,   wl_min = 400, wl_max = 2450)

# (b) ASD Savitzky-Golay — trim to 400-2450 nm
s_asd_sg     <- spec_to_long(asd_pp$sg,     wl_min = 400, wl_max = 2450)

# (c) NIRVascan original — use resampled object (already 950-1650 nm, 5 nm)
s_nirv_orig  <- spec_to_long(nirv_nir_orig, wl_min = 950, wl_max = 1650)

# (d) NIRVascan Savitzky-Golay — use resampled SG object (already 950-1650 nm, 5 nm)
s_nirv_sg    <- spec_to_long(nirv_nir_sg,   wl_min = 950, wl_max = 1650)

# (e) ASD NIR splice corrected — already 950-1650 nm, 5 nm
s_asd_5nm    <- spec_to_long(asd_nir_orig,  wl_min = 950, wl_max = 1650)

# (f) ASD NIR Savitzky-Golay — already 950-1650 nm, 5 nm
s_asd_sg_5nm <- spec_to_long(asd_nir_sg,    wl_min = 950, wl_max = 1650)

# Verify ranges
message(sprintf("(a) ASD orig:     %.0f-%.0f nm", min(s_asd_orig$wl),   max(s_asd_orig$wl)))
message(sprintf("(b) ASD SG:       %.0f-%.0f nm", min(s_asd_sg$wl),     max(s_asd_sg$wl)))
message(sprintf("(c) NIRVascan:    %.0f-%.0f nm", min(s_nirv_orig$wl),  max(s_nirv_orig$wl)))
message(sprintf("(d) NIRVascan SG: %.0f-%.0f nm", min(s_nirv_sg$wl),    max(s_nirv_sg$wl)))
message(sprintf("(e) ASD 5nm:      %.0f-%.0f nm", min(s_asd_5nm$wl),    max(s_asd_5nm$wl)))
message(sprintf("(f) ASD SG 5nm:   %.0f-%.0f nm", min(s_asd_sg_5nm$wl), max(s_asd_sg_5nm$wl)))

# ---- Generic panel builder -------------------------------------------------
make_spec_panel <- function(df, x_breaks, tag, title, y_lim = c(0, 1)) {
  ggplot(df, aes(x = wl)) +
    geom_ribbon(aes(ymin = lo, ymax = hi),
                fill  = "grey60",
                alpha = 0.25,
                na.rm = TRUE) +          # <-- add this
    geom_line(aes(y = mn),
              colour    = "black",
              linewidth = 0.55,
              na.rm     = TRUE) +        # <-- add this
    scale_x_continuous(breaks = x_breaks,
                       expand = expansion(mult = 0.01)) +
    scale_y_continuous(limits = y_lim,
                       expand = expansion(mult = 0.02)) +
    labs(x = "Wavelength (nm)",
         y = "Reflectance Factor",
         tag   = tag,
         title = title) +
    theme_pub(10) +
    theme(
      axis.text.x  = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y  = element_text(size = 8),
      axis.title   = element_text(size = 9),
      plot.tag     = element_text(face = "bold", size = 12),
      plot.title   = element_text(face = "bold", size = 9, hjust = 0.5),
      plot.margin  = margin(6, 10, 6, 6)
    )
}


# ---- ASD panels: full vis-NIR range (400-2450 nm) --------------------------
brk_full <- seq(400, 2500, 200)

pa <- make_spec_panel(s_asd_orig, brk_full, "(a)",
                      "ASD splice corrected (400\u20132450 nm, 1 nm)",
                      y_lim = c(0, 1.2))
pb <- make_spec_panel(s_asd_sg,   brk_full, "(b)",
                      "ASD Savitzky-Golay (400\u20132450 nm, 1 nm)",
                      y_lim = c(0, 1.2))

# ---- NIRVascan + resampled panels: NIR range (950-1650 nm) -----------------
brk_nir  <- seq(950, 1650, 100)
ylim_nir <- c(0, 1)

pc <- make_spec_panel(s_nirv_orig,  brk_nir, "(c)",
                      "NIRVascan original (950\u20131650 nm, 5 nm)")
pd <- make_spec_panel(s_nirv_sg,    brk_nir, "(d)",
                      "NIRVascan Savitzky-Golay (950\u20131650 nm, 5 nm)")
pe <- make_spec_panel(s_asd_5nm,    brk_nir, "(e)",
                      "ASD NIR splice corrected (950\u20131650 nm, 5 nm)")
pf <- make_spec_panel(s_asd_sg_5nm, brk_nir, "(f)",
                      "ASD NIR Savitzky-Golay (950\u20131650 nm, 5 nm)")
#  ^^ was NIRVascan resampled — now correctly ASD NIR SG-filtered
# ---- Common subtitle annotation --------------------------------------------
subtitle_grob <- cowplot::ggdraw() +
  cowplot::draw_label(
    "Mean (solid line) \u00b1 full range (shaded ribbon); n = 253 soil samples",
    fontface = "plain", size = 8.5, colour = "grey40", hjust = 0, x = 0.01
  )

# ---- Assemble 3-row layout -------------------------------------------------
# Row 1: (a) and (b) — full vis-NIR ASD
# Row 2: (c) and (d) — NIRVascan original + SG
# Row 3: (e) and (f) — ASD and NIRVascan both at 5 nm

row1 <- cowplot::plot_grid(pa, pb, ncol = 2, align = "hv", axis = "tblr")
row2 <- cowplot::plot_grid(pc, pd, ncol = 2, align = "hv", axis = "tblr")
row3 <- cowplot::plot_grid(pe, pf, ncol = 2, align = "hv", axis = "tblr")

# Row labels
row1_lab <- cowplot::plot_grid(
  cowplot::ggdraw() + cowplot::draw_label("ASD (400\u20132450 nm)",
                                          fontface = "bold", size = 9, angle = 90),
  row1, ncol = 2, rel_widths = c(0.03, 1))

row2_lab <- cowplot::plot_grid(
  cowplot::ggdraw() + cowplot::draw_label("NIRVascan (950\u20131650 nm)",
                                          fontface = "bold", size = 9, angle = 90),
  row2, ncol = 2, rel_widths = c(0.03, 1))

row3_lab <- cowplot::plot_grid(
  cowplot::ggdraw() + cowplot::draw_label("Resampled NIR (950\u20131650 nm, 5 nm)",
                                          fontface = "bold", size = 9, angle = 90),
  row3, ncol = 2, rel_widths = c(0.03, 1))

fig_spec <- cowplot::plot_grid(
  pa, pb,
  pc, pd,
  pe, pf,
  ncol  = 2,
  align = "hv",
  axis  = "tblr"
)

fig_spec_final <- cowplot::plot_grid(
  cowplot::ggdraw() +
    cowplot::draw_label(
      "Mean (solid line) \u00b1 full range (shaded ribbon); n = 253 soil samples",
      fontface = "plain", colour = "grey40", size = 9, hjust = 0, x = 0.01
    ),
  fig_spec,
  ncol        = 1,
  rel_heights = c(0.03, 1)
)

ggsave(file.path(cfg$dir_figs, "Fig2_spectral_preprocessing.jpeg"),
       fig_spec, width = 11, height = 13, dpi = 300, units = "in")
message("  Fig2 spectral pre-processing saved.")

# =============================================================================
# SECTION 5 - CALIBRATION / VALIDATION SPLIT (cLHS on NIRVascan PCA scores)
# =============================================================================

# Define Lucky Bay ID once — used here and in Section 6
lb_id <- min(nirv_nir_orig$id)   # id = 0 (standard, no lab measurements)

# ---- GROUPED split: leave-profile-out (cLHS at the PROFILE level) ----------
# Whole profiles are assigned to calibration OR validation, so NO profile has
# observations in both sets (addresses reviewer M5). cLHS is run on profile-mean
# NIRVascan PC scores, so the calibration set stays representative while
# respecting profile boundaries. Requires data/profile_map.csv (cols: id, profile).
# The cLHS is STRATIFIED by ecosystem and the number of calibration profiles is
# tuned so validation holds ~(1 - cal_frac) of each ecosystem's SAMPLES
# (US grassland profiles = County + Treatment/Study plot, e.g. Hardee 'Control (1-3)').
set.seed(cfg$random_seed)
nirv_for_clhs <- nirv_nir_orig %>% filter(id != lb_id)   # 253 soil samples
nirv_mat   <- apply(as.matrix(nirv_for_clhs[, -1]), 2, as.numeric)
pca_scores <- prcomp(nirv_mat, scale. = TRUE, center = TRUE)$x[, 1:10]

pmap     <- read.csv(file.path(cfg$dir_data, "profile_map.csv"), stringsAsFactors = FALSE)
prof_vec <- pmap$profile[match(nirv_for_clhs$id, pmap$id)]
if (anyNA(prof_vec))
  prof_vec[is.na(prof_vec)] <- paste0("solo_", nirv_for_clhs$id[is.na(prof_vec)])

prof_df     <- aggregate(pca_scores, by = list(profile = prof_vec), FUN = mean)
prof_size   <- as.integer(table(prof_vec)[prof_df$profile])        # samples per profile

# Ecosystem of each profile (grassland profiles carry the "US_" prefix)
pmap_full <- file.path(cfg$dir_data, "profile_map_full.csv")
if (file.exists(pmap_full)) {
  pf <- read.csv(pmap_full, stringsAsFactors = FALSE)
  prof_eco <- pf$ecosystem[match(prof_df$profile, pf$profile)]
} else prof_eco <- rep(NA_character_, nrow(prof_df))
prof_eco[is.na(prof_eco)] <- ifelse(grepl("^US_", prof_df$profile[is.na(prof_eco)]),
                                    "Grassland", "Peatland")

# Stratified, sample-targeted profile cLHS:
# within each ecosystem, cLHS picks k calibration profiles; k is chosen so that
# the leftover (validation) profiles hold as close as possible to
# (1 - cal_frac) of that ecosystem's SAMPLES (not profiles).
cal_profiles <- character(0)
split_log    <- list()
for (eco in sort(unique(prof_eco))) {
  ie      <- which(prof_eco == eco)
  sc_e    <- as.data.frame(prof_df[ie, -1])
  sz_e    <- prof_size[ie]
  n_e     <- sum(sz_e)
  tgt_val <- round(n_e * (1 - cfg$cal_frac))
  k_hat   <- length(ie) - round(tgt_val / mean(sz_e))
  k_try   <- unique(pmin(pmax(seq(k_hat - 6, k_hat + 6), 2), length(ie) - 1))
  best <- NULL
  for (k in k_try) {
    set.seed(cfg$random_seed + k)
    s     <- clhs::clhs(sc_e, size = k, iter = cfg$clhs_iter, simple = TRUE, progress = FALSE)
    n_val <- n_e - sum(sz_e[s])
    gap   <- abs(n_val - tgt_val)
    if (is.null(best) || gap < best$gap || (gap == best$gap && n_val > best$n_val))
      best <- list(sel = s, k = k, n_val = n_val, gap = gap)
  }
  cal_profiles <- c(cal_profiles, prof_df$profile[ie][best$sel])
  split_log[[eco]] <- data.frame(ecosystem = eco, n_profiles = length(ie),
                                 n_samples = n_e, target_val = tgt_val,
                                 cal_profiles = best$k, val_profiles = length(ie) - best$k,
                                 cal_samples = n_e - best$n_val, val_samples = best$n_val)
  message(sprintf("    %s: %d/%d profiles to cal -> %d cal / %d val samples (target val %d)",
                  eco, best$k, length(ie), n_e - best$n_val, best$n_val, tgt_val))
}
split_log <- do.call(rbind, split_log)
write.csv(split_log, file.path(cfg$dir_tables, "grouped_split_by_ecosystem.csv"), row.names = FALSE)

id_cal <- nirv_for_clhs$id[prof_vec %in% cal_profiles]
id_val <- nirv_for_clhs$id[!(prof_vec %in% cal_profiles)]
n_cal  <- length(id_cal)

.pc <- prof_vec[nirv_for_clhs$id %in% id_cal]; .pv <- prof_vec[nirv_for_clhs$id %in% id_val]
stopifnot(length(intersect(.pc, .pv)) == 0)   # guarantee: no profile straddles
write.csv(data.frame(id = id_cal), file.path(cfg$dir_tables, "grouped_id_cal.csv"), row.names = FALSE)
write.csv(data.frame(id = id_val), file.path(cfg$dir_tables, "grouped_id_val.csv"), row.names = FALSE)
message(sprintf("  GROUPED split (stratified by ecosystem): %d cal / %d val across %d profiles (%d cal profiles, 0 straddling).",
                length(id_cal), length(id_val), nrow(prof_df), length(cal_profiles)))

# Variance explained — computed on same 253-sample matrix
pca_var <- prcomp(nirv_mat, scale. = TRUE, center = TRUE)
var_exp <- round(summary(pca_var)$importance[2, 1:3] * 100, 1)

# PCA plot data — 253 soil samples only
pca_df  <- as.data.frame(pca_scores) %>%
  mutate(id  = nirv_for_clhs$id,
         set = if_else(id %in% id_cal, "Calibration", "Validation"))

pca_plot <- function(df, x, y, var_exp) {
  xi <- as.integer(gsub("PC","",x)); yi <- as.integer(gsub("PC","",y))
  ggplot(df, aes(.data[[x]], .data[[y]], colour=set, shape=set)) +
    geom_point(size=2, alpha=0.8) +
    stat_ellipse(aes(group=set), linewidth=0.5, linetype="dashed") +
    scale_colour_manual(values=c(Calibration="#1B4F72", Validation="#C0392B"), name=NULL) +
    scale_shape_manual(values=c(Calibration=16, Validation=17), name=NULL) +
    labs(x=sprintf("PC%d (%.1f%%)",xi,var_exp[xi]),
         y=sprintf("PC%d (%.1f%%)",yi,var_exp[yi])) +
    theme_pub(11) + theme(legend.position="bottom", legend.key.size=unit(0.4,"cm"))
}

ggsave(file.path(cfg$dir_figs, "pcs_clhs_selection.png"),
       (pca_plot(pca_df,"PC1","PC2",var_exp) + pca_plot(pca_df,"PC1","PC3",var_exp)) +
         plot_layout(guides="collect") +
         plot_annotation(
           title    = "cLHS calibration/validation split",
           subtitle = sprintf("Calibration: n = %d | Validation: n = %d (Lucky Bay standard excluded from split)",
                              length(id_cal), length(id_val)),
           theme    = theme(plot.title    = element_text(face="bold", size=11),
                            plot.subtitle = element_text(colour="grey40", size=9))) &
         theme(legend.position="bottom"),
       width=10, height=5, dpi=300, units="in")

# ---- Partition all spectral datasets (Lucky Bay excluded via id_cal/id_val) -
partition_spec <- function(df, id_cal, id_val) {
  list(cal = df[df$id %in% id_cal, ], val = df[df$id %in% id_val, ])
}
spec <- list(
  asd_orig  = partition_spec(asd_nir_orig,  id_cal, id_val),
  asd_sg    = partition_spec(asd_nir_sg,    id_cal, id_val),
  nirv_orig = partition_spec(nirv_nir_orig, id_cal, id_val),
  nirv_sg   = partition_spec(nirv_nir_sg,   id_cal, id_val)
)


# =============================================================================
# SECTION 6 - SPECTRAL STANDARDISATION (NIRVascan → ASD NIR space)
# =============================================================================

message("\n[6] Fitting spectral standardisation models (Indices 1–6)...")

# ---- Step 1: Paired calibration matrices -----------------------------------
paired_ids <- intersect(spec$asd_orig$cal$id, spec$nirv_orig$cal$id)
get_mat    <- function(df, ids) {
  m <- apply(as.matrix(df[df$id %in% ids, -1]), 2, as.numeric)
  colnames(m) <- as.character(wl_target);  m
}
target_orig_cal <- get_mat(spec$asd_orig$cal,  paired_ids)
source_orig_cal <- get_mat(spec$nirv_orig$cal, paired_ids)
target_sg_cal   <- get_mat(spec$asd_sg$cal,    paired_ids)
source_sg_cal   <- get_mat(spec$nirv_sg$cal,   paired_ids)

# ---- Step 2: Lucky Bay reference vectors -----------------------------------
lb_idx_target_orig <- as.numeric(asd_nir_orig[asd_nir_orig$id   == min(asd_nir_orig$id),   -1])
lb_idx_source_orig <- as.numeric(nirv_nir_orig[nirv_nir_orig$id == min(nirv_nir_orig$id), -1])
lb_idx_target_sg   <- as.numeric(asd_nir_sg[asd_nir_sg$id       == min(asd_nir_sg$id),     -1])
lb_idx_source_sg   <- as.numeric(nirv_nir_sg[nirv_nir_sg$id     == min(nirv_nir_sg$id),   -1])

# ---- Step 3: Lucky Bay offset plot -----------------------------------------
lb_ribbon <- data.frame(wavelength = wl_target,
                         asd = lb_idx_target_orig, nirv = lb_idx_source_orig,
                         asd_sg = lb_idx_target_sg, nirv_sg = lb_idx_source_sg)

ggsave(file.path(cfg$dir_figs, "06a_lucky_bay_ASD_vs_NIRvascan.png"),
  ggplot(lb_ribbon, aes(x = wavelength)) +
    geom_ribbon(aes(ymin=nirv, ymax=asd, fill="Instrument offset"), alpha=0.25) +
    geom_line(aes(y=asd,     colour="ASD",      linetype="No pre-processing"), linewidth=0.7) +
    geom_line(aes(y=asd_sg,  colour="ASD",      linetype="Savitzky-Golay"),    linewidth=0.5) +
    geom_line(aes(y=nirv,    colour="NIRVascan", linetype="No pre-processing"), linewidth=0.7) +
    geom_line(aes(y=nirv_sg, colour="NIRVascan", linetype="Savitzky-Golay"),    linewidth=0.5) +
    geom_hline(yintercept=1, colour="grey50", linetype="dotted", linewidth=0.4) +
    annotate("text", x=max(wl_target)-30, y=1.002,
             label="Spectralon ref.", colour="grey50", hjust=1, size=3) +
    annotate("segment", x=1300, xend=1300,
             y    = lb_ribbon$nirv[lb_ribbon$wavelength==1300],
             yend = lb_ribbon$asd[lb_ribbon$wavelength==1300],
             arrow=arrow(ends="both", length=unit(0.2,"cm"), type="closed"),
             colour="grey20", linewidth=0.7) +
    annotate("label", x=1310,
             y=mean(c(lb_ribbon$nirv[lb_ribbon$wavelength==1300],
                      lb_ribbon$asd[lb_ribbon$wavelength==1300])),
             label=sprintf("\u0394 = %.3f \u00b1 %.4f",
                           mean(lb_ribbon$asd - lb_ribbon$nirv),
                           sd(lb_ribbon$asd   - lb_ribbon$nirv)),
             hjust=0, size=4.5, fontface="bold", colour="grey20", fill="white",
             label.size=0.3, label.padding=unit(0.35,"lines")) +
    scale_colour_manual(values=c(ASD="#1B4F72", NIRVascan="#C0392B"), name="Instrument") +
    scale_fill_manual(values=c("Instrument offset"="grey60"), name=NULL) +
    scale_linetype_manual(values=c("No pre-processing"="solid","Savitzky-Golay"="dashed"),
                          name="Pre-processing") +
    scale_x_continuous(breaks=seq(950,1650,100), expand=expansion(mult=0.01)) +
    labs(x="Wavelength (nm)", y="Reflectance Factor",
         title="Lucky Bay soil spectral standard",
         subtitle="Shaded area = systematic offset | \u0394 = mean \u00b1 sd across 950\u20131650 nm") +
    theme_pub(11) + theme(axis.text.x=element_text(angle=45,hjust=1),
                          legend.position="bottom", legend.key.width=unit(1.2,"cm")),
  width=10, height=5, dpi=300, units="in")
message("  Lucky Bay plot saved.")

# ---- Step 4: Fit all 6 standardisation models ------------------------------

message("    [1/6] Direct Standardisation (DS) - orig")
idx1_orig <- perform_ds(target_orig_cal, source_orig_cal)
message("    [1/6] Direct Standardisation (DS) - sg")
idx1_sg   <- perform_ds(target_sg_cal,   source_sg_cal)

message("    [2/6] Global CF at lambda=1400 - orig")
idx2_orig <- perform_cf_global(target_orig_cal, source_orig_cal, wl_target, cfg$lb_lambda)
message("    [2/6] Global CF at lambda=1400 - sg")
idx2_sg   <- perform_cf_global(target_sg_cal,   source_sg_cal,   wl_target, cfg$lb_lambda)

message("    [3/6] Band-wise CF (Lucky Bay) - orig")
idx3_orig <- perform_cf_lb(lb_idx_target_orig, lb_idx_source_orig)
message("    [3/6] Band-wise CF (Lucky Bay) - sg")
idx3_sg   <- perform_cf_lb(lb_idx_target_sg,   lb_idx_source_sg)

message("    [4/6] Piecewise DS (PDS) - orig  [slowest step]")
idx4_orig <- perform_pds(target_orig_cal, source_orig_cal, MWsize = 2, Ncomp = 2)
message("    [4/6] Piecewise DS (PDS) - sg")
idx4_sg   <- perform_pds(target_sg_cal,   source_sg_cal,   MWsize = 2, Ncomp = 2)

message("    [5/6] Band-wise affine + low-rank PLS-DS - orig")
idx5_aff_orig <- perform_bandwise_affine(target_orig_cal, source_orig_cal)
idx5_orig     <- list(affine = idx5_aff_orig,
                      plsds  = perform_pls_ds(target_orig_cal,
                                 apply_bandwise_affine(source_orig_cal, idx5_aff_orig),
                                 ncomp_max = cfg$pls_ncomp))
message(sprintf("      orig: PLS-DS components retained = %d", idx5_orig$plsds$ncomp))
message("    [5/6] Band-wise affine + low-rank PLS-DS - sg")
idx5_aff_sg <- perform_bandwise_affine(target_sg_cal, source_sg_cal)
idx5_sg     <- list(affine = idx5_aff_sg,
                    plsds  = perform_pls_ds(target_sg_cal,
                               apply_bandwise_affine(source_sg_cal, idx5_aff_sg),
                               ncomp_max = cfg$pls_ncomp))
message(sprintf("      sg: PLS-DS components retained = %d", idx5_sg$plsds$ncomp))

message("    [6/6] Regularised Band-wise Regression (RBR) - orig  [slow: one Ridge CV per band]")
idx6_orig <- perform_rbr(target_orig_cal, source_orig_cal, lambda = cfg$rbr_lambda)
message(sprintf("      orig complete — mean lambda = %.4f", idx6_orig$lambda_mean))

message("    [6/6] Regularised Band-wise Regression (RBR) - sg")
idx6_sg   <- perform_rbr(target_sg_cal, source_sg_cal, lambda = cfg$rbr_lambda)
message(sprintf("      sg complete — mean lambda = %.4f", idx6_sg$lambda_mean))

# Save RBR coefficient diagnostic plot
ggsave(file.path(cfg$dir_figs, "06d_rbr_coefficients.png"),
       plot_rbr_coefs(idx6_orig, wl_target),
       width = 8, height = 9, dpi = 300, units = "in")
message("  RBR coefficient plot saved.")

std_models <- list(
  idx1_orig = idx1_orig, idx1_sg = idx1_sg,
  idx2_orig = idx2_orig, idx2_sg = idx2_sg,
  idx3_orig = idx3_orig, idx3_sg = idx3_sg,
  idx4_orig = idx4_orig, idx4_sg = idx4_sg,
  idx5_orig = idx5_orig, idx5_sg = idx5_sg,
  idx6_orig = idx6_orig, idx6_sg = idx6_sg   # NEW
)

saveRDS(std_models, file.path(cfg$dir_models, "spectral_std_models.rds"))
saveRDS(wl_target,  file.path(cfg$dir_models, "wavelength_grid.rds"))
message("  All 6 standardisation models fitted and saved.")

# ---- Step 5: Apply models to calibration set -------------------------------

corrected_list <- list(
  idx1_orig = apply_ds(source_orig_cal,         std_models$idx1_orig),
  idx1_sg   = apply_ds(source_sg_cal,           std_models$idx1_sg),
  idx2_orig = apply_cf_global(source_orig_cal,  std_models$idx2_orig),
  idx2_sg   = apply_cf_global(source_sg_cal,    std_models$idx2_sg),
  idx3_orig = apply_cf_lb(source_orig_cal,      std_models$idx3_orig),
  idx3_sg   = apply_cf_lb(source_sg_cal,        std_models$idx3_sg),
  idx4_orig = apply_pds(source_orig_cal,        std_models$idx4_orig),
  idx4_sg   = apply_pds(source_sg_cal,          std_models$idx4_sg),
  idx5_orig = apply_pls_ds(apply_bandwise_affine(source_orig_cal, std_models$idx5_orig$affine), std_models$idx5_orig$plsds),
  idx5_sg   = apply_pls_ds(apply_bandwise_affine(source_sg_cal,   std_models$idx5_sg$affine),   std_models$idx5_sg$plsds),
  idx6_orig = apply_rbr(source_orig_cal, std_models$idx6_orig),  # RBR
  idx6_sg   = apply_rbr(source_sg_cal,   std_models$idx6_sg)     # RBR
)

corrected_list <- lapply(corrected_list, function(m) {
  colnames(m) <- as.character(wl_target); m
})

# ---- Step 6: Build panel_lines for calibration (Indices 1–6) ---------------

n_idx   <- 6   # total number of indices
methods <- c("DS", "CF global", "CF band-wise (LB)",
             "Piecewise DS", "Affine + PLS-DS", "RBR (novel)")

panel_lines <- purrr::map_dfr(c("orig", "sg"), function(pp) {
  pp_label <- if (pp == "orig") "No pre-processing" else "Savitzky-Golay"
  target   <- if (pp == "orig") target_orig_cal else target_sg_cal
  source   <- if (pp == "orig") source_orig_cal else source_sg_cal

  purrr::map_dfr(1:n_idx, function(i) {
    key     <- paste0("idx", i, "_", pp)
    cor     <- corrected_list[[key]]
    wl_use  <- if (i == 4) wl_target[4:(length(wl_target) - 3)] else wl_target
    col_use <- as.character(wl_use)

    bind_rows(
      as.data.frame(target[, col_use]) %>% mutate(sample=seq_len(nrow(target)), source="Target (ASD)"),
      as.data.frame(source[, col_use]) %>% mutate(sample=seq_len(nrow(source)), source="Source (NIRVascan)"),
      as.data.frame(cor[,   col_use]) %>% mutate(sample=seq_len(nrow(cor)),    source="Corrected NIRVascan")
    ) %>%
      tidyr::pivot_longer(-c(sample, source), names_to="wavelength", values_to="reflectance") %>%
      mutate(wavelength = as.numeric(wavelength),
             index      = sprintf("Index %d", i),
             pp         = pp_label)
  })
}) %>%
  mutate(source = factor(source, levels = c("Target (ASD)",
                                             "Source (NIRVascan)",
                                             "Corrected NIRVascan")),
         index  = factor(index,  levels = paste("Index", 1:n_idx)),
         pp     = factor(pp,     levels = c("No pre-processing", "Savitzky-Golay")))

# ---- Step 7: Calibration RMSE + ranking ------------------------------------

rmse_df <- purrr::map_dfr(c("orig", "sg"), function(pp) {
  target <- if (pp == "orig") target_orig_cal else target_sg_cal
  source <- if (pp == "orig") source_orig_cal else source_sg_cal
  rmse_baseline <- sqrt(mean((target - source)^2, na.rm = TRUE))

  purrr::map_dfr(1:n_idx, function(i) {
    key       <- paste0("idx", i, "_", pp)
    corrected <- corrected_list[[key]]
    wl_use    <- if (i == 4) wl_target[4:(length(wl_target) - 3)] else wl_target
    col_use   <- as.character(wl_use)
    rmse_corr <- sqrt(mean((target[, col_use] - corrected[, col_use])^2, na.rm = TRUE))
    data.frame(
      Index           = sprintf("Index %d", i),
      Method          = methods[i],
      Pre_processing  = if (pp == "orig") "No pre-processing" else "Savitzky-Golay",
      RMSE_baseline   = round(rmse_baseline, 4),
      RMSE            = round(rmse_corr, 4),
      Improvement_pct = round((1 - rmse_corr / rmse_baseline) * 100, 1)
    )
  })
})

ranked_table <- rmse_df %>%
  group_by(Index, Method) %>%
  summarise(RMSE_baseline   = round(mean(RMSE_baseline), 4),
            RMSE_orig       = RMSE[Pre_processing == "No pre-processing"],
            RMSE_sg         = RMSE[Pre_processing == "Savitzky-Golay"],
            RMSE_mean       = round(mean(RMSE), 4),
            Improvement_pct = round(mean(Improvement_pct), 1),
            .groups = "drop") %>%
  arrange(RMSE_mean) %>%
  mutate(Rank = row_number(),
         Assessment = case_when(Improvement_pct >= 50 ~ "Good", TRUE ~ "Poor")) %>%
  dplyr::select(Rank, Index, Method, RMSE_baseline, RMSE_orig, RMSE_sg,
                RMSE_mean, Improvement_pct, Assessment)

print(ranked_table)
write.csv(ranked_table, file.path(cfg$dir_tables, "06c_spectral_std_ranking.csv"),
          row.names = FALSE)

# ---- Step 8: Build panel_sum with RMSE strip labels ------------------------

rmse_labels <- rmse_df %>%
  rename(index = Index) %>%
  group_by(index) %>%
  summarise(RMSE_mean       = mean(RMSE),
            Improvement_pct = mean(Improvement_pct),
            .groups = "drop") %>%
  mutate(index_label = sprintf("%s\nRMSE = %.4f | \u0394 = %.1f%%",
                               index, RMSE_mean, Improvement_pct))

panel_sum <- panel_lines %>%
  group_by(index, pp, source, wavelength) %>%
  summarise(mn = mean(reflectance, na.rm=T), lo = min(reflectance, na.rm=T),
            hi = max(reflectance, na.rm=T), .groups="drop") %>%
  left_join(rmse_labels, by = "index") %>%
  mutate(index_label = factor(index_label,
                              levels = rmse_labels$index_label[order(rmse_labels$index)]))

# ---- Step 9: Calibration plot (6 panels) -----------------------------------

fig_std <- ggplot(panel_sum, aes(x = wavelength)) +
  geom_ribbon(aes(ymin=lo, ymax=hi, fill=source), alpha=0.08) +
  geom_line(aes(y=mn, colour=source), linewidth=0.35) +
  facet_grid(pp ~ index_label, scales="free_y") +
  scale_colour_manual(values=c("Target (ASD)"="#0072B2",
                                "Source (NIRVascan)"="#E69F00",
                                "Corrected NIRVascan"="#009E73"), name=NULL) +
  scale_fill_manual(values=c("Target (ASD)"="#0072B2",
                              "Source (NIRVascan)"="#E69F00",
                              "Corrected NIRVascan"="#009E73"), name=NULL) +
  scale_x_continuous(breaks=seq(950,1650,200), expand=expansion(mult=0.01)) +
  scale_y_continuous(expand=expansion(mult=0.02)) +
  labs(x="Wavelength (nm)", y="Reflectance Factor",
       title="Spectral standardisation: NIRVascan \u2192 ASD NIR space (calibration set)",
       subtitle="Mean (solid line) \u00b1 full range (ribbon) \u00b7 strip = RMSE and % improvement over uncorrected NIRVascan") +
  theme_bw(base_size=10) +
  theme(panel.grid.minor=element_blank(),
        panel.grid.major=element_line(colour="grey92", linewidth=0.3),
        panel.border=element_rect(colour="grey40"),
        strip.background=element_rect(fill="grey95"),
        strip.text=element_text(face="bold", size=7),
        strip.text.y=element_text(angle=0),
        axis.text=element_text(colour="black", size=8),
        axis.text.x=element_text(angle=45, hjust=1),
        axis.title=element_text(colour="black", size=9),
        plot.title=element_text(face="bold", size=11),
        plot.subtitle=element_text(colour="grey40", size=8),
        legend.position="bottom", legend.key.width=unit(1.2,"cm")) +
  guides(fill=guide_legend(override.aes=list(alpha=0.4)),
         colour=guide_legend(override.aes=list(linewidth=1.2)))

ggsave(file.path(cfg$dir_figs, "06b_std_all_indices_cal.png"),
       fig_std, width=19, height=7, dpi=300, units="in")
message("  Calibration standardisation plot saved.")

# ---- Step 10: Apply transfer to validation set -----------------------------

apply_all_std <- function(nirv_df, pp_label, std_models, wl) {
  ids <- nirv_df$id
  m   <- apply(as.matrix(nirv_df[, -1]), 2, as.numeric)
  colnames(m) <- as.character(wl)
  sfx <- pp_label

  out <- list(
    std  = nirv_df,
    idx1 = data.frame(id=ids, as.data.frame(apply_ds(m, std_models[[paste0("idx1_",sfx)]]))),
    idx2 = data.frame(id=ids, as.data.frame(apply_cf_global(m, std_models[[paste0("idx2_",sfx)]]))),
    idx3 = data.frame(id=ids, as.data.frame(apply_cf_lb(m, std_models[[paste0("idx3_",sfx)]]))),
    idx4 = data.frame(id=ids, as.data.frame(apply_pds(m, std_models[[paste0("idx4_",sfx)]]))),
    idx5 = data.frame(id=ids, as.data.frame(
      apply_pls_ds(apply_bandwise_affine(m, std_models[[paste0("idx5_",sfx)]]$affine),
                   std_models[[paste0("idx5_",sfx)]]$plsds))),
    idx6 = data.frame(id=ids, as.data.frame(   # RBR
      apply_rbr(m, std_models[[paste0("idx6_",sfx)]])))
  )
  for (nm in names(out)) colnames(out[[nm]])[-1] <- as.character(wl)
  out
}

transferred <- list(
  val_orig = apply_all_std(spec$nirv_orig$val, "orig", std_models, wl_target),
  val_sg   = apply_all_std(spec$nirv_sg$val,   "sg",   std_models, wl_target)
)
message("  Spectral standardisation applied to validation set.")

# ---- Step 11: Validation spectral curves -----------------------------------

target_orig_val <- get_mat(spec$asd_orig$val,
                            intersect(spec$asd_orig$val$id, spec$nirv_orig$val$id))
target_sg_val   <- get_mat(spec$asd_sg$val,
                            intersect(spec$asd_sg$val$id,   spec$nirv_sg$val$id))

panel_lines_val <- purrr::map_dfr(c("orig", "sg"), function(pp) {
  pp_label       <- if (pp == "orig") "No pre-processing" else "Savitzky-Golay"
  target         <- if (pp == "orig") target_orig_val      else target_sg_val
  transferred_pp <- if (pp == "orig") transferred$val_orig  else transferred$val_sg
  source_mat     <- apply(as.matrix(transferred_pp$std[,-1]), 2, as.numeric)
  colnames(source_mat) <- as.character(wl_target)

  purrr::map_dfr(1:n_idx, function(i) {
    key     <- paste0("idx", i)
    cor_mat <- apply(as.matrix(transferred_pp[[key]][,-1]), 2, as.numeric)
    colnames(cor_mat) <- as.character(wl_target)
    wl_use  <- if (i == 4) wl_target[4:(length(wl_target)-3)] else wl_target
    col_use <- as.character(wl_use)

    bind_rows(
      as.data.frame(target[,     col_use]) %>% mutate(sample=seq_len(nrow(target)),     source="Target (ASD)"),
      as.data.frame(source_mat[, col_use]) %>% mutate(sample=seq_len(nrow(source_mat)), source="Source (NIRVascan)"),
      as.data.frame(cor_mat[,    col_use]) %>% mutate(sample=seq_len(nrow(cor_mat)),    source="Corrected NIRVascan")
    ) %>%
      tidyr::pivot_longer(-c(sample,source), names_to="wavelength", values_to="reflectance") %>%
      mutate(wavelength=as.numeric(wavelength), index=sprintf("Index %d",i), pp=pp_label)
  })
}) %>%
  mutate(source=factor(source,levels=c("Target (ASD)","Source (NIRVascan)","Corrected NIRVascan")),
         index=factor(index,levels=paste("Index",1:n_idx)),
         pp=factor(pp,levels=c("No pre-processing","Savitzky-Golay")))

rmse_val_df <- purrr::map_dfr(c("orig","sg"), function(pp) {
  target         <- if (pp == "orig") target_orig_val      else target_sg_val
  transferred_pp <- if (pp == "orig") transferred$val_orig  else transferred$val_sg
  source_mat     <- apply(as.matrix(transferred_pp$std[,-1]), 2, as.numeric)
  colnames(source_mat) <- as.character(wl_target)
  rmse_baseline  <- sqrt(mean((target - source_mat)^2, na.rm=TRUE))

  purrr::map_dfr(1:n_idx, function(i) {
    key     <- paste0("idx", i)
    cor_mat <- apply(as.matrix(transferred_pp[[key]][,-1]), 2, as.numeric)
    colnames(cor_mat) <- as.character(wl_target)
    wl_use  <- if (i == 4) wl_target[4:(length(wl_target)-3)] else wl_target
    col_use <- as.character(wl_use)
    rmse_corr       <- sqrt(mean((target[,col_use]-cor_mat[,col_use])^2, na.rm=TRUE))
    pct_improvement <- round((1 - rmse_corr / rmse_baseline) * 100, 1)
    data.frame(index=sprintf("Index %d",i),
               Pre_processing=if(pp=="orig") "No pre-processing" else "Savitzky-Golay",
               RMSE=round(rmse_corr,4), Improvement_pct=pct_improvement)
  })
})

rmse_val_labels <- rmse_val_df %>%
  group_by(index) %>%
  summarise(RMSE_mean=round(mean(RMSE),4),
            Improvement_pct=round(mean(Improvement_pct),1), .groups="drop") %>%
  mutate(index=as.character(index),
         index_label=sprintf("%s\nRMSE = %.4f | \u0394 = %.1f%%",
                             index, RMSE_mean, Improvement_pct))

panel_sum_val <- panel_lines_val %>%
  group_by(index,pp,source,wavelength) %>%
  summarise(mn=mean(reflectance,na.rm=T), lo=min(reflectance,na.rm=T),
            hi=max(reflectance,na.rm=T), .groups="drop") %>%
  mutate(index=as.character(index)) %>%
  left_join(rmse_val_labels, by="index") %>%
  mutate(index=factor(index,levels=paste("Index",1:n_idx)),
         index_label=factor(index_label,
                            levels=rmse_val_labels$index_label[order(rmse_val_labels$index)]))

fig_std_val <- ggplot(panel_sum_val, aes(x = wavelength)) +
  geom_ribbon(aes(ymin=lo, ymax=hi, fill=source), alpha=0.08) +
  geom_line(aes(y=mn, colour=source), linewidth=0.35) +
  facet_grid(pp ~ index_label, scales="free_y") +
  scale_colour_manual(values=c("Target (ASD)"="#0072B2",
                                "Source (NIRVascan)"="#E69F00",
                                "Corrected NIRVascan"="#009E73"), name=NULL) +
  scale_fill_manual(values=c("Target (ASD)"="#0072B2",
                              "Source (NIRVascan)"="#E69F00",
                              "Corrected NIRVascan"="#009E73"), name=NULL) +
  scale_x_continuous(breaks=seq(950,1650,200), expand=expansion(mult=0.01)) +
  scale_y_continuous(expand=expansion(mult=0.02)) +
  labs(x="Wavelength (nm)", y="Reflectance Factor",
       title="Spectral standardisation: NIRVascan \u2192 ASD NIR space (validation set)",
       subtitle="Mean (solid line) \u00b1 full range (ribbon) \u00b7 strip = validation RMSE and % improvement") +
  theme_bw(base_size=10) +
  theme(panel.grid.minor=element_blank(),
        panel.grid.major=element_line(colour="grey92", linewidth=0.3),
        panel.border=element_rect(colour="grey40"),
        strip.background=element_rect(fill="grey95"),
        strip.text=element_text(face="bold", size=7),
        strip.text.y=element_text(angle=0),
        axis.text=element_text(colour="black", size=8),
        axis.text.x=element_text(angle=45, hjust=1),
        axis.title=element_text(colour="black", size=9),
        plot.title=element_text(face="bold", size=11),
        plot.subtitle=element_text(colour="grey40", size=8),
        legend.position="bottom", legend.key.width=unit(1.2,"cm")) +
  guides(fill=guide_legend(override.aes=list(alpha=0.4)),
         colour=guide_legend(override.aes=list(linewidth=1.2)))

ggsave(file.path(cfg$dir_figs, "06c_std_all_indices_val.png"),
       fig_std_val, width=19, height=7, dpi=300, units="in")
message("  Validation standardisation plot saved.")

# ---- Step 12: Cal vs val comparison table ----------------------------------

comparison_table <- left_join(
  ranked_table %>%
    dplyr::select(Rank, Index, Method, RMSE_mean, Improvement_pct) %>%
    rename(RMSE_cal = RMSE_mean, Delta_cal = Improvement_pct),
  rmse_val_df %>%
    group_by(index) %>%
    summarise(RMSE_val  = round(mean(RMSE),4),
              Delta_val = round(mean(Improvement_pct),1), .groups="drop") %>%
    rename(Index = index),
  by = "Index"
) %>%
  mutate(
    Generalisation = case_when(
      Delta_val >= 50                  ~ "Good",
      Delta_val >= 25 & Delta_val < 50 ~ "Moderate",
      Delta_val >= 0  & Delta_val < 25 ~ "Weak",
      TRUE                             ~ "Overfits"
    ),
    RMSE_increase_pct = round((RMSE_val - RMSE_cal) / RMSE_cal * 100, 1)
  ) %>%
  arrange(desc(Delta_val))

print(comparison_table)
write.csv(comparison_table,
          file.path(cfg$dir_tables, "06d_spectral_std_cal_vs_val.csv"),
          row.names = FALSE)
message("  Cal vs val comparison table saved.")
message("\n  Section 6 complete. Best method based on validation: ",
        comparison_table$Index[1], " (", comparison_table$Method[1], ")",
        " — Delta_val = ", comparison_table$Delta_val[1], "%")

# =============================================================================
# SECTION 7 - MODELLING
# =============================================================================

message("\n[7] Fitting PLSR and Cubist models...")
summary(soil)
# Soil properties to model
# C15: Pdl is strongly right-skewed -> model it on a square-root scale and
# back-transform predictions (identity for the other, roughly symmetric targets).
.id <- function(z) z
targets <- list(
  tc   = list(col = "tc.perc", unit = "%", name = "Total Carbon",
              trans = .id, inv = .id, tlab = "none"),
  tn   = list(col = "tn.perc", unit = "%", name = "Total Nitrogen",
              trans = .id, inv = .id, tlab = "none"),
  ph   = list(col = "ph.water", unit = "adimensional", name = "pH (water)",
              trans = .id, inv = .id, tlab = "none"),
  p_dl = list(col = "p.dl.mg_100g_ok", unit = "mg/100g", name = "Plant-available phosphorus",
              trans = sqrt, inv = function(z) pmax(z, 0)^2, tlab = "sqrt")
)

# Spectral datasets for modelling
# Calibration always uses ASD (the target instrument)
# Validation uses the transferred NIRVascan spectra for index datasets
# M9: scatter-correction baselines (SNV, 1st derivative) applied to BOTH
# instruments, with NO transfer model -- the natural baseline the six transfer
# methods should be judged against. cal = ASD, val = NIRVascan, same correction.
snv_mat <- function(df) {
  m <- apply(as.matrix(df[, -1]), 2, as.numeric)
  m <- t(apply(m, 1, function(x) (x - mean(x)) / (sd(x) + 1e-8)))
  out <- data.frame(id = df$id, as.data.frame(m)); colnames(out)[-1] <- colnames(df)[-1]; out
}
d1_mat <- function(df) {
  m <- apply(as.matrix(df[, -1]), 2, as.numeric)
  d <- prospectr::savitzkyGolay(m, m = 1, p = 2, w = 11)
  data.frame(id = df$id, as.data.frame(d))
}
asd_snv  <- snv_mat(asd_nir_orig); nirv_snv <- snv_mat(nirv_nir_orig)
asd_d1   <- d1_mat(asd_nir_orig);  nirv_d1  <- d1_mat(nirv_nir_orig)
sub_id <- function(df, ids) df[df$id %in% ids, ]

spec_datasets <- list(
  # --- Standard instrument comparisons ---
  asd_orig  = list(cal = spec$asd_orig$cal,  val = spec$asd_orig$val,
                   label = "ASD NIR (No pre-processing)"),
  asd_sg    = list(cal = spec$asd_sg$cal,    val = spec$asd_sg$val,
                   label = "ASD NIR (Savitzky-Golay)"),
  nirv_orig = list(cal = spec$nirv_orig$cal, val = spec$nirv_orig$val,
                   label = "NIRVascan NIR (No pre-processing)"),
  nirv_sg   = list(cal = spec$nirv_sg$cal,   val = spec$nirv_sg$val,
                   label = "NIRVascan NIR (Savitzky-Golay)"),
  
  # --- Index 1: Direct Standardisation (DS) ---
  idx1_orig = list(cal = spec$asd_orig$cal, val = transferred$val_orig$idx1,
                   label = "Index 1 – DS (No pre-processing)"),
  idx1_sg   = list(cal = spec$asd_sg$cal,   val = transferred$val_sg$idx1,
                   label = "Index 1 – DS (Savitzky-Golay)"),
  
  # --- Index 2: Global CF ---
  idx2_orig = list(cal = spec$asd_orig$cal, val = transferred$val_orig$idx2,
                   label = "Index 2 – CF global (No pre-processing)"),
  idx2_sg   = list(cal = spec$asd_sg$cal,   val = transferred$val_sg$idx2,
                   label = "Index 2 – CF global (Savitzky-Golay)"),
  
  # --- Index 3: Band-wise CF (Lucky Bay) ---
  idx3_orig = list(cal = spec$asd_orig$cal, val = transferred$val_orig$idx3,
                   label = "Index 3 – CF band-wise (No pre-processing)"),
  idx3_sg   = list(cal = spec$asd_sg$cal,   val = transferred$val_sg$idx3,
                   label = "Index 3 – CF band-wise (Savitzky-Golay)"),
  
  # --- Index 4: Piecewise DS (PDS) ---
  idx4_orig = list(cal = spec$asd_orig$cal, val = transferred$val_orig$idx4,
                   label = "Index 4 – PDS (No pre-processing)"),
  idx4_sg   = list(cal = spec$asd_sg$cal,   val = transferred$val_sg$idx4,
                   label = "Index 4 – PDS (Savitzky-Golay)"),
  
  # --- Index 5: Band-wise affine + low-rank PLS-DS ---
  idx5_orig = list(cal = spec$asd_orig$cal, val = transferred$val_orig$idx5,
                   label = "Index 5 – Affine+PLS-DS (No pre-processing)"),
  idx5_sg   = list(cal = spec$asd_sg$cal,   val = transferred$val_sg$idx5,
                   label = "Index 5 – Affine+PLS-DS (Savitzky-Golay)"),
  
  # --- Index 6: Regularised Band-wise Regression (RBR) — novel ---
  idx6_orig = list(cal = spec$asd_orig$cal, val = transferred$val_orig$idx6,
                   label = "Index 6 – RBR (No pre-processing)"),
  idx6_sg   = list(cal = spec$asd_sg$cal,   val = transferred$val_sg$idx6,
                   label = "Index 6 – RBR (Savitzky-Golay)")
)

# M9 baselines appended: SNV / 1st-derivative, NO transfer (cal ASD, val NIRVascan)
spec_datasets$snv_notransfer <- list(cal = sub_id(asd_snv, id_cal),
                                     val = sub_id(nirv_snv, id_val),
                                     label = "SNV, no transfer")
spec_datasets$d1_notransfer  <- list(cal = sub_id(asd_d1, id_cal),
                                     val = sub_id(nirv_d1, id_val),
                                     label = "1st derivative, no transfer")

# Storage
all_models  <- list()
all_metrics <- list()
all_preds   <- list()

for (tgt_nm in names(targets)) {
  tgt <- targets[[tgt_nm]]
  message(sprintf("  --- Property: %s ---", tgt$name))
  
  for (spec_nm in names(spec_datasets)) {
    sd    <- spec_datasets[[spec_nm]]
    label <- sd$label
    
    cal_df <- merge(soil[, c("id", tgt$col)], sd$cal, by = "id")
    val_df <- merge(soil[, c("id", tgt$col)], sd$val, by = "id")
    
    if (nrow(cal_df) < 10 || nrow(val_df) < 3) {
      message(sprintf("    Skipping %s [%s]: insufficient data.", tgt_nm, spec_nm))
      next
    }
    
    y_cal_raw <- cal_df[[tgt$col]]
    y_cal <- tgt$trans(y_cal_raw)                   # C15: fit on transformed scale
    x_cal <- apply(as.matrix(cal_df[, -(1:2)]), 2, as.numeric)
    
    y_val <- val_df[[tgt$col]]                      # raw scale, for metrics
    x_val <- apply(as.matrix(val_df[, -(1:2)]), 2, as.numeric)
    
    model_key <- paste(tgt_nm, spec_nm, sep = ".")
    
    # -- PLSR --
    message(sprintf("    PLSR: %s | %s", tgt$name, label))
    tryCatch({
      pls_fit  <- fit_plsr(x_cal, y_cal, ncomp = cfg$pls_ncomp, n_cores = n_cores)
      pls_pred <- tgt$inv(predict_plsr(pls_fit, x_val))   # back-transform (C15)
      all_models[[paste0(model_key, ".pls")]]  <- pls_fit
      all_preds[[paste0(model_key, ".pls")]]   <- data.frame(id = val_df$id,
                                                             obs = y_val,
                                                             pred = pls_pred)
      all_metrics[[paste0(model_key, ".pls")]] <- cbind(
        data.frame(property = tgt$name, spectra = label, model = "PLSR"),
        goof(y_val, pls_pred))
    }, error = function(e) message("      PLSR error: ", e$message))
    
    # -- Cubist --
    message(sprintf("    Cubist: %s | %s", tgt$name, label))
    tryCatch({
      cub_fit  <- fit_cubist(x_cal, y_cal,
                             folds = cfg$cub_folds, repeats = cfg$cub_repeats)
      cub_pred <- tgt$inv(predict_cubist(cub_fit, x_val)) # back-transform (C15)
      all_models[[paste0(model_key, ".cub")]]  <- cub_fit
      all_preds[[paste0(model_key, ".cub")]]   <- data.frame(id = val_df$id,
                                                             obs = y_val,
                                                             pred = cub_pred)
      all_metrics[[paste0(model_key, ".cub")]] <- cbind(
        data.frame(property = tgt$name, spectra = label, model = "Cubist"),
        goof(y_val, cub_pred))
    }, error = function(e) message("      Cubist error: ", e$message))
  }
}

saveRDS(all_models, file.path(cfg$dir_models, "all_fitted_models.rds"))
message("\n  All models saved to: ", cfg$dir_models)
beepr::beep(2)


# =============================================================================
# SECTION 8 - METRICS TABLE
# =============================================================================

message("\n[8] Compiling validation metrics...")

metrics_df <- dplyr::bind_rows(all_metrics) %>%
  dplyr::arrange(property, model, spectra) %>%
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 3)))

write.csv(metrics_df,
          file.path(cfg$dir_tables, "validation_metrics_all.csv"),
          row.names = FALSE)
message("  Metrics table saved.")
print(metrics_df)


# =============================================================================
# SECTION 9 - PUBLICATION-QUALITY FIGURES
# =============================================================================

message("\n[9] Generating figures...")

# ---- 9.1  Obs vs. predicted: standard instruments -------------------------
ax_limits <- list(
  tc   = c(0, 60),
  tn   = c(0, 4),
  ph   = c(3, 9),
  p_dl = c(0, 35)
)

for (tgt_nm in names(targets)) {
  tgt  <- targets[[tgt_nm]]
  xlim <- ax_limits[[tgt_nm]]
  
  for (algo in c("pls", "cub")) {
    algo_label <- if (algo == "pls") "PLSR" else "Cubist"
    
    # --- 9.1a Standard instrument panel (2×2: ASD and NIRVascan × 2 pp) ---
    std_specs  <- c("asd_orig", "asd_sg", "nirv_orig", "nirv_sg")
    std_panels <- lapply(std_specs, function(sp) {
      key <- paste0(tgt_nm, ".", sp, ".", algo)
      if (is.null(all_preds[[key]])) return(NULL)
      prd <- all_preds[[key]]
      obs_pred_plot(pred = prd$pred, obs = prd$obs,
                    title = spec_datasets[[sp]]$label,
                    unit = tgt$unit, axis_lim = xlim)
    }) %>% Filter(Negate(is.null), .)
    
    if (length(std_panels) > 0) {
      fig <- patchwork::wrap_plots(std_panels, ncol = 2) +
        patchwork::plot_annotation(
          title = sprintf("%s – %s validation (standard instruments)", tgt$name, algo_label),
          theme = theme(plot.title = element_text(size = 11, face = "bold")))
      fn <- sprintf("07_%s_std_instruments_%s", tgt_nm, algo)
      ggsave(file.path(cfg$dir_figs, paste0(fn, ".pdf")),
             fig, width = 8, height = 8, dpi = 300)
      ggsave(file.path(cfg$dir_figs, paste0(fn, ".jpeg")),
             fig, width = 8, height = 8, dpi = 300)
    }
    
    # --- 9.1b All 6 indices panel (6 indices × 2 pp = 12 panels) ----------
    idx_specs <- c(
      paste0("idx", 1:6, "_orig"),
      paste0("idx", 1:6, "_sg")
    )
    
    idx_panels <- lapply(idx_specs, function(sp) {
      key <- paste0(tgt_nm, ".", sp, ".", algo)
      if (is.null(all_preds[[key]])) return(NULL)
      prd <- all_preds[[key]]
      obs_pred_plot(pred = prd$pred, obs = prd$obs,
                    title = spec_datasets[[sp]]$label,
                    unit = tgt$unit, axis_lim = xlim)
    }) %>% Filter(Negate(is.null), .)
    
    if (length(idx_panels) > 0) {
      fig_idx <- patchwork::wrap_plots(idx_panels, ncol = 4) +
        patchwork::plot_annotation(
          title = sprintf("%s – %s: all 6 standardisation indices", tgt$name, algo_label),
          theme = theme(plot.title = element_text(size = 11, face = "bold")))
      fn <- sprintf("08_%s_all_indices_%s", tgt_nm, algo)
      ggsave(file.path(cfg$dir_figs, paste0(fn, ".pdf")),
             fig_idx, width = 20, height = 10, dpi = 300)
      ggsave(file.path(cfg$dir_figs, paste0(fn, ".jpeg")),
             fig_idx, width = 20, height = 10, dpi = 300)
    }
  }
  message(sprintf("  Saved obs-vs-pred figures for: %s", tgt$name))
}

# ---- 9.2  Best index per property summary ----------------------------------
# Select best Cubist model per property based on RPIQ (higher = better)
best_summary <- metrics_df %>%
  dplyr::filter(model == "Cubist") %>%
  dplyr::group_by(property) %>%
  dplyr::slice_max(RPIQ, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

message("\n  Best Cubist model per property (by RPIQ):")
print(best_summary[, c("property", "spectra", "RMSE", "CCC", "RPIQ")])

write.csv(best_summary,
          file.path(cfg$dir_tables, "best_model_per_property.csv"),
          row.names = FALSE)

# Best index for TC from the ranking
#  Extract index-only metrics (exclude raw ASD/NIRVascan) --------
metrics_idx_only <- metrics_df %>%
  dplyr::filter(
    model   == "Cubist",
    grepl("^Index", spectra)           # only standardised NIRVascan indices
  ) %>%
  dplyr::mutate(
    index = stringr::str_extract(spectra, "Index \\d+"),
    pp    = dplyr::if_else(grepl("Savitzky", spectra),
                           "Savitzky-Golay", "No pre-processing")
  )

# Select top 2 indices for TC
best_tc_2 <- metrics_idx_only %>%
  dplyr::filter(property == "Total Carbon") %>%
  dplyr::slice_max(RPIQ, n = 2, with_ties = FALSE) %>%
  dplyr::mutate(
    idx_key = paste0("idx", stringr::str_extract(index, "\\d+")),
    pp_key  = if_else(pp == "Savitzky-Golay", "sg", "orig")
  )

message("Top 2 indices for Total Carbon:")
print(best_tc_2[, c("index", "pp", "RMSE", "CCC", "RPIQ", "idx_key", "pp_key")])

# Store individually for easy reference
best_tc_1 <- best_tc_2[1, ]   # rank 1
best_tc_2r <- best_tc_2[2, ]  # rank 2

message(sprintf("  Rank 1: %s | %s | RPIQ = %.3f",
                best_tc_1$index, best_tc_1$pp, best_tc_1$RPIQ))
message(sprintf("  Rank 2: %s | %s | RPIQ = %.3f",
                best_tc_2r$index, best_tc_2r$pp, best_tc_2r$RPIQ))


# ---- 9.3  Metrics heatmap (all indices, Cubist only) ----------------------
# Compute per-metric range for independent colour scaling
metrics_idx <- metrics_df %>%
  dplyr::filter(model == "Cubist") %>%
  tidyr::pivot_longer(cols = c(RMSE, MEC, CCC, RPIQ),
                      names_to = "metric", values_to = "value") %>%
  dplyr::mutate(
    metric  = factor(metric, levels = c("RPIQ", "CCC", "MEC", "RMSE")),
    spectra = stringr::str_wrap(spectra, width = 20),
    # Flip RMSE direction so that darker = better for ALL metrics
    value_plot = if_else(metric == "RMSE", -value, value)
  )

# Build one plot per metric then combine — this is the only reliable way
# to get truly independent colour scales in ggplot2
make_metric_panel <- function(metric_name, df, low_col, high_col) {
  df_m <- df %>% filter(metric == metric_name)
  
  ggplot(df_m, aes(x = spectra, y = property, fill = value_plot)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", value)),
              size = 2.2, colour = "black") +
    scale_fill_gradient(
      low  = low_col,
      high = high_col,
      name = if (metric_name == "RMSE") "−RMSE\n(darker=lower)" else metric_name,
      guide = guide_colourbar(barwidth = 0.6, barheight = 4)
    ) +
    scale_x_discrete(position = "bottom") +
    labs(x = NULL, y = NULL, title = metric_name) +
    theme_pub(base_size = 8) +
    theme(
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 6.5),
      axis.text.y     = element_text(size = 7),
      strip.text      = element_text(face = "bold", size = 9),
      plot.title      = element_text(face = "bold", size = 9, hjust = 0.5),
      legend.position = "right",
      legend.title    = element_text(size = 7),
      legend.text     = element_text(size = 6)
    )
}

# Colorblind-safe: Okabe-Ito sequential pairs
# RPIQ/CCC/MEC: white → teal  (higher = better = darker)
# RMSE:         white → orange (lower = better → we plot -RMSE so darker = better)
p_rpiq <- make_metric_panel("RPIQ", metrics_idx, "#FFFFFF", "#009E73")
p_ccc  <- make_metric_panel("CCC",  metrics_idx, "#FFFFFF", "#0072B2")
p_mec  <- make_metric_panel("MEC",  metrics_idx, "#FFFFFF", "#56B4E9")
p_rmse <- make_metric_panel("RMSE", metrics_idx, "#FFFFFF", "#E69F00")

fig_heat <- (p_rpiq + p_ccc) / (p_mec + p_rmse) +
  patchwork::plot_annotation(
    title    = "Validation metrics \u2014 all standardisation indices (Cubist)",
    subtitle = "Darker = better for all panels | RMSE panel shows \u2212RMSE so colour direction is consistent",
    theme    = theme(
      plot.title    = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(colour = "grey40", size = 8)
    )
  )

ggsave(file.path(cfg$dir_figs, "09_metrics_heatmap_indices.jpeg"),
       fig_heat, width = 16, height = 10, dpi = 300, units = "in")
ggsave(file.path(cfg$dir_figs, "09_metrics_heatmap_indices.pdf"),
       fig_heat, width = 16, height = 10, dpi = 300, units = "in")

# ---- 9.4  Index ranking dot plot per property ------------------------------
metrics_rank <- metrics_df %>%
  dplyr::filter(model == "Cubist",
                grepl("^Index", spectra)) %>%
  dplyr::mutate(
    index = stringr::str_extract(spectra, "Index \\d+"),
    pp    = dplyr::if_else(grepl("Savitzky", spectra),
                           "Savitzky-Golay", "No pre-processing")
  )

p_rank <- ggplot(metrics_rank,
                 aes(x = RPIQ, y = reorder(index, RPIQ),
                     colour = pp, shape = pp)) +
  geom_point(size = 3, alpha = 0.9) +
  facet_wrap(~property, scales = "free_x", ncol = 2) +
  scale_colour_manual(values = c("No pre-processing" = "#0072B2",
                                 "Savitzky-Golay"    = "#E69F00"),
                      name = "Pre-processing") +
  scale_shape_manual(values  = c("No pre-processing" = 16,
                                 "Savitzky-Golay"    = 17),
                     name = "Pre-processing") +
  labs(x = "RPIQ (validation)", y = NULL,
       title    = "Standardisation index ranking by soil property (Cubist)",
       subtitle = "Higher RPIQ = better generalisation to NIRVascan validation set") +
  theme_pub(base_size = 10) +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))

ggsave(file.path(cfg$dir_figs, "10_index_ranking_rpiq.pdf"),
       p_rank, width = 10, height = 8, dpi = 300)
ggsave(file.path(cfg$dir_figs, "10_index_ranking_rpiq.jpeg"),
       p_rank, width = 10, height = 8, dpi = 300)

message("  All figures saved to: ", cfg$dir_figs)

# =============================================================================
# ADD-ON: PLSR versions of figure 09 (metrics heatmap) and figure 10 (index
#         ranking dot plot).
#
# Paste this block immediately AFTER Section 9.4 (i.e. after the line
# `message("  All figures saved to: ", cfg$dir_figs)` around line 1505).
#
# It is purely additive: it does NOT modify the existing Cubist code. It reuses
# the globally-defined make_metric_panel() helper, so the look of the PLSR
# panels is identical to the Cubist ones (Okabe-Ito palette, -RMSE flip, layout).
#
# Only change vs. the Cubist blocks: dplyr::filter(model == "PLSR").
# =============================================================================
packageVersion("ggplot2")   # expect 3.5.x
packageVersion("patchwork") # need >= 1.2.0 (1.3.x is current)
packageVersion("gtable")    # 0.3.6

# Guard: only proceed if PLSR rows exist in metrics_df
if (any(metrics_df$model == "PLSR")) {
  
# ---- 9.3-PLSR  Metrics heatmap (all spectra, PLSR only) -------------------
  metrics_idx_plsr <- metrics_df %>%
    dplyr::filter(model == "PLSR") %>%
    tidyr::pivot_longer(cols = c(RMSE, MEC, CCC, RPIQ),
                        names_to = "metric", values_to = "value") %>%
    dplyr::mutate(
      metric  = factor(metric, levels = c("RPIQ", "CCC", "MEC", "RMSE")),
      spectra = stringr::str_wrap(spectra, width = 20),
      # Flip RMSE direction so that darker = better for ALL metrics
      value_plot = dplyr::if_else(metric == "RMSE", -value, value)
    )
  
  # Reuse the existing make_metric_panel() helper (same colours as Cubist fig)
  p_rpiq_pls <- make_metric_panel("RPIQ", metrics_idx_plsr, "#FFFFFF", "#009E73")
  p_ccc_pls  <- make_metric_panel("CCC",  metrics_idx_plsr, "#FFFFFF", "#0072B2")
  p_mec_pls  <- make_metric_panel("MEC",  metrics_idx_plsr, "#FFFFFF", "#56B4E9")
  p_rmse_pls <- make_metric_panel("RMSE", metrics_idx_plsr, "#FFFFFF", "#E69F00")
  
  fig_heat_plsr <- (p_rpiq_pls + p_ccc_pls) / (p_mec_pls + p_rmse_pls) +
    patchwork::plot_annotation(
      title    = "Validation metrics \u2014 all standardisation indices (PLSR)",
      subtitle = "Darker = better for all panels | RMSE panel shows \u2212RMSE so colour direction is consistent",
      theme    = theme(
        plot.title    = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(colour = "grey40", size = 8)
      )
    )
  
  ggsave(file.path(cfg$dir_figs, "09_metrics_heatmap_indices_plsr.jpeg"),
         fig_heat_plsr, width = 16, height = 10, dpi = 300, units = "in")
  ggsave(file.path(cfg$dir_figs, "09_metrics_heatmap_indices_plsr.pdf"),
         fig_heat_plsr, width = 16, height = 10, dpi = 300, units = "in")
  
# ---- 9.4-PLSR  Index ranking dot plot per property (PLSR only) ------------
  metrics_rank_plsr <- metrics_df %>%
    dplyr::filter(model == "PLSR",
                  grepl("^Index", spectra)) %>%
    dplyr::mutate(
      index = stringr::str_extract(spectra, "Index \\d+"),
      pp    = dplyr::if_else(grepl("Savitzky", spectra),
                             "Savitzky-Golay", "No pre-processing")
    )
  
  p_rank_plsr <- ggplot(metrics_rank_plsr,
                        aes(x = RPIQ, y = reorder(index, RPIQ),
                            colour = pp, shape = pp)) +
    geom_point(size = 3, alpha = 0.9) +
    facet_wrap(~property, scales = "free_x", ncol = 2) +
    scale_colour_manual(values = c("No pre-processing" = "#0072B2",
                                   "Savitzky-Golay"    = "#E69F00"),
                        name = "Pre-processing") +
    scale_shape_manual(values  = c("No pre-processing" = 16,
                                   "Savitzky-Golay"    = 17),
                       name = "Pre-processing") +
    labs(x = "RPIQ (validation)", y = NULL,
         title    = "Standardisation index ranking by soil property (PLSR)",
         subtitle = "Higher RPIQ = better generalisation to NIRVascan validation set") +
    theme_pub(base_size = 10) +
    theme(legend.position = "bottom",
          panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))
  
  ggsave(file.path(cfg$dir_figs, "10_index_ranking_rpiq_plsr.pdf"),
         p_rank_plsr, width = 10, height = 8, dpi = 300)
  ggsave(file.path(cfg$dir_figs, "10_index_ranking_rpiq_plsr.jpeg"),
         p_rank_plsr, width = 10, height = 8, dpi = 300)
  
  message("  PLSR figures saved: 09_metrics_heatmap_indices_plsr + 10_index_ranking_rpiq_plsr")
  
} else {
  message("  No PLSR rows found in metrics_df \u2014 skipping PLSR figures.")
}

# ---- 9.5 Normalise RPIQ per property (0-1 scale) ----------------------
# This makes TC, TN, pH, P comparable despite different units
metrics_norm <- metrics_idx_only %>%
  dplyr::group_by(property) %>%
  dplyr::mutate(
    RPIQ_norm = (RPIQ - min(RPIQ, na.rm = TRUE)) /
      (max(RPIQ, na.rm = TRUE) - min(RPIQ, na.rm = TRUE)),
    RMSE_norm = 1 - (RMSE - min(RMSE, na.rm = TRUE)) /
      (max(RMSE, na.rm = TRUE) - min(RMSE, na.rm = TRUE)),
    CCC_norm  = (CCC  - min(CCC,  na.rm = TRUE)) /
      (max(CCC,  na.rm = TRUE)  - min(CCC,  na.rm = TRUE))
  ) %>%
  dplyr::ungroup()

# ---- Aggregate score per index + pp --------------------------------
# Equal weight: RPIQ (40%) + CCC (40%) + RMSE (20%)
index_ranking <- metrics_norm %>%
  dplyr::group_by(index, pp) %>%
  dplyr::summarise(
    score_mean  = round(mean(0.4 * RPIQ_norm +
                               0.4 * CCC_norm  +
                               0.2 * RMSE_norm, na.rm = TRUE), 3),
    RPIQ_mean   = round(mean(RPIQ, na.rm = TRUE), 3),
    CCC_mean    = round(mean(CCC,  na.rm = TRUE), 3),
    RMSE_mean   = round(mean(RMSE, na.rm = TRUE), 3),
    # Count how many properties this index is best for
    n_best      = sum(RPIQ == max(RPIQ)),   # rough check
    .groups     = "drop"
  ) %>%
  dplyr::arrange(desc(score_mean)) %>%
  dplyr::mutate(rank = dplyr::row_number())

message("\n  Index ranking (aggregated across all properties):")
print(index_ranking)

# ---- Best overall index --------------------------------------------
best_index     <- index_ranking$index[1]
best_pp        <- index_ranking$pp[1]
best_score     <- index_ranking$score_mean[1]

message(sprintf("\n  >>> BEST OVERALL: %s | %s | score = %.3f <<<",
                best_index, best_pp, best_score))

write.csv(index_ranking,
          file.path(cfg$dir_tables, "index_overall_ranking.csv"),
          row.names = FALSE)

# ---- Visual ranking — dot plot -------------------------------------
p_rank_overall <- ggplot(index_ranking,
                         aes(x = score_mean,
                             y = reorder(paste(index, pp, sep = "\n"), score_mean),
                             colour = pp, shape = pp)) +
  geom_vline(xintercept = max(index_ranking$score_mean),
             colour = "#009E73", linetype = "dashed",
             linewidth = 0.4, alpha = 0.7) +
  geom_segment(aes(xend = 0,
                   yend = reorder(paste(index, pp, sep = "\n"), score_mean)),
               colour = "grey80", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", score_mean)),
            hjust = -0.35, size = 3, colour = "grey30") +
  scale_colour_manual(
    values = c("No pre-processing" = "#0072B2",
               "Savitzky-Golay"    = "#E69F00"),
    name   = "Pre-processing") +
  scale_shape_manual(
    values = c("No pre-processing" = 16,
               "Savitzky-Golay"    = 17),
    name   = "Pre-processing") +
  scale_x_continuous(limits = c(0, 1.12),
                     expand = expansion(mult = 0.01)) +
  labs(
    x        = "Aggregate score (0\u20131)",
    y        = NULL,
    title    = "Overall standardisation index ranking",
    subtitle = paste0("Score = 0.4 \u00d7 RPIQ\u2099\u2092\u02b3\u1d39 + ",
                      "0.4 \u00d7 CCC\u2099\u2092\u02b3\u1d39 + ",
                      "0.2 \u00d7 (1\u2212RMSE\u2099\u2092\u02b3\u1d39) ",
                      "| averaged across TC, TN, pH, P")
  ) +
  theme_pub(11) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
    legend.position    = "bottom"
  )

# ---- Find best cell per property -------------------------------------------
best_per_property <- metrics_idx_only %>%
  dplyr::mutate(label = paste(index, pp, sep = "\n")) %>%
  dplyr::group_by(property) %>%
  dplyr::slice_max(RPIQ, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

# ---- Rebuild heatmap with red rectangle ------------------------------------
p_heat_rank <- ggplot(
  metrics_idx_only %>%
    dplyr::mutate(label = paste(index, pp, sep = "\n")),
  aes(x = reorder(label, -RPIQ), y = property, fill = RPIQ)) +
  
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", RPIQ)),
            size = 2.8, colour = "black") +
  
  # Red rectangle on best cell per property
  geom_tile(data = best_per_property %>%
              dplyr::mutate(label = paste(index, pp, sep = "\n")),
            aes(x = label, y = property),
            fill        = NA,
            colour      = "#C0392B",
            linewidth   = 1.2,
            inherit.aes = FALSE) +
  
  scale_fill_gradient(low  = "#F7FCF5",
                      high = "#00441B",
                      name = "RPIQ") +
  labs(x = NULL, y = NULL,
       title    = "RPIQ by index and soil property",
       subtitle = "Darker green = better | red box = best index per property") +
  theme_pub(10) +
  theme(axis.text.x    = element_text(angle = 45, hjust = 1, size = 8),
        legend.position = "right")

# ---- Combine and save ----------------------------------------------
fig_ranking <- p_rank_overall / p_heat_rank +
  plot_layout(heights = c(1.2, 1)) +
  plot_annotation(
    theme = theme(plot.margin = margin(5, 5, 5, 5))
  )

ggsave(file.path(cfg$dir_figs, "13_best_index_overall_ranking.jpeg"),
       fig_ranking, width = 12, height = 12, dpi = 300, units = "in")

message(sprintf("  Ranking figure saved. Use %s (%s) for the OSSL transfer step.",
                best_index, best_pp))

# =============================================================================
# SECTION 11 - REVISION ANALYSES on the grouped (leave-profile-out) run
#   M2 main-text metrics table | M3 bootstrap CIs | M4 per-ecosystem |
#   M6 effectiveness-criterion reconciliation | M5 split diagnostics.
#   Uses the in-memory objects built above (all_preds, metrics_df, soil,
#   comparison_table, prof_vec, id_cal/id_val). Outputs to results/.
# =============================================================================
message("\n[11] Revision analyses (M2/M3/M4/M6/M5) ...")

cfg_nboot <- 2000L; cfg_boot_seed <- 2026L

soil$ecosystem <- dplyr::case_when(
  grepl("peat",  soil$landuse, ignore.case = TRUE) ~ "Peatland",
  grepl("grass", soil$landuse, ignore.case = TRUE) ~ "Grassland",
  TRUE ~ as.character(soil$landuse))

goof_n <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred); o <- obs[ok]; p <- pred[ok]; n <- length(o)
  if (n < 3) return(data.frame(n = n, MEC = NA_real_, CCC = NA_real_, RMSE = NA_real_,
                               bias = NA_real_, RPD = NA_real_, RPIQ = NA_real_))
  cbind(n = n, goof(o, p))
}

# per-sample predictions with ecosystem
pred_long <- purrr::map_dfr(names(all_preds), function(key) {
  parts <- strsplit(key, ".", fixed = TRUE)[[1]]
  tgt_nm <- parts[1]; algo <- parts[length(parts)]
  spec_nm <- paste(parts[-c(1, length(parts))], collapse = ".")
  if (is.null(targets[[tgt_nm]]) || is.null(spec_datasets[[spec_nm]])) return(NULL)
  d <- all_preds[[key]]
  data.frame(property = targets[[tgt_nm]]$name, spectra = spec_datasets[[spec_nm]]$label,
             model = ifelse(algo == "pls", "PLSR", "Cubist"),
             id = d$id, obs = d$obs, pred = d$pred, stringsAsFactors = FALSE)
}) %>% dplyr::left_join(soil[, c("id", "ecosystem")], by = "id")

# ---- M2: main-text metrics table -------------------------------------------
metrics_overall <- pred_long %>%
  dplyr::group_by(property, spectra, model) %>%
  dplyr::group_modify(~ goof_n(.x$obs, .x$pred)) %>% dplyr::ungroup() %>%
  dplyr::mutate(dplyr::across(c(MEC, CCC, RMSE, bias, RPD, RPIQ), ~ round(.x, 3)))
write.csv(metrics_overall, file.path(cfg$dir_tables, "M2_metrics_overall_long.csv"), row.names = FALSE)
make_wide <- function(df, m) df %>% dplyr::select(spectra, model, property, dplyr::all_of(m)) %>%
  tidyr::pivot_wider(names_from = property, values_from = dplyr::all_of(m)) %>%
  dplyr::mutate(metric = m, .before = 1)
cub <- metrics_overall %>% dplyr::filter(model == "Cubist")
wide_cub <- dplyr::bind_rows(lapply(c("RPIQ", "CCC", "RMSE", "MEC"), make_wide, df = cub))
write.csv(wide_cub, file.path(cfg$dir_tables, "M2_maintext_table_cubist_wide.csv"), row.names = FALSE)

# ---- M4: per-ecosystem metrics + plots -------------------------------------
metrics_eco <- pred_long %>%
  dplyr::group_by(property, spectra, model, ecosystem) %>%
  dplyr::group_modify(~ goof_n(.x$obs, .x$pred)) %>% dplyr::ungroup() %>%
  dplyr::mutate(dplyr::across(c(MEC, CCC, RMSE, bias, RPD, RPIQ), ~ round(.x, 3)))
write.csv(metrics_eco, file.path(cfg$dir_tables, "M4_metrics_per_ecosystem_long.csv"), row.names = FALSE)
best_keys <- metrics_overall %>% dplyr::filter(model == "Cubist", grepl("^Index", spectra)) %>%
  dplyr::group_by(property) %>% dplyr::slice_max(RPIQ, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
plot_df <- pred_long %>% dplyr::filter(model == "Cubist",
  (spectra %in% best_keys$spectra) | grepl("^ASD NIR|^NIRVascan NIR", spectra)) %>%
  dplyr::mutate(residual = pred - obs)
ggsave(file.path(cfg$dir_figs, "M4_residuals_by_ecosystem.jpeg"),
  ggplot(plot_df, aes(obs, residual, colour = ecosystem)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.4) +
    geom_point(size = 1.6, alpha = 0.7) + facet_wrap(~property, scales = "free") +
    scale_colour_manual(values = c(Grassland = "#56B4E9", Peatland = "#E69F00"), name = NULL) +
    labs(x = "Observed (lab)", y = "Residual (pred - obs)",
         title = "M4 - Validation residuals by ecosystem (Cubist, grouped split)") +
    theme_pub(10) + theme(legend.position = "bottom"), width = 10, height = 8, dpi = 300)
ggsave(file.path(cfg$dir_figs, "M4_obs_pred_by_ecosystem.jpeg"),
  ggplot(plot_df, aes(obs, pred, colour = ecosystem)) +
    geom_abline(slope = 1, intercept = 0, colour = "black", linewidth = 0.5) +
    geom_point(size = 1.6, alpha = 0.7) + facet_wrap(~property, scales = "free") +
    scale_colour_manual(values = c(Grassland = "#56B4E9", Peatland = "#E69F00"), name = NULL) +
    labs(x = "Observed (lab)", y = "Predicted",
         title = "M4 - Observed vs predicted by ecosystem (Cubist, grouped split)") +
    theme_pub(10) + theme(legend.position = "bottom"), width = 10, height = 8, dpi = 300)

# ---- M3: bootstrap confidence intervals ------------------------------------
ci_one <- function(df) {
  g <- goof_n(df$obs, df$pred); mets <- c("MEC","CCC","RMSE","bias","RPD","RPIQ")
  if (nrow(df) >= 4) {
    set.seed(cfg_boot_seed)
    M <- replicate(cfg_nboot, {
      s <- sample.int(nrow(df), nrow(df), replace = TRUE); gg <- goof_n(df$obs[s], df$pred[s])
      c(MEC = gg$MEC, CCC = gg$CCC, RMSE = gg$RMSE, bias = gg$bias, RPD = gg$RPD, RPIQ = gg$RPIQ) })
    lo <- apply(M, 1, quantile, 0.025, na.rm = TRUE); hi <- apply(M, 1, quantile, 0.975, na.rm = TRUE)
  } else { lo <- hi <- setNames(rep(NA_real_, 6), mets) }
  data.frame(metric = mets, estimate = as.numeric(g[mets]),
             lower = as.numeric(lo[mets]), upper = as.numeric(hi[mets]), n = g$n)
}
ci_overall <- pred_long %>% dplyr::group_by(property, spectra, model) %>%
  dplyr::group_modify(~ ci_one(.x)) %>% dplyr::ungroup() %>%
  dplyr::mutate(dplyr::across(c(estimate, lower, upper), ~ round(.x, 3)))
write.csv(ci_overall, file.path(cfg$dir_tables, "M3_bootstrap_CI_overall.csv"), row.names = FALSE)
ci_eco <- pred_long %>% dplyr::group_by(property, spectra, model, ecosystem) %>%
  dplyr::group_modify(~ ci_one(.x)) %>% dplyr::ungroup() %>%
  dplyr::mutate(dplyr::across(c(estimate, lower, upper), ~ round(.x, 3)))
write.csv(ci_eco, file.path(cfg$dir_tables, "M3_bootstrap_CI_per_ecosystem.csv"), row.names = FALSE)
ci_plot_df <- ci_overall %>% dplyr::filter(model == "Cubist", metric == "RPIQ", grepl("^Index", spectra))
ggsave(file.path(cfg$dir_figs, "M3_RPIQ_bootstrap_CI.jpeg"),
  ggplot(ci_plot_df, aes(estimate, reorder(spectra, estimate))) +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25, colour = "grey50") +
    geom_point(size = 2.2, colour = "#0072B2") + facet_wrap(~property, scales = "free") +
    labs(x = "RPIQ (validation) with 95% bootstrap CI", y = NULL,
         title = "M3 - RPIQ uncertainty across transfer indices (Cubist, grouped split)",
         subtitle = "Overlapping intervals = ranking difference not distinguishable from noise") +
    theme_pub(10), width = 11, height = 8, dpi = 300)

# ---- M6: cal-vs-val spectral reduction with Section-2.9 flags ---------------
if (exists("comparison_table")) {
  m6 <- comparison_table %>%
    dplyr::transmute(Index, Method, RMSE_cal, Reduction_cal_pct = Delta_cal,
                     RMSE_val, Reduction_val_pct = Delta_val,
                     Effective_val_ge50 = Delta_val >= 50,
                     Overfit_val_lt0 = Delta_val < 0,
                     Cal_to_val_gap_pts = round(Delta_cal - Delta_val, 1))
  write.csv(m6, file.path(cfg$dir_tables, "M6_spectral_reduction_cal_vs_val.csv"), row.names = FALSE)
  cat(sprintf("\n  M6: %d of %d methods meet the >=50%% val criterion; min val reduction = %.1f%%.\n",
              sum(m6$Effective_val_ge50), nrow(m6), min(m6$Reduction_val_pct)))
}

# ---- M5: split diagnostics (grouped = 0 straddling; random split for reference)
prof_cal <- prof_vec[nirv_for_clhs$id %in% id_cal]
val_eco  <- soil$ecosystem[match(id_val, soil$id)]; cal_eco <- soil$ecosystem[match(id_cal, soil$id)]
grp <- data.frame(split = "grouped (leave-profile-out)",
  n_cal = length(id_cal), n_val = length(id_val),
  cal_grassland = sum(cal_eco == "Grassland"), cal_peat = sum(cal_eco == "Peatland"),
  val_grassland = sum(val_eco == "Grassland"), val_peat = sum(val_eco == "Peatland"),
  n_val_sharing_profile_with_cal = sum(prof_vec[nirv_for_clhs$id %in% id_val] %in% prof_cal))
# reference: what the ORIGINAL random (sample-level) cLHS split would have shared
set.seed(cfg$random_seed)
rpca <- prcomp(nirv_mat, scale. = TRUE, center = TRUE)$x[, 1:10]
ridx <- clhs::clhs(as.data.frame(rpca), size = round(nrow(nirv_for_clhs) * cfg$cal_frac),
                   iter = cfg$clhs_iter, simple = TRUE, progress = FALSE)
rid_cal <- nirv_for_clhs$id[ridx]; rid_val <- nirv_for_clhs$id[-ridx]
rprof_cal <- prof_vec[nirv_for_clhs$id %in% rid_cal]
ref <- data.frame(split = "random (sample-level cLHS)",
  n_cal = length(rid_cal), n_val = length(rid_val),
  cal_grassland = NA, cal_peat = NA, val_grassland = NA, val_peat = NA,
  n_val_sharing_profile_with_cal = sum(prof_vec[nirv_for_clhs$id %in% rid_val] %in% rprof_cal))
m5 <- rbind(grp, ref)
write.csv(m5, file.path(cfg$dir_tables, "M5_split_diagnostics.csv"), row.names = FALSE)
cat("\n--- M5: split diagnostics ---\n"); print(m5)


# =============================================================================
# SECTION 12 - M7 (transfer vs local NIRVascan), M9 baseline comparison,
#              C16 PLSR components, M11(b) EPO (non-DS-family method)
# =============================================================================
message("\n[12] M7 / M9 / C16 / M11(b) analyses ...")

cub_m <- metrics_overall %>% dplyr::filter(model == "Cubist") %>%
  dplyr::mutate(approach = dplyr::case_when(
    grepl("no transfer", spectra)                 ~ "Scatter-correction (no transfer)",
    grepl("^Index", spectra)                      ~ "Transfer (DS/CF family)",
    grepl("^ASD NIR", spectra)                    ~ "ASD reference (upper bound)",
    grepl("^NIRVascan NIR", spectra)              ~ "Native local NIRVascan",
    TRUE ~ "other"))

# ---- M7: transfer vs native local NIRVascan vs ASD (best per property) -----
m7 <- cub_m %>%
  dplyr::filter(approach %in% c("Native local NIRVascan", "Transfer (DS/CF family)",
                                "ASD reference (upper bound)")) %>%
  dplyr::group_by(property, approach) %>%
  dplyr::slice_max(RPIQ, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::select(property, approach, spectra, RMSE, RPIQ, CCC)
write.csv(m7, file.path(cfg$dir_tables, "M7_transfer_vs_local_nirvascan.csv"), row.names = FALSE)
m7_verdict <- m7 %>% dplyr::select(property, approach, RPIQ) %>%
  tidyr::pivot_wider(names_from = approach, values_from = RPIQ) %>%
  dplyr::mutate(transfer_beats_local =
    `Transfer (DS/CF family)` > `Native local NIRVascan`)
write.csv(m7_verdict, file.path(cfg$dir_tables, "M7_verdict.csv"), row.names = FALSE)
cat("\n--- M7: does transfer beat a native local NIRVascan model? ---\n"); print(m7_verdict)

# ---- M9: scatter-correction (no transfer) vs best transfer, per property ---
m9 <- cub_m %>%
  dplyr::filter(approach %in% c("Scatter-correction (no transfer)",
                                "Transfer (DS/CF family)", "Native local NIRVascan")) %>%
  dplyr::group_by(property, approach) %>%
  dplyr::slice_max(RPIQ, n = 1, with_ties = FALSE) %>% dplyr::ungroup() %>%
  dplyr::select(property, approach, spectra, RMSE, RPIQ, CCC)
write.csv(m9, file.path(cfg$dir_tables, "M9_scatter_correction_vs_transfer.csv"), row.names = FALSE)
cat("\n--- M9: can SNV / 1st-derivative (no transfer) rival the transfer methods? ---\n"); print(m9)

# ---- C16: PLSR components selected per model (one-SE rule) ------------------
pls_keys <- grep("\\.pls$", names(all_models), value = TRUE)
c16 <- purrr::map_dfr(pls_keys, function(k) {
  parts <- strsplit(k, ".", fixed = TRUE)[[1]]
  sp <- paste(parts[-c(1, length(parts))], collapse = ".")
  data.frame(property = targets[[parts[1]]]$name,
             spectra = spec_datasets[[sp]]$label,
             ncomp_oneSE = all_models[[k]]$ncomp_opt)
})
write.csv(c16, file.path(cfg$dir_tables, "C16_plsr_ncomponents.csv"), row.names = FALSE)
cat(sprintf("\n  C16: PLSR components (one-SE) range %d-%d (median %d).\n",
            min(c16$ncomp_oneSE), max(c16$ncomp_oneSE), as.integer(median(c16$ncomp_oneSE))))

# ---- M11(b): EPO (External Parameter Orthogonalisation), a non-DS method ----
# Removes the top-k instrument-difference directions estimated from the paired
# calibration set, then models EPO-projected ASD cal -> EPO-projected NIRVascan val.
epo_result <- tryCatch({
  epo_fit <- function(target_cal, source_cal, k = 2) {
    D  <- target_cal - source_cal
    sv <- svd(D); P <- sv$v[, seq_len(k), drop = FALSE]
    diag(ncol(D)) - P %*% t(P)
  }
  Q <- epo_fit(target_orig_cal, source_orig_cal, k = 2)   # from Section 6 objects
  nirv_val_mat <- get_mat(spec$nirv_orig$val, spec$nirv_orig$val$id)
  Xcal <- target_orig_cal %*% Q; colnames(Xcal) <- as.character(wl_target)
  Xval <- nirv_val_mat    %*% Q; colnames(Xval) <- as.character(wl_target)
  cal_ids <- intersect(spec$asd_orig$cal$id, spec$nirv_orig$cal$id)
  val_ids <- spec$nirv_orig$val$id
  purrr::map_dfr(names(targets), function(tn) {
    tg <- targets[[tn]]
    yc <- tg$trans(soil[[tg$col]][match(cal_ids, soil$id)])
    yv <- soil[[tg$col]][match(val_ids, soil$id)]
    ok <- is.finite(yc)
    fit <- fit_cubist(Xcal[ok, , drop = FALSE], yc[ok],
                      folds = cfg$cub_folds, repeats = cfg$cub_repeats)
    pr <- tg$inv(predict_cubist(fit, Xval))
    cbind(data.frame(property = tg$name, method = "EPO (k=2)"), goof_n(yv, pr))
  })
}, error = function(e) { message("   EPO skipped: ", e$message); NULL })
if (!is.null(epo_result)) {
  epo_result <- epo_result %>% dplyr::mutate(dplyr::across(c(MEC, CCC, RMSE, bias, RPD, RPIQ), ~ round(.x, 3)))
  write.csv(epo_result, file.path(cfg$dir_tables, "M11b_EPO_cubist.csv"), row.names = FALSE)
  cat("\n--- M11(b): EPO (non-DS family) vs the DS/CF transfer methods ---\n"); print(epo_result)
}

message("\nALL DONE. Grouped leave-profile-out results + revision analyses in: ",
        normalizePath(cfg$dir_results, mustWork = FALSE))

# ---- M3b: CCC and MEC bootstrap CIs (same layout as the RPIQ figure) --------
plot_ci_metric <- function(ci_df, met, xlab, ref_line = NULL, file_tag) {
  d <- ci_df %>%
    dplyr::filter(model == "Cubist", metric == met, grepl("^Index", spectra)) %>%
    dplyr::mutate(spectra = factor(spectra, levels = rev(sort(unique(spectra)))))
  p <- ggplot(d, aes(estimate, spectra))
  if (!is.null(ref_line))
    p <- p + geom_vline(xintercept = ref_line, linetype = "dashed", colour = "grey60")
  p <- p +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.25, colour = "grey50") +
    geom_point(size = 2.2, colour = "#0072B2") +
    facet_wrap(~property, scales = "free_x") +
    labs(x = sprintf("%s (validation) with 95%% bootstrap CI", xlab), y = NULL,
         title = sprintf("M3 - %s uncertainty across transfer indices (Cubist, grouped split)", met),
         subtitle = "Overlapping intervals = ranking difference not distinguishable from noise") +
    theme_pub(10)
  ggsave(file.path(cfg$dir_figs, sprintf("M3_%s_bootstrap_CI.jpeg", file_tag)),
         p, width = 11, height = 8, dpi = 300)
  invisible(p)
}

plot_ci_metric(ci_overall, "CCC", "CCC", file_tag = "CCC")
plot_ci_metric(ci_overall, "MEC", "MEC", ref_line = 0, file_tag = "MEC")
message("  M3b: CCC and MEC bootstrap CI figures saved.")

# =============================================================================
# SECTION 13 - OSSL CASE STUDY (Total Carbon only) — OSSL v1.3, grouped split
#
# Same design as the v3 case study, re-run on the grouped (leave-profile-out)
# split and on the updated OSSL release (v1.3, downloaded per dataset).
#   A: OSSL only           (vis-NIR 400-2450 nm, PCA) -> val: local ASD full range
#   B: OSSL + local ASD    (vis-NIR 400-2450 nm, PCA) -> val: local ASD full range
#   C: OSSL + local ASD    (NIR 950-1650 nm, PCA)     -> val: local ASD NIR +
#                                                        top-2 transferred NIRVascan
# Extra for the revision:
#   C18  - instrument / dataset composition of the OSSL subset actually used
#   C14  - absolute errors per ecosystem (grassland vs peatland)
# Needs: R.utils (for fread on .csv.gz). Downloads are cached in data/ossl_v1.3.
# =============================================================================
message("\n[13] OSSL case study (TC, OSSL v1.3) ...")

ossl_cfg <- list(
  version     = "v1.3",
  datasets    = c("KSSL"), # , "ICRAF_ISRIC", "LUCAS", "BESB", "Geocradle", "HSDOS", "LF_BRA"
  asd_only    = FALSE,   # TRUE = keep only ASD-measured OSSL spectra (C18)
  dir         = file.path(cfg$dir_data, "ossl_v1.3"),
  benchmark   = FALSE,   # TRUE = quick test on n_bench OSSL samples
  n_bench     = 3000,
  n_pca_full  = 30,
  n_pca_nir   = 20,
  cub_folds   = 10,
  cub_repeats = 5,
  n_workers   = 4
)
dir.create(ossl_cfg$dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("R.utils", quietly = TRUE)) install.packages("R.utils")
options(timeout = max(3600, getOption("timeout")))

wl_asd_full <- 400:2450

# ---- 13.1 Download (cached) -------------------------------------------------
ossl_get <- function(ds, type) {
  f   <- file.path(ossl_cfg$dir, sprintf("%s_ossl_%s_%s.csv.gz", ds, type, ossl_cfg$version))
  url <- sprintf("https://storage.googleapis.com/soilspec4gg-public/datasets/%s/ossl_%s_%s.csv.gz",
                 ds, type, ossl_cfg$version)
  if (!file.exists(f) || file.size(f) < 1000) {
    message(sprintf("  downloading %s %s ...", ds, type))
    ok <- tryCatch({ utils::download.file(url, f, mode = "wb", quiet = TRUE); TRUE },
                   error = function(e) { message("    failed: ", e$message); FALSE })
    if (!ok) { if (file.exists(f)) file.remove(f); return(NA_character_) }
  }
  f
}

# resample one dataset's spectra to a target grid (only rows that cover the range)
ossl_resample <- function(mat, wl, grid) {
  inr <- wl >= min(grid) - 5 & wl <= max(grid) + 5
  if (sum(inr) < 10 || min(wl) > min(grid) || max(wl) < max(grid)) return(NULL)
  m  <- mat[, inr, drop = FALSE]; ok <- stats::complete.cases(m)
  if (!any(ok)) return(NULL)
  out <- matrix(NA_real_, nrow(mat), length(grid), dimnames = list(NULL, as.character(grid)))
  out[ok, ] <- prospectr::resample(m[ok, , drop = FALSE], wl[inr], grid, interpol = "spline")
  out
}

# ---- 13.2 Read, join, harmonise each dataset ---------------------------------
ossl_parts <- list(); ossl_comp <- list()
for (ds in ossl_cfg$datasets) {
  f_lab <- ossl_get(ds, "soillab"); f_vn <- ossl_get(ds, "visnir")
  if (is.na(f_lab) || is.na(f_vn)) next
  lab <- data.table::fread(f_lab, data.table = FALSE, showProgress = FALSE)
  # v1.3: per-dataset files keyed by id.layer_local_c (v1.2 used id.layer_uuid_txt)
  vn_names <- names(data.table::fread(f_vn, nrows = 0))
  key_cand <- intersect(grep("^id\\.layer|uuid", names(lab), value = TRUE),
                        grep("^id\\.layer|uuid", vn_names,  value = TRUE))
  key <- c(grep("layer", key_cand, value = TRUE), key_cand)[1]
  if (is.na(key)) { message(sprintf("  %s: no shared layer ID column, skipped.", ds)); next }
  tc_col <- if ("c.tot_usda.a622_w.pct" %in% names(lab)) "c.tot_usda.a622_w.pct" else
    grep("^c\\.tot", names(lab), value = TRUE)[1]
  if (is.na(tc_col)) { message(sprintf("  %s: no total-carbon column, skipped.", ds)); next }
  lab <- data.frame(key = as.character(lab[[key]]), tc.perc = as.numeric(lab[[tc_col]]))
  lab <- lab[is.finite(lab$tc.perc) & lab$tc.perc >= 0 & lab$tc.perc <= 100, ]
  if (!nrow(lab)) { message(sprintf("  %s: no TC values, skipped.", ds)); next }
  
  vn <- data.table::fread(f_vn, data.table = FALSE, showProgress = FALSE)
  sc <- grep("^scan_visnir\\.[0-9.]+_ref$", names(vn), value = TRUE)
  if (!length(sc)) { message(sprintf("  %s: no visnir reflectance columns, skipped.", ds)); next }
  inst_col <- c(grep("model|instrument", names(vn), value = TRUE, ignore.case = TRUE),
                grep("optics", names(vn), value = TRUE, ignore.case = TRUE))[1]
  inst <- if (!is.na(inst_col)) as.character(vn[[inst_col]]) else NA_character_
  vn <- data.frame(key = as.character(vn[[key]]),
                   instrument = if (length(inst) == nrow(vn)) inst else NA_character_,
                   vn[, sc], check.names = FALSE)
  # several scans per layer -> average them (one spectrum per layer)
  if (anyDuplicated(vn$key)) {
    vdt  <- data.table::as.data.table(vn)
    inst <- vdt[, .(instrument = instrument[1]), by = key]
    vdt  <- vdt[, lapply(.SD, mean, na.rm = TRUE), by = key, .SDcols = sc]
    vn   <- merge(as.data.frame(inst), as.data.frame(vdt), by = "key")
    rm(vdt, inst)
  }
  lab <- lab[!duplicated(lab$key), ]
  d <- merge(lab, vn, by = "key")
  rm(lab, vn); gc()
  if (!nrow(d)) next
  
  wl  <- as.numeric(gsub("^scan_visnir\\.|_ref$", "", sc))
  raw <- as.matrix(d[, sc]); storage.mode(raw) <- "double"
  if (stats::median(raw, na.rm = TRUE) > 1.5) raw <- raw / 100     # % -> 0-1 reflectance
  full <- ossl_resample(raw, wl, wl_asd_full)
  nir  <- ossl_resample(raw, wl, wl_target)
  rm(raw); gc()
  
  ossl_parts[[ds]] <- list(dataset = ds, instrument = d$instrument, y = d$tc.perc,
                           full = full, nir = nir)
  ossl_comp[[ds]] <- d %>% dplyr::mutate(instrument = dplyr::coalesce(instrument, "not reported")) %>%
    dplyr::count(instrument, name = "n_with_TC") %>%
    dplyr::mutate(dataset = ds, covers_400_2450 = !is.null(full), covers_950_1650 = !is.null(nir))
  message(sprintf("  %s: %d samples with TC + vis-NIR (%s)", ds, nrow(d), tc_col))
}
ossl_comp <- dplyr::bind_rows(ossl_comp) %>% dplyr::relocate(dataset)
print(ossl_comp)

# lab <- data.table::fread(file.path(ossl_cfg$dir, "KSSL_ossl_soillab_v1.3.csv.gz"),
#                          data.table = FALSE, nrows = 5)
# vn  <- data.table::fread(file.path(ossl_cfg$dir, "KSSL_ossl_visnir_v1.3.csv.gz"),
#                          data.table = FALSE, nrows = 5)
# grep("id|uuid|code", names(lab), value = TRUE, ignore.case = TRUE)
# grep("id|uuid|code", names(vn),  value = TRUE, ignore.case = TRUE)
# grep("c\\.tot|carbon", names(lab), value = TRUE, ignore.case = TRUE)
# head(grep("scan", names(vn), value = TRUE)); tail(names(vn), 3)

# for (ds in ossl_cfg$datasets) {
#   f  <- file.path(ossl_cfg$dir, sprintf("%s_ossl_soillab_v1.3.csv.gz", ds))
#   nm <- names(data.table::fread(f, nrows = 0))
#   cat(ds, ":", paste(grep("^c\\.|^oc|carbon", nm, value = TRUE, ignore.case = TRUE),
#                      collapse = ", "), "\n")
# }

# ---- 13.3 Stack datasets (optionally ASD only) -------------------------------
stack_part <- function(key) {
  rows <- purrr::map(ossl_parts, function(p) {
    m <- p[[key]]; if (is.null(m)) return(NULL)
    keep <- stats::complete.cases(m)
    if (ossl_cfg$asd_only) {
      is_asd <- if (all(is.na(p$instrument))) rep(p$dataset %in% c("KSSL", "ICRAF_ISRIC"), length(p$y))
                else grepl("ASD|FieldSpec|LabSpec", p$instrument, ignore.case = TRUE)
      keep <- keep & is_asd
    }
    list(x = m[keep, , drop = FALSE], y = p$y[keep],
         ds = rep(p$dataset, sum(keep)), inst = p$instrument[keep])
  }) %>% purrr::compact()
  list(x = do.call(rbind, purrr::map(rows, "x")), y = unlist(purrr::map(rows, "y")),
       ds = unlist(purrr::map(rows, "ds")), inst = unlist(purrr::map(rows, "inst")))
}
ossl_full <- stack_part("full"); ossl_nir <- stack_part("nir")
rm(ossl_parts); gc()

if (ossl_cfg$benchmark) {
  set.seed(cfg$random_seed)
  sb <- function(s) { i <- sample.int(length(s$y), min(ossl_cfg$n_bench, length(s$y)))
                      list(x = s$x[i, ], y = s$y[i], ds = s$ds[i], inst = s$inst[i]) }
  ossl_full <- sb(ossl_full); ossl_nir <- sb(ossl_nir)
}
message(sprintf("  OSSL used: full range n = %d | NIR range n = %d (asd_only = %s)",
                length(ossl_full$y), length(ossl_nir$y), ossl_cfg$asd_only))

# C18: what the OSSL training set actually is
ossl_used <- dplyr::bind_rows(
  data.frame(range = "400-2450 nm (Models A, B)", dataset = ossl_full$ds,
             instrument = dplyr::coalesce(ossl_full$inst, "not reported")),
  data.frame(range = "950-1650 nm (Model C)", dataset = ossl_nir$ds,
             instrument = dplyr::coalesce(ossl_nir$inst, "not reported"))) %>%
  dplyr::count(range, dataset, instrument, name = "n")
write.csv(ossl_used, file.path(cfg$dir_tables, "OSSL_C18_training_composition.csv"), row.names = FALSE)
print(ossl_used)

# ---- 13.4 Top-2 TC transfer indices from the grouped results ---------------
best_tc_top2 <- metrics_idx_only %>%
  dplyr::filter(property == "Total Carbon") %>%
  dplyr::group_by(index) %>% dplyr::slice_max(RPIQ, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>% dplyr::slice_max(RPIQ, n = 2, with_ties = FALSE) %>%
  dplyr::mutate(idx_key = paste0("idx", stringr::str_extract(index, "\\d+")),
                pp_key  = dplyr::if_else(pp == "Savitzky-Golay", "sg", "orig"))
message("  Top-2 TC indices (grouped split):")
print(best_tc_top2[, c("index", "pp", "RMSE", "CCC", "RPIQ")])

# ---- 13.5 Local ASD data on the grouped split ---------------------------------
strip_x <- function(df) { colnames(df) <- sub("^X", "", colnames(df)); df }
mk_num_mat <- function(df, cols)
  matrix(as.numeric(as.matrix(df[, cols])), nrow = nrow(df), dimnames = list(NULL, cols))

wl_cols_asd <- colnames(asd_pp$orig)[suppressWarnings(!is.na(as.numeric(gsub("X", "", colnames(asd_pp$orig)))))]
wl_asd_num  <- as.numeric(gsub("X", "", wl_cols_asd))
keep_full   <- wl_asd_num >= 400 & wl_asd_num <= 2450
asd_full_df <- asd_pp$orig %>% dplyr::filter(!is.na(id), id != lb_id) %>%
  dplyr::select(id, dplyr::all_of(wl_cols_asd[keep_full]))
colnames(asd_full_df)[-1] <- as.character(wl_asd_num[keep_full])

loc_full_cal <- merge(soil[, c("id", "tc.perc")], asd_full_df[asd_full_df$id %in% id_cal, ], by = "id")
loc_full_val <- merge(soil[, c("id", "tc.perc")], asd_full_df[asd_full_df$id %in% id_val, ], by = "id")
loc_nir_cal  <- merge(soil[, c("id", "tc.perc")], strip_x(spec$asd_orig$cal), by = "id")
loc_nir_val  <- merge(soil[, c("id", "tc.perc")], strip_x(spec$asd_orig$val), by = "id")

shared_full <- intersect(colnames(ossl_full$x), colnames(loc_full_cal)[-(1:2)])
shared_nir  <- intersect(colnames(ossl_nir$x),  colnames(loc_nir_cal)[-(1:2)])
message(sprintf("  Local ASD: cal %d / val %d | bands full %d, NIR %d",
                nrow(loc_full_cal), nrow(loc_full_val), length(shared_full), length(shared_nir)))

# ---- 13.6 PCA compression ----------------------------------------------------
pca_pick <- function(p, nmax) min(nmax, which(cumsum(p$sdev^2) / sum(p$sdev^2) >= 0.999)[1])

x_full_cal <- mk_num_mat(loc_full_cal, shared_full); x_full_val <- mk_num_mat(loc_full_val, shared_full)
pca_full   <- prcomp(rbind(ossl_full$x[, shared_full], x_full_cal), center = TRUE, scale. = FALSE)
n_pc_full  <- pca_pick(pca_full, ossl_cfg$n_pca_full)
sc_A       <- predict(pca_full, ossl_full$x[, shared_full])[, 1:n_pc_full]
sc_full_cal <- predict(pca_full, x_full_cal)[, 1:n_pc_full]
sc_full_val <- predict(pca_full, x_full_val)[, 1:n_pc_full]

x_nir_cal <- mk_num_mat(loc_nir_cal, shared_nir); x_nir_val <- mk_num_mat(loc_nir_val, shared_nir)
pca_nir   <- prcomp(rbind(ossl_nir$x[, shared_nir], x_nir_cal), center = TRUE, scale. = FALSE)
n_pc_nir  <- pca_pick(pca_nir, ossl_cfg$n_pca_nir)
sc_ossl_nir <- predict(pca_nir, ossl_nir$x[, shared_nir])[, 1:n_pc_nir]
sc_nir_cal  <- predict(pca_nir, x_nir_cal)[, 1:n_pc_nir]
sc_nir_val  <- predict(pca_nir, x_nir_val)[, 1:n_pc_nir]
message(sprintf("  PCA: full %d PCs | NIR %d PCs", n_pc_full, n_pc_nir))

# ---- 13.7 Cubist fitter (own cluster; resets foreach to sequential after) ---
fit_cubist_ossl <- function(x, y) {
  ctrl <- caret::trainControl(method = "repeatedcv", number = ossl_cfg$cub_folds,
                              repeats = ossl_cfg$cub_repeats, allowParallel = TRUE)
  grid <- expand.grid(committees = c(1, 10, 50, 100), neighbors = c(0, 1, 5, 9))
  cl <- parallel::makeCluster(ossl_cfg$n_workers, type = "PSOCK")
  doParallel::registerDoParallel(cl)
  on.exit({ parallel::stopCluster(cl); foreach::registerDoSEQ() }, add = TRUE)
  caret::train(x = as.data.frame(x), y = y, method = "cubist", trControl = ctrl, tuneGrid = grid)
}
pred_df <- function(m, sc) as.numeric(predict(m, newdata = as.data.frame(sc)))

# ---- 13.8 Models A, B, C ----------------------------------------------------
cub_A  <- fit_cubist_ossl(sc_A, ossl_full$y)
pred_A <- pred_df(cub_A, sc_full_val)
cub_B  <- fit_cubist_ossl(rbind(sc_A, sc_full_cal), c(ossl_full$y, loc_full_cal$tc.perc))
pred_B <- pred_df(cub_B, sc_full_val)
cub_C  <- fit_cubist_ossl(rbind(sc_ossl_nir, sc_nir_cal), c(ossl_nir$y, loc_nir_cal$tc.perc))
pred_C_asd <- pred_df(cub_C, sc_nir_val)

nirv_results <- purrr::map(seq_len(nrow(best_tc_top2)), function(i) {
  lab   <- sprintf("%s (%s)", best_tc_top2$index[i], best_tc_top2$pp[i])
  tv    <- strip_x(transferred[[paste0("val_", best_tc_top2$pp_key[i])]][[best_tc_top2$idx_key[i]]])
  v     <- merge(soil[, c("id", "tc.perc")], tv, by = "id")
  sc    <- predict(pca_nir, mk_num_mat(v, shared_nir))[, 1:n_pc_nir]
  list(label = lab, id = v$id, obs = v$tc.perc, pred = pred_df(cub_C, sc))
})

# ---- 13.9 Metrics: overall + per ecosystem (C14) ------------------------------
ossl_runs <- c(
  list(list(model = "A: OSSL only",        val_set = "ASD full range", n_cal = length(ossl_full$y),
            id = loc_full_val$id, obs = loc_full_val$tc.perc, pred = pred_A),
       list(model = "B: OSSL + local ASD", val_set = "ASD full range",
            n_cal = length(ossl_full$y) + nrow(loc_full_cal),
            id = loc_full_val$id, obs = loc_full_val$tc.perc, pred = pred_B),
       list(model = "C: OSSL + local ASD", val_set = "ASD NIR range",
            n_cal = length(ossl_nir$y) + nrow(loc_nir_cal),
            id = loc_nir_val$id, obs = loc_nir_val$tc.perc, pred = pred_C_asd)),
  purrr::map(nirv_results, function(r)
    list(model = "C: OSSL + local ASD", val_set = paste("NIRVascan into ASD |", r$label),
         n_cal = length(ossl_nir$y) + nrow(loc_nir_cal), id = r$id, obs = r$obs, pred = r$pred)))

ossl_pred_long <- purrr::map_dfr(ossl_runs, function(r)
  data.frame(model = r$model, val_set = r$val_set, n_cal = r$n_cal,
             id = r$id, obs = r$obs, pred = r$pred)) %>%
  dplyr::left_join(soil[, c("id", "ecosystem")], by = "id")

ossl_metrics <- ossl_pred_long %>%
  dplyr::group_by(model, val_set, n_cal) %>%
  dplyr::group_modify(~ goof_n(.x$obs, .x$pred)) %>% dplyr::ungroup() %>%
  dplyr::mutate(dplyr::across(where(is.numeric) & !c(n_cal, n), ~ round(.x, 3)))
ossl_metrics_eco <- ossl_pred_long %>%
  dplyr::group_by(model, val_set, ecosystem) %>%
  dplyr::group_modify(~ cbind(goof_n(.x$obs, .x$pred),
                              mean_obs = mean(.x$obs), MAE = mean(abs(.x$obs - .x$pred)))) %>%
  dplyr::ungroup() %>% dplyr::mutate(dplyr::across(where(is.numeric) & !n, ~ round(.x, 3)))

write.csv(ossl_metrics,     file.path(cfg$dir_tables, "OSSL_tc_metrics_overall.csv"),       row.names = FALSE)
write.csv(ossl_metrics_eco, file.path(cfg$dir_tables, "OSSL_C14_tc_metrics_per_ecosystem.csv"), row.names = FALSE)
write.csv(ossl_pred_long,   file.path(cfg$dir_tables, "OSSL_tc_predictions.csv"),           row.names = FALSE)
print(ossl_metrics); print(ossl_metrics_eco)

# ---- 13.10 Figures -------------------------------------------------------------
ax <- c(0, max(60, ceiling(max(ossl_pred_long$obs, ossl_pred_long$pred, na.rm = TRUE))))
op_panels <- purrr::map(ossl_runs, function(r) {
  g <- goof(observed = r$obs, predicted = r$pred)
  obs_pred_plot(r$pred, r$obs, unit = "%", axis_lim = ax,
                title = sprintf("%s\n%s | RPIQ = %.2f", r$model, r$val_set, g$RPIQ))
})
ggsave(file.path(cfg$dir_figs, "OSSL_tc_obs_pred_all.jpeg"),
       patchwork::wrap_plots(op_panels, ncol = 3) +
         patchwork::plot_annotation(
           title = sprintf("Total Carbon - OSSL %s case study (grouped split, val n = %d)",
                           ossl_cfg$version, nrow(loc_full_val))),
       width = 14, height = 4.8 * ceiling(length(op_panels) / 3), dpi = 300)

ggsave(file.path(cfg$dir_figs, "OSSL_C14_obs_pred_by_ecosystem.jpeg"),
  ggplot(dplyr::mutate(ossl_pred_long, panel = paste(model, val_set, sep = "\n")),
         aes(obs, pred, colour = ecosystem)) +
    geom_abline(linetype = "dashed", colour = "grey50") + geom_point(size = 1.8, alpha = 0.8) +
    facet_grid(ecosystem ~ panel, scales = "free") +
    scale_colour_manual(values = c(Grassland = "#E69F00", Peatland = "#0072B2"), guide = "none") +
    labs(x = "Observed TC (%)", y = "Predicted TC (%)",
         title = "OSSL case study - TC predictions within each ecosystem") +
    theme_pub(10), width = 16, height = 7, dpi = 300)

var_exp_nir <- round(summary(pca_nir)$importance[2, 1:3] * 100, 1)
pc_df <- dplyr::bind_rows(
  data.frame(sc_ossl_nir[, 1:3], set = "OSSL (calibration)"),
  data.frame(sc_nir_val[, 1:3],  set = "Local ASD (validation)"))
pc_panel <- function(a, b) {
  ggplot(pc_df, aes(.data[[a]], .data[[b]], colour = set)) +
    geom_point(data = subset(pc_df, set == "OSSL (calibration)"), size = 0.6, alpha = 0.15) +
    geom_point(data = subset(pc_df, set != "OSSL (calibration)"), size = 2, alpha = 0.9, shape = 17) +
    stat_ellipse(linetype = "dashed") +
    scale_colour_manual(values = c("OSSL (calibration)" = "#0072B2", "Local ASD (validation)" = "#C0392B"),
                        name = NULL) +
    labs(x = sprintf("%s (%.1f%%)", a, var_exp_nir[as.integer(sub("PC", "", a))]),
         y = sprintf("%s (%.1f%%)", b, var_exp_nir[as.integer(sub("PC", "", b))])) +
    theme_pub(11) + theme(legend.position = "bottom")
}
ggsave(file.path(cfg$dir_figs, "OSSL_pca_coverage_nir.jpeg"),
       (pc_panel("PC1", "PC2") + pc_panel("PC1", "PC3")) +
         patchwork::plot_layout(guides = "collect") +
         patchwork::plot_annotation(
           title = sprintf("OSSL %s coverage vs local ASD validation (NIR 950-1650 nm, PCA)", ossl_cfg$version),
           subtitle = sprintf("OSSL n = %d | local val n = %d", nrow(sc_ossl_nir), nrow(sc_nir_val))) &
         theme(legend.position = "bottom"),
       width = 11, height = 5.5, dpi = 300)

# ---- 13.11 Save models ----------------------------------------------------------
saveRDS(list(model = cub_A, pca = pca_full, n_pc = n_pc_full, bands = shared_full),
        file.path(cfg$dir_models, "OSSL_tc_modelA_ossl_only.rds"))
saveRDS(list(model = cub_B, pca = pca_full, n_pc = n_pc_full, bands = shared_full),
        file.path(cfg$dir_models, "OSSL_tc_modelB_ossl_local_full.rds"))
saveRDS(list(model = cub_C, pca = pca_nir, n_pc = n_pc_nir, bands = shared_nir),
        file.path(cfg$dir_models, "OSSL_tc_modelC_ossl_local_nir.rds"))
message("  OSSL case study done: tables OSSL_*.csv, figures OSSL_*.jpeg")

# save the whole workspace (grouped / revision run)
save.image(file.path(cfg$dir_root, "scripts", "calibration_pipeline.RData"))
