# Marco Baldo - contact: baldo@fld.czu.cz
#
# Distributional similarity between real (FID) and sim, using two-sample
# distribution-comparison metrics instead of single summary-value comparisons:
#   OVL (overlapping coefficient): fit a KDE to each sample (shared bandwidth,
#        bw.nrd0 on the pooled data, for comparability), integrate
#        min(f_real(x), f_sim(x)). 1 = identical distributions, 0 = no overlap.
#   AUC (rank-based, NOT ROC-classifier AUC): P(sim > real) via the
#        Mann-Whitney/Wilcoxon rank-sum statistic / (n_real * n_sim).
#        0.5 = indistinguishable, 0 or 1 = fully separated.
#
# TWO LEVELS (both, per Marco):
#  A) PLOT-POOL: for each variable, compare the distribution of a plot-level
#     SUMMARY statistic (n trees, median dbh, median h, basal area, volume)
#     ACROSS ALL PLOTS, real vs sim -- one OVL/AUC per variable per scenario
#     per year. All variables use sim CROPPED to the same 500m2 circle as
#     06d (matched area) -- volume now included this way too, since tree_scen
#     has a confirmed per-tree volume_m3 column (previously it fell back to
#     the uncropped landscape total; that limitation no longer applies).
#  B) PER-PLOT: within EACH plot, compare the raw TREE-LEVEL distribution
#     (every tree's dbh/h/basal-area/volume in that plot), real vs
#     sim-cropped -- one OVL/AUC per plot per variable per scenario per year.
#     Volume is now INCLUDED here too (see A) -- the earlier "skip volume"
#     decision no longer applies now that per-tree sim volume is confirmed.
#     Plots with fewer than min_trees_per_plot trees on EITHER side are
#     flagged (flag_low_n) and get NA instead of an unreliable KDE.
#     Outlier plots (worst overlap) are flagged and plotted; the per-plot
#     OVL/AUC vectors also feed a PCA (one point per plot) to see overall
#     structural-fit clustering/outliers across all three variables at once.

library(tidyverse)

#===============================================================================
# --- LOAD (guarded) -----------------------------------------------------------
#===============================================================================

base_dir              <- "C:/P/DMP_CROSS_CASCADE"
raw_process_data_path <- file.path(base_dir, "03_rawdata/02_process_storage")
sim_root              <- "C:/iLand/2026/Bialowieza/RDS"

if (!exists("FID_2015_clean_alive")) FID_2015_clean_alive <- readRDS(file.path(raw_process_data_path, "FID_order_rds/FID_2015_clean_alive.rds"))
if (!exists("FID_2019_clean_alive")) FID_2019_clean_alive <- readRDS(file.path(raw_process_data_path, "FID_order_rds/FID_2019_clean_alive.rds"))

fid2022_path <- file.path(raw_process_data_path, "FID_order_rds/FID_2022_clean_alive.rds")
if (!exists("FID_2022_clean_alive") && file.exists(fid2022_path)) FID_2022_clean_alive <- readRDS(fid2022_path)
if (exists("FID_2022_clean_alive") && "dead2022" %in% names(FID_2022_clean_alive) && !"dead" %in% names(FID_2022_clean_alive)) {
  FID_2022_clean_alive <- dplyr::rename(FID_2022_clean_alive, dead = dead2022)
}

if (!exists("FID_2015_2019_Info_clean")) FID_2015_2019_Info_clean <- readRDS(file.path(raw_process_data_path, "FID_2015_2019_Info_clean.rds"))

scenario_tags <- c("ALS_V1", "ALS_V2", "FID_V1", "FID_V2")
load_scen_rds <- function(prefix, scenario_tag) {
  fname <- paste0(prefix, "_", scenario_tag, "_FULL.rds")
  candidates <- c(file.path(sim_root, paste0(scenario_tag, "_Full"), fname), file.path(sim_root, fname))
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) { message(fname, " not found -- ", scenario_tag, " skipped."); return(NULL) }
  readRDS(hit[1])
}
tree_scen_list <- list()
for (tag in scenario_tags) {
  t_obj <- paste0("tree_scen_", tag, "_FULL")
  t <- if (exists(t_obj)) get(t_obj) else load_scen_rds("tree_scen", tag)
  if (!is.null(t)) tree_scen_list[[tag]] <- t
}
message("Loaded tree_scen for: ", paste(names(tree_scen_list), collapse = ", "))
if (length(tree_scen_list) > 0) {
  tscols <- names(tree_scen_list[[1]])
  if (!"volume_m3" %in% tscols) message("WARNING: expected column 'volume_m3' not found in tree_scen (columns: ", paste(tscols, collapse = ", "), ") -- volume comparisons below will error/return NA.")
}
scen_dataset <- function(tag) if (grepl("^ALS", tag)) "ALS" else "FID"


#===============================================================================
# --- Real FID sources + crop sim to the same 500m2 circle (as in 06d) --------
#===============================================================================

fid_500_year_dfs <- list(list(df = FID_2015_clean_alive, year = 2015))
if (exists("FID_2019_clean_alive")) fid_500_year_dfs <- append(fid_500_year_dfs, list(list(df = FID_2019_clean_alive, year = 2019)))
if (exists("FID_2022_clean_alive")) fid_500_year_dfs <- append(fid_500_year_dfs, list(list(df = FID_2022_clean_alive, year = 2022)))
real_years_available <- unlist(purrr::map(fid_500_year_dfs, "year"))
fid_df_for <- function(yr) purrr::keep(fid_500_year_dfs, ~ .x$year == yr)[[1]]$df

#-------------------------------------------------------------------------------
# Flag + exclude plots with any missing dbh or h among LIVE real trees, any
# year -- per Marco, a likely source of mismatch if left in silently (NA
# would otherwise just get dropped inside median()/sum(), understating the
# real tree count without anyone noticing). Excluded before common_plots_all
# is computed below, for now.
#-------------------------------------------------------------------------------

missing_dbh_h_by_year <- purrr::map_dfr(fid_500_year_dfs, function(src) {
  src$df %>% dplyr::filter(dead == 0) %>% dplyr::group_by(plotid) %>%
    dplyr::summarise(n_missing_dbh = sum(is.na(dbh)), n_missing_h = sum(is.na(h)), .groups = "drop") %>%
    dplyr::filter(n_missing_dbh > 0 | n_missing_h > 0) %>%
    dplyr::mutate(year = src$year)
})
problematic_plots_missing_dbh_h <- unique(missing_dbh_h_by_year$plotid)
message(length(problematic_plots_missing_dbh_h), " real plots have at least one live tree with missing dbh or h (any year) -- excluded below. See missing_dbh_h_by_year for which plot/year/how many trees.")

fid_500_year_dfs <- purrr::map(fid_500_year_dfs, function(src) {
  src$df <- dplyr::filter(src$df, !plotid %in% problematic_plots_missing_dbh_h)
  src
})

#-------------------------------------------------------------------------------
# Exclude trees below the 4m height threshold (iLand's regeneration/sapling
# layer -- not tracked as individual trees the way adult stems are), applied
# to BOTH real and sim, consistently, before anything downstream is computed.
#-------------------------------------------------------------------------------

# Small-tree filter (Marco, Nov 2026): keep only trees with dbh >= 10 cm AND h >= 4 m,
# applied identically to real FID and all simulations, before anything else.
min_dbh_cm <- 10
min_h_m    <- 4

fid_500_year_dfs <- purrr::map(fid_500_year_dfs, function(src) {
  src$df <- dplyr::filter(src$df, dbh / 10 >= min_dbh_cm, h >= min_h_m)  # real dbh is in mm
  src
})

nominal_plot_area_m2 <- 500
plot_radius_m         <- sqrt(nominal_plot_area_m2 / pi)

plot_centers_real <- FID_2015_2019_Info_clean %>%
  dplyr::select(plotid, center_x = x, center_y = y) %>%
  dplyr::filter(!is.na(center_x), !is.na(center_y))

detect_coord_system <- function(df) {
  if (!all(c("x", "y") %in% names(df))) return("missing")
  if (median(abs(df$x), na.rm = TRUE) > 1000) "real_crs" else "local"
}
crop_to_500m2 <- function(df, coord_sys) {
  if (coord_sys == "local") {
    df %>% dplyr::mutate(dist_to_center = sqrt((x - 50)^2 + (y - 50)^2)) %>%
      dplyr::filter(dist_to_center <= plot_radius_m) %>% dplyr::select(-dist_to_center)
  } else {
    df %>% dplyr::inner_join(plot_centers_real, by = "plotid") %>%
      dplyr::mutate(dist_to_center = sqrt((x - center_x)^2 + (y - center_y)^2)) %>%
      dplyr::filter(dist_to_center <= plot_radius_m) %>% dplyr::select(-center_x, -center_y, -dist_to_center)
  }
}

tree_scen_cropped_list <- list()
for (tag in names(tree_scen_list)) {
  df <- tree_scen_list[[tag]] %>%
    dplyr::mutate(plotid = stringr::str_remove(run, "DB_") %>% stringr::str_remove("\\.sqlite"),
                  calendar_year = year + 2015)
  if ("dead" %in% names(df)) df <- dplyr::filter(df, dead == 0)
  if ("height" %in% names(df) && !"h" %in% names(df)) df <- dplyr::rename(df, h = height)
  coord_sys <- detect_coord_system(df)
  if (tag == names(tree_scen_list)[1]) message("Detected sim coordinate system: ", coord_sys)
  df_cropped <- if (coord_sys == "missing") df else crop_to_500m2(df, coord_sys)
  tree_scen_cropped_list[[tag]] <- dplyr::filter(df_cropped, calendar_year %in% real_years_available, dbh >= min_dbh_cm, h >= min_h_m)  # sim dbh in cm
}

#-------------------------------------------------------------------------------
# ONE common plot set for the WHOLE analysis (both A and B below), per Marco:
# intersection across every real year AND every cropped sim scenario, so every
# row -- plot-pool and per-plot alike -- is built from the exact same plots.
#-------------------------------------------------------------------------------

common_plots_all <- purrr::reduce(
  c(
    purrr::map(fid_500_year_dfs, ~ unique(.x$df$plotid)),
    purrr::map(tree_scen_cropped_list, ~ unique(.x$plotid))
  ),
  intersect
)
message(length(common_plots_all), " plots common to every real year and every cropped sim scenario -- ",
        "used for ALL comparisons below (this is usually capped by whichever source covers the fewest plots, e.g. FID2022's 343).")

fid_500_year_dfs <- purrr::map(fid_500_year_dfs, function(src) {
  src$df <- dplyr::filter(src$df, plotid %in% common_plots_all)
  src
})
tree_scen_cropped_list <- purrr::map(tree_scen_cropped_list, ~ dplyr::filter(.x, plotid %in% common_plots_all))

#===============================================================================
# --- OVL and AUC (two-sample distribution comparison) ------------------------
#===============================================================================

compute_ovl <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  rng <- range(c(x, y))
  bw <- stats::bw.nrd0(c(x, y))                      # shared bandwidth -> comparable smoothing
  if (!is.finite(bw) || bw <= 0) bw <- 0.1
  dx <- stats::density(x, from = rng[1], to = rng[2], n = 512, bw = bw)
  dy <- stats::density(y, from = rng[1], to = rng[2], n = 512, bw = bw)
  overlap <- pmin(dx$y, dy$y)
  raw <- sum(diff(dx$x) * (utils::head(overlap, -1) + utils::tail(overlap, -1)) / 2)   # trapezoid integral
  # OVL is mathematically bounded [0,1] by definition (integral of the min of
  # two densities that each integrate to <=1). Any value outside that range is
  # trapezoid/KDE numerical noise (typically small-n or near-discrete
  # variables like n_species), not a real result -- clip rather than report it.
  pmin(1, pmax(0, raw))
}

compute_auc <- function(x, y) {
  # AUC = P(sim > real), via Wilcoxon rank-sum statistic / (n_real * n_sim)
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 1 || length(y) < 1) return(NA_real_)
  w <- suppressWarnings(stats::wilcox.test(y, x, exact = FALSE)$statistic)
  as.numeric(w) / (length(x) * length(y))
}

#===============================================================================
# A) PLOT-POOL LEVEL -- distribution of plot-level summaries across all plots
#===============================================================================

build_plot_summary_real <- function(df) {
  df %>% dplyr::mutate(dbh_cm = dbh / 10, ba_m2 = pi * (dbh_cm / 200)^2) %>%
    dplyr::group_by(plotid) %>%
    dplyr::summarise(n_trees = dplyr::n(),
                      median_dbh_cm = median(dbh_cm, na.rm = TRUE),
                      median_h_m    = median(h, na.rm = TRUE),
                      basal_area_m2ha = sum(ba_m2, na.rm = TRUE) * 20,
                      volume_m3ha = sum(v, na.rm = TRUE) * 20, .groups = "drop")
}
build_plot_summary_sim <- function(df) {   # df already cropped, dead-filtered, h renamed, dbh in cm
  df %>% dplyr::mutate(ba_m2 = pi * (dbh / 200)^2) %>%
    dplyr::group_by(plotid) %>%
    dplyr::summarise(n_trees = dplyr::n(),
                      median_dbh_cm = median(dbh, na.rm = TRUE),
                      median_h_m    = median(h, na.rm = TRUE),
                      basal_area_m2ha = sum(ba_m2, na.rm = TRUE) * 20,
                      volume_m3ha = sum(volume_m3, na.rm = TRUE) * 20, .groups = "drop")
}

plot_pool_ovl_auc <- purrr::map_dfr(names(tree_scen_cropped_list), function(tag) {
  purrr::map_dfr(real_years_available, function(yr) {
    real_summary <- build_plot_summary_real(dplyr::filter(fid_df_for(yr), dead == 0))
    sim_yr <- dplyr::filter(tree_scen_cropped_list[[tag]], calendar_year == yr)
    if (nrow(sim_yr) == 0) return(tibble::tibble())
    sim_summary <- build_plot_summary_sim(sim_yr)
    common <- intersect(real_summary$plotid, sim_summary$plotid)
    real_summary <- dplyr::filter(real_summary, plotid %in% common)
    sim_summary  <- dplyr::filter(sim_summary,  plotid %in% common)

    purrr::map_dfr(c("n_trees", "median_dbh_cm", "median_h_m", "basal_area_m2ha", "volume_m3ha"), function(var) {
      tibble::tibble(
        scenario = tag, dataset_sim = scen_dataset(tag), year = yr, variable = var,
        scale_note = "500m2-cropped sim vs 500m2 real (matched area)",   # now true for ALL variables, volume included
        n_real_plots = sum(is.finite(real_summary[[var]])), n_sim_plots = sum(is.finite(sim_summary[[var]])),
        OVL = compute_ovl(real_summary[[var]], sim_summary[[var]]),
        AUC = compute_auc(real_summary[[var]], sim_summary[[var]])
      )
    })
  })
}) %>%
  dplyr::arrange(variable, dataset_sim, scenario, year)
plot_pool_ovl_auc

#===============================================================================
# B) PER-PLOT LEVEL -- tree-level distributions within each plot
#    Volume now INCLUDED (confirmed per-tree volume_m3 in tree_scen) -- the
#    earlier "skip volume here" decision was made when no per-tree sim volume
#    was known to exist; that's no longer the case, so it's added below like
#    dbh/h/basal-area. Say so if you'd rather keep it plot-pool-only.
#===============================================================================

min_trees_per_plot <- 5   # below this on either side, OVL/AUC is unreliable -> NA + flagged

compare_plot_variable <- function(real_vec, sim_vec, var_label, min_n) {
  n_ok <- sum(is.finite(real_vec)) >= min_n && sum(is.finite(sim_vec)) >= min_n
  tibble::tibble(
    variable = var_label,
    n_real_trees = sum(is.finite(real_vec)), n_sim_trees = sum(is.finite(sim_vec)),
    OVL = if (n_ok) compute_ovl(real_vec, sim_vec) else NA_real_,
    AUC = if (n_ok) compute_auc(real_vec, sim_vec) else NA_real_,
    flag_low_n = !n_ok
  )
}

per_plot_ovl_auc <- purrr::map_dfr(names(tree_scen_cropped_list), function(tag) {
  purrr::map_dfr(real_years_available, function(yr) {
    real_yr_df <- fid_df_for(yr) %>% dplyr::filter(dead == 0) %>%
      dplyr::mutate(dbh_cm = dbh / 10, ba_m2 = pi * (dbh_cm / 200)^2)
    sim_yr_df <- tree_scen_cropped_list[[tag]] %>% dplyr::filter(calendar_year == yr) %>%
      dplyr::mutate(ba_m2 = pi * (dbh / 200)^2)
    if (nrow(sim_yr_df) == 0) return(tibble::tibble())

    common_plots <- intersect(unique(real_yr_df$plotid), unique(sim_yr_df$plotid))

    purrr::map_dfr(common_plots, function(pid) {
      real_p <- dplyr::filter(real_yr_df, plotid == pid)
      sim_p  <- dplyr::filter(sim_yr_df,  plotid == pid)
      dplyr::bind_rows(
        compare_plot_variable(real_p$dbh_cm, sim_p$dbh,        "dbh_cm",        min_trees_per_plot),
        compare_plot_variable(real_p$h,      sim_p$h,          "h_m",           min_trees_per_plot),
        compare_plot_variable(real_p$ba_m2,  sim_p$ba_m2,      "basal_area_m2", min_trees_per_plot),
        compare_plot_variable(real_p$v,      sim_p$volume_m3,  "volume_m3",     min_trees_per_plot)
      ) %>% dplyr::mutate(plotid = pid)
    }) %>% dplyr::mutate(year = yr)
  }) %>% dplyr::mutate(scenario = tag, dataset_sim = scen_dataset(tag))
})

n_flagged <- sum(per_plot_ovl_auc$flag_low_n)
message(n_flagged, " of ", nrow(per_plot_ovl_auc), " plot-variable-scenario-year rows flagged for too few trees (<", min_trees_per_plot, ") on at least one side.")

#-------------------------------------------------------------------------------
# Outlier plots: flag worst OVL per variable/scenario/year (below threshold
# AND bottom 10% -- both flags kept so you can pick the stricter one)
#-------------------------------------------------------------------------------

ovl_flag_threshold <- 0.5

per_plot_ovl_auc <- per_plot_ovl_auc %>%
  dplyr::group_by(variable, scenario, year) %>%
  dplyr::mutate(
    flag_low_ovl_abs = !is.na(OVL) & OVL < ovl_flag_threshold,
    flag_low_ovl_pct = !is.na(OVL) & OVL <= stats::quantile(OVL, 0.10, na.rm = TRUE)
  ) %>%
  dplyr::ungroup()

#===============================================================================
# --- Visualization: distribution of per-plot OVL, worst offenders, PCA -------
#===============================================================================

plot_ovl_hist <- ggplot2::ggplot(per_plot_ovl_auc %>% dplyr::filter(!flag_low_n), ggplot2::aes(x = OVL, fill = dataset_sim)) +
  ggplot2::geom_histogram(alpha = 0.6, position = "identity", bins = 30) +
  ggplot2::geom_vline(xintercept = ovl_flag_threshold, linetype = "dashed") +
  ggplot2::facet_wrap(~ variable, ncol = 1, scales = "free_y") +
  ggplot2::labs(title = "Per-plot OVL distribution (dashed line = flag threshold)", x = "OVL", y = "N plot-scenario-year rows", fill = "Sim init") +
  ggplot2::theme_bw()

plot_worst_offenders <- function(df, var, tag, yr, n_show = 20) {
  d <- df %>% dplyr::filter(variable == var, scenario == tag, year == yr, !flag_low_n) %>%
    dplyr::arrange(OVL) %>% utils::head(n_show) %>%
    dplyr::mutate(plotid = factor(plotid, levels = rev(plotid)))
  if (nrow(d) == 0) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(x = OVL, y = plotid)) +
    ggplot2::geom_point(size = 2) +
    ggplot2::geom_vline(xintercept = ovl_flag_threshold, linetype = "dashed") +
    ggplot2::labs(title = paste0("Worst-OVL plots -- ", var, ", ", tag, " (", yr, ")"), x = "OVL", y = "plotid") +
    ggplot2::theme_bw(base_size = 9)
}

worst_offender_plots <- list()
for (var in unique(per_plot_ovl_auc$variable)) {
  for (tag in unique(per_plot_ovl_auc$scenario)) {
    for (yr in unique(per_plot_ovl_auc$year)) {
      p <- plot_worst_offenders(per_plot_ovl_auc, var, tag, yr)
      if (!is.null(p)) worst_offender_plots[[paste(var, tag, yr, sep = "_")]] <- p
    }
  }
}

#-------------------------------------------------------------------------------
# PCA on per-plot OVL/AUC feature vectors (one PCA per scenario x year)
#-------------------------------------------------------------------------------

run_pca_for <- function(df, tag, yr) {
  df_ty <- df %>% dplyr::filter(scenario == tag, year == yr, !flag_low_n)

  wide <- df_ty %>% dplyr::select(plotid, variable, OVL, AUC) %>%
    tidyr::pivot_wider(names_from = variable, values_from = c(OVL, AUC))

  # n_real_trees can differ slightly between variables (e.g. a tree missing
  # height but not dbh), so pull a single representative count via a join
  # rather than assuming it's constant across the dbh/h/BA rows for a plot.
  n_trees_lookup <- df_ty %>% dplyr::filter(variable == "dbh_cm") %>%
    dplyr::select(plotid, n_trees = n_real_trees)
  wide <- wide %>% dplyr::left_join(n_trees_lookup, by = "plotid")

  feature_cols <- setdiff(names(wide), c("plotid", "n_trees"))
  wide_complete <- wide %>% tidyr::drop_na(dplyr::all_of(feature_cols))
  n_dropped <- nrow(wide) - nrow(wide_complete)
  if (nrow(wide_complete) < 4) return(list(plot = NULL, loadings = tibble::tibble()))   # not enough plots for a meaningful PCA

  pca <- stats::prcomp(wide_complete %>% dplyr::select(dplyr::all_of(feature_cols)), scale. = TRUE)
  scores <- tibble::as_tibble(pca$x[, 1:2]) %>%
    dplyr::mutate(plotid = wide_complete$plotid,
                   n_trees = wide_complete$n_trees,
                   mean_OVL = rowMeans(wide_complete %>% dplyr::select(dplyr::starts_with("OVL_"))))
  var_exp <- round(100 * summary(pca)$importance[2, 1:2], 1)

  # Loadings, scaled to sit legibly among the score points (standard biplot scaling)
  loadings <- tibble::as_tibble(pca$rotation[, 1:2], rownames = "feature")
  score_range <- max(abs(range(scores$PC1, scores$PC2)))
  load_range  <- max(abs(c(loadings$PC1, loadings$PC2)))
  arrow_scale <- 0.8 * score_range / load_range
  loadings_scaled <- loadings %>% dplyr::mutate(PC1_arrow = PC1 * arrow_scale, PC2_arrow = PC2 * arrow_scale)

  p <- ggplot2::ggplot(scores, ggplot2::aes(x = PC1, y = PC2)) +
    ggplot2::geom_point(ggplot2::aes(color = mean_OVL, size = n_trees), alpha = 0.8) +
    ggplot2::geom_text(data = scores %>% dplyr::filter(mean_OVL < ovl_flag_threshold),
                        ggplot2::aes(label = plotid), vjust = -0.7, size = 2.5, color = "black") +
    ggplot2::geom_segment(data = loadings_scaled,
                           ggplot2::aes(x = 0, y = 0, xend = PC1_arrow, yend = PC2_arrow),
                           inherit.aes = FALSE, arrow = ggplot2::arrow(length = ggplot2::unit(0.2, "cm")), color = "black") +
    ggplot2::geom_text(data = loadings_scaled,
                        ggplot2::aes(x = PC1_arrow * 1.12, y = PC2_arrow * 1.12, label = feature),
                        inherit.aes = FALSE, size = 3, fontface = "bold", color = "black") +
    ggplot2::scale_color_viridis_c(option = "C") +
    ggplot2::labs(title = paste0("PCA biplot of per-plot OVL/AUC -- ", tag, " (", yr, ")",
                                  ifelse(n_dropped > 0, paste0("  [", n_dropped, " plots dropped: incomplete/low-n]"), "")),
                  x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)"),
                  color = "Mean OVL", size = "N real trees") +
    ggplot2::theme_bw()

  list(plot = p, loadings = loadings %>% dplyr::mutate(scenario = tag, year = yr, .before = 1))
}

pca_plots <- list()
pca_loadings_all <- list()
for (tag in unique(per_plot_ovl_auc$scenario)) {
  for (yr in unique(per_plot_ovl_auc$year)) {
    res <- run_pca_for(per_plot_ovl_auc, tag, yr)
    if (!is.null(res$plot)) pca_plots[[paste(tag, yr, sep = "_")]] <- res$plot
    if (nrow(res$loadings) > 0) pca_loadings_all[[paste(tag, yr, sep = "_")]] <- res$loadings
  }
}
pca_loadings <- dplyr::bind_rows(pca_loadings_all)
pca_loadings   # which of the 6 OVL/AUC features actually drive PC1 vs PC2, per scenario/year

#===============================================================================
# --- DBH & height distribution: real vs sim (cropped), same as 06d -----------
#===============================================================================

dbh_h_real <- purrr::map_dfr(fid_500_year_dfs, function(src) {
  src$df %>% dplyr::filter(dead == 0) %>%
    dplyr::mutate(dbh_cm = dbh / 10, year = src$year, source = "real_FID") %>%
    dplyr::select(plotid, dbh_cm, h, year, source)
})
dbh_h_sim <- purrr::imap_dfr(tree_scen_cropped_list, function(df, tag) {
  df %>% dplyr::mutate(dbh_cm = dbh, year = calendar_year, source = paste0("sim_", tag)) %>%
    dplyr::select(plotid, dbh_cm, h, year, source)
})
dbh_h_real_sim <- dplyr::bind_rows(dbh_h_real, dbh_h_sim)

plot_dbh_dist_cropped <- ggplot2::ggplot(dbh_h_real_sim, ggplot2::aes(x = dbh_cm, fill = source)) +
  ggplot2::geom_histogram(alpha = 0.5, position = "identity", bins = 40) +
  ggplot2::coord_cartesian(xlim = c(0, 150)) +
  ggplot2::facet_wrap(~ year, ncol = 1) +
  ggplot2::labs(title = "DBH distribution (500m2, real vs sim-cropped, overlaid), x capped at 150cm",
                x = "DBH (cm)", y = "N trees", fill = "Source") +
  ggplot2::theme_bw()

plot_dbh_dist_cropped_separated <- ggplot2::ggplot(dbh_h_real_sim, ggplot2::aes(x = dbh_cm, fill = source)) +
  ggplot2::geom_histogram(bins = 40) +
  ggplot2::coord_cartesian(xlim = c(0, 150)) +
  ggplot2::facet_grid(year ~ source) +
  ggplot2::labs(title = "DBH distribution (500m2, real vs sim-cropped, separated), x capped at 150cm",
                x = "DBH (cm)", y = "N trees") +
  ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")

plot_h_dist_cropped <- ggplot2::ggplot(dbh_h_real_sim, ggplot2::aes(x = h, fill = source)) +
  ggplot2::geom_histogram(alpha = 0.5, position = "identity", bins = 40) +
  ggplot2::coord_cartesian(xlim = c(0, 50)) +
  ggplot2::facet_wrap(~ year, ncol = 1) +
  ggplot2::labs(title = "Height distribution (500m2, real vs sim-cropped, overlaid), x capped at 50m",
                x = "Height (m)", y = "N trees", fill = "Source") +
  ggplot2::theme_bw()

plot_h_dist_cropped_separated <- ggplot2::ggplot(dbh_h_real_sim, ggplot2::aes(x = h, fill = source)) +
  ggplot2::geom_histogram(bins = 40) +
  ggplot2::coord_cartesian(xlim = c(0, 50)) +
  ggplot2::facet_grid(year ~ source) +
  ggplot2::labs(title = "Height distribution (500m2, real vs sim-cropped, separated), x capped at 50m",
                x = "Height (m)", y = "N trees") +
  ggplot2::theme_bw() + ggplot2::theme(legend.position = "none")

#===============================================================================
# --- SAVE OUTPUTS --------------------------------------------------------------
#===============================================================================

output_dir <- file.path(base_dir, "04_Figure_analysis", "06e_outputs")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

pdf_path <- file.path(output_dir, "06e_OVL_AUC_plots.pdf")
grDevices::pdf(pdf_path, width = 11, height = 8)
print(plot_ovl_hist)
for (p in worst_offender_plots) print(p)
for (p in pca_plots) print(p)
print(plot_dbh_dist_cropped)
print(plot_dbh_dist_cropped_separated)
print(plot_h_dist_cropped)
print(plot_h_dist_cropped_separated)
grDevices::dev.off()
message("Saved all plots to: ", pdf_path)

if (requireNamespace("writexl", quietly = TRUE)) {
  xlsx_path <- file.path(output_dir, "06e_OVL_AUC_tables.xlsx")
  writexl::write_xlsx(
    list(plot_pool = plot_pool_ovl_auc, per_plot = per_plot_ovl_auc, pca_loadings = pca_loadings,
         missing_dbh_h_excluded = missing_dbh_h_by_year),
    path = xlsx_path
  )
  message("Saved key tables to: ", xlsx_path)
} else {
  message("Package 'writexl' not installed -- install.packages('writexl') to get the .xlsx export.")
}
