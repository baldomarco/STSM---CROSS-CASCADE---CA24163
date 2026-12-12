# Marco Baldo - contact: baldo@fld.czu.cz
#
# NEW SCRIPT (per Marco's direction, distinct from 06c):
#  - Simulated trees are cropped to the SAME 500m2 circle (from the plot
#    center) as the real FID plots, instead of using the full 1ha stand --
#    "same proportion of the area" for every comparison below.
#  - Only sim vs real-FID (obs is ALWAYS realFID; no ALS real, no FID-vs-ALS,
#    no sim-vs-sim). Matched EXACTLY by year: 2015-2015, 2019-2019,
#    2022-2022 -- no cross-year comparisons.
#  - Median (not mean) dbh and height.
#  - Basal area (m2/ha) added.
#  - Volume (m3/ha) added -- CONFIRMED per-tree volume_m3 column in tree_scen
#    (screenshot from Marco), so it's cropped to 500m2 like everything else
#    instead of falling back to the uncropped landscape total.
#  - Biodiversity indicators added: ba_broadl / trees_10_40 / broadl_40 --
#    formulas CONFIRMED against your process_inventory() (06a PART A):
#      ba_broadl   = sum(basal_area_m2) for species NOT in species_to_remove
#      trees_10_40 = count of trees (any species) with dbh_cm in [10,40]
#      broadl_40   = count of trees with dbh_cm > 40 AND species NOT in
#                    species_to_remove (a strict count, not a basal area)
#      basal_area_m2 per tree = pi * (dbh_cm / 200)^2
#    All three (plus total basal area, new here) are per-ha via the same x20
#    scaling process_inventory() uses for FID (500m2 -> 1ha).
#  - DBH distribution plots capped at 150cm, height distribution at 50m
#    (coord_cartesian, so data isn't dropped -- just the view is zoomed).
#
# CONFIRMED GEOMETRY (from Marco): the original 500m2 FID plot is placed at
# the CENTER of the 1ha square; the rest of the quadrant is filled with
# randomly-replicated structure that preserves the plot's proportions/density.
# So a center-crop at (50,50) with plot_radius_m SHOULD recover the original
# real sample almost exactly at year 0 -- for FID-initialized scenarios only
# (ALS-initialized sim starts from a different real dataset entirely, so it
# is NOT expected to match realFID even geometrically, at any year).
# If simFID_V1/V2 cropped year-2015 values still don't closely match
# realFID2015 despite this, the geometry is not the explanation -- the next
# suspect is iLand reinitializing attributes internally at t0 (e.g. height
# recomputed from its own H-D allometry rather than the field-measured value)
# rather than preserving every field measurement verbatim.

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
  obj <- paste0("tree_scen_", tag, "_FULL")
  t <- if (exists(obj)) get(obj) else load_scen_rds("tree_scen", tag)
  if (!is.null(t)) tree_scen_list[[tag]] <- t
}
message("Loaded tree_scen for: ", paste(names(tree_scen_list), collapse = ", "))
scen_dataset <- function(tag) if (grepl("^ALS", tag)) "ALS" else "FID"

species_to_remove <- c("piab", "pisy", "abal", "lade", "psme", "pini", "pice")

metrics_one_var_v2 <- function(pred_df, obs_df, pred_col, obs_col, label, var_label) {
  pred_sel <- pred_df %>% dplyr::select(plotid, pred = dplyr::all_of(pred_col))
  obs_sel  <- obs_df  %>% dplyr::select(plotid, obs  = dplyr::all_of(obs_col))
  if (anyDuplicated(pred_sel$plotid) != 0) stop(paste0(label, ": pred_df has duplicate plotid rows."))
  if (anyDuplicated(obs_sel$plotid)  != 0) stop(paste0(label, ": obs_df has duplicate plotid rows."))
  joined <- dplyr::inner_join(pred_sel, obs_sel, by = "plotid")
  if (nrow(joined) == 0) { warning(paste0("No overlap for ", label)); return(tibble::tibble()) }
  per_plot <- joined %>% dplyr::mutate(rel_diff_pct = (pred - obs) / (obs + 0.001) * 100, sq_diff = (pred - obs)^2)
  r <- tryCatch(cor(per_plot$pred, per_plot$obs, use = "complete.obs"), error = function(e) NA_real_)
  if (is.na(r)) r <- 0
  tibble::tibble(
    comparison = label, variable = var_label, n_plots = nrow(per_plot),
    rel_difference_pct = median(per_plot$rel_diff_pct, na.rm = TRUE),
    rel_difference_sd  = sd(per_plot$rel_diff_pct, na.rm = TRUE),
    pooled_rel_diff_pct = sum(per_plot$pred - per_plot$obs, na.rm = TRUE) / (sum(per_plot$obs, na.rm = TRUE) + 0.001) * 100,
    MSD = mean(per_plot$sq_diff, na.rm = TRUE),
    SB  = (mean(per_plot$pred, na.rm = TRUE) - mean(per_plot$obs, na.rm = TRUE))^2,
    SDSD = (sd(per_plot$pred, na.rm = TRUE) - sd(per_plot$obs, na.rm = TRUE))^2,
    LC  = 2 * sd(per_plot$pred, na.rm = TRUE) * sd(per_plot$obs, na.rm = TRUE) * (1 - r),
    r = r
  )
}

dbh_min <- 10; dbh_max <- 40

#===============================================================================
# --- REAL FID sources (500m2, native scale -- this IS the target area) -------
#===============================================================================

fid_500_year_dfs <- list(list(df = FID_2015_clean_alive, year = 2015))
if (exists("FID_2019_clean_alive")) fid_500_year_dfs <- append(fid_500_year_dfs, list(list(df = FID_2019_clean_alive, year = 2019)))
if (exists("FID_2022_clean_alive")) fid_500_year_dfs <- append(fid_500_year_dfs, list(list(df = FID_2022_clean_alive, year = 2022)))
real_years_available <- unlist(purrr::map(fid_500_year_dfs, "year"))

#-------------------------------------------------------------------------------
# Flag + exclude plots with any missing dbh or h among LIVE real trees, any
# year -- per Marco, a likely source of mismatch if left in silently (NA
# would otherwise just get dropped inside median()/sum(), understating the
# real tree count without anyone noticing). Excluded from everything below,
# for now.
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

#===============================================================================
# --- Crop simulated trees to the same 500m2 circle around the plot center ----
#===============================================================================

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

# Prepare cropped, dead-filtered, calendar-year-aligned, h-renamed sim tables,
# one per scenario -- reused for every metric below.
tree_scen_cropped_list <- list()
for (tag in names(tree_scen_list)) {
  df <- tree_scen_list[[tag]] %>%
    dplyr::mutate(plotid = stringr::str_remove(run, "DB_") %>% stringr::str_remove("\\.sqlite"),
                  calendar_year = year + 2015)
  if ("dead" %in% names(df)) df <- dplyr::filter(df, dead == 0)
  if ("height" %in% names(df) && !"h" %in% names(df)) df <- dplyr::rename(df, h = height)

  coord_sys <- detect_coord_system(df)
  if (tag == names(tree_scen_list)[1]) message("Detected sim coordinate system: ", coord_sys)

  df_cropped <- if (coord_sys == "missing") {
    message(tag, ": no x/y columns in tree_scen -- cannot crop, using FULL 1ha stand for this scenario.")
    df
  } else {
    crop_to_500m2(df, coord_sys)
  }
  tree_scen_cropped_list[[tag]] <- dplyr::filter(df_cropped, calendar_year %in% real_years_available, dbh >= min_dbh_cm, h >= min_h_m)  # sim dbh in cm
}

#-------------------------------------------------------------------------------
# ONE common plot set for the whole script: plots present in EVERY real year
# (2015/2019/2022, already missing-dbh/h-filtered) AND every cropped sim
# scenario (FID_V1, FID_V2, ALS_V1, ALS_V2) -- so every row in battery_cropped
# rests on the exact same plots, not a different subset per pairwise join.
#-------------------------------------------------------------------------------

common_plots_all <- purrr::reduce(
  c(
    purrr::map(fid_500_year_dfs, ~ unique(.x$df$plotid)),
    purrr::map(tree_scen_cropped_list, ~ unique(.x$plotid))
  ),
  intersect
)
message(length(common_plots_all), " plots common to every real year and every cropped sim scenario -- used for ALL comparisons below.")

fid_500_year_dfs <- purrr::map(fid_500_year_dfs, function(src) {
  src$df <- dplyr::filter(src$df, plotid %in% common_plots_all)
  src
})
tree_scen_cropped_list <- purrr::map(tree_scen_cropped_list, ~ dplyr::filter(.x, plotid %in% common_plots_all))

#===============================================================================
# --- Value functions (median dbh/h, basal area, biodiversity indicators) -----
#===============================================================================

value_fun_nspecies      <- function(df) df %>% dplyr::group_by(plotid) %>% dplyr::summarise(value = dplyr::n_distinct(species), .groups = "drop")
value_fun_ntrees_re     <- function(df) df %>% dplyr::group_by(plotid) %>% dplyr::summarise(value = dplyr::n() * 20, .groups = "drop")
value_fun_ntrees_si     <- function(df) df %>% dplyr::group_by(plotid) %>% dplyr::summarise(value = dplyr::n() * 20, .groups = "drop")
value_fun_median_dbh_re <- function(df) df %>% dplyr::mutate(dbh_cm = dbh / 10) %>% dplyr::group_by(plotid) %>% dplyr::summarise(value = median(dbh_cm, na.rm = TRUE), .groups = "drop")
value_fun_median_dbh_si <- function(df) df %>% dplyr::group_by(plotid) %>% dplyr::summarise(value = median(dbh, na.rm = TRUE), .groups = "drop")  # sim dbh assumed cm, see 06c note
value_fun_median_h      <- function(df) df %>% dplyr::group_by(plotid) %>% dplyr::summarise(value = median(h, na.rm = TRUE), .groups = "drop")

value_fun_ba_re <- function(df) df %>% dplyr::mutate(dbh_cm = dbh / 10, ba_m2 = pi * (dbh_cm / 200)^2) %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(ba_m2, na.rm = TRUE) * 20, .groups = "drop")
value_fun_ba_si <- function(df) df %>% dplyr::mutate(ba_m2 = pi * (dbh / 200)^2) %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(ba_m2, na.rm = TRUE) * 20, .groups = "drop")

value_fun_ba_broadl_re <- function(df) df %>% dplyr::mutate(dbh_cm = dbh / 10, ba_m2 = pi * (dbh_cm / 200)^2) %>%
  dplyr::group_by(plotid) %>%
  dplyr::summarise(value = sum(ba_m2[!species %in% species_to_remove], na.rm = TRUE) * 20, .groups = "drop")
value_fun_ba_broadl_si <- function(df) df %>% dplyr::mutate(ba_m2 = pi * (dbh / 200)^2) %>%
  dplyr::group_by(plotid) %>%
  dplyr::summarise(value = sum(ba_m2[!species %in% species_to_remove], na.rm = TRUE) * 20, .groups = "drop")

value_fun_trees1040_re <- function(df) df %>% dplyr::mutate(dbh_cm = dbh / 10) %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(dbh_cm >= dbh_min & dbh_cm <= dbh_max, na.rm = TRUE) * 20, .groups = "drop")
value_fun_trees1040_si <- function(df) df %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(dbh >= dbh_min & dbh <= dbh_max, na.rm = TRUE) * 20, .groups = "drop")

value_fun_broadl40_re <- function(df) df %>% dplyr::mutate(dbh_cm = dbh / 10) %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(dbh_cm > dbh_max & !species %in% species_to_remove, na.rm = TRUE) * 20, .groups = "drop")
value_fun_broadl40_si <- function(df) df %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(dbh > dbh_max & !species %in% species_to_remove, na.rm = TRUE) * 20, .groups = "drop")

# CONFIRMED: tree_scen has a per-tree volume_m3 column, so volume is now
# cropped to 500m2 like everything else above (previously fell back to the
# uncropped landscape total -- that limitation no longer applies).
value_fun_volume_re <- function(df) df %>% dplyr::filter(!is.na(v)) %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(v, na.rm = TRUE) * 20, .groups = "drop")
value_fun_volume_si <- function(df) df %>% dplyr::filter(!is.na(volume_m3)) %>%
  dplyr::group_by(plotid) %>% dplyr::summarise(value = sum(volume_m3, na.rm = TRUE) * 20, .groups = "drop")

age_stats <- function(df) {
  df %>% dplyr::group_by(plotid) %>%
    dplyr::summarise(mean_age = mean(age, na.rm = TRUE), median_age = median(age, na.rm = TRUE),
                      p80 = quantile(age, 0.8, na.rm = TRUE),
                      age_oldest20pct = mean(age[age >= p80], na.rm = TRUE), .groups = "drop")
}

#===============================================================================
# --- Battery: sim (cropped) vs realFID, matched EXACTLY by year --------------
#===============================================================================

run_simplecrop_battery <- function(value_fun_real, value_fun_sim, var_label) {
  purrr::map_dfr(fid_500_year_dfs, function(src) {
    obs <- value_fun_real(dplyr::filter(src$df, dead == 0))
    purrr::map_dfr(names(tree_scen_cropped_list), function(tag) {
      sim_yr <- dplyr::filter(tree_scen_cropped_list[[tag]], calendar_year == src$year)
      if (nrow(sim_yr) == 0) return(tibble::tibble())
      pred <- value_fun_sim(sim_yr)
      if (nrow(pred) == 0) return(tibble::tibble())
      metrics_one_var_v2(pred, obs, "value", "value",
                          label = paste0("sim_", tag, "_", src$year, "cropped500m2_vs_realFID", src$year),
                          var_label = var_label) %>%
        dplyr::mutate(scenario = tag, dataset_sim = scen_dataset(tag), year = src$year)
    })
  })
}

age_metric_stats_cropped <- function(df) {
  df %>% dplyr::group_by(plotid) %>%
    dplyr::summarise(mean_age = mean(age, na.rm = TRUE), median_age = median(age, na.rm = TRUE),
                      p80 = quantile(age, 0.8, na.rm = TRUE),
                      age_oldest20pct = mean(age[age >= p80], na.rm = TRUE), .groups = "drop")
}

field_age_years <- c(2015, 2019, 2022)[paste0("domspeciesage", c(2015, 2019, 2022)) %in% names(FID_2015_2019_Info_clean)]
message("Field dominant-species age column found for year(s): ", paste(field_age_years, collapse = ", "))

run_age_battery_cropped <- function(metric) {
  purrr::map_dfr(field_age_years, function(yr) {
    col <- paste0("domspeciesage", yr)
    obs <- FID_2015_2019_Info_clean %>% dplyr::select(plotid, value = dplyr::all_of(col)) %>% dplyr::filter(!is.na(value))
    purrr::map_dfr(names(tree_scen_cropped_list), function(tag) {
      sim_yr <- dplyr::filter(tree_scen_cropped_list[[tag]], calendar_year == yr)
      if (nrow(sim_yr) == 0) return(tibble::tibble())
      stats <- age_metric_stats_cropped(sim_yr)
      pred <- stats %>% dplyr::select(plotid, value = dplyr::all_of(metric))
      metrics_one_var_v2(pred, obs, "value", "value",
                          label = paste0("sim_", tag, "_", yr, "cropped500m2_vs_realFID", yr, "_field"),
                          var_label = metric) %>%
        dplyr::mutate(scenario = tag, dataset_sim = scen_dataset(tag), year = yr)
    })
  })
}
# NOTE: obs here is field-metadata age (plot-level, e.g. domspeciesage2015),
# NOT derived from FID_500_year_dfs like the other variables -- cropping only
# changes the sim (pred) side, since the real side was never a tree list here.
age_battery_cropped <- purrr::map_dfr(c("mean_age", "median_age", "age_oldest20pct"), run_age_battery_cropped)

battery_cropped <- dplyr::bind_rows(
  run_simplecrop_battery(value_fun_ntrees_re,     value_fun_ntrees_si,     "n_trees_per_ha"),
  run_simplecrop_battery(value_fun_median_dbh_re, value_fun_median_dbh_si, "median_dbh_cm"),
  run_simplecrop_battery(value_fun_median_h,      value_fun_median_h,      "median_h_m"),
  run_simplecrop_battery(value_fun_nspecies,      value_fun_nspecies,      "n_species"),
  run_simplecrop_battery(value_fun_ba_re,         value_fun_ba_si,         "basal_area_m2ha"),
  run_simplecrop_battery(value_fun_ba_broadl_re,  value_fun_ba_broadl_si,  "ba_broadl_m2ha"),
  run_simplecrop_battery(value_fun_trees1040_re,  value_fun_trees1040_si,  "trees_10_40_per_ha"),
  run_simplecrop_battery(value_fun_broadl40_re,   value_fun_broadl40_si,   "broadl_40_per_ha"),
  run_simplecrop_battery(value_fun_volume_re,     value_fun_volume_si,     "volume_m3ha"),
  age_battery_cropped
) %>%
  dplyr::arrange(variable, dataset_sim, scenario, year)

battery_cropped <- battery_cropped %>% dplyr::mutate(comparison = factor(comparison, levels = unique(comparison)))
battery_cropped

#-------------------------------------------------------------------------------
# Drill-down: plot-by-plot pred vs obs for ONE variable/scenario/year, the
# same way your own metrics_one_var returns $table -- use this whenever a
# battery row looks off, instead of guessing from the summary alone.
# Usage: inspect_comparison("trees_10_40_per_ha", "FID_V1", 2015) %>% View()
#-------------------------------------------------------------------------------

value_fun_lookup <- list(
  n_trees_per_ha     = list(re = value_fun_ntrees_re,     si = value_fun_ntrees_si),
  median_dbh_cm      = list(re = value_fun_median_dbh_re, si = value_fun_median_dbh_si),
  median_h_m         = list(re = value_fun_median_h,      si = value_fun_median_h),
  n_species          = list(re = value_fun_nspecies,      si = value_fun_nspecies),
  basal_area_m2ha    = list(re = value_fun_ba_re,         si = value_fun_ba_si),
  ba_broadl_m2ha     = list(re = value_fun_ba_broadl_re,  si = value_fun_ba_broadl_si),
  trees_10_40_per_ha = list(re = value_fun_trees1040_re,  si = value_fun_trees1040_si),
  broadl_40_per_ha   = list(re = value_fun_broadl40_re,   si = value_fun_broadl40_si),
  volume_m3ha        = list(re = value_fun_volume_re,     si = value_fun_volume_si)
)

inspect_comparison <- function(var_label, tag, yr) {
  vf <- value_fun_lookup[[var_label]]
  if (is.null(vf)) stop("var_label must be one of: ", paste(names(value_fun_lookup), collapse = ", "))
  src <- purrr::keep(fid_500_year_dfs, ~ .x$year == yr)
  if (length(src) == 0) stop("No real data for year ", yr)
  obs <- vf$re(dplyr::filter(src[[1]]$df, dead == 0)) %>% dplyr::rename(obs = value)
  sim_yr <- dplyr::filter(tree_scen_cropped_list[[tag]], calendar_year == yr)
  if (nrow(sim_yr) == 0) stop("No cropped sim data for ", tag, " in ", yr)
  pred <- vf$si(sim_yr) %>% dplyr::rename(pred = value)

  dplyr::inner_join(pred, obs, by = "plotid") %>%
    dplyr::mutate(diff = pred - obs, rel_diff_pct = diff / (obs + 0.001) * 100) %>%
    dplyr::arrange(dplyr::desc(abs(rel_diff_pct)))   # worst mismatches first
}
# e.g.: inspect_comparison("trees_10_40_per_ha", "FID_V1", 2015)
#       inspect_comparison("broadl_40_per_ha",   "FID_V1", 2015)

#===============================================================================
# --- Visualization: combined + per-variable pages ----------------------------
#===============================================================================

plot_cropped_metric <- function(df, metric_col, y_label, title_suffix = "") {
  ggplot2::ggplot(df, ggplot2::aes(x = comparison, y = .data[[metric_col]], fill = dataset_sim)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = paste0("n=", n_plots),
                                      hjust = ifelse(.data[[metric_col]] >= 0, 1.1, -0.1)),
                        size = 2.5, color = "black") +
    ggplot2::coord_flip() +
    { if (title_suffix == "") ggplot2::facet_wrap(~ variable, scales = "free", ncol = 2) else NULL } +
    ggplot2::labs(title = paste0(y_label, " -- sim (500m2 cropped) vs realFID", title_suffix),
                  subtitle = paste0(length(common_plots_all), " common plots underlie every row"),
                  x = NULL, y = y_label, fill = "Sim init") +
    ggplot2::theme_bw(base_size = 9)
}

cropped_metrics_to_plot <- c(rel_difference_pct = "Median relative difference (%)",
                              pooled_rel_diff_pct = "Pooled relative difference (%)",
                              MSD = "MSD")

cropped_plots_combined <- purrr::imap(cropped_metrics_to_plot, ~ plot_cropped_metric(battery_cropped, .y, .x))

cropped_plots_per_variable <- purrr::map(unique(battery_cropped$variable), function(v) {
  df_v <- battery_cropped %>% dplyr::filter(variable == v) %>% dplyr::mutate(comparison = droplevels(comparison))
  purrr::imap(cropped_metrics_to_plot, ~ plot_cropped_metric(df_v, .y, .x, title_suffix = paste0(" -- ", v)))
})
names(cropped_plots_per_variable) <- unique(battery_cropped$variable)

#===============================================================================
# --- DBH & height distribution: real vs sim (cropped), axis-limited ----------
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
# --- SAVE OUTPUTS: single PDF (all plots) + single Excel (key tables) --------
#===============================================================================

output_dir <- file.path(base_dir, "04_Figure_analysis", "06d_outputs")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

pdf_path <- file.path(output_dir, "06d_cropped_sim_vs_FID_plots.pdf")
grDevices::pdf(pdf_path, width = 11, height = 8)
for (p in cropped_plots_combined) print(p)
for (var_plots in cropped_plots_per_variable) for (p in var_plots) print(p)
print(plot_dbh_dist_cropped)
print(plot_dbh_dist_cropped_separated)
print(plot_h_dist_cropped)
print(plot_h_dist_cropped_separated)
grDevices::dev.off()
message("Saved all plots to: ", pdf_path)

if (requireNamespace("writexl", quietly = TRUE)) {
  xlsx_path <- file.path(output_dir, "06d_cropped_sim_vs_FID_tables.xlsx")
  writexl::write_xlsx(list(battery_cropped = battery_cropped, missing_dbh_h_excluded = missing_dbh_h_by_year), path = xlsx_path)
  message("Saved key tables to: ", xlsx_path)
} else {
  message("Package 'writexl' not installed -- install.packages('writexl') to get the .xlsx export.")
}

