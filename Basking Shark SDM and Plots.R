remove(list = ls())

# ============================================================
# BASKING SHARK SDM — FIT ONCE, PROJECT FORWARD
# Northwest Atlantic, biomod2 4.1-2
#
# Replaces the per-decade sections of
# Basking_Shark_Models_With_Ensemble_Validation.R, which refit the
# models for every decade using that decade's environment. Here,
# as your own notes in that script intended, the model is fitted
# ONCE and only the projection environment changes:
#
#   1. Build a 2000–2020 baseline (mean of the 2000–2010 and
#      2010–2020 layers; bathymetry is static)
#   2. Collinearity check, background points, 10 km thinning,
#      latitudinal spatial block CV  (all unchanged)
#   3. Fit GLM / RF / MaxEnt and the TSS-weighted ensemble ONCE
#   4. Individual-model evaluation, ensemble variable importance,
#      biomod2 internal ensemble metrics (not reported) and the
#      northern-band ensemble validation  (all unchanged)
#   5. Project the SAME model onto every decade and scenario
#      (study area), flag extrapolation, write HSI files
#   6. Baseline HSI map, HSI vs sightings (Fig. S8)
#   7. HSI + ΔHSI figures for each scenario, plotted as before
#      (Figs. 2, 3 and S2)
#
# Everything is written to "Fit Once Outputs/".
# ============================================================

library(biomod2)
library(sf)
library(ggplot2)
library(patchwork)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(dplyr)
library(spThin)
library(usdm)

setwd("~/Desktop/Basking SDM Code Outputs")
out_dir <- "Fit Once Outputs"
hsi_dir <- file.path(out_dir, "HSI Results")
dir.create(hsi_dir, recursive = TRUE, showWarnings = FALSE)

# Ensemble output used for every HSI value (maps, validation, Fig. S8).
# The paper describes a TSS-weighted mean, so EMwmeanByTSS is used and
# averaged over the two pseudo-absence datasets.
# (The old script used ef.out[, 1], the first ensemble column.)
HSI_MODEL <- "EMwmeanByTSS"

MAKE_DIAGNOSTIC_PLOTS <- TRUE   # biomod2 evaluation / importance / response-curve plots

final_vars <- c("bathy_mean", "chl_mean", "sal_mean", "temp_mean")

# Study area used for projections and maps (as in your reprojection step)
lat_min <- 35; lat_max <- 62
lon_min <- -75; lon_max <- -38
in_study <- function(d) d$top >= lat_min & d$top <= lat_max & d$left >= lon_min & d$left <= lon_max
key      <- function(d) paste(d$left, d$top)

# Each decade folder holds one combined file, enviro_*.gpkg
read_env <- function(folder) {
  f <- list.files(folder, pattern = "^enviro_.*\\.gpkg$", full.names = TRUE)
  if (length(f) != 1) stop("Expected one enviro_*.gpkg in ", folder, ", found ", length(f))
  d <- as.data.frame(st_read(f, quiet = TRUE))
  d$left <- round(d$left, 4); d$top <- round(d$top, 4)   # avoid floating-point mismatches in joins
  d
}

# Projection periods: name = output suffix used by your plotting script
periods <- list(
  list(name = "2000_2010",    scen = "SSP1-2.6", folder = "SSP1-2.6/Environmental 2000-2010"),
  list(name = "2010_2020",    scen = "SSP1-2.6", folder = "SSP1-2.6/Environmental 2010-2020"),
  list(name = "2020_2030",    scen = "SSP1-2.6", folder = "SSP1-2.6/Environmental 2020-2030"),
  list(name = "2030_2040",    scen = "SSP1-2.6", folder = "SSP1-2.6/Environmental 2030-2040"),
  list(name = "2040_2050",    scen = "SSP1-2.6", folder = "SSP1-2.6/Environmental 2040-2050"),
  list(name = "45_2020_2030", scen = "SSP1-4.5", folder = "SSP1-4.5/Environmental 4.5 2020-2030"),
  list(name = "45_2030_2040", scen = "SSP1-4.5", folder = "SSP1-4.5/Environmental 4.5 2030-2040"),
  list(name = "45_2040_2050", scen = "SSP1-4.5", folder = "SSP1-4.5/Environmental 4.5 2040-2050"),
  list(name = "85_2020_2030", scen = "SSP1-8.5", folder = "SSP1-8.5/Environmental 8.5 2020-2030"),
  list(name = "85_2030_2040", scen = "SSP1-8.5", folder = "SSP1-8.5/Environmental 8.5 2030-2040"),
  list(name = "85_2040_2050", scen = "SSP1-8.5", folder = "SSP1-8.5/Environmental 8.5 2040-2050")
)

# ============================================================
# 1. LOAD DATA AND BUILD THE 2000–2020 BASELINE
# ============================================================

basking_seasonal  <- st_read("basking_shark_presence_absence_grid.gpkg")
basking_seasonal2 <- as.data.frame(basking_seasonal)
basking_seasonal2$left <- round(basking_seasonal2$left, 4); basking_seasonal2$top <- round(basking_seasonal2$top, 4)

env_00 <- read_env("SSP1-2.6/Environmental 2000-2010")
env_10 <- read_env("SSP1-2.6/Environmental 2010-2020")

# Same grid, same row order as the presence grid
stopifnot(isTRUE(all.equal(env_00$left, env_10$left)),
          isTRUE(all.equal(env_00$top,  env_10$top)),
          isTRUE(all.equal(env_00$left, basking_seasonal2$left)),
          isTRUE(all.equal(env_00$top,  basking_seasonal2$top)))

env2 <- data.frame(
  left         = env_00$left,
  top          = env_00$top,
  bathy_mean   = env_00$bathy_mean,                                  # static
  slope_mean   = env_00$slope_mean,                                  # static (collinearity check only)
  chl_mean     = (env_00$chl_mean     + env_10$chl_mean)     / 2,
  sal_mean     = (env_00$sal_mean     + env_10$sal_mean)     / 2,
  temp_mean    = (env_00$temp_mean    + env_10$temp_mean)    / 2,
  primpro_mean = (env_00$primpro_mean + env_10$primpro_mean) / 2
)
bathy_lookup <- env2[, c("left", "top", "bathy_mean")]

expl.var.coords <- env2[, c("left", "top")]
expl.var        <- env2[, c("bathy_mean", "chl_mean", "sal_mean", "temp_mean",
                            "primpro_mean", "slope_mean")]

resp.xy   <- basking_seasonal2[, c("left", "top")]
myrespVar <- as.numeric(basking_seasonal2[, "presence"])   # 1 = presence, NA = background

rows_with_NAs   <- which(rowSums(is.na(expl.var)) > 0)
if (length(rows_with_NAs) > 0) {
  resp.xy         <- resp.xy[-rows_with_NAs, ]
  myrespVar       <- myrespVar[-rows_with_NAs]
  expl.var        <- expl.var[-rows_with_NAs, ]
  expl.var.coords <- expl.var.coords[-rows_with_NAs, ]
}

# ============================================================
# 2. COLLINEARITY, BACKGROUND, THINNING, SPATIAL CV (unchanged)
# ============================================================

cat("\n--- Correlation matrix (all 6 predictors, 2000–2020 baseline) ---\n")
print(round(cor(expl.var, use = "complete.obs"), 2))
cat("\n--- VIF (all 6 predictors) ---\n")
print(vif(expl.var))

# slope removed (r = 1.00 with bathymetry); primpro removed (r = 0.96 with chlorophyll)
expl.var <- expl.var[, final_vars]
cat("\n--- VIF (final 4 predictors) ---\n")
print(vif(expl.var))

presence_indices <- which(myrespVar == 1)
background_all   <- which(is.na(myrespVar))
cat("\nTotal presences:", length(presence_indices),
    "| Available background cells:", length(background_all), "\n")

set.seed(42)
background_indices <- sample(background_all, size = 5000, replace = FALSE)

presence_df_thin <- data.frame(Species   = "Basking_Shark",
                               Longitude = resp.xy$left[presence_indices],
                               Latitude  = resp.xy$top[presence_indices])
set.seed(42)
thinned_out <- thin(loc.data = presence_df_thin, lat.col = "Latitude", long.col = "Longitude",
                    spec.col = "Species", thin.par = 10, reps = 10, write.files = FALSE,
                    locs.thinned.list.return = TRUE, verbose = FALSE)
thinned_presences <- thinned_out[[which.max(sapply(thinned_out, nrow))]]

thinned_keys  <- paste(round(thinned_presences$Longitude, 2), round(thinned_presences$Latitude, 2), sep = "_")
resp_keys     <- paste(round(resp.xy$left, 2), round(resp.xy$top, 2), sep = "_")
thinned_match <- which(resp_keys %in% thinned_keys)
cat("Thinned presences:", nrow(thinned_presences), "| Matched rows:", length(thinned_match), "\n")

keep_rows <- sort(c(thinned_match, background_indices))
resp.xy.thinned         <- resp.xy[keep_rows, ]
myrespVar.thinned       <- myrespVar[keep_rows]
myrespVar.thinned[is.na(myrespVar.thinned)] <- 0
expl.var.thinned        <- expl.var[keep_rows, ]
expl.var.coords.thinned <- expl.var.coords[keep_rows, ]
cat("Presences:", sum(myrespVar.thinned == 1), "| Background:", sum(myrespVar.thinned == 0), "\n")

presence_lats <- resp.xy.thinned$top[myrespVar.thinned == 1]
lat_breaks    <- quantile(presence_lats, probs = seq(0, 1, by = 0.2))
foldID_full   <- as.integer(cut(resp.xy.thinned$top, breaks = lat_breaks, labels = 1:5, include.lowest = TRUE))
foldID_full[resp.xy.thinned$top < min(lat_breaks)] <- 1
foldID_full[resp.xy.thinned$top > max(lat_breaks)] <- 5
cat("\nPresences per fold:\n"); print(table(foldID_full[myrespVar.thinned == 1]))

k <- 5
DataSplitTable_spatial <- matrix(TRUE, nrow = length(foldID_full), ncol = k)
colnames(DataSplitTable_spatial) <- paste0("RUN", 1:k)
for (i in 1:k) DataSplitTable_spatial[foldID_full == i, i] <- FALSE

# ============================================================
# 3. FIT ONCE: INDIVIDUAL MODELS + ENSEMBLE
# ============================================================

basking_seasonal_options <- BIOMOD_ModelingOptions(
  GLM = list(type = "quadratic", interaction.level = 0),
  RF  = list(ntree = 1000),
  MAXENT.Phillips = list(
    path_to_maxent.jar = "~/Desktop/FOME Github/Hannahs SDM/maxent/maxent.jar",
    memory_allocated = 8192, maximumiterations = 200, visible = FALSE,
    linear = TRUE, quadratic = TRUE, product = TRUE, threshold = TRUE, hinge = TRUE,
    lq2lqptthreshold = 80, l2lqthreshold = 10, hingethreshold = 15,
    beta_threshold = -1, beta_categorical = -1, beta_lqp = -1, beta_hinge = -1,
    defaultprevalence = 0.5)
)

myBiomodData <- BIOMOD_FormatingData(
  resp.var       = myrespVar.thinned,
  expl.var       = expl.var.thinned,
  resp.xy        = resp.xy.thinned,
  resp.name      = "Basking_Seasonal",
  PA.nb.rep      = 2,
  PA.nb.absences = 5000,
  PA.strategy    = "random"
)

basking_seasonal_model <- BIOMOD_Modeling(
  bm.format        = myBiomodData,
  models           = c("GLM", "RF", "MAXENT.Phillips.2"),
  bm.options       = basking_seasonal_options,
  data.split.table = DataSplitTable_spatial,
  var.import       = 3,
  do.full.models   = FALSE,
  modeling.id      = "Basking Seasonal SDM 2000-2020",
  metric.eval      = c("TSS", "ROC")
)

basking_model_seasonal_ensemble <- BIOMOD_EnsembleModeling(
  bm.mod                 = basking_seasonal_model,
  models.chosen          = basking_seasonal_model@models.computed,
  em.by                  = "PA_dataset",
  metric.select          = c("TSS"),
  metric.select.thresh   = c(0.40),
  var.import             = 3,
  metric.eval            = c("TSS", "ROC"),
  prob.mean              = TRUE,
  prob.median            = TRUE,
  prob.cv                = FALSE,
  prob.ci                = TRUE,
  prob.ci.alpha          = 0.05,
  committee.averaging    = TRUE,
  prob.mean.weight       = TRUE,
  prob.mean.weight.decay = "proportional"
)

# Helper: project the fitted model + ensemble onto any environment
# and return HSI (0–1000) from the chosen ensemble output
project_hsi <- function(env_df, xy_df, proj_name) {
  p <- BIOMOD_Projection(bm.mod = basking_seasonal_model, proj.name = proj_name,
                         new.env = env_df[, final_vars], new.env.xy = xy_df,
                         models.chosen = "all", metric.binary = "all", metric.filter = "all",
                         build.clamping.mask = FALSE)
  ef <- BIOMOD_EnsembleForecasting(bm.em = basking_model_seasonal_ensemble,
                                   proj.name = paste0(proj_name, "_ensemble"), bm.proj = p,
                                   models.chosen = "all", metric.binary = "all", metric.filter = "all")
  pred <- tryCatch(as.data.frame(get_predictions(ef)), error = function(e) NULL)
  if (is.null(pred) || ncol(pred) == 0) {           # fallback: load the saved .RData, as before
    f <- sprintf("Basking.Seasonal/proj_%1$s_ensemble/proj_%1$s_ensemble_Basking.Seasonal_ensemble.RData", proj_name)
    load(f); pred <- as.data.frame(ef.out)
  }
  cols <- grep(HSI_MODEL, colnames(pred))
  if (length(cols) == 0) stop("No '", HSI_MODEL, "' column. Columns are: ", paste(colnames(pred), collapse = ", "))
  rowMeans(pred[, cols, drop = FALSE])
}

# ============================================================
# 4. EVALUATION, IMPORTANCE AND VALIDATION
# ============================================================

# Individual models (spatial block CV) — Table 1
aa <- get_evaluations(basking_seasonal_model)
tab1 <- data.frame(
  Model = c("GLM", "RF", "MaxEnt"),
  ROC   = c(mean(aa["ROC", "Testing.data", "GLM", , ]),
            mean(aa["ROC", "Testing.data", "RF", , ]),
            mean(aa["ROC", "Testing.data", "MAXENT.Phillips.2", , ])),
  TSS   = c(mean(aa["TSS", "Testing.data", "GLM", , ]),
            mean(aa["TSS", "Testing.data", "RF", , ]),
            mean(aa["TSS", "Testing.data", "MAXENT.Phillips.2", , ]))
)
print(tab1)

# Individual-model variable importance
get_variables_importance(basking_seasonal_model, as.data.frame = TRUE)

# biomod2 internal ensemble evaluation — NOT spatially blocked, do not report
bb            <- get_evaluations(basking_model_seasonal_ensemble, as.data.frame = TRUE)
ensemble_data <- bb[bb$Model == "EMmeanByTSS", ]
mean_roc_ensemble_internal <- mean(ensemble_data$Testing.data[ensemble_data$Eval.metric == "ROC"])
mean_tss_ensemble_internal <- mean(ensemble_data$Testing.data[ensemble_data$Eval.metric == "TSS"])

# Ensemble variable importance — Table S3
rankings_basking_seasonal <- get_variables_importance(basking_model_seasonal_ensemble, as.data.frame = TRUE)
averageMDA <- tapply(rankings_basking_seasonal$Var.imp, rankings_basking_seasonal$Expl.var, mean)
cat("\nEnsemble variable importance:\n"); print(averageMDA)
write.csv(data.frame(Predictor = names(averageMDA), Importance = round(as.numeric(averageMDA), 3)),
          file.path(out_dir, "TableS3_variable_importance.csv"), row.names = FALSE)

if (MAKE_DIAGNOSTIC_PLOTS) {
  bm_PlotEvalMean(bm.out = basking_seasonal_model)
  bm_PlotEvalBoxplot(bm.out = basking_seasonal_model, group.by = c("algo", "algo"))
  bm_PlotEvalBoxplot(bm.out = basking_seasonal_model, group.by = c("algo", "run"))
  bm_PlotVarImpBoxplot(bm.out = basking_seasonal_model, group.by = c("expl.var", "algo", "algo"))
  bm_PlotVarImpBoxplot(bm.out = basking_seasonal_model, group.by = c("expl.var", "algo", "dataset"))
  bm_PlotEvalMean(bm.out = basking_model_seasonal_ensemble, group.by = "model")
  bm_PlotVarImpBoxplot(bm.out = basking_model_seasonal_ensemble, group.by = c("expl.var", "model", "model"))
  bm_PlotResponseCurves(bm.out = basking_seasonal_model,
                        models.chosen = get_built_models(basking_seasonal_model)[c(1:3, 12:14)],
                        fixed.var = "median")
  bm_PlotResponseCurves(bm.out = basking_model_seasonal_ensemble,
                        models.chosen = get_built_models(basking_model_seasonal_ensemble)[c(1, 6, 7)],
                        fixed.var = "median")
}

# Northern-band ensemble validation (same method as before)
calc_roc <- function(predicted, observed) {
  thresholds <- seq(0, 1000, by = 1)
  tpr <- fpr <- numeric(length(thresholds))
  for (j in seq_along(thresholds)) {
    pred_bin <- ifelse(predicted >= thresholds[j], 1, 0)
    tp <- sum(pred_bin == 1 & observed == 1); tn <- sum(pred_bin == 0 & observed == 0)
    fp <- sum(pred_bin == 1 & observed == 0); fn <- sum(pred_bin == 0 & observed == 1)
    tpr[j] <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
    fpr[j] <- ifelse((fp + tn) > 0, fp / (fp + tn), 0)
  }
  ord <- order(fpr)
  abs(sum(diff(fpr[ord]) * (tpr[ord][-1] + tpr[ord][-length(tpr)]) / 2))
}

lat_80th <- quantile(resp.xy.thinned$top[myrespVar.thinned == 1], 0.8)
val_all_indices <- c(which(resp.xy.thinned$top > lat_80th & myrespVar.thinned == 1),
                     which(resp.xy.thinned$top > lat_80th & myrespVar.thinned == 0))
val_resp <- myrespVar.thinned[val_all_indices]
predicted_raw <- project_hsi(expl.var.thinned[val_all_indices, ],
                             expl.var.coords.thinned[val_all_indices, ], "validation")

roc_ensemble_honest <- calc_roc(predicted_raw, val_resp)
tss_vals <- sapply(1:999, function(thresh) {
  pb <- ifelse(predicted_raw >= thresh, 1, 0)
  tp <- sum(pb == 1 & val_resp == 1); tn <- sum(pb == 0 & val_resp == 0)
  fp <- sum(pb == 1 & val_resp == 0); fn <- sum(pb == 0 & val_resp == 1)
  ifelse((tp + fn) > 0, tp / (tp + fn), NA) + ifelse((tn + fp) > 0, tn / (tn + fp), NA) - 1
})
tss_ensemble_honest <- max(tss_vals, na.rm = TRUE)

cat("\nNorthern band (>", round(lat_80th, 2), "°N):", sum(val_resp == 1), "presences,",
    sum(val_resp == 0), "background\n")
cat("Ensemble ROC:", round(roc_ensemble_honest, 3), "| TSS:", round(tss_ensemble_honest, 3), "\n")
cat("(biomod2 internal, not spatially blocked — do not report: ROC",
    round(mean_roc_ensemble_internal, 3), "TSS", round(mean_tss_ensemble_internal, 3), ")\n")

validation_summary <- data.frame(
  Method = c("biomod2 internal (not spatially blocked — do not report)",
             "Northern-band validation (report this)"),
  ROC = c(mean_roc_ensemble_internal, roc_ensemble_honest),
  TSS = c(mean_tss_ensemble_internal, tss_ensemble_honest))
write.csv(validation_summary, file.path(out_dir, "ensemble_validation_results.csv"), row.names = FALSE)

write.csv(rbind(transform(tab1, ROC = round(ROC, 3), TSS = round(TSS, 3)),
                data.frame(Model = "Ensemble (northern band)",
                           ROC = round(roc_ensemble_honest, 3), TSS = round(tss_ensemble_honest, 3))),
          file.path(out_dir, "Table1_model_performance.csv"), row.names = FALSE)

# ============================================================
# 5. PROJECT THE SAME MODEL ONTO EVERY DECADE AND SCENARIO
# ============================================================

train_range <- apply(expl.var.thinned[, final_vars], 2, range)
hsi_list <- list(); extrap <- data.frame()

for (p in periods) {
  env_p <- read_env(p$folder)
  env_p$bathy_mean <- NULL
  env_p <- left_join(env_p, bathy_lookup, by = c("left", "top"))      # static bathymetry
  cropped_data <- env_p[in_study(env_p) & complete.cases(env_p[, final_vars]), ]

  cropped_data$HSI <- project_hsi(cropped_data, cropped_data[, c("left", "top")], paste0("proj_", p$name))
  cropped_data$extrap <- rowSums(sapply(final_vars, function(v)
    cropped_data[[v]] < train_range[1, v] | cropped_data[[v]] > train_range[2, v])) > 0

  hsi_list[[p$name]] <- cropped_data[, c("left", "top", "HSI", "extrap")]
  extrap <- rbind(extrap, data.frame(period = p$name, scenario = p$scen,
                                     pct_cells_outside_training_range = round(100 * mean(cropped_data$extrap), 1)))
  cat("Projected", p$name, "\n")
}
print(extrap)
write.csv(extrap, file.path(out_dir, "TableS4_extrapolation.csv"), row.names = FALSE)

# Keep the same cells, in the same order, in every file so that
# row-by-row deltas line up (as your plotting code assumes)
common <- Reduce(intersect, lapply(hsi_list, key))
for (p in periods) {
  d <- hsi_list[[p$name]][match(common, key(hsi_list[[p$name]])), ]
  d$HSI_scaled <- d$HSI / 1000
  dir.create(file.path(hsi_dir, p$scen), showWarnings = FALSE)
  write.csv(d, file.path(hsi_dir, p$scen, paste0("basking_seasonal_hs_results_ensemble_", p$name, ".csv")),
            row.names = FALSE)
}

# ============================================================
# 6. BASELINE MAP AND FIG. S8 (HSI vs number of sightings)
# ============================================================

world <- ne_countries(scale = "medium", returnclass = "sf") %>% st_transform(crs = 4326)

base_crop <- env2[in_study(env2) & complete.cases(env2[, final_vars]), ]
base_crop$HSI <- project_hsi(base_crop, base_crop[, c("left", "top")], "baseline")
base_crop$HSI_scaled <- base_crop$HSI / 1000
write.csv(base_crop[, c("left", "top", "HSI", "HSI_scaled")],
          file.path(hsi_dir, "basking_seasonal_hs_results_ensemble_baseline_2000_2020.csv"), row.names = FALSE)

baseline_map <- ggplot() +
  geom_point(aes(color = base_crop$HSI_scaled, x = base_crop$left, y = base_crop$top), size = 0.3) +
  scale_color_distiller(palette = "Spectral", name = "Habitat\nSuitability", limits = c(0, 1)) +
  geom_sf(data = world, fill = "black", colour = "white", size = 0.2) +
  coord_sf(xlim = c(-75, -42), ylim = c(39, 60)) +
  xlab("Longitude") + ylab("Latitude") +
  ggtitle("Basking Shark Habitat Suitability 2000-2020 (baseline)") +
  theme_minimal()
ggsave(file.path(out_dir, "baseline_HSI_map.png"), baseline_map, width = 8, height = 7, dpi = 300, bg = "white")

sightings <- read.csv("Master_Basking_Shark_Data.csv")                  # UPDATE path if needed
sightings <- sightings[!is.na(sightings$LONGITUDE) & !is.na(sightings$LATITUDE), ]
sight_sf  <- st_as_sf(sightings, coords = c("LONGITUDE", "LATITUDE"), crs = 4326)
counts <- st_join(sight_sf, st_transform(basking_seasonal[, c("left", "top")], 4326)) %>%
  st_drop_geometry() %>% filter(!is.na(left)) %>%
  mutate(left = round(left, 4), top = round(top, 4)) %>% count(left, top, name = "n_sightings")
s8 <- inner_join(counts, base_crop[, c("left", "top", "HSI")], by = c("left", "top"))
r_s8 <- cor(s8$n_sightings, s8$HSI)
cat("\nFig. S8:", nrow(s8), "cells | Pearson r =", round(r_s8, 2),
    "| min HSI in cells with >10 sightings =", round(min(s8$HSI[s8$n_sightings > 10]), 0),
    "| max sightings in a cell with HSI < 500 =", max(c(0, s8$n_sightings[s8$HSI < 500])), "\n")

figS8 <- ggplot(s8, aes(x = n_sightings, y = HSI)) +
  geom_point(aes(colour = HSI), alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, colour = "black") +
  scale_colour_distiller(palette = "Spectral", limits = c(0, 1000), name = "Habitat\nSuitability") +
  annotate("text", x = max(s8$n_sightings) * 0.8, y = 100, label = paste0("r = ", round(r_s8, 2))) +
  labs(title = "Habitat Suitability vs. Observed Sightings (2000-2020)",
       x = "Number of Basking Shark Sightings", y = "Habitat Suitability Index") +
  theme_minimal()
ggsave(file.path(out_dir, "FigS8_HSI_vs_sightings.png"), figS8, width = 8, height = 6, dpi = 300, bg = "white")

# ============================================================
# 7. HSI AND ΔHSI FIGURES — plotted as in Basking_Shark_Delta_and_HSIs.R
#    (can be rerun on its own once the HSI files exist)
# ============================================================

plot_HSV_Delta <- function(data_to_plot, data_label, layer_to_plot, x_col, y_col, xcoords = c(-71,-46), ycoords = c(41,46)) {
  ggplot(data = data_to_plot) +
    geom_point(aes(color = layer_to_plot, x = x_col, y = y_col)) +
    scale_color_gradient2(name = paste0("Δ ", data_label),
                          low = "blue", high = "red", midpoint = 0, limits = c(-300, 300),
                          oob = scales::squish) +                     # values beyond ±300 shown at the ends, not grey
    geom_sf(data = world, fill = "black", colour = "white", size = 0.2) +
    ggspatial::annotation_scale(location = "br") +
    coord_sf(xlim = xcoords, ylim = ycoords) +
    xlab("Longitude") + ylab("Latitude") +
    scale_x_continuous(breaks = seq(xcoords[1], xcoords[2], by = 15)) +
    scale_y_continuous(breaks = seq(ycoords[1], ycoords[2], by = 10)) +
    theme(legend.title = element_text(size = 9))
}

plot_HSV <- function(data_to_plot, data_label, layer_to_plot, x_col, y_col, xcoords = c(-75,-50), ycoords = c(35,50)) {
  ggplot(data = data_to_plot) +
    geom_point(aes(color = layer_to_plot, x = x_col, y = y_col)) +
    scale_color_distiller(palette = "Spectral", name = data_label, limits = c(0, 1000)) +   # was 0–900; HSI runs to 1000
    geom_sf(data = world, fill = "black", colour = "white", size = 0.2) +
    ggspatial::annotation_scale(location = "br") +
    coord_sf(xlim = xcoords, ylim = ycoords) +
    xlab("Longitude") + ylab("Latitude") +
    scale_x_continuous(breaks = seq(xcoords[1], xcoords[2], by = 15)) +
    scale_y_continuous(breaks = seq(ycoords[1], ycoords[2], by = 10)) +
    theme(legend.title = element_text(size = 9))
}

make_scenario_plot <- function(folder, prefix, scen_label, out_file) {
  rd <- function(f) read.csv(file.path(hsi_dir, f), header = TRUE)
  o1 <- rd("SSP1-2.6/basking_seasonal_hs_results_ensemble_2000_2010.csv")
  o2 <- rd("SSP1-2.6/basking_seasonal_hs_results_ensemble_2010_2020.csv")
  o3 <- rd(paste0(folder, "/basking_seasonal_hs_results_ensemble_", prefix, "2020_2030.csv"))
  o4 <- rd(paste0(folder, "/basking_seasonal_hs_results_ensemble_", prefix, "2030_2040.csv"))
  o5 <- rd(paste0(folder, "/basking_seasonal_hs_results_ensemble_", prefix, "2040_2050.csv"))
  stopifnot(identical(key(o1), key(o5)))                                # rows line up

  delta_df <- data.frame(Hist_Past_Delta  = o2$HSI - o1$HSI,
                         Past_Mid_Delta   = o3$HSI - o2$HSI,
                         Mid_Fut_Delta    = o4$HSI - o3$HSI,
                         Fut_FarFut_Delta = o5$HSI - o4$HSI,
                         longitude = o1$left, latitude = o1$top)
  cat(scen_label, "ΔHSI range:", round(range(unlist(delta_df[, 1:4])), 0), "\n")

  xc <- c(-75, -38); yc <- c(35, 62)
  plot4 <- plot_HSV_Delta(delta_df, paste0("Years (2000/10 - 2010/20)\nScenario (", scen_label, ")"),
                          delta_df$Hist_Past_Delta, delta_df$longitude, delta_df$latitude, xc, yc)
  plot5 <- plot_HSV_Delta(delta_df, paste0("Years (2010/20 - 2020/30)\nScenario (", scen_label, ")"),
                          delta_df$Past_Mid_Delta, delta_df$longitude, delta_df$latitude, xc, yc)
  plot6 <- plot_HSV_Delta(delta_df, paste0("Years (2020/30 - 2030/40)\nScenario (", scen_label, ")"),
                          delta_df$Mid_Fut_Delta, delta_df$longitude, delta_df$latitude, xc, yc)
  plot7 <- plot_HSV_Delta(delta_df, paste0("Years (2030/40 - 2040/50)\nScenario (", scen_label, ")"),
                          delta_df$Fut_FarFut_Delta, delta_df$longitude, delta_df$latitude, xc, yc)

  plot1 <- plot_HSV(o1, paste0("Years (2000-2010)\nScenario (", scen_label, ")"), o1$HSI, o1$left, o1$top, xc, yc)
  plot2 <- plot_HSV(o2, paste0("Years (2010-2020)\nScenario (", scen_label, ")"), o2$HSI, o2$left, o2$top, xc, yc)
  plot3 <- plot_HSV(o3, paste0("Years (2020-2030)\nScenario (", scen_label, ")"), o3$HSI, o3$left, o3$top, xc, yc)
  plot8 <- plot_HSV(o4, paste0("Years (2030-2040)\nScenario (", scen_label, ")"), o4$HSI, o4$left, o4$top, xc, yc)
  plot9 <- plot_HSV(o5, paste0("Years (2040-2050)\nScenario (", scen_label, ")"), o5$HSI, o5$left, o5$top, xc, yc)

  combined <- (plot1 + plot4 + plot2 + plot5 + plot3 + plot6 + plot8 + plot7 + plot9) +
    plot_layout(ncol = 2) + plot_annotation(tag_levels = "a")
  ggsave(file.path(out_dir, out_file), combined, width = 15, height = 18, dpi = 300, bg = "white")
  combined
}

basking_seasonal_combined_plot    <- make_scenario_plot("SSP1-2.6", "",    "SSP1-2.6", "Fig2_basking_seasonal_combined_plot_26.png")
basking_seasonal_combined_plot_85 <- make_scenario_plot("SSP1-8.5", "85_", "SSP5-8.5", "Fig3_basking_seasonal_combined_plot_85.png")
basking_seasonal_combined_plot_45 <- make_scenario_plot("SSP1-4.5", "45_", "SSP2-4.5", "FigS2_basking_seasonal_combined_plot_45.png")

cat("\nDone. Outputs are in '", out_dir, "'.\n", sep = "")
