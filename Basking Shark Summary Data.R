# ============================================================
# Summary statistics reported in the Results (Table S4, Fig. S8
# numbers, projected changes). Run after Basking_Shark_SDM_Fit_Once_Project.R.
# Reproduces the values written into the manuscript.
# ============================================================
library(dplyr)

setwd("~/Desktop/Basking SDM Code Outputs")
hsi_dir <- "Fit Once Outputs/HSI Results"

files <- c(
  "2000_2010"    = "SSP1-2.6/basking_seasonal_hs_results_ensemble_2000_2010.csv",
  "2010_2020"    = "SSP1-2.6/basking_seasonal_hs_results_ensemble_2010_2020.csv",
  "2020_2030"    = "SSP1-2.6/basking_seasonal_hs_results_ensemble_2020_2030.csv",
  "2030_2040"    = "SSP1-2.6/basking_seasonal_hs_results_ensemble_2030_2040.csv",
  "2040_2050"    = "SSP1-2.6/basking_seasonal_hs_results_ensemble_2040_2050.csv",
  "45_2020_2030" = "SSP1-4.5/basking_seasonal_hs_results_ensemble_45_2020_2030.csv",
  "45_2030_2040" = "SSP1-4.5/basking_seasonal_hs_results_ensemble_45_2030_2040.csv",
  "45_2040_2050" = "SSP1-4.5/basking_seasonal_hs_results_ensemble_45_2040_2050.csv",
  "85_2020_2030" = "SSP1-8.5/basking_seasonal_hs_results_ensemble_85_2020_2030.csv",
  "85_2030_2040" = "SSP1-8.5/basking_seasonal_hs_results_ensemble_85_2030_2040.csv",
  "85_2040_2050" = "SSP1-8.5/basking_seasonal_hs_results_ensemble_85_2040_2050.csv")

H <- read.csv(file.path(hsi_dir, files[1]))[, c("left", "top")]
for (k in names(files)) H[[k]] <- read.csv(file.path(hsi_dir, files[[k]]))$HSI
H$lat  <- H$top - 0.05; H$lon <- H$left + 0.05                      # cell centres
H$area <- (0.1 * 111.32)^2 * cos(H$lat * pi / 180)                  # km2 per 0.1° cell

box <- function(la0, la1, lo0, lo1) H$lat >= la0 & H$lat < la1 & H$lon >= lo0 & H$lon < lo1
regions <- list(
  "Mid-Atlantic Bight"            = box(35, 40, -76, -70),
  "S New England shelf / GSC"     = box(40, 41.8, -72, -68.8),
  "Georges Bank"                  = box(40.5, 42.2, -68.8, -65.5),
  "Gulf of Maine"                 = box(42.2, 45.2, -71, -66),
  "Scotian Shelf"                 = box(42.5, 46.2, -66, -57.5) & !box(45.2, 46.2, -66, -61.5),
  "Gulf of St. Lawrence"          = box(45.6, 51.5, -66.5, -58.5) & !box(45.6, 47.2, -61.5, -58.5),
  "Grand Banks"                   = box(42.5, 48, -56, -48.5),
  "Flemish Cap"                   = box(45.5, 49, -48.5, -43.5),
  "NE Newfoundland / Labrador"    = box(49, 60, -62, -48))

cols <- c("2000_2010", "2010_2020", "2040_2050", "45_2040_2050", "85_2040_2050")

# Table S4: regional mean HSI
tabS4 <- t(sapply(regions, function(m) round(colMeans(H[m, cols]))))
area500 <- sapply(cols, function(k) round(sum(H$area[H[[k]] >= 500]) / 1000))
lat500  <- sapply(cols, function(k) { s <- H[[k]] >= 500; round(weighted.mean(H$lat[s], H[[k]][s] * H$area[s]), 2) })
print(rbind(tabS4, "Area HSI>=500 (10^3 km2)" = area500, "Mean lat HSI>=500" = lat500))

# Regional change 2010-2020 -> 2040-2050 (and 2000-2010 -> 2010-2020)
print(t(sapply(regions, function(m) round(colMeans(H[m, cols[3:5]]) - mean(H[m, "2010_2020"])))))
print(sapply(regions, function(m) round(mean(H[m, "2010_2020"]) - mean(H[m, "2000_2010"]))))

# % of cells with |ΔHSI| > 50 between consecutive decades
pairs <- list(c("2010_2020", "2020_2030"), c("2020_2030", "2030_2040"), c("2030_2040", "2040_2050"),
              c("2010_2020", "85_2020_2030"), c("85_2020_2030", "85_2030_2040"), c("85_2030_2040", "85_2040_2050"))
for (p in pairs) cat(p[1], "->", p[2], ":", round(100 * mean(abs(H[[p[2]]] - H[[p[1]]]) > 50), 1), "%\n")

# Fig. S8 numbers (baseline HSI vs sightings per cell)
b <- read.csv(file.path(hsi_dir, "basking_seasonal_hs_results_ensemble_baseline_2000_2020.csv"))
s <- read.csv("Master_Basking_Shark_Data.csv") %>% filter(!is.na(LATITUDE), !is.na(LONGITUDE))
s$left <- round(floor((s$LONGITUDE + 0.05) * 10) / 10 - 0.05, 2)
s$top  <- round(ceiling(s$LATITUDE * 10) / 10, 2)
m <- s %>% count(left, top) %>% inner_join(b %>% mutate(left = round(left, 2), top = round(top, 2)), by = c("left", "top"))
cat("cells:", nrow(m), " r =", round(cor(m$n, m$HSI), 2),
    " %HSI>=750:", round(100 * mean(m$HSI >= 750), 1), " %HSI>=500:", round(100 * mean(m$HSI >= 500), 1),
    " min HSI (>10 sightings):", min(m$HSI[m$n > 10]), " cells HSI<500:", sum(m$HSI < 500),
    " max sightings there:", max(m$n[m$HSI < 500]), "\n")
