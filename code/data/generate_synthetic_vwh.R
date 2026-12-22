# Simulate the three VWH input files from a factor model with invented parameters.
# This program never reads the real VWH files, and no value is estimated from them.
source("code/lib/get_io_paths.R")
source("code/lib/env_config.R")
library(haven)
set.seed(APM_SEED)

PROVINCES <- c("BL", "PD", "RO", "TV", "VE", "VI", "VR")
FIRM_TYPES <- 3L
FIRMS_PER_GROUP <- 9L       # 27 firms per province allows up to 25 clusters
WORKERS_PER_COHORT <- 80L   # just above the 75-worker minimum cohort size
WEEKS_PER_YEAR <- 4L        # per employer; each worker has ten employers
NOISE_SD <- 0.005           # idiosyncratic log-wage noise

groups <- expand.grid(type = seq_len(FIRM_TYPES), province = seq_along(PROVINCES))
num_groups <- nrow(groups)
firms <- data.frame(matr_az = 9000000 + seq_len(num_groups * FIRMS_PER_GROUP),
                    group = rep(seq_len(num_groups), each = FIRMS_PER_GROUP))
firms$prov <- PROVINCES[groups$province[firms$group]]
firm_effect <- rnorm(nrow(firms), 0, 0.02)

# Log weekly wage = two worker factors times group loadings, plus small firm
# effects and noise. The first loading carries province and firm-type wage levels.
# Firm types are far enough apart for clustering to recover them.
province_effect <- c(0, 0.45, 0.10, 0.30, 0.60, 0.20, 0.50)
type_effect <- c(-0.5, 0, 0.5)
loading_1 <- 6 + province_effect[groups$province] + type_effect[groups$type]
loading_2 <- rnorm(num_groups, 0, 1)
sorting <- 0.05 * province_effect  # workers in high-wage provinces earn more anywhere

# Cohort g works at every firm in group g and one firm in the next group in both
# periods. All its workers share the same employers, so the cohort stays intact
# for every number of firm clusters, and overlapping cohorts identify the model.
spells <- list()
for (g in seq_len(num_groups)) {
  next_group <- g %% num_groups + 1L
  employers <- c(which(firms$group == g), which(firms$group == next_group)[1])
  workers <- (g - 1L) * WORKERS_PER_COHORT + seq_len(WORKERS_PER_COHORT)
  factor_1 <- 1 + sorting[groups$province[g]] + rnorm(1, 0, 0.003) + rnorm(WORKERS_PER_COHORT, 0, 0.01)
  factor_2 <- rnorm(1, 0, 0.03) + rnorm(WORKERS_PER_COHORT, 0, 0.06)
  for (firm in employers) {
    h <- firms$group[firm]
    for (year in FIRST_YEAR:LAST_YEAR) {
      period <- (year - FIRST_YEAR) %/% YEAR_CLUSTER_SIZE
      log_wage <- factor_1 * (loading_1[h] + 0.03 * period) +
        factor_2 * (loading_2[h] + 0.3 * period) +
        firm_effect[firm] + rnorm(WORKERS_PER_COHORT, 0, NOISE_SD)
      spells[[length(spells) + 1L]] <- data.frame(
        cod_pgr = workers, anno = year, matr_az = firms$matr_az[firm],
        sett_r = WEEKS_PER_YEAR, retrib03 = exp(log_wage) * WEEKS_PER_YEAR,
        prov_l = firms$prov[firm])
    }
  }
}
spells <- do.call(rbind, spells)

# A few invented records that the sample restrictions must drop: workers seen in
# one period only, a firm outside Veneto, an earlier year, and zero paid weeks.
num_workers <- num_groups * WORKERS_PER_COHORT
extra_firm <- data.frame(matr_az = max(firms$matr_az) + 1, group = NA, prov = "MI")
extra <- function(workers, year, firm, province, weeks = WEEKS_PER_YEAR) {
  data.frame(cod_pgr = workers, anno = year, matr_az = firm, sett_r = weeks,
             retrib03 = 400 * weeks, prov_l = province)
}
spells <- rbind(spells,
  extra(num_workers + 1:20, FIRST_YEAR, firms$matr_az[1], firms$prov[1]),
  extra(num_workers + 21:40, LAST_YEAR, extra_firm$matr_az, extra_firm$prov),
  extra(1:20, FIRST_YEAR - 1L, firms$matr_az[1], firms$prov[1]),
  extra(21:40, FIRST_YEAR, firms$matr_az[nrow(firms)], firms$prov[nrow(firms)], weeks = 0))
firms <- rbind(firms, extra_firm)
spells <- spells[order(spells$cod_pgr, spells$anno, spells$matr_az), ]

# Keep only the variables the scripts read, with their original names and types.
# Location and contribution codes are read but do not affect results, so are empty.
rownames(spells) <- NULL
spells$anno <- as.numeric(spells$anno)
spells$gior_r <- 6 * spells$sett_r
firms <- data.frame(matr_az = firms$matr_az, cap = NA_real_, comune = "", prov = firms$prov, csc = NA_real_)

save_dta <- function(data, stem) {
  path <- file.path(RAW_DATA_PATH, paste0(stem, "_synthetic.dta"))
  write_dta(data, path)
  # Open-format copy at full precision; conversion reads it if the .dta is absent.
  readr::write_csv(data, sub("[.]dta$", ".csv", path), na = "", progress = FALSE)
  message("Saved ", nrow(data), " synthetic records to ", path)
}
save_dta(data.frame(cod_pgr = as.numeric(seq_len(num_workers + 40L))), "anagr")
save_dta(firms, "azien")
save_dta(spells[c("cod_pgr", "anno", "matr_az", "sett_r", "gior_r", "retrib03", "prov_l")], "contr")
