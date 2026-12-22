# Generate riders_synthetic.csv from the published Figure 1a grid.
# This program never reads the private riders.csv.
source("code/lib/get_io_paths.R")
source("code/lib/env_config.R")
source("code/lib/driver_panel_helpers.R")
set.seed(APM_SEED)

grid <- read.csv(file.path(PROCESSED_DATA_PATH, "driver_panel_grid_published.csv"))
validate_driver_panel_grid(grid)

# Each rectangle fixes a cohort's entry week, treatment week and number of drivers.
drivers <- data.frame(first_week = grid$xmin + 0.5, treatment_week = grid$xmax - 0.5)
drivers <- drivers[rep(seq_len(nrow(grid)), grid$ymax - grid$ymin), ]
drivers <- drivers[sample(nrow(drivers)), ]
output <- data.frame(rider_id = sprintf("SYN%05d", seq_len(nrow(drivers))),
                     first_week_in_panel_dateweek_id = as.integer(drivers$first_week),
                     began_active_week_id = as.integer(drivers$treatment_week))
path <- file.path(RAW_DATA_PATH, "riders_synthetic.csv")
write.csv(output, path, row.names = FALSE, quote = FALSE)
message("Saved ", nrow(output), " synthetic driver records to ", path)
