# Construct the Figure 1a grid from real or synthetic driver records (DRIVER_DATA).
source("code/lib/get_io_paths.R")
source("code/lib/driver_panel_helpers.R")

input_path <- file.path(RAW_DATA_PATH, data_file_name("riders", "csv", Sys.getenv("DRIVER_DATA")))
published_path <- file.path(PROCESSED_DATA_PATH, "driver_panel_grid_published.csv")
if (!file.exists(input_path)) {
  stop("Missing driver records: ", input_path, ". The real riders.csv is private; ",
       "set DRIVER_DATA=synthetic to use the supplied riders_synthetic.csv.", call. = FALSE)
}
if (!file.exists(published_path)) stop("Missing published Figure 1a grid: ", published_path, call. = FALSE)
required_columns <- c("rider_id", "first_week_in_panel_dateweek_id", "began_active_week_id")
# Read identifiers as strings, and never write or print them.
drivers <- read.csv(input_path, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"))
if (!all(required_columns %in% names(drivers))) {
  stop("Driver records are missing required Figure 1a columns.", call. = FALSE)
}
drivers <- drivers[required_columns]
drivers <- drivers[complete.cases(drivers), , drop = FALSE]
if (!nrow(drivers)) stop("No complete driver records for Figure 1a.", call. = FALSE)
if (any(!nzchar(trimws(drivers$rider_id)))) {
  stop("Driver records contain an empty driver identifier.", call. = FALSE)
}
first_week <- suppressWarnings(as.numeric(drivers$first_week_in_panel_dateweek_id))
treatment_week <- suppressWarnings(as.numeric(drivers$began_active_week_id))
if (any(!is.finite(first_week) | !is.finite(treatment_week)) ||
    any(first_week != round(first_week) | treatment_week != round(treatment_week))) {
  stop("Driver weeks must be finite integers.",
       call. = FALSE)
}
drivers <- unique(data.frame(rider_id = drivers$rider_id,
                             first_week = first_week, treatment_week = treatment_week))
if (anyDuplicated(drivers$rider_id)) {
  stop("A driver has conflicting entry/treatment cohorts; resolve the input.",
       call. = FALSE)
}
# Historical str_pad(width = 2) plus arrange(cohort) sets the vertical order.
pad_week <- function(week) {
  value <- as.character(week)
  ifelse(nchar(value) < 2, paste0("0", value), value)
}
drivers$cohort <- paste(pad_week(drivers$first_week),
                        pad_week(drivers$treatment_week), sep = " - ")
cohorts <- aggregate(list(cohort_size = rep(1, nrow(drivers))),
                     drivers[c("cohort", "first_week", "treatment_week")], sum)
cohorts <- cohorts[cohorts$cohort_size >= 100, , drop = FALSE]
cohorts <- cohorts[order(cohorts$cohort), , drop = FALSE]
if (!nrow(cohorts)) stop("No driver cohort meets the minimum size of 100.", call. = FALSE)
# geom_tile's default width is the smallest spacing of observed week centers.
# Historical seq(first_week, treatment_week) includes reversed intervals too.
# Inclusive multiweek intervals guarantee spacing 1; singleton-only panels may not.
week_centers <- sort(unique(cohorts$first_week))
tile_width <- if (any(cohorts$treatment_week != cohorts$first_week) ||
                  length(week_centers) < 2) 1 else min(diff(week_centers))
last_row <- cumsum(cohorts$cohort_size)
grid <- data.frame(xmin = pmin(cohorts$first_week, cohorts$treatment_week) - tile_width / 2,
                   xmax = pmax(cohorts$first_week, cohorts$treatment_week) + tile_width / 2,
                   ymin = c(0, head(last_row, -1)) + 0.5,
                   ymax = last_row + 0.5)
validate_driver_panel_grid(grid)
if (!isTRUE(all.equal(grid, read.csv(published_path), tolerance = 0, check.attributes = FALSE))) {
  stop("The grid built from ", input_path, " differs from the published Figure 1a grid.", call. = FALSE)
}
grid_path <- file.path(PROCESSED_DATA_PATH, "driver_panel_grid.csv")
write.csv(grid, grid_path, row.names = FALSE)
message("Saved Figure 1a cohort rectangles from ", basename(input_path), " to ", grid_path, "; they match the published grid.")
