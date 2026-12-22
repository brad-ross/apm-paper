# Shared estimation helper functions for replication scripts
#
# This file provides common functions for loading data and setting up estimations.
# Requires: tidyverse, arrow, and the apm package to be loaded.
# Requires: env_config.R and get_io_paths.R to be sourced first.

library(arrow)

load_clustered_panels <- function(first_year = FIRST_YEAR, 
                                   last_year = LAST_YEAR,
                                   year_cluster_size = YEAR_CLUSTER_SIZE,
                                   max_rank = MAX_RANK) {
    read_parquet(file.path(PROCESSED_DATA_PATH, 
        vwh_file_name(str_glue("panels_with_clustered_outcomes_start_year={first_year}_end_year={last_year}_year_cluster_size={year_cluster_size}_max_rank={max_rank}")))) |>
        .to_arrow_dataset() |>
        mutate(log_avg_weekly_earnings = log10(avg_weekly_earnings)) |>
        collect()
}

# Filter clustered panels to a specific k value
filter_panel_by_k <- function(clustered_panels, chosen_k = CHOSEN_K) {
    clustered_panels |>
        .to_arrow_dataset() |>
        filter(k == chosen_k) |>
        collect()
}

# Create an UnbalancedPanel for estimation
create_estimation_panel <- function(panel_df,
                                     unit_col = "worker",
                                     outcome_col = "outcome", 
                                     value_col = "log_avg_weekly_earnings",
                                     model_rank = MAX_RANK,
                                     min_cohort_size = MIN_COHORT_SIZE,
                                     subset_to_largest_super_cohort = TRUE) {
    UnbalancedPanel$new(panel_df,
        unit_col, outcome_col, value_col,
        model_rank = model_rank, 
        min_cohort_size = min_cohort_size,
        subset_to_largest_super_cohort = subset_to_largest_super_cohort)
}

load_firm_clusters <- function(first_year = FIRST_YEAR,
                                last_year = LAST_YEAR,
                                year_cluster_size = YEAR_CLUSTER_SIZE) {
    read_parquet(file.path(PROCESSED_DATA_PATH, 
        vwh_file_name(str_glue("firm_clusters_start_year={first_year}_end_year={last_year}_year_cluster_size={year_cluster_size}"))))
}

# Get default estimation specifications (TWFE and PC)
get_default_est_specs <- function(include_extended = FALSE) {
    specs <- list(
        "twfe" = list(
            factor_model_estimator = "twfe",
            include_outcome_fes = TRUE,
            r = 1
        ),
        "pc_1_no_fes_equal_weights" = list(
            factor_model_estimator = "principal_components",
            include_outcome_fes = FALSE,
            r = 1,
            cohort_weighting = "equal"
        )
    )
    
    if (include_extended) {
        specs <- c(specs, list(
            "pc_1_fes_equal_weights" = list(
                factor_model_estimator = "principal_components",
                include_outcome_fes = TRUE,
                r = 1,
                cohort_weighting = "equal"
            ),
            "pc_2_no_fes_equal_weights" = list(
                factor_model_estimator = "principal_components",
                include_outcome_fes = FALSE,
                r = 2,
                cohort_weighting = "equal"
            ),
            "pc_2_fes_equal_weights" = list(
                factor_model_estimator = "principal_components",
                include_outcome_fes = TRUE,
                r = 2,
                cohort_weighting = "equal"
            )
        ))
    }
    
    specs
}

# Get default bootstrap draws
get_default_bootstrap <- function(panel, n_draws = 1000, seed = APM_SEED) {
    get_weighted_bootstrap_draws(panel$get_num_units(), n_draws, type = "bayesian", seed = seed)
}

# Compute number of firms per (k, province, cluster) grouping
# Returns a data frame with columns: k, province, cluster, num_firms
compute_firms_per_cluster <- function(firm_clusters) {
    firm_clusters |>
        group_by(k, province, cluster) |>
        summarize(
            num_firms = n_distinct(firm),
            .groups = "drop"
        )
}

# Build a data frame of outcomes with their associated firm counts
# Joins panel outcomes with firms per cluster information
build_outcomes_with_firm_counts_df <- function(panels_df, firms_per_cluster_df) {
    panels_df |>
        .to_arrow_dataset() |>
        select(k, year, province, cluster, outcome) |>
        distinct() |>
        left_join(firms_per_cluster_df, by = c("k", "province", "cluster")) |>
        collect()
}

# Get ordered vector of outcome weights (firm counts) for a specific k
# Returns a vector of firm counts ordered by outcome_idx
get_outcome_weights_for_k <- function(outcomes_with_firm_counts_df, curr_k, outcome_ids) {
    outcomes_with_firm_counts_df |>
        filter(k == curr_k) |>
        mutate(outcome_idx = match(outcome, outcome_ids)) |>
        arrange(outcome_idx) |>
        pull(num_firms)
}

# Compute number of firms by outcome for weighting (convenience function)
# This is a wrapper that combines the above functions for a single k value
compute_num_firms_by_outcome <- function(firm_clusters, panel_df, panel, chosen_k = CHOSEN_K) {
    firms_per_cluster <- firm_clusters |>
        filter(k == chosen_k) |>
        group_by(province, cluster) |>
        summarize(
            firms_for_outcome = n(),
            .groups = "drop"
        ) |>
        inner_join(panel_df |> select(province, cluster, outcome) |> distinct(), 
                   by = c("province", "cluster")) |>
        mutate(outcome_idx = panel$get_outcome_to_index()[outcome]) |>
        select(outcome_idx, firms_for_outcome) |>
        arrange(outcome_idx) |>
        pull(firms_for_outcome)
}

get_imputation_options <- function() {
    list(solver = "lsmr", lsmr_atol = 1e-8, lsmr_btol = 1e-8, lsmr_max_iters = 1000, lsmr_conlim = Inf)
}
