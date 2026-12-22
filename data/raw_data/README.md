# Raw data

This directory contains the source records used by the replication programs and the converted VWH files. Its location is `DATA_PATH/raw_data/`, which defaults to `data/raw_data/` within the package. The public archive includes only the synthetic files described below and this README.

## Veneto Workers Histories (VWH)

Obtain the three source files through the application process described in the [main README](../../README.md#veneto-workers-histories-vwh) and place them in this directory. All three are required for the VWH analysis.

| File | Contents/source | Availability |
|---|---|---|
| `anagr.dta` | VWH worker registry | Obtain from provider |
| `azien.dta` | VWH firm registry | Obtain from provider |
| `contr.dta` | VWH employment/contribution records | Obtain from provider |

The `conversion` stage runs [raw_vwh_dta_to_parquet.R](../../code/data/raw_vwh_dta_to_parquet.R) and writes `workers.parquet`, `firms.parquet`, and `earnings.parquet`, respectively, in this directory. The remaining VWH stages read these converted files. With `VWH_DATA=synthetic`, the stage reads the synthetic files and adds `_synthetic` to the output names. Running `make vwh-all` from the package root includes conversion automatically; Stata is not required.

### Character encoding

The conversion program reads `azien.dta` and `contr.dta` using Latin-1 encoding and `anagr.dta` using Haven's default encoding.

## Driver data and Figure 1a

The private source file, `riders.csv`, comes from *Road Pricing Under Heterogeneity* by Ater, Ross, Shany and Vasserman (2026). See that paper for details about the driver data. These records cannot be shared, including with the replication team, and are used only to construct the plotting grid for Figure 1a.

The `figure_1a_data_prep` stage runs [construct_driver_panel_grid.R](../../code/data/construct_driver_panel_grid.R). It reads `riders_synthetic.csv` by default, or `riders.csv` with `DRIVER_DATA=real`, using `rider_id`, `first_week_in_panel_dateweek_id`, and `began_active_week_id`, and writes `driver_panel_grid.csv` to `DATA_PATH/processed_data/`.

The [processed-data README](../processed_data/README.md) documents the grid.

## Synthetic data

The synthetic files contain no real records. The [main README](../../README.md#synthetic-data) describes how they are constructed. `make synthetic-data` regenerates them.

| File | Contents | Generating program |
|---|---|---|
| `riders_synthetic.csv` | Driver records | [generate_synthetic_drivers.R](../../code/data/generate_synthetic_drivers.R) |
| `anagr_synthetic.dta`, `.csv` | Worker registry | [generate_synthetic_vwh.R](../../code/data/generate_synthetic_vwh.R) |
| `azien_synthetic.dta`, `.csv` | Firm registry | [generate_synthetic_vwh.R](../../code/data/generate_synthetic_vwh.R) |
| `contr_synthetic.dta`, `.csv` | Employment/contribution records | [generate_synthetic_vwh.R](../../code/data/generate_synthetic_vwh.R) |

The CSV files are copies of the Stata files with the same contents. The conversion program reads the Stata file if it is present and the CSV file otherwise. They contain only the variables that the scripts read.

| File | Variable | Meaning in the synthetic data |
|---|---|---|
| `riders_synthetic.csv` | `rider_id` | Invented driver identifier, beginning with `SYN` |
| `riders_synthetic.csv` | `first_week_in_panel_dateweek_id` | Entry week (integer week ID) |
| `riders_synthetic.csv` | `began_active_week_id` | Treatment week (integer week ID) |
| `anagr_synthetic`, `contr_synthetic` | `cod_pgr` | Invented worker identifier |
| `azien_synthetic`, `contr_synthetic` | `matr_az` | Invented firm identifier |
| `azien_synthetic` | `prov` | Firm's province (two-letter code) |
| `azien_synthetic` | `cap`, `comune`, `csc` | Postal code, city, and contribution code (read but not used in the results; empty) |
| `contr_synthetic` | `anno` | Year |
| `contr_synthetic` | `sett_r` | Paid weeks |
| `contr_synthetic` | `gior_r` | Paid days (six per paid week) |
| `contr_synthetic` | `retrib03` | Total pay, in arbitrary units |
| `contr_synthetic` | `prov_l` | Province of work (two-letter code) |

## Distribution restrictions

The real source records and all converted records in this directory are excluded from the public archive. VWH files must not be redistributed without permission, and the individual driver records cannot be shared. The only files in this directory approved for distribution are the synthetic files listed above.
