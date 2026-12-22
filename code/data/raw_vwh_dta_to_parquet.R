library(tidyverse)
library(haven)
library(arrow)

source("code/lib/get_io_paths.R")

# Text variables in the VWH files; all others are numeric. CSV files do not
# record types, so empty columns could otherwise be read with the wrong type.
TEXT_COLUMNS <- c("sesso", "com_n", "prov_n", "naz", "com_r", "prov_r",
  "rag_soc", "att_econ", "indirizzo", "comune", "prov", "cod_fis", "part_iva", "ateco91",
  "contrat", "livello", "qualif", "tipo_rap", "d_cess", "prov_l")

# Use the Stata file when present and otherwise a CSV file with the same name.
find_vwh_input <- function(stem) {
  paths <- file.path(RAW_DATA_PATH, c(vwh_file_name(stem, "dta"), vwh_file_name(stem, "csv")))
  found <- paths[file.exists(paths)]
  if (!length(found)) {
    stop("Missing VWH input: ", paths[1], " (or .csv). Obtain the real files as described in ",
         "README.md, or set VWH_DATA=synthetic to use the supplied synthetic files.", call. = FALSE)
  }
  found[1]
}

read_vwh_input <- function(path, encoding = NULL) {
  message("Reading ", path)
  if (endsWith(path, ".dta")) return(read_dta(path, encoding = encoding))
  columns <- names(read.csv(path, nrows = 1, check.names = FALSE))
  types <- lapply(columns, \(name) if (name %in% TEXT_COLUMNS) utf8() else float64())
  # Haven represents missing Stata text as empty strings.
  read_csv_arrow(path, schema = do.call(schema, setNames(types, columns)), skip = 1, na = c("", "NA")) |>
    mutate(across(where(is.character), \(x) replace_na(x, "")))
}

inputs <- vapply(c("anagr", "azien", "contr"), find_vwh_input, character(1))

workers_data = read_vwh_input(inputs[["anagr"]])
write_parquet(workers_data, file.path(RAW_DATA_PATH, vwh_file_name("workers")))

# These legacy firms/earnings files contain bytes undefined in Haven's
# Windows-1252 default. Latin-1 preserves them without dropping/replacing text.
firms_data = read_vwh_input(inputs[["azien"]], encoding = "latin1")
write_parquet(firms_data, file.path(RAW_DATA_PATH, vwh_file_name("firms")))

earnings_data = read_vwh_input(inputs[["contr"]], encoding = "latin1")
write_parquet(earnings_data, file.path(RAW_DATA_PATH, vwh_file_name("earnings")))
