# ===============================================================================
# PATIENT AND CAREGIVER COSTS: INPUTS (issue #220, extended healthcare perspective)
# ===============================================================================
# The Norwegian guidelines for health technology assessment ask for an extended
# healthcare perspective: the time that patients and accompanying caregivers
# spend on treatment and travel and the travel expense are costs; productivity
# losses are not. data/external/patient_costs.csv holds the inputs with their
# sources: the value of an hour of time, the travel expense and travel time of
# a round trip to the hospital, the hours at the hospital per kind of contact
# and the share of contacts with an accompanying caregiver. This file reads the
# table, checks its contract and derives the model inputs
# (PATIENT_COST_MODEL_PARAMETERS in R/calculate_outcomes.R, which charges them
# on the contacts the model already counts):
#
#   * NOK amounts are inflated from their price year to 2026 with the consumer
#     price index of the unit-cost table (inflate_nok()) and converted at its
#     one exchange rate, like every other cost of the model (issue #219);
#   * hours and the caregiver share are used as they are;
#   * bounds are the table's lower and upper; the standard error of a sampled
#     input reads them as an approximate 95% interval, as for the second-line
#     pathway (an ASSUMPTION: the bounds are sourced or assumed ranges, not
#     confidence intervals).
#
# Requires R/unit_costs.R (unit_cost_value(), inflate_nok()). Public tariffs
# and published aggregates only.
# ===============================================================================

#' Repository-relative path of the patient-cost table
PATIENT_COSTS_PATH <- "data/external/patient_costs.csv"

#' Columns the patient-cost table must carry
PATIENT_COST_COLUMNS <- c("component", "parameter", "value", "lower", "upper", "unit",
                          "price_year", "source", "doi_or_url", "retrieved", "note")

#' Model field of each table row (model field -> table parameter)
PATIENT_COST_TABLE_FIELDS <- c(
  c_patient_hour = "value_of_time",
  c_patient_trip = "travel_cost_round_trip",
  t_patient_trip = "travel_hours_round_trip",
  t_patient_FLOX = "hospital_hours_FLOX_administration",
  t_patient_nivo = "hospital_hours_nivolumab_administration",
  t_patient_visit = "hospital_hours_visit",
  t_patient_sl = "hospital_hours_second_line_contact",
  p_caregiver = "share_contacts_with_caregiver")

#' Units the rows of the patient-cost table must have (table parameter -> unit)
PATIENT_COST_UNITS <- c(
  value_of_time = "NOK per hour",
  travel_cost_round_trip = "NOK per round trip",
  travel_hours_round_trip = "hours per round trip",
  hospital_hours_FLOX_administration = "hours per administration",
  hospital_hours_nivolumab_administration = "hours per administration",
  hospital_hours_visit = "hours per contact",
  hospital_hours_second_line_contact = "hours per contact",
  share_contacts_with_caregiver = "proportion")

#' Model fields fixed in the PSA (values of the DMP unit cost database, like
#' tariffs; issue #154)
PATIENT_COST_FIXED_FIELDS <- c("c_patient_hour", "c_patient_trip")

#' Read the patient-cost table and check its contract
#'
#' Contract: the required columns exist; exactly the rows of
#' PATIENT_COST_TABLE_FIELDS, each once, with the unit of PATIENT_COST_UNITS;
#' value, lower and upper finite and nonnegative with lower <= value <= upper;
#' the proportion within [0, 1]; a whole price year; a source, a DOI or URL
#' (or "assumption") and an ISO retrieval date.
#'
#' @param path Path of the CSV; default PATIENT_COSTS_PATH under the
#'   repository root.
#' @return Data frame of the table with numeric value, lower, upper and
#'   integer price_year, and attribute `path`.
read_patient_costs <- function(path = here::here(PATIENT_COSTS_PATH)) {
  if (!file.exists(path)) {
    stop("File not found: ", path, ". The patient-cost table (issue #220) is required for ",
         "the extended healthcare perspective.", call. = FALSE)
  }
  df_raw <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                            na.strings = c("", "NA"), encoding = "UTF-8")
  v_missing <- setdiff(PATIENT_COST_COLUMNS, names(df_raw))
  if (length(v_missing)) {
    stop("patient_costs.csv lacks columns: ", paste(v_missing, collapse = ", "), call. = FALSE)
  }
  v_problems <- character(0)
  add <- function(message, rows) {
    if (length(rows)) v_problems <<- c(v_problems, paste0(message, ": ", paste(rows, collapse = ", ")))
  }
  blank <- function(x) is.na(x) | !nzchar(trimws(as.character(x)))
  for (column in c("value", "lower", "upper", "price_year")) {
    df_raw[[column]] <- suppressWarnings(as.numeric(df_raw[[column]]))
  }
  add("duplicated parameters", unique(df_raw$parameter[duplicated(df_raw$parameter)]))
  add("unknown parameters", setdiff(df_raw$parameter, PATIENT_COST_TABLE_FIELDS))
  add("missing parameters", setdiff(PATIENT_COST_TABLE_FIELDS, df_raw$parameter))
  v_numeric_ok <- is.finite(df_raw$value) & is.finite(df_raw$lower) & is.finite(df_raw$upper) &
    df_raw$lower >= 0
  add("value, lower or upper not finite and nonnegative", df_raw$parameter[!v_numeric_ok])
  add("not lower <= value <= upper",
      df_raw$parameter[v_numeric_ok & !(df_raw$lower <= df_raw$value & df_raw$value <= df_raw$upper)])
  v_unit <- unname(PATIENT_COST_UNITS[df_raw$parameter])
  add("wrong unit", df_raw$parameter[!is.na(v_unit) & !(df_raw$unit %in% v_unit & df_raw$unit == v_unit)])
  add("proportions above 1", df_raw$parameter[df_raw$unit %in% "proportion" & v_numeric_ok & df_raw$upper > 1])
  add("price years not whole years", df_raw$parameter[!(is.finite(df_raw$price_year) &
                                                         df_raw$price_year == round(df_raw$price_year))])
  add("rows without a source", df_raw$parameter[blank(df_raw$source)])
  add("rows without a DOI or URL", df_raw$parameter[blank(df_raw$doi_or_url)])
  v_date <- suppressWarnings(as.Date(as.character(df_raw$retrieved), format = "%Y-%m-%d"))
  add("rows without an ISO retrieval date (YYYY-MM-DD)", df_raw$parameter[is.na(v_date)])
  if (length(v_problems)) {
    stop("patient_costs.csv violates its contract:\n  ", paste(v_problems, collapse = "\n  "), call. = FALSE)
  }
  df_raw$price_year <- as.integer(df_raw$price_year)
  attr(df_raw, "path") <- path
  df_raw
}

#' Patient-cost model inputs from the table
#'
#' @param df_patient Output of read_patient_costs().
#' @param df_unit Output of read_unit_costs() (consumer price index and
#'   exchange rate).
#' @return List with named numeric vectors `values`, `lower`, `upper` over
#'   PATIENT_COST_TABLE_FIELDS (EUR of the model's price year for the two
#'   cost fields; `lower`/`upper` NA where the table gives no range), `se`
#'   (sampled fields: all but PATIENT_COST_FIXED_FIELDS), `nok` (the two cost
#'   fields in NOK of the model's price year) and `derivation` (data frame:
#'   field, parameter, table value, unit, price year, model value).
patient_cost_model_inputs <- function(df_patient = read_patient_costs(), df_unit = read_unit_costs()) {
  v_rows <- match(PATIENT_COST_TABLE_FIELDS, df_patient$parameter)
  if (anyNA(v_rows)) {
    stop("Patient-cost table lacks: ", paste(PATIENT_COST_TABLE_FIELDS[is.na(v_rows)], collapse = ", "))
  }
  v_fields <- names(PATIENT_COST_TABLE_FIELDS)
  nok_per_eur <- unit_cost_value(df_unit, "nok_per_eur")
  # NOK rows: inflate to the model's price year, then convert once.
  v_factor <- vapply(v_rows, function(i) {
    if (!grepl("^NOK", df_patient$unit[i])) return(1)
    inflate_nok(df_unit, 1, df_patient$price_year[i]) / nok_per_eur
  }, numeric(1))
  v_values <- stats::setNames(df_patient$value[v_rows] * v_factor, v_fields)
  v_lower <- stats::setNames(df_patient$lower[v_rows] * v_factor, v_fields)
  v_upper <- stats::setNames(df_patient$upper[v_rows] * v_factor, v_fields)
  v_no_range <- !(v_lower < v_upper)
  v_lower[v_no_range] <- NA_real_
  v_upper[v_no_range] <- NA_real_
  v_sampled <- setdiff(v_fields, PATIENT_COST_FIXED_FIELDS)
  v_se <- (v_upper[v_sampled] - v_lower[v_sampled]) / (2 * stats::qnorm(0.975))
  if (anyNA(v_se) || any(v_se <= 0)) {
    stop("Every sampled patient-cost parameter needs a range (lower < upper) in the table: ",
         paste(v_sampled[is.na(v_se) | v_se <= 0], collapse = ", "))
  }
  v_cost_fields <- v_fields[grepl("^NOK", df_patient$unit[v_rows])]
  list(values = v_values, lower = v_lower, upper = v_upper, se = v_se,
       nok = v_values[v_cost_fields] * nok_per_eur,
       derivation = data.frame(
         field = v_fields, parameter = unname(PATIENT_COST_TABLE_FIELDS),
         table_value = df_patient$value[v_rows], unit = df_patient$unit[v_rows],
         price_year = df_patient$price_year[v_rows], model_value = unname(v_values),
         stringsAsFactors = FALSE))
}
