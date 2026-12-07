# ===============================================================================
# UNIT COSTS IN 2026 NOK, ONE CONVERSION TO EUROS (issue #219)
# ===============================================================================
# data/external/unit_costs.csv holds every unit-cost input of the first-line
# model with its source, price year and retrieval date: the exchange rate, the
# Norwegian consumer price index, the 2026 ISF unit price and DRG weight, the
# 2026 Helfo tariffs, the 2026 DMP maximum prices of nivolumab and oxaliplatin,
# the FLOX doses and the published costs of other years (next-generation
# sequencing, the routine blood panel, end-of-life care). This file reads the
# table, checks its contract and derives the model's unit costs:
#
#   * every input is first valued in 2026 NOK: tariffs and prices of 2026 are
#     used as they are, costs of other years are inflated with the all-items
#     consumer price index of Statistics Norway (inflate_nok()), the index
#     recommended by the DMP unit-cost database;
#   * the 2026 NOK values are divided once by `nok_per_eur` (Norges Bank,
#     2026 average) to give the EUR inputs of l_params_base.
#
# The FLOX drug cost reuses the vial costing of the second-line pathway
# (second_line_vial_cost(), body surface area, relative dose intensity, vial
# sharing and the 5-FU and calcium folinate prices of
# data/external/second_line_pathway.csv), so every drug is priced from the one
# DMP list. The second-line table must carry the same `nok_per_eur`
# (unit_cost_inputs() stops otherwise).
#
# Requires R/second_line_costs.R (read_second_line_pathway(),
# second_line_values(), second_line_vial_cost()). The derivation is documented
# in docs/manuscripts/2_cost_effectiveness/inputs/unit_cost_derivation.md
# (private repository). Public prices, tariffs and published aggregates only.
# ===============================================================================

#' Repository-relative path of the unit-cost table
UNIT_COSTS_PATH <- "data/external/unit_costs.csv"

#' Price year of every cost of the model
UNIT_COST_PRICE_YEAR <- 2026L

#' Columns the unit-cost table must carry
UNIT_COST_COLUMNS <- c("component", "parameter", "value", "unit", "price_year", "source",
                       "doi_or_url", "retrieved", "note")

#' Parameters the unit-cost table must define (component -> parameters)
UNIT_COST_REQUIRED <- list(
  currency = c("nok_per_eur", "nok_per_usd_2026"),
  cpi = c("cpi_2013", "cpi_2018", "cpi_2023", "cpi_2024", "cpi_2025", "cpi_2026_on_2025"),
  isf = c("isf_unit_price", "drg_weight_906A"),
  helfo = c("refund_CT4", "refund_MB3", "tariff_cost_share"),
  drug = c("price_nivolumab_240mg", "nivolumab_discount", "price_oxaliplatin_50mg",
           "price_oxaliplatin_100mg", "price_oxaliplatin_200mg"),
  dose = c("dose_FLOX_oxaliplatin", "dose_FLOX_fluorouracil", "dose_FLOX_folinate"),
  source_cost = c("ngs_henkel_usd", "ngs_henkel_nok_per_usd", "blood_panel_nok", "end_of_life_nok"),
  threshold = "wtp_nok_per_qaly")

#' Administrations per FLOX cycle of each dose row (Nordic FLOX: oxaliplatin
#' on day 1, bolus 5-FU and folinic acid on days 1 and 2)
FLOX_ADMINISTRATIONS_PER_CYCLE <- c(dose_FLOX_oxaliplatin = 1, dose_FLOX_fluorouracil = 2,
                                    dose_FLOX_folinate = 2)

#' Drug of each FLOX dose row (the `drug` of the price rows that price it)
FLOX_DRUGS <- c(dose_FLOX_oxaliplatin = "oxaliplatin", dose_FLOX_fluorouracil = "fluorouracil",
                dose_FLOX_folinate = "calcium_folinate")

#' Model unit costs derived from the table (fields of l_params_base)
UNIT_COST_MODEL_FIELDS <- c("c_drug_nivo", "c_drug_FLOX", "c_test_CT", "c_test_blood", "c_test_CRP",
                            "c_test_NGS", "c_other_visit", "c_other_baseline", "c_other_follow",
                            "c_other_last")

#' Read the unit-cost table and check its contract
#'
#' Contract: the required columns exist; parameter names are unique; every
#' row has a known component (names of UNIT_COST_REQUIRED), a finite
#' positive value, a whole price year, a source, a DOI or URL and an ISO
#' retrieval date; proportions lie in (0, 1]; every parameter of
#' UNIT_COST_REQUIRED is present.
#'
#' @param path Path of the CSV; default UNIT_COSTS_PATH under the repository
#'   root.
#' @return Data frame of the table with numeric `value` and integer
#'   `price_year`, and attribute `path`.
read_unit_costs <- function(path = here::here(UNIT_COSTS_PATH)) {
  if (!file.exists(path)) {
    stop("File not found: ", path, ". The unit-cost table (issue #219) is required for ",
         "the model's cost inputs.", call. = FALSE)
  }
  df_raw <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                            na.strings = c("", "NA"), encoding = "UTF-8")
  v_missing <- setdiff(UNIT_COST_COLUMNS, names(df_raw))
  if (length(v_missing)) {
    stop("unit_costs.csv lacks columns: ", paste(v_missing, collapse = ", "), call. = FALSE)
  }
  v_problems <- character(0)
  add <- function(message, rows) {
    if (length(rows)) v_problems <<- c(v_problems, paste0(message, ": ", paste(rows, collapse = ", ")))
  }
  blank <- function(x) is.na(x) | !nzchar(trimws(as.character(x)))
  df_raw$value <- suppressWarnings(as.numeric(df_raw$value))
  df_raw$price_year <- suppressWarnings(as.numeric(df_raw$price_year))
  add("rows without a parameter name", which(blank(df_raw$parameter)))
  add("duplicated parameters", unique(df_raw$parameter[duplicated(df_raw$parameter)]))
  add("unknown components", unique(df_raw$component[!df_raw$component %in% names(UNIT_COST_REQUIRED)]))
  add("values not finite and positive", df_raw$parameter[!(is.finite(df_raw$value) & df_raw$value > 0)])
  add("price years not whole years", df_raw$parameter[!(is.finite(df_raw$price_year) &
                                                         df_raw$price_year == round(df_raw$price_year))])
  add("rows without a source", df_raw$parameter[blank(df_raw$source)])
  add("rows without a DOI or URL", df_raw$parameter[blank(df_raw$doi_or_url)])
  v_date <- suppressWarnings(as.Date(as.character(df_raw$retrieved), format = "%Y-%m-%d"))
  add("rows without an ISO retrieval date (YYYY-MM-DD)", df_raw$parameter[is.na(v_date)])
  v_proportion <- df_raw$unit %in% "proportion"
  add("proportions outside (0, 1]", df_raw$parameter[v_proportion & is.finite(df_raw$value) &
                                                       df_raw$value > 1])
  for (component in names(UNIT_COST_REQUIRED)) {
    v_absent <- setdiff(UNIT_COST_REQUIRED[[component]],
                        df_raw$parameter[df_raw$component %in% component])
    add(sprintf("missing %s parameters", component), v_absent)
  }
  if (length(v_problems)) {
    stop("unit_costs.csv violates its contract:\n  ", paste(v_problems, collapse = "\n  "), call. = FALSE)
  }
  df_raw$price_year <- as.integer(df_raw$price_year)
  attr(df_raw, "path") <- path
  df_raw
}

#' Value of one parameter of the unit-cost table
#'
#' @param df_unit Output of read_unit_costs().
#' @param parameter Parameter name.
#' @return Numeric scalar.
unit_cost_value <- function(df_unit, parameter) {
  v_row <- which(df_unit$parameter == parameter)
  if (length(v_row) != 1L) stop("Unit-cost table has no single row '", parameter, "'")
  df_unit$value[[v_row]]
}

#' Norwegian consumer price index of a year (2015 = 100)
#'
#' Annual averages of Statistics Norway table 03014 for the years in the
#' table; 2026 chains the mean of the available 2026 months on the 2025 = 100
#' base of table 14700 through the 2025 annual average.
#'
#' @param df_unit Output of read_unit_costs().
#' @param year Year (one of the `cpi_<year>` rows, or 2026).
#' @return Numeric scalar, index with 2015 = 100.
cpi_level <- function(df_unit, year) {
  year <- as.integer(year)
  if (year == 2026L) {
    return(unit_cost_value(df_unit, "cpi_2025") * unit_cost_value(df_unit, "cpi_2026_on_2025") / 100)
  }
  key <- paste0("cpi_", year)
  if (!key %in% df_unit$parameter) stop("No consumer price index for ", year, " in the unit-cost table")
  unit_cost_value(df_unit, key)
}

#' Inflate a NOK amount to the model's price year with the consumer price index
#'
#' @param df_unit Output of read_unit_costs().
#' @param amount NOK amount(s) of `from_year`.
#' @param from_year Price year of `amount`.
#' @param to_year Target price year (default UNIT_COST_PRICE_YEAR).
#' @return NOK of `to_year` (names of `amount` kept).
inflate_nok <- function(df_unit, amount, from_year, to_year = UNIT_COST_PRICE_YEAR) {
  amount * cpi_level(df_unit, to_year) / cpi_level(df_unit, from_year)
}

#' Nivolumab cost per administration in 2026 NOK
#'
#' The 2026 maximum pharmacy price of one 240 mg vial excluding VAT less the
#' assumed hospital discount (`nivolumab_discount`).
#'
#' @param df_unit Output of read_unit_costs().
#' @return Numeric scalar, NOK.
nivolumab_cost_nok <- function(df_unit) {
  unit_cost_value(df_unit, "price_nivolumab_240mg") * (1 - unit_cost_value(df_unit, "nivolumab_discount"))
}

#' FLOX drug cost per cycle in 2026 NOK
#'
#' Oxaliplatin on day 1, 5-FU and folinic acid on days 1 and 2
#' (FLOX_ADMINISTRATIONS_PER_CYCLE), each dose = dose per m2 x body surface
#' area x relative dose intensity, made up from vials by
#' second_line_vial_cost() with the vial-sharing fraction of the second-line
#' table. Oxaliplatin is priced from this table, 5-FU and calcium folinate
#' from the second-line table (one DMP price list). Drugs only: the
#' administration contacts, blood tests and CT scans are costed by their own
#' parameters.
#'
#' @param df_unit Output of read_unit_costs().
#' @param df_pathway Output of read_second_line_pathway().
#' @return Numeric scalar, NOK per cycle (one FLOX administration of the
#'   model's schedules).
flox_drug_cost_nok <- function(df_unit, df_pathway) {
  values <- second_line_values(df_pathway)
  df_sl_price <- df_pathway[df_pathway$component == "price", , drop = FALSE]
  df_ox <- df_unit[grepl("^price_oxaliplatin_[0-9]+mg$", df_unit$parameter), , drop = FALSE]
  v_ox_mg <- as.numeric(sub("^price_oxaliplatin_([0-9]+)mg$", "\\1", df_ox$parameter))
  sum(vapply(names(FLOX_ADMINISTRATIONS_PER_CYCLE), function(field) {
    dose_mg <- unit_cost_value(df_unit, field) * values[["bsa"]] * values[["relative_dose_intensity"]]
    drug <- FLOX_DRUGS[[field]]
    if (drug == "oxaliplatin") {
      v_mg <- v_ox_mg
      v_price <- df_ox$value
    } else {
      df_vials <- df_sl_price[df_sl_price$drug == drug, , drop = FALSE]
      if (!nrow(df_vials)) stop("The second-line table has no price rows for ", drug)
      v_mg <- df_vials$vial_mg
      v_price <- values[df_vials$parameter]
    }
    FLOX_ADMINISTRATIONS_PER_CYCLE[[field]] *
      second_line_vial_cost(dose_mg, v_mg, v_price, values[["vial_sharing"]])
  }, numeric(1)))
}

#' Unit costs of the model in 2026 NOK and EUR
#'
#' Derives every unit cost of UNIT_COST_MODEL_FIELDS in 2026 NOK and converts
#' it once at `nok_per_eur`:
#'   * c_drug_nivo: nivolumab_cost_nok();
#'   * c_drug_FLOX: flox_drug_cost_nok();
#'   * c_test_CT: Helfo refund of category CT4 / tariff share;
#'   * c_test_CRP: Helfo refund of category MB3 / tariff share;
#'   * c_test_blood: the 2023 blood panel inflated with the CPI;
#'   * c_test_NGS: Henkel et al. 2025 (2024 USD at the paper's rate = 2024
#'     NOK) inflated with the CPI;
#'   * c_other_visit, c_other_baseline, c_other_follow: ISF 2026 unit price x
#'     DRG 906A weight;
#'   * c_other_last: Bjornelv et al. 2020 (2013 NOK) inflated with the CPI.
#'
#' @param df_unit Output of read_unit_costs().
#' @param df_pathway Output of read_second_line_pathway(); its `nok_per_eur`
#'   must equal the unit-cost table's.
#' @return List with `nok` and `eur` (named numeric vectors over
#'   UNIT_COST_MODEL_FIELDS), `nok_per_eur`, `price_year` and `derivation`
#'   (data frame: field, nok_2026, eur, method).
unit_cost_inputs <- function(df_unit = read_unit_costs(), df_pathway = read_second_line_pathway()) {
  nok_per_eur <- unit_cost_value(df_unit, "nok_per_eur")
  sl_rate <- second_line_values(df_pathway)[["nok_per_eur"]]
  if (!isTRUE(all.equal(sl_rate, nok_per_eur, tolerance = 0))) {
    stop(sprintf("second_line_pathway.csv converts at %s NOK/EUR, unit_costs.csv at %s: one rate only (#219).",
                 format(sl_rate), format(nok_per_eur)), call. = FALSE)
  }
  share <- unit_cost_value(df_unit, "tariff_cost_share")
  ngs_nok_2024 <- unit_cost_value(df_unit, "ngs_henkel_usd") * unit_cost_value(df_unit, "ngs_henkel_nok_per_usd")
  visit <- unit_cost_value(df_unit, "isf_unit_price") * unit_cost_value(df_unit, "drg_weight_906A")
  year_of <- function(parameter) df_unit$price_year[df_unit$parameter == parameter]
  v_nok <- c(
    c_drug_nivo = nivolumab_cost_nok(df_unit),
    c_drug_FLOX = flox_drug_cost_nok(df_unit, df_pathway),
    c_test_CT = unit_cost_value(df_unit, "refund_CT4") / share,
    c_test_blood = inflate_nok(df_unit, unit_cost_value(df_unit, "blood_panel_nok"), year_of("blood_panel_nok")),
    c_test_CRP = unit_cost_value(df_unit, "refund_MB3") / share,
    c_test_NGS = inflate_nok(df_unit, ngs_nok_2024, year_of("ngs_henkel_usd")),
    c_other_visit = visit,
    c_other_baseline = visit,
    c_other_follow = visit,
    c_other_last = inflate_nok(df_unit, unit_cost_value(df_unit, "end_of_life_nok"), year_of("end_of_life_nok")))
  stopifnot(identical(names(v_nok), UNIT_COST_MODEL_FIELDS), all(is.finite(v_nok)), all(v_nok > 0))
  v_method <- c(
    c_drug_nivo = "DMP maximum price 240 mg excl. VAT x (1 - discount)",
    c_drug_FLOX = "DMP maximum prices, Nordic FLOX doses, whole vials (drugs only)",
    c_test_CT = "Helfo 2026 refund CT4 / tariff share",
    c_test_blood = "2023 blood panel x CPI 2023-2026",
    c_test_CRP = "Helfo 2026 refund MB3 / tariff share",
    c_test_NGS = "Henkel et al. 2025, 2024 NOK x CPI 2024-2026",
    c_other_visit = "ISF 2026 unit price x DRG 906A weight",
    c_other_baseline = "ISF 2026 unit price x DRG 906A weight",
    c_other_follow = "ISF 2026 unit price x DRG 906A weight",
    c_other_last = "Bjornelv et al. 2020, 2013 NOK x CPI 2013-2026")
  v_eur <- v_nok / nok_per_eur
  list(nok = v_nok, eur = v_eur, nok_per_eur = nok_per_eur, price_year = UNIT_COST_PRICE_YEAR,
       derivation = data.frame(field = names(v_nok), nok_2026 = unname(v_nok), eur = unname(v_eur),
                               method = unname(v_method[names(v_nok)]), stringsAsFactors = FALSE))
}
