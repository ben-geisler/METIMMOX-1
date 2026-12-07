# ===============================================================================
# TEST: unit costs in 2026 NOK with one conversion to euros (issue #219)
# ===============================================================================
# 1. A synthetic unit-cost table that meets the contract gives every model
#    unit cost equal to a hand calculation: nivolumab list price less the
#    discount; FLOX drug cost from whole vials (oxaliplatin from this table,
#    5-FU and folinate from the second-line table); Helfo refunds divided by
#    the tariff share; CPI inflation chained through the 2025 = 100 series for
#    2026; ISF unit price x DRG weight for every visit; one division by
#    nok_per_eur.
# 2. A second-line table with another nok_per_eur stops (one rate only).
# 3. Every contract violation stops with a message naming it.
# 4. The biosimilar price is one third of the base price, and
#    define_scenarios() uses it by default.
# 5. Live (when data/external/unit_costs.csv exists; not in the public
#    mirror): the table meets the contract, the 2026 EUR inputs are finite
#    and positive, and the paper 3 constants agree with it (NOK_PER_EUR_MODEL,
#    the 2026 CPI of NO_CPI_ANNUAL, the USD/EUR cross rate) and the WTP of
#    script 02 equals the NOK threshold at the model's rate.
#
# Run: "C:\Program Files\R\R-4.3.2\bin\x64\Rscript.exe" tests/test_unit_costs.R
# ===============================================================================

source(here::here("R", "second_line_costs.R"))
source(here::here("R", "unit_costs.R"))
source(here::here("R", "scenario_analysis.R"))

#' Stop unless `expr` raises an error whose message matches `pattern`.
expect_error_matching <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  if (!inherits(error, "error") || !grepl(pattern, conditionMessage(error), fixed = TRUE)) {
    stop("Expected an error matching '", pattern, "', got: ",
         if (inherits(error, "error")) conditionMessage(error) else "no error")
  }
  invisible(TRUE)
}

#' Stop unless two numbers agree within a relative tolerance.
expect_near <- function(x, y, tol = 1e-12) {
  if (!isTRUE(abs(x - y) <= tol * max(1, abs(y)))) stop("Expected ", y, ", got ", x)
  invisible(TRUE)
}

# --- Synthetic tables ----------------------------------------------------------
#' One row of the synthetic unit-cost table.
unit_row <- function(component, parameter, value, unit = "NOK", price_year = 2026) {
  data.frame(component = component, parameter = parameter, value = value, unit = unit,
             price_year = price_year, source = "synthetic", doi_or_url = "synthetic",
             retrieved = "2026-12-06", note = "", stringsAsFactors = FALSE)
}

df_unit_valid <- rbind(
  unit_row("currency", "nok_per_eur", 10, "NOK per EUR"),
  unit_row("currency", "nok_per_usd_2026", 9, "NOK per USD"),
  unit_row("cpi", "cpi_2013", 80, "index (2015=100)", 2013),
  unit_row("cpi", "cpi_2018", 100, "index (2015=100)", 2018),
  unit_row("cpi", "cpi_2023", 120, "index (2015=100)", 2023),
  unit_row("cpi", "cpi_2024", 125, "index (2015=100)", 2024),
  unit_row("cpi", "cpi_2025", 130, "index (2015=100)", 2025),
  unit_row("cpi", "cpi_2026_on_2025", 110, "index (2025=100)", 2026),
  unit_row("isf", "isf_unit_price", 50000, "NOK per ISF point"),
  unit_row("isf", "drg_weight_906A", 0.05, "ISF points"),
  unit_row("helfo", "refund_CT4", 800, "NOK per examination"),
  unit_row("helfo", "refund_MB3", 8, "NOK per analysis"),
  unit_row("helfo", "tariff_cost_share", 0.4, "proportion"),
  unit_row("drug", "price_nivolumab_240mg", 30000, "NOK per vial"),
  unit_row("drug", "nivolumab_discount", 0.4, "proportion"),
  unit_row("drug", "price_oxaliplatin_50mg", 400, "NOK per vial"),
  unit_row("drug", "price_oxaliplatin_100mg", 750, "NOK per vial"),
  unit_row("drug", "price_oxaliplatin_200mg", 1600, "NOK per vial"),
  unit_row("dose", "dose_FLOX_oxaliplatin", 85, "mg/m2"),
  unit_row("dose", "dose_FLOX_fluorouracil", 500, "mg/m2"),
  unit_row("dose", "dose_FLOX_folinate", 60, "mg/m2"),
  unit_row("source_cost", "ngs_henkel_usd", 3000, "USD per sample", 2024),
  unit_row("source_cost", "ngs_henkel_nok_per_usd", 10, "NOK per USD", 2024),
  unit_row("source_cost", "blood_panel_nok", 200, "NOK per panel", 2023),
  unit_row("source_cost", "end_of_life_nok", 100000, "NOK per patient", 2013),
  unit_row("threshold", "wtp_nok_per_qaly", 605000, "NOK per QALY"))

#' One row of the synthetic second-line table (only what the FLOX costing reads).
sl_row <- function(component, parameter, value, unit, drug = NA, vial_mg = NA) {
  data.frame(component = component, parameter = parameter, regimen = NA, drug = drug,
             value = value, lower = value, upper = value, unit = unit, vial_mg = vial_mg,
             administrations_per_cycle = NA, cost_parameter = NA, source = "synthetic",
             doi_or_url = "synthetic", retrieved = "2026-12-06", note = "", stringsAsFactors = FALSE)
}
df_pathway <- rbind(
  sl_row("patient", "bsa", 2, "m2"),
  sl_row("dose_intensity", "relative_dose_intensity", 1, "proportion"),
  sl_row("wastage", "vial_sharing", 0, "proportion"),
  sl_row("currency", "nok_per_eur", 10, "NOK per EUR"),
  sl_row("price", "price_fluorouracil_1000mg", 250, "NOK per vial", "fluorouracil", 1000),
  sl_row("price", "price_fluorouracil_2500mg", 600, "NOK per vial", "fluorouracil", 2500),
  sl_row("price", "price_calcium_folinate_100mg", 300, "NOK per vial", "calcium_folinate", 100))

#' Write a variant of the synthetic unit-cost table and return its path.
write_unit_variant <- function(df) {
  path <- tempfile(fileext = ".csv")
  utils::write.csv(df, path, row.names = FALSE)
  path
}

# --- 1. Hand calculation ---------------------------------------------------------
df_unit <- read_unit_costs(write_unit_variant(df_unit_valid))
cpi_2026 <- 130 * 110 / 100
expect_near(cpi_level(df_unit, 2026), cpi_2026)
expect_near(inflate_nok(df_unit, 100, 2023), 100 * cpi_2026 / 120)
u <- unit_cost_inputs(df_unit, df_pathway)
# FLOX at BSA 2: oxaliplatin 170 mg from two 100 mg vials (1,500), cheaper
# than one 200 mg vial (1,600) or 100 + 50 + 50 (1,550); 5-FU 1,000 mg = one
# 1,000 mg vial (250) on each of two days; folinate 120 mg = two 100 mg
# ampoules (600) on each of two days.
flox <- 1500 + 2 * 250 + 2 * 600
v_expected_nok <- c(
  c_drug_nivo = 30000 * 0.6, c_drug_FLOX = flox, c_test_CT = 800 / 0.4,
  c_test_blood = 200 * cpi_2026 / 120, c_test_CRP = 8 / 0.4,
  c_test_NGS = 3000 * 10 * cpi_2026 / 125, c_other_visit = 50000 * 0.05,
  c_other_baseline = 50000 * 0.05, c_other_follow = 50000 * 0.05,
  c_other_last = 100000 * cpi_2026 / 80)
stopifnot(identical(names(u$nok), UNIT_COST_MODEL_FIELDS), identical(names(u$eur), UNIT_COST_MODEL_FIELDS),
          u$nok_per_eur == 10, u$price_year == 2026L, nrow(u$derivation) == length(UNIT_COST_MODEL_FIELDS))
for (field in UNIT_COST_MODEL_FIELDS) {
  expect_near(u$nok[[field]], v_expected_nok[[field]])
  expect_near(u$eur[[field]], v_expected_nok[[field]] / 10)
}
cat("PASS: every unit cost equals the hand calculation in 2026 NOK and EUR\n")

# --- 2. One rate only ------------------------------------------------------------
df_pathway_other <- df_pathway
df_pathway_other$value[df_pathway_other$parameter == "nok_per_eur"] <- 10.9
expect_error_matching(unit_cost_inputs(df_unit, df_pathway_other), "one rate only")
cat("PASS: a second-line table with another NOK/EUR rate stops\n")

# --- 3. Contract -----------------------------------------------------------------
expect_error_matching(read_unit_costs(tempfile(fileext = ".csv")), "File not found")
expect_error_matching(read_unit_costs(write_unit_variant(df_unit_valid[, names(df_unit_valid) != "source"])),
                      "lacks columns: source")
df_bad <- rbind(df_unit_valid, df_unit_valid[1, ])
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)), "duplicated parameters: nok_per_eur")
df_bad <- df_unit_valid
df_bad$component[1] <- "money"
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)), "unknown components: money")
df_bad <- df_unit_valid
df_bad$value[df_bad$parameter == "refund_CT4"] <- 0
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)), "values not finite and positive: refund_CT4")
df_bad <- df_unit_valid
df_bad$price_year[df_bad$parameter == "cpi_2013"] <- 2013.5
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)), "price years not whole years: cpi_2013")
df_bad <- df_unit_valid
df_bad$doi_or_url[df_bad$parameter == "isf_unit_price"] <- ""
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)), "rows without a DOI or URL: isf_unit_price")
df_bad <- df_unit_valid
df_bad$retrieved[df_bad$parameter == "isf_unit_price"] <- "6 December 2026"
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)),
                      "rows without an ISO retrieval date (YYYY-MM-DD): isf_unit_price")
df_bad <- df_unit_valid
df_bad$value[df_bad$parameter == "tariff_cost_share"] <- 1.5
expect_error_matching(read_unit_costs(write_unit_variant(df_bad)), "proportions outside (0, 1]: tariff_cost_share")
expect_error_matching(read_unit_costs(write_unit_variant(df_unit_valid[df_unit_valid$parameter != "refund_MB3", ])),
                      "missing helfo parameters: refund_MB3")
expect_error_matching(cpi_level(df_unit, 2019), "No consumer price index for 2019")
cat("PASS: every contract violation stops with a message naming it\n")

# --- 4. Biosimilar price -----------------------------------------------------------
expect_near(nivolumab_biosimilar_price(1800), 600)
expect_error_matching(nivolumab_biosimilar_price(0), "base_price must be one positive number")
df_scen <- define_scenarios(base_wtp = 51000, base_c_drug_nivo = 1800)
stopifnot(identical(sort(unique(df_scen$c_drug_nivo)), c(600, 1800)))
expect_error_matching(define_scenarios(base_wtp = 51000), "needs base_c_drug_nivo")
cat("PASS: the biosimilar price is one third of the base price\n")

# --- 5. Live table -------------------------------------------------------------------
live_path <- here::here(UNIT_COSTS_PATH)
if (!file.exists(live_path) || !file.exists(here::here(SECOND_LINE_PATHWAY_PATH))) {
  cat("SKIP: live unit-cost or second-line table absent (data/external is not in the public mirror)\n")
} else {
  df_live <- read_unit_costs(live_path)
  live <- unit_cost_inputs(df_live, read_second_line_pathway())
  stopifnot(all(is.finite(live$eur)), all(live$eur > 0))
  source(here::here("R", "voi_research_value.R"))
  expect_near(NOK_PER_EUR_MODEL, unit_cost_value(df_live, "nok_per_eur"))
  expect_near(NO_CPI_ANNUAL[["2026"]], cpi_level(df_live, 2026))
  expect_near(NO_CPI_ANNUAL[["2018"]], cpi_level(df_live, 2018))
  expect_near(NO_CPI_ANNUAL[["2023"]], cpi_level(df_live, 2023))
  expect_near(USD_PER_EUR_2026, unit_cost_value(df_live, "nok_per_eur") / unit_cost_value(df_live, "nok_per_usd_2026"))
  cat("PASS: live table:", paste(sprintf("%s EUR %.2f", names(live$eur), live$eur), collapse = "; "), "\n")
  cat("PASS: paper 3 constants agree with the live table\n")
  # The base-case WTP of script 02 is the NOK threshold at the model's rate (#219).
  v_wtp <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("WTP")),
                  as.list(parse(here::here("analysis", "02_setup_and_global_variables.R"), keep.source = FALSE)))
  stopifnot(length(v_wtp) == 1L)
  expect_near(eval(v_wtp[[1]][[3]]),
              unit_cost_value(df_live, "wtp_nok_per_qaly") / unit_cost_value(df_live, "nok_per_eur"))
  cat("PASS: WTP of script 02 = NOK threshold / NOK per EUR\n")
}

cat("PASS: test_unit_costs.R\n")
