# ===============================================================================
# TEST: patient and caregiver costs, extended healthcare perspective (issue #220)
# ===============================================================================
# Synthetic (no trial data or cache):
#   1. Table contract: read_patient_costs() accepts a valid table and names
#      every violation (missing or unknown row, wrong unit, value outside its
#      bounds, proportion above 1, missing source, bad date).
#   2. Model inputs: NOK rows inflated with the consumer price index and
#      converted once; hours and the share unchanged; standard errors from the
#      bounds for the sampled fields only; no range gives NA bounds; a sampled
#      row without a range stops.
#   3. patient_cost_per_event() against a hand calculation.
#   4. calculate_outcomes(): the patient costs against a hand calculation on a
#      small grid (scheduled contacts by kind, baseline visit, later
#      sequences, progressed-state follow-up, second-line contacts at
#      progression), part of the discounted total; QALYs and life-years
#      unchanged; linear in the curves (a mixture of two cohorts costs the
#      mixture).
#   5. Zero patient costs reproduce the former results exactly: the
#      Perspective scenario (drop_patient_costs()) gives the outcomes of a
#      list without any patient-cost field; a partial list stops.
#   6. Specification: the patient_costs rows come after every earlier row,
#      hours gamma and the share beta with the supplied standard errors, the
#      two unit values fixed in the PSA, an EVPPI group of their own that is
#      no cost group, sourced one-way bounds; a list without the fields keeps
#      the former specification.
# Live (skips without data/tidy/METIMMOX.rds or the patient-cost table):
#   7. Script 05's fields equal patient_cost_model_inputs() on the sourced
#      table; the Perspective scenario reproduces the model without the
#      fields exactly; QALYs and life-years are unchanged and every strategy
#      costs more under the extended perspective.
#
# Run: "C:\Program Files\R\R-4.3.2\bin\x64\Rscript.exe" tests/test_patient_costs.R
# ===============================================================================

source("R/model_configs.R")
source("R/calculate_outcomes.R")
source("R/second_line_costs.R")
source("R/unit_costs.R")
source("R/patient_costs.R")
source("R/parameter_distributions.R")

#' Stop unless two numbers agree within a relative tolerance.
expect_near <- function(x, y, tol = 1e-10) {
  if (!isTRUE(all(abs(x - y) <= tol * pmax(1, abs(y))))) {
    stop("Expected ", paste(signif(y, 10), collapse = ", "), ", got ", paste(signif(x, 10), collapse = ", "))
  }
  invisible(TRUE)
}

#' Stop unless the expression fails with a message matching the pattern.
expect_error_matching <- function(expr, pattern) {
  message <- tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
  if (is.na(message) || !grepl(pattern, message, fixed = TRUE)) {
    stop("Expected an error matching '", pattern, "', got: ", message)
  }
  invisible(TRUE)
}

# --- 1. Table contract ----------------------------------------------------------
#' One row of a synthetic patient-cost table.
row <- function(component, parameter, value, lower = value, upper = value, price_year = 2026) {
  data.frame(component = component, parameter = parameter, value = value, lower = lower,
             upper = upper, unit = unname(PATIENT_COST_UNITS[parameter]), price_year = price_year,
             source = "Synthetic", doi_or_url = "https://example.org", retrieved = "2026-12-11",
             note = "", stringsAsFactors = FALSE)
}
df_valid <- rbind(
  row("time", "value_of_time", 300, price_year = 2024),
  row("travel", "travel_cost_round_trip", 1500, 300, 1800, price_year = 2024),
  row("travel", "travel_hours_round_trip", 2, 1, 4),
  row("hospital", "hospital_hours_FLOX_administration", 3, 2, 5),
  row("hospital", "hospital_hours_nivolumab_administration", 1, 0.5, 2),
  row("hospital", "hospital_hours_visit", 2, 1, 3),
  row("hospital", "hospital_hours_second_line_contact", 1.5, 1, 2.5),
  row("caregiver", "share_contacts_with_caregiver", 0.5, 0.25, 0.75))
#' Write a table variant to a temporary CSV and return its path.
write_variant <- function(df) {
  path <- tempfile(fileext = ".csv")
  utils::write.csv(df, path, row.names = FALSE, na = "")
  path
}
df_patient <- read_patient_costs(write_variant(df_valid))
stopifnot(nrow(df_patient) == length(PATIENT_COST_TABLE_FIELDS), is.integer(df_patient$price_year))
expect_error_matching(read_patient_costs(tempfile(fileext = ".csv")), "File not found")
expect_error_matching(read_patient_costs(write_variant(df_valid[names(df_valid) != "lower"])),
                      "lacks columns: lower")
expect_error_matching(read_patient_costs(write_variant(df_valid[-3, ])),
                      "missing parameters: travel_hours_round_trip")
df_bad <- df_valid; df_bad$parameter[3] <- "travel_minutes"
expect_error_matching(read_patient_costs(write_variant(df_bad)), "unknown parameters: travel_minutes")
df_bad <- df_valid; df_bad$unit[1] <- "EUR per hour"
expect_error_matching(read_patient_costs(write_variant(df_bad)), "wrong unit: value_of_time")
df_bad <- df_valid; df_bad$lower[4] <- 4
expect_error_matching(read_patient_costs(write_variant(df_bad)),
                      "not lower <= value <= upper: hospital_hours_FLOX_administration")
df_bad <- df_valid; df_bad$upper[8] <- 1.2
expect_error_matching(read_patient_costs(write_variant(df_bad)),
                      "proportions above 1: share_contacts_with_caregiver")
df_bad <- df_valid; df_bad$source[2] <- ""
expect_error_matching(read_patient_costs(write_variant(df_bad)), "rows without a source: travel_cost_round_trip")
df_bad <- df_valid; df_bad$retrieved[5] <- "11.12.2026"
expect_error_matching(read_patient_costs(write_variant(df_bad)), "rows without an ISO retrieval date")
df_bad <- df_valid; df_bad$value[6] <- -1; df_bad$lower[6] <- -1
expect_error_matching(read_patient_costs(write_variant(df_bad)), "not finite and nonnegative: hospital_hours_visit")
cat("PASS: patient-cost table contract\n")

# --- 2. Model inputs -------------------------------------------------------------
df_unit <- data.frame(parameter = c("nok_per_eur", "cpi_2024", "cpi_2025", "cpi_2026_on_2025"),
                      value = c(10, 130, 135, 104), stringsAsFactors = FALSE)
inputs <- patient_cost_model_inputs(df_patient, df_unit)
inflation <- 135 * 1.04 / 130
stopifnot(identical(names(inputs$values), PATIENT_COST_MODEL_PARAMETERS),
          setequal(names(PATIENT_COST_TABLE_FIELDS), PATIENT_COST_MODEL_PARAMETERS),
          setequal(names(inputs$se), setdiff(PATIENT_COST_MODEL_PARAMETERS, PATIENT_COST_FIXED_FIELDS)),
          is.na(inputs$lower[["c_patient_hour"]]), is.na(inputs$upper[["c_patient_hour"]]))
expect_near(inputs$values[["c_patient_hour"]], 300 * inflation / 10)
expect_near(inputs$values[["c_patient_trip"]], 1500 * inflation / 10)
expect_near(c(inputs$lower[["c_patient_trip"]], inputs$upper[["c_patient_trip"]]),
            c(300, 1800) * inflation / 10)
expect_near(inputs$nok[["c_patient_trip"]], 1500 * inflation)
expect_near(unname(inputs$values[c("t_patient_trip", "t_patient_FLOX", "t_patient_nivo", "t_patient_visit",
                                   "t_patient_sl", "p_caregiver")]), c(2, 3, 1, 2, 1.5, 0.5))
expect_near(inputs$se[["t_patient_FLOX"]], (5 - 2) / (2 * qnorm(0.975)))
expect_near(inputs$se[["p_caregiver"]], 0.5 / (2 * qnorm(0.975)))
df_bad <- df_patient; df_bad$lower[df_bad$parameter == "hospital_hours_visit"] <- 2
df_bad$upper[df_bad$parameter == "hospital_hours_visit"] <- 2
expect_error_matching(patient_cost_model_inputs(df_bad, df_unit), "needs a range (lower < upper) in the table: t_patient_visit")
cat("PASS: patient-cost model inputs (inflation, conversion, bounds, standard errors)\n")

# --- 3. Cost per event -----------------------------------------------------------
v_patient <- c(c_patient_hour = 30, c_patient_trip = 150, t_patient_trip = 2, t_patient_FLOX = 3,
               t_patient_nivo = 1, t_patient_visit = 2, t_patient_sl = 1.5, p_caregiver = 0.5)
v_event <- patient_cost_per_event(as.list(v_patient))
hour <- 30 * 1.5            # patient plus half a caregiver
trip <- 150 + 2 * hour      # 240
expect_near(v_event, c(FLOX = 2 * trip + 3 * hour, nivolumab = trip + 1 * hour,
                       visit = trip + 2 * hour, second_line = trip + 1.5 * hour))
stopifnot(identical(unname(v_event), c(615, 285, 330, 307.5)))
p_bad <- as.list(v_patient); p_bad$p_caregiver <- 1.2
expect_error_matching(patient_cost_per_event(p_bad), "p_caregiver must be in [0, 1]")
p_bad <- as.list(v_patient); p_bad$t_patient_trip <- -1
expect_error_matching(patient_cost_per_event(p_bad), "must be a finite nonnegative scalar")
cat("PASS: patient and caregiver cost per event against a hand calculation\n")

# --- 4. calculate_outcomes() -----------------------------------------------------
# Six yearly grid points. Experimental regimen: FLOX at points 1 and 3,
# nivolumab at point 2, a visit at every one of points 1-4 (point 4 a CT only).
zero_params <- list(u_np = 0.7, u_p = 0.5, c_drug_nivo = 0, c_drug_FLOX = 0, c_test_CT = 0,
                    c_test_blood = 0, c_test_CRP = 0, c_test_NGS = 0, c_other_visit = 0,
                    c_other_baseline = 0, c_other_follow = 0, c_other_pp = 0, c_other_last = 0,
                    l_nivo = c(0, 1, 0, 0, 0, 0), l_FLOX_exp = c(1, 0, 1, 0, 0, 0),
                    l_FLOX_control = c(1, 1, 1, 0, 0, 0), l_CT = c(1, 0, 0, 1, 0, 0),
                    l_blood = c(1, 1, 1, 1, 0, 0), l_visit = c(1, 1, 1, 1, 0, 0))
p_pt <- c(zero_params, as.list(v_patient))
v_pfs <- c(1, 0.9, 0.9, 0.6, 0.35, 0.2)
v_os <- c(1, 1, 0.95, 0.8, 0.6, 0.5)
states <- partitioned_survival_states(v_os, v_pfs)
v_dw <- 1 / 1.04^(seq_along(v_pfs) - 1)
out_exp <- calculate_outcomes(p_pt, states$p_pf, states$p_p, states$p_d, "experimental", NULL,
                              v_dw, v_dw, 1)
v_weights <- c(0.5, 1, 1, 1, 1, 0.5)
v_progressed <- states$p_p * PROGRESSED_MONITORING_PER_YEAR * v_weights * 330
v_expected_exp <- c(615, 285, 615, 330, 0, 0) * v_pfs + c(330, 0, 0, 0, 0, 0) + v_progressed
expect_near(out_exp$patient_costs, v_expected_exp)
expect_near(out_exp$costs_total, sum(v_expected_exp * v_dw))
# Standard regimen: FLOX at points 1-3, no nivolumab.
out_ctrl <- calculate_outcomes(p_pt, states$p_pf, states$p_p, states$p_d, "standard", NULL,
                               v_dw, v_dw, 1)
expect_near(out_ctrl$patient_costs,
            c(615, 615, 615, 330, 0, 0) * v_pfs + c(330, 0, 0, 0, 0, 0) + v_progressed)
# Outcomes other than costs are untouched.
out_none <- calculate_outcomes(zero_params, states$p_pf, states$p_p, states$p_d, "experimental", NULL,
                               v_dw, v_dw, 1)
stopifnot(identical(out_exp$qalys_total, out_none$qalys_total),
          identical(out_exp$ly_disc_total, out_none$ly_disc_total),
          identical(out_exp$nivo_administrations_total, out_none$nivo_administrations_total),
          all(out_none$patient_costs == 0), out_none$costs_total == 0)

# Later sequences: half the experimental patients start a third sequence at
# week (grid point) 2 with one FLOX then one nivolumab administration.
p_later <- p_pt
p_later$later_sequences <- list(
  regimen = list(control = list(FLOX = c(0, 1), nivolumab = integer(0)),
                 experimental = list(FLOX = 0, nivolumab = 1)),
  start_weeks = data.frame(arm = "experimental", sequence = 3L, week = 2, n = 4))
p_later[c("p_seq3_control", "p_seq3_experimental", "p_seq4_given_seq3_control",
          "p_seq4_given_seq3_experimental")] <- list(0, 0.5, 0, 0)
out_later <- calculate_outcomes(p_later, states$p_pf, states$p_p, states$p_d, "experimental", NULL,
                                v_dw, v_dw, 1)
expect_near(out_later$patient_costs - out_exp$patient_costs, c(0, 0, 0.5 * 615, 0.5 * 285, 0, 0))

# Second-line contacts at incident progression: share treated x mean contacts
# per cycle x mean cycles, per progressing patient.
v_sl <- c(p_pfs_progression = 0.9, p_sl_treated = 0.8, p_sl_folfiri = 0.4, p_sl_ras_braf_wt = 0.35,
          p_sl_antiegfr_if_wt = 0.5, p_sl_bevacizumab_if_no_antiegfr = 0.3, n_sl_cycles_none = 9.8,
          n_sl_cycles_bevacizumab = 12, n_sl_cycles_panitumumab = 10.8, n_sl_contacts_FOLFIRI = 1,
          n_sl_contacts_FLIRI = 2, n_sl_blood_tests = 0, c_sl_drug_FOLFIRI = 0, c_sl_drug_FLIRI = 0,
          c_sl_drug_bevacizumab = 0, c_sl_drug_panitumumab = 0)
p_sl <- c(p_pt, as.list(v_sl))
p_egfr <- 0.35 * 0.5
p_bev <- (1 - p_egfr) * 0.3
contacts <- 0.8 * (0.4 * 1 + 0.6 * 2) * ((1 - p_egfr - p_bev) * 9.8 + p_bev * 12 + p_egfr * 10.8)
expect_near(second_line_cost_per_progression(p_sl, contacts_only = TRUE), contacts)
# With every other second-line price zero, the health-care cost per
# progression is the contacts times the visit price.
p_price <- p_sl; p_price$c_other_visit <- 200
expect_near(second_line_cost_per_progression(p_price), contacts * 200)
out_sl <- calculate_outcomes(p_sl, states$p_pf, states$p_p, states$p_d, "experimental", NULL,
                             v_dw, v_dw, 1)
expect_near(out_sl$patient_costs - out_exp$patient_costs,
            c(0, 0.1, 0, 0.3, 0.25, 0.15) * 0.9 * contacts * 307.5)
stopifnot(all(out_sl$second_line_costs == 0))

# Linear in the curves: a mixture of two cohorts costs the mixture.
states_b <- partitioned_survival_states(c(1, 0.9, 0.7, 0.5, 0.3, 0.2), c(1, 0.7, 0.5, 0.3, 0.2, 0.1))
out_b <- calculate_outcomes(p_sl, states_b$p_pf, states_b$p_p, states_b$p_d, "experimental", NULL,
                            v_dw, v_dw, 1)
mix <- function(a, b) 0.3 * a + 0.7 * b
out_mix <- calculate_outcomes(p_sl, mix(states$p_pf, states_b$p_pf), mix(states$p_p, states_b$p_p),
                              mix(states$p_d, states_b$p_d), "experimental", NULL, v_dw, v_dw, 1)
expect_near(out_mix$patient_costs, mix(out_sl$patient_costs, out_b$patient_costs))
expect_near(out_mix$costs_total, mix(out_sl$costs_total, out_b$costs_total))
cat("PASS: patient costs on scheduled contacts, later sequences, progressed follow-up and second-line contacts\n")

# --- 5. Zero patient costs reproduce the former model exactly --------------------
p_full <- p_sl
p_full$c_other_visit <- 213; p_full$c_drug_nivo <- 1500; p_full$c_drug_FLOX <- 300
p_full$c_test_CT <- 180; p_full$c_other_last <- 9000; p_full$c_test_CRP <- 2
p_off <- apply_structural_scenario("Perspective", 0, p_full, 5)$params
p_without <- p_full[setdiff(names(p_full), PATIENT_COST_MODEL_PARAMETERS)]
out_off <- calculate_outcomes(p_off, states$p_pf, states$p_p, states$p_d, "experimental", "crp",
                              v_dw, v_dw, 1)
out_without <- calculate_outcomes(p_without, states$p_pf, states$p_p, states$p_d, "experimental", "crp",
                                  v_dw, v_dw, 1)
out_on <- calculate_outcomes(p_full, states$p_pf, states$p_p, states$p_d, "experimental", "crp",
                             v_dw, v_dw, 1)
stopifnot(identical(out_off, out_without), all(out_off$patient_costs == 0),
          all(patient_cost_per_event(p_off) == 0),
          patient_costed(p_full), !patient_costed(p_without),
          identical(apply_structural_scenario("Perspective", 1, p_full, 5)$params, p_full),
          identical(drop_patient_costs(p_without), p_without),
          identical(structural_scenario_label("Perspective", 0),
                    "Healthcare perspective (no patient and caregiver costs)"))
expect_near(out_on$costs_total - out_off$costs_total, sum(out_on$patient_costs * v_dw))
p_partial <- p_without; p_partial$c_patient_hour <- 30
expect_error_matching(patient_costed(p_partial), "Patient-cost parameters incomplete")
cat("PASS: the healthcare-perspective scenario reproduces the model without patient costs exactly\n")

# --- 6. Parameter specification ---------------------------------------------------
spec <- parameter_distribution_spec()
pt_rows <- spec[spec$group == "patient_costs", ]
v_sampled <- pt_rows$parameter[pt_rows$psa]
stopifnot(setequal(pt_rows$parameter, PATIENT_COST_MODEL_PARAMETERS),
          identical(v_sampled, c("t_patient_trip", "t_patient_FLOX", "t_patient_nivo", "t_patient_visit",
                                 "t_patient_sl", "p_caregiver")),
          setequal(pt_rows$parameter[!pt_rows$psa], PATIENT_COST_FIXED_FIELDS),
          all(pt_rows$dsa), !any(pt_rows$derived),
          # After every earlier row: the earlier draws keep their RNG stream.
          identical(tail(spec$parameter, nrow(pt_rows)), pt_rows$parameter))
base_values <- list(c_drug_nivo = 1500, c_drug_FLOX = 300, c_test_CT = 180, c_test_blood = 18,
                    c_test_CRP = 2, c_test_NGS = 3000, c_other_visit = 250, c_other_baseline = 250,
                    c_other_follow = 250, c_other_last = 13000, u_np = 0.73, u_decrement = 0.14,
                    u_p = 0.59, p_crp = 23 / 68, p_tmb_braf = 30 / 68,
                    joint_counts = c("00" = 26, "01" = 19, "10" = 12, "11" = 11),
                    p_seq3_control = 5 / 32, p_seq3_experimental = 13 / 36,
                    p_seq4_given_seq3_control = 0, p_seq4_given_seq3_experimental = 4 / 13,
                    later_sequences = list(counts = data.frame(
                      arm = c("control", "experimental"), n_patients = c(32, 36),
                      n_seq3 = c(5, 13), n_seq4 = c(0, 4))))
for (cell in c("00", "01", "10", "11")) base_values[[paste0("p_joint_", cell)]] <-
  unname(base_values$joint_counts[cell] / 68)
config_without <- configure_parameter_distributions(base_values)
pt_values <- c(base_values, as.list(inputs$values))
pt_values$psa_se <- inputs$se
v_ranged <- !is.na(inputs$lower)
pt_values$dsa_bounds <- data.frame(pars = names(inputs$lower)[v_ranged],
                                   min = unname(inputs$lower[v_ranged]),
                                   max = unname(inputs$upper[v_ranged]), stringsAsFactors = FALSE)
config <- configure_parameter_distributions(pt_values)
stopifnot(!any(config_without$spec$group == "patient_costs"),
          is.null(config_without$groups$patient_costs),
          identical(head(names(config$distributions), length(config_without$distributions)),
                    names(config_without$distributions)),
          identical(tail(names(config$distributions), length(v_sampled)), v_sampled),
          identical(config$groups$patient_costs, v_sampled),
          is.null(config$groups$all_costs),
          identical(config$groups[names(config_without$groups)], config_without$groups),
          config$distributions$p_caregiver$dist == "beta",
          all(vapply(config$distributions[grep("^t_", v_sampled, value = TRUE)],
                     function(d) d$dist == "gamma", logical(1))),
          !any(PATIENT_COST_FIXED_FIELDS %in% names(config$distributions)))
# Gamma with the supplied standard error: mean and SD of the distribution.
d_flox <- config$distributions$t_patient_FLOX
expect_near(c(d_flox$shape / d_flox$rate, sqrt(d_flox$shape) / d_flox$rate),
            c(3, inputs$se[["t_patient_FLOX"]]))
ranges <- build_dsa_ranges(pt_values, config$spec, mult = 0.2)
ranges_without <- build_dsa_ranges(base_values, config_without$spec, mult = 0.2)
range_of <- function(par) unlist(ranges[ranges$pars == par, c("min", "max")], use.names = FALSE)
stopifnot(all(PATIENT_COST_MODEL_PARAMETERS %in% ranges$pars),
          !any(PATIENT_COST_MODEL_PARAMETERS %in% ranges_without$pars),
          identical(ranges[match(ranges_without$pars, ranges$pars), ], ranges_without) ||
            isTRUE(all.equal(ranges[match(ranges_without$pars, ranges$pars), ], ranges_without,
                             check.attributes = FALSE)))
expect_near(range_of("c_patient_hour"), inputs$values[["c_patient_hour"]] * c(0.8, 1.2))
expect_near(range_of("c_patient_trip"), c(inputs$lower[["c_patient_trip"]], inputs$upper[["c_patient_trip"]]))
expect_near(range_of("p_caregiver"), c(0.25, 0.75))
expect_near(range_of("t_patient_trip"), c(1, 4))
cat("PASS: patient-cost rows of the PSA, EVPPI and one-way specification\n")

# --- 7. Live -----------------------------------------------------------------------
if (!file.exists("data/tidy/METIMMOX.rds") || !file.exists(PATIENT_COSTS_PATH)) {
  cat("SKIP: live checks need data/tidy/METIMMOX.rds and", PATIENT_COSTS_PATH, "\n")
} else {
  suppressPackageStartupMessages({
    library(dplyr); library(flexsurv); library(survival)
  })
  options(metimmox.sampling_allow_regenerate = FALSE)
  invisible(capture.output(suppressMessages(suppressWarnings({
    for (script in c("02_setup_and_global_variables", "03_biomarker_strategies",
                     "04_parametric_survival_analysis", "05_basecase_input_parameters")) {
      source(file.path("analysis", paste0(script, ".R")))
    }
  }))))
  source("R/model_fun.R"); source("R/calculate_outcomes.R"); source("R/prediction_functions.R")
  live <- patient_cost_model_inputs(read_patient_costs(), read_unit_costs())
  stopifnot(identical(PERSPECTIVE, "extended"), patient_costed(l_params_base))
  expect_near(unlist(l_params_base[PATIENT_COST_MODEL_PARAMETERS]), live$values[PATIENT_COST_MODEL_PARAMETERS])
  expect_near(l_params_base$psa_se[names(live$se)], live$se)
  df_base <- model_fun(l_params_base)
  df_off <- model_fun(apply_structural_scenario("Perspective", 0, l_params_base, time_horizon)$params)
  p_without <- l_params_base[setdiff(names(l_params_base), PATIENT_COST_MODEL_PARAMETERS)]
  df_without <- model_fun(p_without)
  stopifnot(identical(df_off, df_without),
            identical(df_base[c("Effect", "LY_disc", "LY_undisc")], df_off[c("Effect", "LY_disc", "LY_undisc")]),
            all(df_base$Cost > df_off$Cost))
  v_event_live <- patient_cost_per_event(l_params_base)
  cat(sprintf("PASS (live): EUR %.0f per FLOX administration, %.0f per nivolumab administration, %.0f per visit; patient and caregiver costs per strategy EUR %s\n",
              v_event_live[["FLOX"]], v_event_live[["nivolumab"]], v_event_live[["visit"]],
              paste(sprintf("%.0f", df_base$Cost - df_off$Cost), collapse = ", ")))
}

cat("PASS: test_patient_costs.R\n")
