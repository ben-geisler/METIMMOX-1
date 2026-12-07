# Baseline disease characteristics for the descriptive tables of the clinical
# report (Table 1 of the clinical effectiveness paper). The columns come from
# the tidy export written by 01_data_prep.R and are joined by ID, so the
# analysis datasets of 03_biomarker_strategies.R (and with them the economic
# caches) are unchanged. Descriptive only: no model reads these columns.

#' Less frequent metastatic organs grouped as "other": display name = pattern
#' in the export's free-text `Metastatic organ` column (case-insensitive).
METASTATIC_OTHER_TERMS <- c(
  "bone" = "bone", "soft tissue" = "soft tissue", "adrenal gland" = "adrenal",
  "spleen" = "spleen", "brain" = "brain", "ovary" = "ovar", "pleura" = "pleura",
  "skin" = "skin"
)

#' Metastatic organ groups and the patterns that identify them in the export's
#' free-text `Metastatic organ` column (case-insensitive).
METASTATIC_SITE_PATTERNS <- c(
  liver      = "liver",
  lung       = "lung",
  lymph_node = "\\bln\\b|lymph",
  peritoneum = "periton",
  other      = paste(METASTATIC_OTHER_TERMS, collapse = "|")
)

#' Names of the "other" metastatic organs that occur in a cohort
#'
#' @param cohort Data frame with an `ID` column.
#' @param raw Optional tidy export (default: `data/tidy/METIMMOX.rds`).
#' @return Character vector of the names of `METASTATIC_OTHER_TERMS` found in
#'   the `Metastatic organ` entries of the cohort's patients (aggregate only).
metastatic_other_terms_present <- function(cohort, raw = NULL) {
  if (is.null(raw)) raw <- readRDS(here::here("data", "tidy", "METIMMOX.rds"))
  v_organ <- tolower(as.character(
    raw$`Metastatic organ`[match(as.character(cohort$ID), as.character(raw$ID))]))
  names(METASTATIC_OTHER_TERMS)[vapply(METASTATIC_OTHER_TERMS,
                                       function(p) any(grepl(p, v_organ)),
                                       logical(1))]
}

#' Read the baseline disease characteristics of a cohort
#'
#' Joins ECOG performance status at screening (`S1V0`, sequence 1 visit 0),
#' primary tumour side (`Right0/Left`; rectal primaries are coded left-sided),
#' RAS mutation status (`Mutation` KRAS or NRAS), the recorded number of
#' metastatic sites and indicators of the metastatic organs (from
#' `Metastatic organ`) to the patients of `cohort` by `ID`.
#'
#' @param cohort Data frame with an `ID` column.
#' @param raw Optional tidy export (default: `data/tidy/METIMMOX.rds`).
#' @return `cohort` with the columns `ecog` (0/1), `primary_left` (1 = left
#'   colon or rectum, 0 = right colon), `ras_mutant` (1 = KRAS or NRAS mutant,
#'   0 = RAS wild-type), `n_met_sites` (integer) and `met_<site>` (0/1, one per
#'   name of `METASTATIC_SITE_PATTERNS`) and `met_unnamed` (1 = the recorded
#'   number of sites exceeds the organ groups named); NA where the export has
#'   no value.
#'   Stops if a needed export column is missing, a cohort ID is not in the
#'   export, a coded value is outside its range, or a non-empty organ entry
#'   matches no site group.
add_baseline_characteristics <- function(cohort, raw = NULL) {
  if (!"ID" %in% names(cohort)) {
    stop("add_baseline_characteristics(): cohort needs an ID column.")
  }
  if (is.null(raw)) raw <- readRDS(here::here("data", "tidy", "METIMMOX.rds"))
  v_needed <- c("ID", "S1V0", "Right0/Left", "Mutation",
                "Number of metastatic sites", "Metastatic organ")
  v_missing <- setdiff(v_needed, names(raw))
  if (length(v_missing) > 0) {
    stop("add_baseline_characteristics(): tidy export lacks ",
         paste(v_missing, collapse = ", "), "; re-run 01_data_prep.R.")
  }
  v_idx <- match(as.character(cohort$ID), as.character(raw$ID))
  if (anyNA(v_idx)) {
    stop("add_baseline_characteristics(): ", sum(is.na(v_idx)),
         " cohort patients are not in the tidy export.")
  }
  df_raw <- raw[v_idx, , drop = FALSE]

  v_ecog <- as.numeric(df_raw$S1V0)
  v_side <- as.numeric(df_raw$`Right0/Left`)
  v_sites <- as.numeric(df_raw$`Number of metastatic sites`)
  v_mutation <- as.character(df_raw$Mutation)
  v_problems <- c(
    if (any(!is.na(v_ecog) & !v_ecog %in% c(0, 1))) "S1V0 (ECOG) outside 0/1",
    if (any(!is.na(v_side) & !v_side %in% c(0, 1))) "Right0/Left outside 0/1",
    if (any(!is.na(v_sites) & (v_sites < 1 | v_sites != round(v_sites))))
      "Number of metastatic sites not a positive integer",
    if (any(!is.na(v_mutation) & !v_mutation %in% c("BRAF", "KRAS", "NRAS", "wt")))
      "Mutation outside BRAF/KRAS/NRAS/wt"
  )

  v_organ <- tolower(as.character(df_raw$`Metastatic organ`))
  v_organ[!is.na(v_organ) & trimws(v_organ) == ""] <- NA
  m_sites <- vapply(METASTATIC_SITE_PATTERNS,
                    function(p) as.numeric(grepl(p, v_organ)),
                    numeric(length(v_organ)))
  m_sites <- matrix(m_sites, nrow = length(v_organ),
                    dimnames = list(NULL, names(METASTATIC_SITE_PATTERNS)))
  m_sites[is.na(v_organ), ] <- NA
  n_unmatched <- sum(!is.na(v_organ) & rowSums(m_sites) == 0)
  if (n_unmatched > 0) {
    v_problems <- c(v_problems, paste0(n_unmatched, " `Metastatic organ` entries ",
                                       "match no site group"))
  }
  if (length(v_problems) > 0) {
    stop("add_baseline_characteristics(): ", paste(v_problems, collapse = "; "))
  }

  cohort$ecog <- v_ecog
  cohort$primary_left <- v_side
  cohort$ras_mutant <- ifelse(is.na(v_mutation), NA_real_,
                              as.numeric(v_mutation %in% c("KRAS", "NRAS")))
  cohort$n_met_sites <- as.integer(v_sites)
  for (site in colnames(m_sites)) cohort[[paste0("met_", site)]] <- m_sites[, site]
  # Sites counted but not named: the recorded count is the trial's field (it
  # reproduces Table 1 of Ree et al. 2024 exactly), the organ text can be
  # incomplete. "Other" never holds two organs, so one group = one site.
  v_named <- rowSums(m_sites)
  if (any(!is.na(v_named) & !is.na(v_sites) & v_named > v_sites)) {
    stop("add_baseline_characteristics(): more organ groups named than the ",
         "recorded number of metastatic sites.")
  }
  cohort$met_unnamed <- as.numeric(v_sites > v_named)
  cohort
}
