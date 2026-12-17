# POLS GU4724 | Replication of Figures 4 and 6
# Jay C. Kao (2026), American Political Science Review 120(3), 795-814.
# Article https://doi.org/10.1017/S0003055426101476
# Original scripts and data https://doi.org/10.7910/DVN/M5M7SR
# Model calls follow Kao's 01_make.tables.R. Code/03_figures.R uses the saved estimates.
# Run from the project root with Rscript --vanilla Code/01_replication.R
# or open the RStudio project and source this file.

# Step 1: Locate the project and check the required packages.
find_project <- function() {
  from_source <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  from_shell <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(rev(from_source), sub("^--file=", "", from_shell))
  folders <- dirname(normalizePath(paths[file.exists(paths)], winslash = "/"))
  candidates <- unique(c(folders, dirname(folders), getwd(), dirname(getwd())))
  roots <- candidates[file.exists(file.path(candidates, "Data", "analysis.dta"))]
  if (!length(roots)) {
    stop("Open the .Rproj in the extracted folder containing Data/analysis.dta.")
  }
  roots[1L]
}
project_dir <- find_project()
data_dir <- file.path(project_dir, "Data")
results_dir <- file.path(project_dir, "Results")
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)
if (!dir.exists(results_dir)) stop("Could not create the Results folder.")

packages <- c("haven", "dplyr", "estimatr", "broom")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Run this once in the R console and try again: install.packages(c(",
       paste(shQuote(missing_packages), collapse = ", "), "))", call. = FALSE)
}
suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(estimatr)
  library(broom)
})

# Step 2: Read the archived file and separate regular readers.
# Kao, 01_make.tables.R, lines 16-29. Each model retains its own complete cases.

# Full sample
analysis <- read_dta(file.path(data_dir, "analysis.dta"))

# Factor labeling
analysis$conditions <- factor(analysis$conditions, labels = c("Control", "Placebo", "Treatment", "Existing"))
analysis$spectrum <- factor(analysis$spectrum, labels = c("Pan-Blue", "Nonpartisan", "Pan-Green"))

# Non-experimental sample
existing.df <- analysis %>%
  filter(conditions== "Existing")

# Experimental sample
experiment.df <- analysis %>%
  filter(conditions!= "Existing")

# Verify the sample split and the assignment code used in both figures.
stopifnot(
  !anyDuplicated(analysis$gid),
  nrow(analysis) == 2077L, nrow(existing.df) == 195L,
  nrow(experiment.df) == 1882L,
  all(as.integer(experiment.df$treatment) == (experiment.df$conditions == "Treatment")),
  sum(experiment.df$wave2 == 1) == 861L,
  sum(!is.na(experiment.df$vote_han_change)) == 738L
)
message("Sample checked: 1,882 randomized, 861 endline respondents, 738 vote outcomes.")

# Step 3: Fit the Figure 4 and Figure 6 models.
# Kao, 01_make.tables.R, lines 269-283 and 401-440.
# The ITT compares political news with the pooled placebo and control arms.
# Existing readers contribute descriptive changes only. The instrument is assignment.

## Table SI-3: Treatment effects on outcomes
vote.han.existing <- lm_robust(vote_han_change ~ 1, data = existing.df)
vote.han.itt <- lm_robust(vote_han_change ~ treatment, data = experiment.df)
vote.han.min <- iv_robust(vote_han_change ~ min_complier | treatment, data = experiment.df)
vote.han.full <- iv_robust(vote_han_change ~ full_complier | treatment, data = experiment.df)

favhan.existing <- lm_robust(relative_thermo_change ~ 1, data = existing.df)
favhan.itt <- lm_robust(relative_thermo_change ~ treatment, data = experiment.df)
favhan.min <- iv_robust(relative_thermo_change ~ min_complier | treatment, data = experiment.df)
favhan.full <- iv_robust(relative_thermo_change ~ full_complier | treatment, data = experiment.df)

china.existing <- lm_robust(prc_index_change ~ 1, data = existing.df)
china.itt <- lm_robust(prc_index_change ~ treatment, data = experiment.df)
china.min <- iv_robust(prc_index_change ~ min_complier | treatment, data = experiment.df)
china.full <- iv_robust(prc_index_change ~ full_complier | treatment, data = experiment.df)

## Table SI-7: Treatment effect by political predispositions
# PRC-friendly respondents
bluehan.itt <- lm_robust(vote_han_change ~ treatment,
                         data = subset(experiment.df, spectrum=="Pan-Blue"))
bluehan.att <- iv_robust(vote_han_change ~ full_complier | treatment,
                         data = subset(experiment.df, spectrum=="Pan-Blue"))
bluefavhan.itt <- lm_robust(relative_thermo_change ~ treatment,
                            data = subset(experiment.df, spectrum=="Pan-Blue"))
bluefavhan.att <- iv_robust(relative_thermo_change ~ full_complier | treatment,
                            data = subset(experiment.df, spectrum=="Pan-Blue"))
bluechina.itt <- lm_robust(prc_index_change ~ treatment,
                           data = subset(experiment.df, spectrum=="Pan-Blue"))
bluechina.att <- iv_robust(prc_index_change ~ full_complier | treatment,
                           data = subset(experiment.df, spectrum=="Pan-Blue"))
# Nonpartisan respondents
indephan.itt <- lm_robust(vote_han_change ~ treatment,
                          data = subset(experiment.df, spectrum=="Nonpartisan"))
indephan.att <- iv_robust(vote_han_change ~ full_complier | treatment,
                          data = subset(experiment.df, spectrum=="Nonpartisan"))
indepfavhan.itt <- lm_robust(relative_thermo_change ~ treatment,
                             data = subset(experiment.df, spectrum=="Nonpartisan"))
indepfavhan.att <- iv_robust(relative_thermo_change ~ full_complier | treatment,
                             data = subset(experiment.df, spectrum=="Nonpartisan"))
indepchina.itt <- lm_robust(prc_index_change ~ treatment,
                            data = subset(experiment.df, spectrum=="Nonpartisan"))
indepchina.att <- iv_robust(prc_index_change ~ full_complier | treatment,
                            data = subset(experiment.df, spectrum=="Nonpartisan"))
# PRC-skeptical respondents
greenhan.itt <- lm_robust(vote_han_change ~ treatment,
                          data = subset(experiment.df, spectrum=="Pan-Green"))
greenhan.att <- iv_robust(vote_han_change ~ full_complier | treatment,
                          data = subset(experiment.df, spectrum=="Pan-Green"))
greenfavhan.itt <- lm_robust(relative_thermo_change ~ treatment,
                             data = subset(experiment.df, spectrum=="Pan-Green"))
greenfavhan.att <- iv_robust(relative_thermo_change ~ full_complier | treatment,
                             data = subset(experiment.df, spectrum=="Pan-Green"))
greenchina.itt <- lm_robust(prc_index_change ~ treatment,
                            data = subset(experiment.df, spectrum=="Pan-Green"))
greenchina.att <- iv_robust(prc_index_change ~ full_complier | treatment,
                            data = subset(experiment.df, spectrum=="Pan-Green"))

# Step 4: Retain the relevant coefficient and sample size for each model.
model_row <- function(fit, term_name) {
  out <- broom::tidy(fit)
  out <- out[out$term == term_name, ]
  stopifnot(nrow(out) == 1L)
  mutate(out, N = stats::nobs(fit))
}

overall_rows <- function(existing, itt, minimum, full) {
  bind_rows(model_row(existing, "(Intercept)"),
            model_row(itt, "treatment"),
            model_row(minimum, "min_complier"),
            model_row(full, "full_complier"))
}
overall <- bind_rows(
  overall_rows(vote.han.existing, vote.han.itt, vote.han.min, vote.han.full),
  overall_rows(favhan.existing, favhan.itt, favhan.min, favhan.full),
  overall_rows(china.existing, china.itt, china.min, china.full)
)

group_rows <- function(label, itt, full) {
  bind_rows(model_row(itt, "treatment"), model_row(full, "full_complier")) %>%
    mutate(group = label)
}
by_group <- bind_rows(
  group_rows("Pan-Blue", bluehan.itt, bluehan.att),
  group_rows("Nonpartisan", indephan.itt, indephan.att),
  group_rows("Pan-Green", greenhan.itt, greenhan.att),
  group_rows("Pan-Blue", bluefavhan.itt, bluefavhan.att),
  group_rows("Nonpartisan", indepfavhan.itt, indepfavhan.att),
  group_rows("Pan-Green", greenfavhan.itt, greenfavhan.att),
  group_rows("Pan-Blue", bluechina.itt, bluechina.att),
  group_rows("Nonpartisan", indepchina.itt, indepchina.att),
  group_rows("Pan-Green", greenchina.itt, greenchina.att)
)

# Step 5: Check all estimates against the published tables.
estimates <- bind_rows(
  mutate(overall, figure = 4L,
         group = if_else(term == "(Intercept)", "Existing CT consumers", "Pooled")),
  mutate(by_group, figure = 6L)
) %>%
  mutate(estimator = case_when(
    term == "treatment"     ~ "ITT",
    term == "min_complier"  ~ "TOT (minimum)",
    term == "full_complier" ~ "TOT (full)",
    term == "(Intercept)"   ~ "Mean change"
  )) %>%
  select(figure, outcome, group, estimator, term, N, estimate, std.error,
         conf.low, conf.high, p.value, df)

stopifnot(
  nrow(overall) == 12L, nrow(by_group) == 18L,
  !anyNA(estimates), all(estimates$conf.low <= estimates$estimate),
  all(estimates$estimate <= estimates$conf.high)
)

# These rounded values are used only for verification, never for estimation or plots.
reference_file <- file.path(project_dir, "Reference", "Kao_tables.csv")
if (file.exists(reference_file)) {
  reference <- read.csv(reference_file, stringsAsFactors = FALSE)
  key <- c("figure", "outcome", "group", "term")
  stopifnot(nrow(reference) == 30L, !anyDuplicated(reference[key]),
            !anyDuplicated(estimates[key]))
  checked <- left_join(estimates, reference, by = key)
  stopifnot(!anyNA(checked$published_estimate),
            all(is.na(checked$published_se) == (checked$term == "(Intercept)")))
  match_est <- round(checked$estimate, 3) == checked$published_estimate
  match_se <- is.na(checked$published_se) | round(checked$std.error, 3) == checked$published_se
  if (!all(match_est & match_se)) {
    print(checked[!(match_est & match_se), ])
    stop("The rows above differ from the archived tables at three decimal places.")
  }
  message("Verified 30 estimates and 27 HC2 standard errors against Kao's tables.")
} else {
  message("Reference/Kao_tables.csv is absent. Skipping the optional table comparison.")
}

# Step 6: Save the full-precision values used in Figures 4 and 6 and Table A1.
write.csv(estimates, file.path(results_dir, "estimates.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(results_dir, "sessionInfo.txt"))
message("Saved estimates.csv and sessionInfo.txt in ", results_dir)
