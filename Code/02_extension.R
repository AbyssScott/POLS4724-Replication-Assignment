# POLS GU4724 | Extension of Kao (2026)
# Part 1. Follow-up and vote outcome availability by baseline vote intention
# Open Kao_2026_Replication.Rproj, then run
# source("Code/02_extension.R", encoding = "UTF-8")
# This script runs independently of 01_replication.R. Figures are made in 03_figures.R.

# Step 1: Locate the same archived data used in the replication.
find_extension_root <- function() {
  src <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  cli <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(rev(src), sub("^--file=", "", cli))
  dirs <- dirname(normalizePath(paths[file.exists(paths)], winslash = "/"))
  candidates <- unique(c(dirs, dirname(dirs), getwd(), dirname(getwd())))
  roots <- candidates[file.exists(file.path(candidates, "Data", "analysis.dta"))]
  if (!length(roots)) stop("Open the project containing Data/analysis.dta.")
  roots[1L]
}
extension_root <- find_extension_root()
results_dir <- file.path(extension_root, "Results")
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE)

library(haven)
library(estimatr)

# Step 2: Keep all randomized participants, including those lost to follow-up.
# Arms 1 and 2 form the pooled control. Arm 3 received the political news offer.
extension.df <- read_dta(file.path(extension_root, "Data", "analysis.dta"))
extension.df <- subset(zap_labels(extension.df), conditions %in% 1:3)
extension.df$undecided <- extension.df$vote_undecided_w1
extension.df$vote_observed <- as.integer(!is.na(extension.df$vote_han_change))

# The 123 nonvoters completed the survey but did not report a candidate choice.
with(extension.df, stopifnot(
  length(gid) == 1882L, !anyNA(gid), !anyDuplicated(gid),
  all(treatment == (conditions == 3)), sum(treatment) == 941L,
  all(undecided == (pres_vote_w1 == 4)), sum(undecided) == 745L,
  all(wave2 %in% 0:1), sum(wave2) == 861L, sum(vote_observed) == 738L,
  all(vote_observed == (wave2 == 1 & turnout_w2 == 1)),
  sum(wave2 == 1 & turnout_w2 == 0) == 123L
))

# Step 3: Fit two linear probability models. Both outcomes use 1 for observed.
# The interaction is (treatment - control) for undecided participants
# minus (treatment - control) for decided participants.
followup.fit <- lm_robust(wave2 ~ treatment * undecided,
                          data = extension.df, se_type = "HC2")
vote.obs.fit <- lm_robust(vote_observed ~ treatment * undecided,
                          data = extension.df, se_type = "HC2")

# Step 4: Show denominators and percentage-point differences.
# Each simple difference uses its own two-group regression. The last row
# uses the full interaction model above. All p-values are two-sided.
attrition_table <- function(outcome, fit) {
  report_row <- function(group, model, term, yt = NULL, yc = NULL) {
    j <- match(term, names(coef(model)))
    stopifnot(!is.na(j))
    row <- data.frame(outcome = outcome, group = group,
                      treatment_n = NA, treatment_observed = NA,
                      control_n = NA, control_observed = NA,
                      treatment_pct = NA, control_pct = NA,
                      diff_pp = 100 * coef(model)[j], se_pp = 100 * model$std.error[j],
                      lower95_pp = 100 * model$conf.low[j],
                      upper95_pp = 100 * model$conf.high[j],
                      p_value = model$p.value[j], row.names = NULL)
    if (!is.null(yt)) {
      row$treatment_n <- length(yt)
      row$treatment_observed <- sum(yt)
      row$control_n <- length(yc)
      row$control_observed <- sum(yc)
      row$treatment_pct <- 100 * mean(yt)
      row$control_pct <- 100 * mean(yc)
    }
    row
  }

  simple_diff <- function(group, d) {
    y <- d[[outcome]]
    z <- d$treatment
    model <- lm_robust(y ~ z, se_type = "HC2")
    report_row(group, model, "z", y[z == 1], y[z == 0])
  }

  tab <- rbind(
    simple_diff("All", extension.df),
    simple_diff("Decided", subset(extension.df, undecided == 0)),
    simple_diff("Undecided", subset(extension.df, undecided == 1)),
    report_row("Undecided minus decided", fit, "treatment:undecided")
  )
  stopifnot(fit$nobs == nrow(extension.df),
            abs(tab$diff_pp[4] - (tab$diff_pp[3] - tab$diff_pp[2])) < 1e-8)
  tab
}

attrition.results <- rbind(attrition_table("wave2", followup.fit),
                           attrition_table("vote_observed", vote.obs.fit))

# Step 5: Save full precision and print a shorter table in RStudio.
attrition_file <- file.path(results_dir, "attrition_checks.csv")
write.csv(attrition.results, attrition_file, row.names = FALSE, na = "")
cat("\n1,882 randomized. 861 completed follow-up. 738 have vote outcomes.\n")
cat("Control pools placebo and pure control. Differences are in percentage points.\n")
for (outcome_name in c("wave2", "vote_observed")) {
  tab <- subset(attrition.results, outcome == outcome_name)
  cat(if (outcome_name == "wave2") "\nFollow-up completed\n" else "\nVote outcome observed\n")
  cat("Group          Treat   Control    Diff     SE       95% CI           p\n")
  for (i in 1:3) {
    cat(sprintf("%-12s %6.2f%%  %6.2f%%  %6.2f  %5.2f  [%6.2f, %6.2f]   %.3f\n",
                tab$group[i], tab$treatment_pct[i], tab$control_pct[i],
                tab$diff_pp[i], tab$se_pp[i], tab$lower95_pp[i], tab$upper95_pp[i],
                tab$p_value[i]))
  }
  cat(sprintf("%-28s %6.2f  %5.2f  [%6.2f, %6.2f]   %.3f\n",
              tab$group[4], tab$diff_pp[4], tab$se_pp[4],
              tab$lower95_pp[4], tab$upper95_pp[4], tab$p_value[4]))
}
cat("\nSaved", attrition_file, "\n")

# Part 2. Heterogeneous effects on the change in support for Han

# Step 6: Replicate the unadjusted interaction from Section 4.2.
# Keep Kao's sample and coding. The treatment coefficient is the ITT for
# decided voters. The interaction is the ITT gap (undecided minus decided).
vote.ext <- subset(extension.df, vote_observed == 1)
vote.het.fit <- lm_robust(vote_han_change ~ treatment * undecided,
                          data = vote.ext, se_type = "HC2")

# Step 7: Use the same block weights for both groups in Section 4.3.
# The reference distribution comes from all 1,882 randomized participants.
block_names <- c("Pan-Blue", "Nonpartisan", "Pan-Green")
block_n <- table(factor(extension.df$spectrum, levels = 1:3, labels = block_names))
block_weights <- as.numeric(block_n) / nrow(extension.df)
vote.ext$block <- factor(vote.ext$spectrum, levels = 1:3, labels = block_names)
stopifnot(sum(block_n) == nrow(extension.df), !anyNA(vote.ext$block))

# Step 8: Compare treatment with pooled control separately in each cell.
# For a difference in means, HC2 variance is s1^2/n1 + s0^2/n0.
cell_itt <- function(d) {
  yt <- d$vote_han_change[d$treatment == 1]
  yc <- d$vote_han_change[d$treatment == 0]
  stopifnot(length(yt) >= 2, length(yc) >= 2)
  c(itt = mean(yt) - mean(yc), variance = var(yt)/length(yt) + var(yc)/length(yc))
}

by_intention <- function(d) {
  decided <- cell_itt(subset(d, undecided == 0))
  undecided <- cell_itt(subset(d, undecided == 1))
  gap <- c(itt = undecided[["itt"]] - decided[["itt"]],
           variance = undecided[["variance"]] + decided[["variance"]])
  rbind(Decided = decided, Undecided = undecided, Gap = gap)
}
unadjusted <- by_intention(vote.ext)
block_estimates <- lapply(split(vote.ext, vote.ext$block), by_intention)
stopifnot(identical(names(block_estimates), names(block_n)))

# Fixed weights enter the estimate once and the variance squared.
# The groups use disjoint samples. Do not average SEs or p-values.
block_itts <- sapply(block_estimates, function(m) m[, "itt"])
block_vars <- sapply(block_estimates, function(m) m[, "variance"])
standardized <- cbind(itt = drop(block_itts %*% block_weights),
                      variance = drop(block_vars %*% (block_weights^2)))
vote.by.block <- data.frame(block = block_names, randomized_n = as.integer(block_n),
                            weight_pct = 100 * block_weights,
                            n_decided = as.integer(table(subset(vote.ext, undecided == 0)$block)),
                            n_undecided = as.integer(table(subset(vote.ext, undecided == 1)$block)),
                            t(100 * block_itts), row.names = NULL)

# Step 9: Check the arithmetic against the interaction regression.
j <- match("treatment:undecided", names(coef(vote.het.fit)))
stopifnot(vote.het.fit$nobs == 738L, !is.na(j),
          abs(unadjusted["Gap", "itt"] - coef(vote.het.fit)[j]) < 1e-9,
          abs(sqrt(unadjusted["Gap", "variance"]) - vote.het.fit$std.error[j]) < 1e-9,
          abs(standardized[3, 1] - (standardized[2, 1] - standardized[1, 1])) < 1e-9)

# Use residual df for the corresponding saturated model, with four means
# without adjustment or four means per block for the standardized results.
itt_summary <- function(method, estimates, df, sample_df) {
  est <- estimates[, "itt"]
  se <- sqrt(estimates[, "variance"])
  margin <- qt(0.975, df) * se
  counts <- c(Decided = sum(sample_df$undecided == 0),
              Undecided = sum(sample_df$undecided == 1), Gap = nrow(sample_df))
  data.frame(method = method, contrast = rownames(estimates),
             estimate_pp = 100 * est, se_pp = 100 * se,
             lower95_pp = 100 * (est - margin), upper95_pp = 100 * (est + margin),
             df = df, p_value = 2 * pt(-abs(est / se), df),
             N = unname(counts[rownames(estimates)]), row.names = NULL)
}
vote.results <- rbind(
  itt_summary("Unadjusted", unadjusted, nrow(vote.ext) - 4, vote.ext),
  itt_summary("Standardized", standardized, nrow(vote.ext) - 4 * length(block_n), vote.ext)
)

# Part 3. Ceiling effect check (Section 4.4)

# Step 10: Repeat Section 4.2 after excluding baseline Han supporters.
# A baseline Han supporter can stay with Han or switch away, but cannot
# increase support on this binary measure. Apply only the baseline filter.
vote.restricted <- subset(vote.ext, vote_han_w1 == 0)
stopifnot(
  all(vote.ext$vote_han_w1 == (vote.ext$pres_vote_w1 == 1)),
  nrow(vote.restricted) == 599L,
  all(vote.restricted$pres_vote_w1 %in% c(2, 3, 4)),
  all(vote.restricted$vote_han_change == vote.restricted$vote_han_w2),
  sum(vote.restricted$undecided == 0) == 350L,
  sum(vote.restricted$undecided == 1) == sum(vote.ext$undecided == 1)
)
vote.ceiling.fit <- lm_robust(vote_han_change ~ treatment * undecided,
                              data = vote.restricted, se_type = "HC2")

# Step 11: Verify the gap using differences in observed vote shares.
# Here "Decided" includes only intended Tsai or Soong voters.
restricted <- by_intention(vote.restricted)
ceiling.results <- itt_summary("No Han at W1", restricted, nrow(vote.restricted) - 4, vote.restricted)
k <- match("treatment:undecided", names(coef(vote.ceiling.fit)))
stopifnot(!is.na(k), vote.ceiling.fit$nobs == nrow(vote.restricted),
          abs(restricted["Gap", "itt"] - coef(vote.ceiling.fit)[k]) < 1e-9,
          abs(sqrt(restricted["Gap", "variance"]) - vote.ceiling.fit$std.error[k]) < 1e-9,
          abs(restricted["Undecided", "itt"] - unadjusted["Undecided", "itt"]) < 1e-9)
vote.results <- rbind(vote.results, ceiling.results)

# Step 12: Save the contrasts and display the weights and within-block ITTs.
vote_file <- file.path(results_dir, "vote_heterogeneity.csv")
stopifnot(nrow(vote.results) == 9L, !anyNA(vote.results),
          !anyDuplicated(vote.results[c("method", "contrast")]))
write.csv(vote.results, vote_file, row.names = FALSE)
cat("\nOriginal blocks and vote analysis counts. ITTs in percentage points.\n")
cat("Block         N   Weight   N(dec)  N(und)  ITT(dec)  ITT(und)   Gap\n")
for (i in seq_len(nrow(vote.by.block))) {
  with(vote.by.block[i, ], cat(sprintf(
    "%-12s %3d  %6.2f%%  %5d   %5d    %6.2f    %6.2f  %6.2f\n",
    block, randomized_n, weight_pct, n_decided, n_undecided, Decided, Undecided, Gap)))
}
cat("\nGap = undecided ITT minus decided ITT. All estimates in percentage points.\n")
cat("No Han at W1 excludes baseline Han supporters (N = 599).\n")
cat("Decided in this row means intended Tsai or Soong voters (n = 350).\n")
cat("Method        Contrast     Est.     SE       95% CI           p\n")
for (i in seq_len(nrow(vote.results))) {
  with(vote.results[i, ], cat(sprintf(
    "%-13s %-10s %6.2f  %5.2f  [%6.2f, %6.2f]  %7s\n",
    method, contrast, estimate_pp, se_pp, lower95_pp, upper95_pp,
    if (p_value < 0.0001) "<0.0001" else sprintf("%.4f", p_value))))
}
cat("\nSaved", vote_file, "\n")

# Step 13: Export the block composition and the contributions to Table A5.
decomp <- vote.by.block
decomp$share_dec <- 100 * decomp$n_decided / sum(decomp$n_decided)
decomp$share_und <- 100 * decomp$n_undecided / sum(decomp$n_undecided)
decomp$gap_se <- 100 * sqrt(block_vars["Gap", decomp$block])
decomp$contribution <- decomp$randomized_n / sum(decomp$randomized_n) * decomp$Gap
std_gap <- subset(vote.results, method == "Standardized" & contrast == "Gap")
stopifnot(nrow(std_gap) == 1L,
          abs(sum(decomp$contribution) - std_gap$estimate_pp) < 1e-8,
          abs(sqrt(sum((decomp$weight_pct / 100 * decomp$gap_se)^2)) -
                std_gap$se_pp) < 1e-8)
write.csv(decomp, file.path(results_dir, "vote_by_block.csv"), row.names = FALSE)

# Step 14: Save the coefficients and model summaries for Table A3.
# Point estimates, standard errors and confidence limits are in percentage points.
fits <- list(followup = followup.fit, vote_observed = vote.obs.fit,
             vote_change = vote.het.fit, no_baseline_han = vote.ceiling.fit)
coef_rows <- function(id) {
  fit <- fits[[id]]
  stopifnot(fit$se_type == "HC2", length(coef(fit)) == 4L)
  data.frame(model = id, term = names(coef(fit)),
             estimate_pp = 100 * coef(fit), se_pp = 100 * fit$std.error,
             t_value = fit$statistic, p_value = fit$p.value,
             lower95_pp = 100 * fit$conf.low, upper95_pp = 100 * fit$conf.high,
             row.names = NULL)
}
model_row_ext <- function(id) {
  fit <- fits[[id]]
  fs <- unname(fit$fstatistic)
  data.frame(model = id, N = fit$nobs, r_squared = fit$r.squared,
             adj_r_squared = fit$adj.r.squared, f_stat = fs[1],
             df1 = fs[2], df2 = fs[3], f_p = pf(fs[1], fs[2], fs[3], lower.tail = FALSE),
             row.names = NULL)
}
extension.coefs <- do.call(rbind, lapply(names(fits), coef_rows))
extension.models <- do.call(rbind, lapply(names(fits), model_row_ext))
stopifnot(nrow(extension.coefs) == 16L, !anyNA(extension.coefs),
          !anyDuplicated(extension.coefs[c("model", "term")]),
          nrow(extension.models) == 4L, !anyNA(extension.models))
write.csv(extension.coefs, file.path(results_dir, "extension_coefficients.csv"),
          row.names = FALSE)
write.csv(extension.models, file.path(results_dir, "extension_models.csv"),
          row.names = FALSE)
message("Saved vote_by_block.csv, extension_coefficients.csv and extension_models.csv in ",
        results_dir)
