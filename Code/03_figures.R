# POLS GU4724 | Figures 4, 6 and 7
# Run after 01_replication.R and 02_extension.R. This script only reads CSV files.
# Figures 4 and 6 adapt Kao's 02_make.figures.R, lines 62-111 and 132-183.
# Source: https://doi.org/10.7910/DVN/M5M7SR

# Step 1: Locate the saved results and check the plotting inputs.
find_figure_root <- function() {
  from_source <- unlist(lapply(sys.frames(), function(f) f$ofile), use.names = FALSE)
  from_shell <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  paths <- c(rev(from_source), sub("^--file=", "", from_shell))
  folders <- dirname(normalizePath(paths[file.exists(paths)], winslash = "/"))
  candidates <- unique(c(folders, dirname(folders), getwd(), dirname(getwd())))
  roots <- candidates[file.exists(file.path(candidates, "Code", "03_figures.R"))]
  if (!length(roots)) {
    stop("Open the RStudio project in the extracted folder.")
  }
  roots[1L]
}
results_dir <- file.path(find_figure_root(), "Results")
inputs <- file.path(results_dir, c("estimates.csv", "vote_heterogeneity.csv"))
if (!all(file.exists(inputs))) {
  stop("Missing ", paste(basename(inputs[!file.exists(inputs)]), collapse = ", "),
       ". Run 01_replication.R and 02_extension.R first.", call. = FALSE)
}
estimates <- read.csv(inputs[1], stringsAsFactors = FALSE)
vote.results <- read.csv(inputs[2], stringsAsFactors = FALSE)
if (!"N" %in% names(vote.results)) {
  stop("Run the current Code/02_extension.R to export sample sizes.", call. = FALSE)
}
stopifnot(nrow(estimates) == 30L, !anyNA(estimates),
          !anyDuplicated(estimates[c("figure", "outcome", "group", "term")]),
          nrow(vote.results) == 9L, !anyNA(vote.results),
          !anyDuplicated(vote.results[c("method", "contrast")]))
suppressPackageStartupMessages(library(ggplot2))
my_pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
outcomes <- c("vote_han_change", "relative_thermo_change", "prc_index_change")
titles <- c("Vote for Han", "Candidate Evaluations", "Pro-PRC Index")
delta <- if (capabilities("cairo")) "\u0394" else "Delta"

# Step 2: Overall effects and changes among regular readers (Figure 4).
main.plot <- subset(estimates, figure == 4L)
main.plot$title <- factor(main.plot$outcome, levels = outcomes,
                          labels = paste0(delta, " (", titles, ")"))
main.plot$model <- factor(main.plot$term,
                          levels = c("(Intercept)", "full_complier", "min_complier", "treatment"),
                          labels = c("Existing", "Full", "Minimal", "ITT"))
stopifnot(nrow(main.plot) == 12L, !anyNA(main.plot))
figure4 <- ggplot(main.plot, aes(x = model, y = estimate)) +
  geom_hline(yintercept = 0, color = "gray60", linetype = 'dashed') +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high),
                  linewidth = 1,
                  colour = "#d62728") +
  scale_x_discrete(labels = c("Existing CT\nConsumers",
                              "Treatment-on-the\nTreated (Full)",
                              "Treatment-on-the\nTreated (Minimum)",
                              "Intent-to-Treat")) +
  facet_grid(. ~ title, scales = "free") + coord_flip() +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 12),
        legend.key.width = unit(2, "lines"),
        strip.background = element_blank(),
        strip.text = element_text(size = 14, face = "bold", margin = margin(b = 5)),
        axis.text.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 12, color = "black"),
        axis.title.x = element_text(size = 12),
        panel.grid.minor = element_blank(),
        panel.grid.major = element_blank()) +
  xlab("") + ylab("")

# Step 3: Treatment effects by political orientation (Figure 6).
subgroup.plot <- subset(estimates, figure == 6L)
subgroup.plot$group <- factor(subgroup.plot$group, levels = c("Pan-Green", "Nonpartisan", "Pan-Blue"))
subgroup.plot$model <- factor(subgroup.plot$term, levels = c("full_complier", "treatment"),
                              labels = c("Treatment-on-the-Treated", "Intent-to-Treat"))
subgroup.plot$title <- factor(subgroup.plot$outcome, levels = outcomes, labels = paste(delta, titles))
stopifnot(nrow(subgroup.plot) == 18L, !anyNA(subgroup.plot))
figure6 <- ggplot(subgroup.plot, aes(x = group, y = estimate, shape = model)) +
  geom_hline(yintercept = 0, color = "gray60", linetype = "dashed") +
  geom_pointrange(aes(ymin = conf.low, ymax = conf.high),
                  position = position_dodge(width = 0.6),
                  size = 0.8) +
  facet_grid(~ title, scales = "free_x") +
  scale_x_discrete(labels = c("Pan-Greens\n(PRC-skeptical)", "Nonpartisans", "Pan-Blues\n(PRC-friendly)")) +
  scale_shape_manual(values = c(1, 16)) +
  theme_bw() +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 12),
        legend.key.width = unit(2, "lines"),
        strip.background = element_blank(),
        strip.text = element_text(size = 14, face = "bold", margin = margin(b = 5)),
        axis.text = element_text(size = 12, color = "black"),
        axis.title.x = element_text(size = 12),
        panel.grid = element_blank()) +
  xlab("") + ylab("") +
  coord_flip() +
  guides(shape = guide_legend(reverse = TRUE))

ggsave(file.path(results_dir, "Figure 4.pdf"), plot = figure4,
       width = 12, height = 4, units = "in", dpi = 300, device = my_pdf_device)
ggsave(file.path(results_dir, "Figure 6.pdf"), plot = figure6,
       width = 1100, height = 380, units = "px", dpi = 96, device = my_pdf_device)

# Step 4: Plot the three differences in ITTs with 95% HC2 intervals.
# The first two rows use the same 738 voters. The last row changes the
# comparison group and does not standardize the political distribution.
draw_figure7 <- function(results) {
  gaps <- subset(results, contrast == "Gap")
  order_methods <- c("Unadjusted", "Standardized", "No Han at W1")
  stopifnot(setequal(gaps$method, order_methods))
  gaps <- gaps[match(order_methods, gaps$method), ]
  y <- 3:1
  labels <- c("Unadjusted", "Standardized by political orientation",
              "Excluding baseline Han supporters")
  n <- gaps$N

  # All plot coordinates on the horizontal axis are in percentage points.
  par(mai = c(0.60, 3.56, 0.10, 2.03), family = "sans", xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(-2, 35), ylim = c(0.48, 4.18))
  segments(0, 0.48, 0, 3.52, col = "grey50", lty = 2)
  segments(gaps$lower95_pp, y, gaps$upper95_pp, y, lwd = 1.7)
  points(gaps$estimate_pp, y, pch = 16, cex = 1.18)
  axis(1, at = seq(0, 35, 5), tcl = -0.24, mgp = c(0, 0.38, 0), cex.axis = 0.94)
  mtext("Difference in ITTs (percentage points)", side = 1, line = 1.68, cex = 0.98)

  # Keep the row labels and numerical columns outside the plotting region.
  par(xpd = NA)
  col_x <- function(inches) par("usr")[1] + inches * diff(par("usr")[1:2]) / par("pin")[1]
  left <- col_x(-3.47)
  count <- col_x(-0.22)
  right <- col_x(par("pin")[1] + 0.16)
  text(left, 3.91, "Analysis", adj = 0, font = 2)
  text(count, 3.91, "N", adj = 1, font = 2)
  text(16.5, 3.91, "Undecided minus decided", font = 2)
  text(right, 3.91, "Estimate [95% CI]", adj = 0, font = 2)
  segments(left, 3.54, col_x(par("pin")[1] + 1.91), 3.54, col = "grey65")
  text(left, y, labels, adj = 0)
  text(count, y, n, adj = 1)
  text(right, y, sprintf("%.2f  [%.2f, %.2f]", gaps$estimate_pp,
                         gaps$lower95_pp, gaps$upper95_pp), adj = 0)
}
figure7_file <- file.path(results_dir, "Figure_7.pdf")
pdf(figure7_file, width = 9.65, height = 2.63, pointsize = 12,
    useDingbats = FALSE, title = "Differences in ITTs by baseline vote intention")
tryCatch(draw_figure7(vote.results), finally = dev.off())
message("Saved Figure 4.pdf, Figure 6.pdf and Figure_7.pdf in ", results_dir)
