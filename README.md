# A Replication and Extension of Kao (2026)

Xiang Lian · POLS GU4724 · Fall 2026

Open `Report/Kao_Replication.pdf` to read the paper. The report reproduces Figures 4 and 6 and asks whether the effect of assignment to political news on the change in electoral support for Han differed between voters who had and had not chosen a candidate at baseline.

## Open the project

Extract the entire folder and open `Kao_2026_Replication.Rproj` in RStudio. The project uses relative paths. All results and the finished report are included.

For PDF output, use R, Pandoc (included with RStudio) and XeLaTeX. To install missing R packages, run the following once.

```r
install.packages(c("haven", "dplyr", "estimatr", "broom", "ggplot2",
                   "knitr", "rmarkdown"))
```

## Reproduce everything from the data

Run these commands from the project root in a fresh R session. They overwrite the generated files in `Results/` and the PDF and LaTeX source in `Report/`.

```r
source("Code/01_replication.R", encoding = "UTF-8")
source("Code/02_extension.R", encoding = "UTF-8")
source("Code/03_figures.R", encoding = "UTF-8")
rmarkdown::render("Report/Kao_Replication.Rmd", encoding = "UTF-8")
```

The first two scripts independently read `Data/analysis.dta`. The first replicates Kao’s results and checks 30 estimates and 27 HC2 standard errors against `Reference/Kao_tables.csv` to three decimal places. The second estimates the extension and exports the results used in the appendix. The third script reads two CSV files and redraws all three figures without fitting any models. The report formats the tables and inserts the saved figure PDFs.

## Update part of the project

- **Text or layout only.** Open `Report/Kao_Replication.Rmd` and select **Knit**. With the supplied results in place, this only renders the report. No objects from the RStudio workspace are needed.
- **Plots only.** Edit and run `Code/03_figures.R`, then Knit. Close any locked figure PDFs before redrawing them.
- **Analysis changes.** Rerun the relevant analysis script, then run `Code/03_figures.R` and Knit. The report does not detect edits to the analysis scripts or data. Check numbers in the prose if you change an analysis.
- **Missing outputs.** Knit runs the relevant analysis script if a required CSV is missing. It runs `03_figures.R` if a figure is missing, a required CSV was regenerated, or a plot input is newer than its figure. Knitting with an empty `Results/` directory rebuilds the project.

## Guide to the results

| Output in `Results/` | Used in the report |
| --- | --- |
| `estimates.csv` | Figures 4 and 6 and Table A1. The file includes 30 estimates, standard errors, confidence intervals, sample sizes and tests. |
| `attrition_checks.csv` | Table 1 and Table A2. Counts, rates and treatment–control differences for follow-up and vote availability. |
| `extension_coefficients.csv` and `extension_models.csv` | Table A3. Coefficients, HC2 standard errors, tests, confidence intervals and fit statistics for the four interaction models. |
| `vote_heterogeneity.csv` | Figure 7 and Table A4. ITTs for decided and undecided voters and their differences, with sample sizes, HC2 standard errors, intervals and tests. |
| `vote_by_block.csv` | Table A5. Political composition, block weights, within-block ITTs and contributions to the standardized difference. |
| `Figure 4.pdf`, `Figure 6.pdf` and `Figure_7.pdf` | Plots inserted into the report. |
| `sessionInfo.txt` | R environment used by `01_replication.R`. The bundled results used R 4.5.0. Fonts may vary across systems. |

The pooled control combines placebo and pure control. For Table A1, electoral support and its standard error are converted to percentage points from the original proportions in `estimates.csv`. Kao’s Table SI-3C reports standard deviations for regular readers. Table A1 reports HC2 standard errors for these three descriptive changes.

In the extension, the ITT difference is the estimate for undecided voters minus that for decided voters. The first two analyses use 738 respondents. Standardization applies the political block shares of all 1,882 randomized participants to both groups. Excluding the 139 baseline Han supporters leaves 599 respondents in the last analysis. All differences are computed before rounding.

## Sources

Jay C. Kao. 2026. “[How the Pro-Beijing Media Influences Voters: Evidence from a Randomized Field Experiment](https://doi.org/10.1017/S0003055426101476).” *American Political Science Review* 120 (3), 795–814.

The original `Data/analysis.dta` and codebook are from [Kao’s Harvard Dataverse replication package](https://doi.org/10.7910/DVN/M5M7SR). The files are included unchanged. The replication adapts the model calls in Kao’s `01_make.tables.R` and plotting code in `02_make.figures.R`. Reference values are from Tables SI-3AB, SI-3C and SI-7A–C. The two original RStudio plots under `Reference/RStudio/` are retained for comparison. The report uses the regenerated plots under `Results/`.
