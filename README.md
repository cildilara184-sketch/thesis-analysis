# Theory of Mind and Prosocial Behavior in Adolescence

Analysis code for my Master's thesis (M.Sc. Psychology: Learning Sciences, LMU Munich, 2026; supervisor: Prof. Dr. Natalie Christner):

> *Theory of Mind and Prosocial Behavior in Adolescence: A Longitudinal Study of Emotional Interpretations and Hostile Rumination*

## The study

Using two waves of a longitudinal study (N = 82 adolescents), I tested whether Theory of Mind (ToM) at age 12 predicts prosocial behavior at age 15, and whether this link depends on how adolescents emotionally interpret ambiguous social situations.

- **Age 12:** ToM (four dimensions of the Socially Ambiguous Stories task) and the emotional valence of each interpretation (positive / negative / ambiguous / mixed)
- **Age 15:** Dictator Game sharing, Donation Box giving, and hostile rumination

| Hypothesis | Model |
|---|---|
| H1: ToM predicts later prosocial behavior | Linear regression |
| H2: ToM moderates the valence–prosocial behavior link | Moderated regression with mean-centered predictors; simple slopes at ±1 SD |
| H3: Non-positive interpretations predict hostile rumination | Linear regression |
| H4: Hostile rumination mediates valence → prosocial behavior | Nonparametric bootstrap mediation (1,000 resamples) |

## What the script does

`analysis/thesis_analysis.R` runs the full pipeline:

1. **Import and cleaning:** reads the four wave files, converts comma decimals, computes positive / negative / non-positive interpretation counts, and merges the files by participant code
2. **Preprocessing:** caps two out-of-range donations, mean-centers predictors, and runs checks on sample sizes and coding consistency (`stopifnot`)
3. **Preliminary analyses:** descriptive statistics, frequency tables, correlation matrix, missing data
4. **Hypothesis tests (H1–H4)** and **sensitivity analyses** for the donation outlier decision
5. **Regression diagnostics:** Shapiro–Wilk, Breusch–Pagan, VIF, Cook's distance, standardized residuals
6. **Exploratory analyses** of the individual ToM dimensions
7. **APA-style tables** exported to Word and HTML with `flextable` / `officer`

## How to run

The participant data are not public (see [`data/README.md`](data/README.md)). With the four input files in your working directory:

```r
install.packages(c("readxl", "dplyr", "car", "lmtest", "flextable", "officer"))
source("analysis/thesis_analysis.R")
```

Results are printed to the console and the tables are saved as `APA_Tables_Thesis.docx` and `.html`.

## Main findings

ToM at age 12 did not predict Dictator Game sharing at age 15, but it showed a small positive association with Donation Box giving. The ToM × valence interaction, the valence → hostile rumination link and the mediation pathway were not supported. Overall, the findings suggest that whether ToM relates to prosocial behavior depends on the behavioral context.

## Note on AI assistance

As stated in the thesis, I used AI tools (ChatGPT, Claude, Claude Code) to help generate and optimize parts of this R code. I specified the analyses, checked the code and its output, and take responsibility for the results.

## Contact

Dilara Çil · cildilara184@gmail.com
