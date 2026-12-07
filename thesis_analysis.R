################################################################################
# Master's thesis analysis (M.Sc. Psychology: Learning Sciences, LMU Munich, 2026)
# Theory of Mind, Emotional Valence, Prosocial Behavior, and Hostile Rumination
# in adolescence: a two-wave longitudinal analysis (age 12 -> age 15)
#
# Input files (NOT included in this repository, see README):
#   t15_tomlac_tom.xlsx        - ToM + emotional valence, age 12 (N=102)
#   t17_tomea_dg.xlsx          - Dictator Game, age 15 (N=90)
#   t17_tomea_donationbox.xlsx - Donation Box Task, age 15 (N=90)
#   t17_tomea_ruminat.xlsx     - Hostile/Depressive Rumination, age 15 (N=90)
#
# Simple slopes and bootstrap mediation are implemented directly in this script
# rather than through the `interactions` and `mediation` packages:
#   - Simple slopes follow Aiken & West (1991): slope = b_focal +
#     b_interaction * (moderator value); SE from the model vcov(); t-test on
#     the model's residual df (the same calculation as interactions::sim_slopes()).
#   - Mediation uses a nonparametric case-resampling bootstrap (Preacher &
#     Hayes, 2004): ACME = a*b, ADE = c', total effect = c, with percentile
#     95% CIs from 1,000 resamples.
################################################################################

library(readxl)
library(dplyr)
library(car)     # vif()
library(lmtest)  # bptest()

# Ensure a UTF-8 locale early so special characters (e.g. "€", "R²")
# print correctly in console output throughout the whole script, not just in
# the APA tables section further below; no-op if already UTF-8.
if (!isTRUE(l10n_info()$`UTF-8`)) {
  for (loc in c("en_US.UTF-8", "en_US.utf8", "C.UTF-8", "C.utf8")) {
    if (nzchar(suppressWarnings(tryCatch(Sys.setlocale("LC_CTYPE", loc), error = function(e) "")))) break
  }
}

set.seed(42)

## -----------------------------------------------------------------------
## 0. Helper functions
## -----------------------------------------------------------------------

# Convert a character vector using comma decimals ("2,5") to numeric.
comma_to_numeric <- function(x) {
  if (is.numeric(x)) return(x)
  x <- trimws(x)
  x[x %in% c("NA", "")] <- NA
  as.numeric(gsub(",", ".", x, fixed = TRUE))
}

# Simple-slopes analysis equivalent to interactions::sim_slopes()
# model      : an lm object fit as y ~ modx * pred  (or pred * modx)
# pred       : name of the focal predictor (character)
# modx       : name of the moderator (character)
# modx_sd    : SD used to define -1SD / Mean / +1SD probe points
# modx_mean  : mean used as the centering reference (0 if variable is
#              already mean-centered, which is the case throughout this script)
sim_slopes_manual <- function(model, pred, modx, modx_mean = 0, modx_sd) {
  b   <- coef(model)
  V   <- vcov(model)
  df_resid <- df.residual(model)

  inter_name <- paste0(modx, ":", pred)
  if (!(inter_name %in% names(b))) inter_name <- paste0(pred, ":", modx)
  stopifnot(inter_name %in% names(b))

  probe_labels <- c("- 1 SD", "Mean", "+ 1 SD")
  probe_values <- c(modx_mean - modx_sd, modx_mean, modx_mean + modx_sd)

  out <- data.frame()
  for (i in seq_along(probe_values)) {
    w <- probe_values[i]
    slope <- b[[pred]] + b[[inter_name]] * w
    var_slope <- V[pred, pred] + (w^2) * V[inter_name, inter_name] +
      2 * w * V[pred, inter_name]
    se <- sqrt(var_slope)
    t_val <- slope / se
    p_val <- 2 * pt(-abs(t_val), df = df_resid)
    ci_lo <- slope - qt(0.975, df_resid) * se
    ci_hi <- slope + qt(0.975, df_resid) * se
    out <- rbind(out, data.frame(
      Moderator_value = probe_labels[i],
      Value = round(w, 3),
      Est. = round(slope, 4),
      S.E. = round(se, 4),
      t = round(t_val, 3),
      p = signif(p_val, 4),
      CI_low = round(ci_lo, 4),
      CI_high = round(ci_hi, 4)
    ))
  }
  names(out)[3] <- "Est."
  out
}

# Nonparametric bootstrap mediation, equivalent to mediation::mediate(boot=TRUE)
# data       : data frame with treat, mediator, outcome columns
# treat      : name of the treatment/predictor variable (character)
# mediator   : name of the mediator variable (character)
# outcome    : name of the outcome variable (character)
# sims       : number of bootstrap resamples
mediate_manual <- function(data, treat, mediator, outcome, sims = 1000, seed = 42) {
  set.seed(seed)
  d <- data[, c(treat, mediator, outcome)]
  d <- d[stats::complete.cases(d), ]
  n <- nrow(d)

  fit_once <- function(dat) {
    f_m <- as.formula(paste(mediator, "~", treat))
    f_y <- as.formula(paste(outcome, "~", treat, "+", mediator))
    m_mod <- lm(f_m, data = dat)
    y_mod <- lm(f_y, data = dat)
    a <- coef(m_mod)[[treat]]
    b <- coef(y_mod)[[mediator]]
    cprime <- coef(y_mod)[[treat]]
    acme <- a * b
    total <- acme + cprime
    prop_med <- acme / total
    c(acme = acme, ade = cprime, total = total, prop_med = prop_med)
  }

  point <- fit_once(d)

  boot_mat <- matrix(NA_real_, nrow = sims, ncol = 4,
                      dimnames = list(NULL, c("acme", "ade", "total", "prop_med")))
  for (s in seq_len(sims)) {
    idx <- sample.int(n, n, replace = TRUE)
    boot_mat[s, ] <- tryCatch(fit_once(d[idx, ]), error = function(e) rep(NA_real_, 4))
  }

  summarize_ci <- function(point_est, boot_vals) {
    boot_vals <- boot_vals[is.finite(boot_vals)]
    ci <- quantile(boot_vals, probs = c(0.025, 0.975), na.rm = TRUE)
    p  <- 2 * min(mean(boot_vals >= 0), mean(boot_vals <= 0))
    p  <- min(p, 1)
    data.frame(Estimate = round(point_est, 4),
               CI_2.5 = round(ci[1], 4),
               CI_97.5 = round(ci[2], 4),
               p_value = signif(p, 4), row.names = NULL)
  }

  res <- rbind(
    data.frame(Effect = "ACME (indirect: treat -> mediator -> outcome)",
               summarize_ci(point["acme"], boot_mat[, "acme"])),
    data.frame(Effect = "ADE (direct: treat -> outcome | mediator)",
               summarize_ci(point["ade"], boot_mat[, "ade"])),
    data.frame(Effect = "Total effect (treat -> outcome)",
               summarize_ci(point["total"], boot_mat[, "total"])),
    data.frame(Effect = "Prop. Mediated",
               summarize_ci(point["prop_med"], boot_mat[, "prop_med"]))
  )
  attr(res, "n") <- n
  attr(res, "sims") <- sims
  res
}

descr <- function(x) {
  x <- x[!is.na(x)]
  c(N = length(x), M = mean(x), SD = sd(x), Min = min(x), Max = max(x))
}

hr <- function(title) {
  cat("\n\n", strrep("=", 80), "\n", sep = "")
  cat(title, "\n")
  cat(strrep("=", 80), "\n", sep = "")
}

## -----------------------------------------------------------------------
## 1. Read data
## -----------------------------------------------------------------------

required_files <- c("t15_tomlac_tom.xlsx", "t17_tomea_dg.xlsx",
                     "t17_tomea_donationbox.xlsx", "t17_tomea_ruminat.xlsx")

# If the 4 files are not in the current working directory, prompt the user
# to click on one of them, then switch the working directory to that folder.
# (Only triggers interactively; if run non-interactively, setwd() manually
# to the folder containing the 4 files before sourcing this script.)
if (!all(file.exists(required_files)) && interactive()) {
  cat("Excel files not found in the current working directory.\n")
  cat("Please click on any one of the 4 xlsx files in their folder...\n")
  chosen <- file.choose()
  setwd(dirname(chosen))
  cat("Working directory set to:", getwd(), "\n")
}

missing <- required_files[!file.exists(required_files)]
if (length(missing) > 0) {
  stop("The following files were not found: ", paste(missing, collapse = ", "),
       "\nPlease use setwd() to point to the folder containing the 4 xlsx files, ",
       "then re-run the script.\nCurrent working directory: ", getwd())
}

tom  <- read_excel("t15_tomlac_tom.xlsx", sheet = 1)
dg   <- read_excel("t17_tomea_dg.xlsx", sheet = 1)
don  <- read_excel("t17_tomea_donationbox.xlsx", sheet = 1)
rum  <- read_excel("t17_tomea_ruminat.xlsx", sheet = 1)

## -----------------------------------------------------------------------
## 2. Fix comma-decimal formatting
## -----------------------------------------------------------------------

tom <- tom %>%
  mutate(
    t15_tom_all        = comma_to_numeric(t15_tom_all),
    t15_M_Valence      = comma_to_numeric(t15_M_Valence),
    t15_F_Valence      = comma_to_numeric(t15_F_Valence),
    t15_M_Alternative  = comma_to_numeric(t15_M_Alternative),
    t15_F_Alternative  = comma_to_numeric(t15_F_Alternative),
    t15_tom_conceptrt  = comma_to_numeric(t15_tom_conceptrt),
    t15_tom_empsens    = comma_to_numeric(t15_tom_empsens)
  )

dg <- dg %>%
  mutate(
    t17_DG1 = comma_to_numeric(t17_DG1),
    t17_DG2 = comma_to_numeric(t17_DG2),
    t17_DG  = comma_to_numeric(t17_DG)
  )

don <- don %>%
  mutate(t17_donation = comma_to_numeric(t17_donation))

rum <- rum %>%
  mutate(
    t17_HostRum = comma_to_numeric(t17_HostRum),
    t17_DepRum  = comma_to_numeric(t17_DepRum)
  )

## -----------------------------------------------------------------------
## 3. Compute Positive_Count, Negative_Count, NonPos_Count
## -----------------------------------------------------------------------

tom <- tom %>%
  rowwise() %>%
  mutate(
    Positive_Count = sum(c(t15_M_Valence, t15_F_Valence) == 1, na.rm = TRUE),
    Negative_Count = sum(c(t15_M_Valence, t15_F_Valence) == 2, na.rm = TRUE),
    NonPos_Count   = sum(c(t15_M_Valence, t15_F_Valence) != 1, na.rm = TRUE),
    n_valid_stories = sum(!is.na(c(t15_M_Valence, t15_F_Valence)))
  ) %>%
  ungroup()

hr("CHECK: Positive_Count + NonPos_Count should equal number of valid story codes (usually 2, occasionally 1)")
print(table(tom$Positive_Count + tom$NonPos_Count, tom$n_valid_stories,
            dnn = c("Pos+NonPos", "n_valid_stories")))

## -----------------------------------------------------------------------
## 4. Merge all four datasets by VPCode (inner join)
## -----------------------------------------------------------------------

d <- tom %>%
  inner_join(dg,  by = "VPCode") %>%
  inner_join(don, by = "VPCode") %>%
  inner_join(rum, by = "VPCode")

hr("CHECK: merged sample size (expected N = 82)")
cat("Merged N =", nrow(d), "\n")

## -----------------------------------------------------------------------
## 4b. Cap Donationbox outliers at €7 (winsorize the two values above €7:
##     12.0 and 13.1 -> 7)
## -----------------------------------------------------------------------

cat("\nDonationbox values above 7 before capping:",
    paste(sort(d$t17_donation[d$t17_donation > 7 & !is.na(d$t17_donation)]), collapse = ", "), "\n")
d$t17_donation <- pmin(d$t17_donation, 7)
cat("Donationbox max after capping:", max(d$t17_donation, na.rm = TRUE), "\n")

## -----------------------------------------------------------------------
## 5. Mean-center predictors
## -----------------------------------------------------------------------

d <- d %>%
  mutate(
    ToM_c        = t15_tom_all - mean(t15_tom_all, na.rm = TRUE),
    PosCount_c   = Positive_Count - mean(Positive_Count, na.rm = TRUE),
    NonPosCount_c = NonPos_Count - mean(NonPos_Count, na.rm = TRUE)
  )

tom_sd <- sd(d$t15_tom_all, na.rm = TRUE)

################################################################################
## PRELIMINARY ANALYSES
################################################################################

hr("PRELIMINARY: Descriptive statistics")
desc_vars <- c("t15_tom_all", "Positive_Count", "Negative_Count", "NonPos_Count",
               "t17_HostRum", "t17_DepRum", "t17_DG", "t17_donation")
desc_table <- t(sapply(desc_vars, function(v) descr(d[[v]])))
print(round(desc_table, 3))

hr("PRELIMINARY: Frequency tables")
cat("\nPositive_Count:\n"); print(table(d$Positive_Count, useNA = "ifany"))
cat("\nNegative_Count:\n"); print(table(d$Negative_Count, useNA = "ifany"))
cat("\nNonPos_Count:\n");   print(table(d$NonPos_Count, useNA = "ifany"))

hr("PRELIMINARY: Bivariate correlation matrix (pairwise complete observations)")
corr_vars <- c("t15_tom_all", "Positive_Count", "Negative_Count", "NonPos_Count",
               "t17_HostRum", "t17_DepRum", "t17_DG", "t17_donation")
corr_mat <- cor(d[, corr_vars], use = "pairwise.complete.obs")
print(round(corr_mat, 3))

hr("PRELIMINARY: Missingness on Donationbox (expected N approx 79)")
cat("Non-missing t17_donation N =", sum(!is.na(d$t17_donation)), "out of", nrow(d), "\n")
cat("Missing t17_donation N =", sum(is.na(d$t17_donation)), "\n")

################################################################################
## H1: DIRECT EFFECT OF ToM ON DG / DONATION
################################################################################

hr("H1a: t17_DG ~ ToM_c")
h1a <- lm(t17_DG ~ ToM_c, data = d)
print(summary(h1a))

hr("H1b: t17_donation ~ ToM_c")
h1b <- lm(t17_donation ~ ToM_c, data = d)
print(summary(h1b))

# Automated checks: H1 sample sizes / degrees of freedom
stopifnot(nobs(h1a) == 82, df.residual(h1a) == 80)
stopifnot(nobs(h1b) == 79, df.residual(h1b) == 77)
cat("\n[CHECK] H1 Dictator Game: N =", nobs(h1a), ", df =", df.residual(h1a), "-> OK\n")
cat("[CHECK] H1 Donation Box Task: N =", nobs(h1b), ", df =", df.residual(h1b), "-> OK\n")

################################################################################
## SENSITIVITY ANALYSIS (non-destructive): does the H1 Donationbox result
## depend on capping two donations >€7 at €7?
##
## This section does NOT modify d, don, h1a, h1b, or any other main-analysis
## object; it only reads from them and builds new, separate objects (all
## prefixed sens_*).
##
## Relevant existing objects (identified by inspection, not changed here):
##   1. Dataset used for the final analyses      -> d (merged, capped)
##   2. Original uncapped Donationbox variable   -> don$t17_donation
##      (comma-decimal-cleaned at read-in; never modified after that, since
##      the capping line further above only overwrites d$t17_donation, a
##      column that belongs to a different data frame)
##   3. Capped Donationbox variable               -> d$t17_donation
##   4. Centered ToM predictor used in H1          -> d$ToM_c
################################################################################

hr("SENSITIVITY ANALYSIS: H1 Donationbox model - capped vs. uncapped vs. high-donors-excluded")

sens_df <- d %>%
  select(VPCode, ToM_c, t17_donation_capped = t17_donation) %>%
  inner_join(don %>% select(VPCode, t17_donation_uncapped = t17_donation), by = "VPCode")

cat("sens_df N =", nrow(sens_df), " (should equal nrow(d) =", nrow(d), ")\n")
stopifnot(nrow(sens_df) == nrow(d))

# Verify the capped column really is pmin(uncapped, 7) for every row (i.e. that
# joining d's capped column against don's uncapped column lined up correctly
# and no other differences crept in) before trusting either column further.
expected_capped <- pmin(sens_df$t17_donation_uncapped, 7)
mismatch <- !is.na(sens_df$t17_donation_capped) &
  (round(sens_df$t17_donation_capped, 6) != round(expected_capped, 6))
cat("Rows where capped != pmin(uncapped, 7) (should be 0):", sum(mismatch), "\n")
stopifnot(sum(mismatch) == 0)
stopifnot(sum(is.na(sens_df$t17_donation_capped)) == sum(is.na(sens_df$t17_donation_uncapped)))

# 1. Participant IDs and original values for donations > 7
high_donors <- sens_df %>% filter(t17_donation_uncapped > 7)
cat("\nParticipants with original (uncapped) Donationbox > 7:\n")
print(high_donors %>% select(VPCode, t17_donation_uncapped), row.names = FALSE)

# 2. Main analysis: capped outcome (reproduces h1b's specification exactly;
#    h1b itself is left untouched)
sens_main <- lm(t17_donation_capped ~ ToM_c, data = sens_df)

# 3. Sensitivity 1: identical specification, uncapped outcome, same
#    participants/missingness pattern (lm() drops NA rows the same way h1b did)
sens_uncapped <- lm(t17_donation_uncapped ~ ToM_c, data = sens_df)

# 4. Sensitivity 2: identical specification, high donors (>7) excluded.
#    Uses the uncapped values for the remaining participants -- these are
#    numerically identical to the capped values for everyone except the two
#    excluded rows, verified explicitly below.
sens_df_excl <- sens_df %>% filter(is.na(t17_donation_uncapped) | t17_donation_uncapped <= 7)
cat("\nsens_df_excl N =", nrow(sens_df_excl), " (should equal nrow(sens_df) - 2 =", nrow(sens_df) - 2, ")\n")
stopifnot(nrow(sens_df_excl) == nrow(sens_df) - 2)
sens_excluded <- lm(t17_donation_uncapped ~ ToM_c, data = sens_df_excl)

# Cross-check: refitting sensitivity 2 on the capped column (for the same
# filtered rows) must give an identical result, since none of the remaining
# rows were affected by capping.
sens_excluded_check <- lm(t17_donation_capped ~ ToM_c, data = sens_df_excl)
stopifnot(isTRUE(all.equal(coef(sens_excluded), coef(sens_excluded_check))))

cat("\n--- sens_main summary ---\n"); print(summary(sens_main))
cat("\n--- sens_uncapped summary ---\n"); print(summary(sens_uncapped))
cat("\n--- sens_excluded summary ---\n"); print(summary(sens_excluded))

extract_sens_row <- function(model, label) {
  s <- summary(model)
  co <- s$coefficients["ToM_c", ]
  ci <- confint(model)["ToM_c", ]
  data.frame(
    Model = label,
    N = nobs(model),
    b = unname(co["Estimate"]),
    SE = unname(co["Std. Error"]),
    t = unname(co["t value"]),
    df = df.residual(model),
    p = unname(co["Pr(>|t|)"]),
    R2 = s$r.squared,
    adj_R2 = s$adj.r.squared,
    CI_low = unname(ci[1]),
    CI_high = unname(ci[2]),
    stringsAsFactors = FALSE
  )
}

sens_table <- rbind(
  extract_sens_row(sens_main, "Main analysis: donations capped at €7"),
  extract_sens_row(sens_uncapped, "Sensitivity analysis 1: original uncapped donations"),
  extract_sens_row(sens_excluded, "Sensitivity analysis 2: participants donating more than €7 excluded")
)

cat("\n--- H1 Donationbox sensitivity comparison table (ToM_c coefficient) ---\n")
print(sens_table, row.names = FALSE, digits = 4)

# Explicit re-verification that results are correctly attached (not just
# relabeled): recompute each row's b/SE/t/p directly from its model object and
# confirm they match what's in sens_table.
for (i in seq_len(nrow(sens_table))) {
  mdl <- list(sens_main, sens_uncapped, sens_excluded)[[i]]
  stopifnot(isTRUE(all.equal(sens_table$b[i], unname(coef(mdl)["ToM_c"]))))
  stopifnot(isTRUE(all.equal(sens_table$N[i], nobs(mdl))))
}
cat("\nRe-verification passed: each table row's statistics match its own model object.\n")

# Confirm main-analysis objects were not altered by this section
stopifnot(identical(coef(h1b), coef(lm(t17_donation ~ ToM_c, data = d))))
cat("Confirmed: d, h1a, h1b unchanged by sensitivity analysis.\n")

################################################################################
## H2: MODERATION (ToM x Valence -> DG / donation)
################################################################################

hr("H2a: t17_DG ~ ToM_c * PosCount_c")
h2a <- lm(t17_DG ~ ToM_c * PosCount_c, data = d)
print(summary(h2a))

hr("H2b: t17_donation ~ ToM_c * PosCount_c")
h2b <- lm(t17_donation ~ ToM_c * PosCount_c, data = d)
print(summary(h2b))

hr("H2c: t17_DG ~ ToM_c * NonPosCount_c")
h2c <- lm(t17_DG ~ ToM_c * NonPosCount_c, data = d)
print(summary(h2c))

hr("H2d: t17_donation ~ ToM_c * NonPosCount_c")
h2d <- lm(t17_donation ~ ToM_c * NonPosCount_c, data = d)
print(summary(h2d))

# Automated checks: H2 degrees of freedom
stopifnot(df.residual(h2a) == 78, df.residual(h2c) == 78)
stopifnot(df.residual(h2b) == 75, df.residual(h2d) == 75)
cat("\n[CHECK] H2 Dictator Game models: df =", df.residual(h2a), "/", df.residual(h2c), "-> OK\n")
cat("[CHECK] H2 Donation Box Task models: df =", df.residual(h2b), "/", df.residual(h2d), "-> OK\n")

################################################################################
## H2 REGRESSION DIAGNOSTICS: Dictator Game x Positive Count model (h2a)
## Explicitly tied to h2a (not any other H2 model) via direct calls on the
## h2a object itself, so these cannot silently drift to the wrong model.
################################################################################

hr("H2a REGRESSION DIAGNOSTICS (DG ~ ToM_c * PosCount_c)")

cat("\n--- Shapiro-Wilk on h2a residuals ---\n")
print(shapiro.test(residuals(h2a)))

cat("\n--- Breusch-Pagan test (lmtest::bptest) on h2a ---\n")
bp_h2a <- bptest(h2a)
print(bp_h2a)
# Automated check: confirm the printed statistic name is "BP", not "LM"
stopifnot(identical(names(bp_h2a$statistic), "BP"))
cat("[CHECK] Breusch-Pagan statistic is labelled '", names(bp_h2a$statistic), "' (not 'LM') -> OK\n", sep = "")

cat("\n--- VIF (car::vif) on h2a ---\n")
print(vif(h2a))

cat("\n--- Cook's Distance on h2a ---\n")
cooksd_h2a <- cooks.distance(h2a)
n_h2a <- nrow(model.frame(h2a))
thresh_h2a <- 4 / n_h2a
cat("n =", n_h2a, " threshold (4/n) =", round(thresh_h2a, 4), "\n")
cat("N exceeding threshold:", sum(cooksd_h2a > thresh_h2a), "\n")
print(round(sort(cooksd_h2a[cooksd_h2a > thresh_h2a], decreasing = TRUE), 4))

cat("\n--- Standardized residuals on h2a (check |resid| > 3) ---\n")
stdres_h2a <- rstandard(h2a)
cat("Max |standardized residual| =", round(max(abs(stdres_h2a)), 3), "\n")
cat("N with |standardized residual| > 3:", sum(abs(stdres_h2a) > 3), "\n")

# Check interaction p-values and run simple slopes where p < .10
check_interaction_p <- function(model, inter_name) {
  co <- summary(model)$coefficients
  if (!(inter_name %in% rownames(co))) return(NA)
  co[inter_name, "Pr(>|t|)"]
}

h2_models <- list(
  list(name = "H2a: DG ~ ToM_c * PosCount_c",       model = h2a, pred = "PosCount_c",    modx = "ToM_c", inter = "ToM_c:PosCount_c"),
  list(name = "H2b: donation ~ ToM_c * PosCount_c", model = h2b, pred = "PosCount_c",    modx = "ToM_c", inter = "ToM_c:PosCount_c"),
  list(name = "H2c: DG ~ ToM_c * NonPosCount_c",     model = h2c, pred = "NonPosCount_c", modx = "ToM_c", inter = "ToM_c:NonPosCount_c"),
  list(name = "H2d: donation ~ ToM_c * NonPosCount_c", model = h2d, pred = "NonPosCount_c", modx = "ToM_c", inter = "ToM_c:NonPosCount_c")
)

hr("H2: Interaction term significance check (flags p < .10 for simple-slopes follow-up)")
for (m in h2_models) {
  p <- check_interaction_p(m$model, m$inter)
  cat(sprintf("%-45s  interaction p = %s  %s\n", m$name, signif(p, 4),
              ifelse(p < .10, "-> RUN SIMPLE SLOPES", "")))
}

simple_slopes_triggered_on <- character(0)
for (m in h2_models) {
  p <- check_interaction_p(m$model, m$inter)
  if (!is.na(p) && p < .10) {
    hr(paste0("SIMPLE SLOPES (manual, equivalent to interactions::sim_slopes): ", m$name))
    cat("Focal predictor:", m$pred, " | Moderator:", m$modx, "(probed at Mean +/- 1 SD, SD =", round(tom_sd, 4), ")\n\n")
    print(sim_slopes_manual(m$model, pred = m$pred, modx = m$modx, modx_mean = 0, modx_sd = tom_sd))
    simple_slopes_triggered_on <- c(simple_slopes_triggered_on, m$name)
    stopifnot(identical(m$model, h2a))  # only the DG x Positive Count model should qualify
  }
}
cat("\n[CHECK] Simple slopes ran for:", paste(simple_slopes_triggered_on, collapse = ", "), "\n")
stopifnot(identical(simple_slopes_triggered_on, "H2a: DG ~ ToM_c * PosCount_c"))
cat("[CHECK] Simple slopes confirmed linked to the Dictator Game x Positive Count model (h2a) only -> OK\n")

################################################################################
## H3: VALENCE -> HOSTILE RUMINATION
################################################################################

hr("H3 Model 1 (primary operationalization): t17_HostRum ~ NonPosCount_c")
h3_model1_nonpositive <- lm(t17_HostRum ~ NonPosCount_c, data = d)
print(summary(h3_model1_nonpositive))

hr("H3 Model 2 (complementary operationalization): t17_HostRum ~ PosCount_c")
h3_model2_positive <- lm(t17_HostRum ~ PosCount_c, data = d)
print(summary(h3_model2_positive))

# Automated checks: H3 sample sizes / degrees of freedom
stopifnot(nobs(h3_model1_nonpositive) == 82, df.residual(h3_model1_nonpositive) == 80)
stopifnot(nobs(h3_model2_positive) == 82, df.residual(h3_model2_positive) == 80)
cat("\n[CHECK] H3 Model 1 (Non-positive Count): N =", nobs(h3_model1_nonpositive),
    ", df =", df.residual(h3_model1_nonpositive), "-> OK\n")
cat("[CHECK] H3 Model 2 (Positive Count): N =", nobs(h3_model2_positive),
    ", df =", df.residual(h3_model2_positive), "-> OK\n")

################################################################################
## H4: MEDIATION (NonPosCount_c -> HostRum -> DG / donation)
## Manual nonparametric bootstrap mediation (equivalent to mediation::mediate)
################################################################################

hr("H4a: Mediation model - t17_DG ~ NonPosCount_c -> t17_HostRum -> t17_DG")
cat("Mediator model: t17_HostRum ~ NonPosCount_c\n")
print(summary(lm(t17_HostRum ~ NonPosCount_c, data = d)))
cat("\nOutcome model: t17_DG ~ NonPosCount_c + t17_HostRum\n")
print(summary(lm(t17_DG ~ NonPosCount_c + t17_HostRum, data = d)))

cat("\nBootstrapped mediation results (", 1000, " resamples, N = ", nrow(d), "):\n\n", sep = "")
med_dg <- mediate_manual(d, treat = "NonPosCount_c", mediator = "t17_HostRum",
                          outcome = "t17_DG", sims = 1000, seed = 42)
print(med_dg, row.names = FALSE)

hr("H4b: Mediation model - t17_donation ~ NonPosCount_c -> t17_HostRum -> t17_donation")
d_don <- d %>% filter(!is.na(t17_donation))
cat("Subsample with non-missing donation data: N =", nrow(d_don), "\n\n")

cat("Mediator model (fit on donation subsample): t17_HostRum ~ NonPosCount_c\n")
print(summary(lm(t17_HostRum ~ NonPosCount_c, data = d_don)))
cat("\nOutcome model: t17_donation ~ NonPosCount_c + t17_HostRum\n")
print(summary(lm(t17_donation ~ NonPosCount_c + t17_HostRum, data = d_don)))

cat("\nBootstrapped mediation results (", 1000, " resamples, N = ", nrow(d_don), "):\n\n", sep = "")
med_don <- mediate_manual(d_don, treat = "NonPosCount_c", mediator = "t17_HostRum",
                           outcome = "t17_donation", sims = 1000, seed = 42)
print(med_don, row.names = FALSE)

# Automated checks: mediation sample sizes
stopifnot(attr(med_dg, "n") == 82)
stopifnot(attr(med_don, "n") == 79)
cat("\n[CHECK] Mediation N: Dictator Game =", attr(med_dg, "n"),
    ", Donation Box Task =", attr(med_don, "n"), "-> OK\n")

################################################################################
## SUPPLEMENTARY / EXPLORATORY ANALYSES (NOT pre-registered hypotheses)
################################################################################

hr("EXPLORATORY (not pre-registered): HostRum ~ standardized ToM dimensions / sub-components")

d <- d %>%
  mutate(
    Amb_Emot_Total     = t15_M_Emot_Total_Amb + t15_F_Emot_Total_Amb,
    Person_Total       = t15_M_Person + t15_F_Person,
    Alternative_Total  = t15_M_Alternative + t15_F_Alternative
  ) %>%
  mutate(
    Amb_Emot_Total_z    = as.numeric(scale(Amb_Emot_Total)),
    Person_Total_z      = as.numeric(scale(Person_Total)),
    Alternative_Total_z = as.numeric(scale(Alternative_Total)),
    ConceptRT_z         = as.numeric(scale(t15_tom_conceptrt)),
    EmpSens_z           = as.numeric(scale(t15_tom_empsens))
  )

cat("\n[EXPLORATORY] t17_HostRum ~ ConceptRT_z (standardized Conceptual Role-Taking)\n")
supp4 <- lm(t17_HostRum ~ ConceptRT_z, data = d)
print(summary(supp4))

cat("\n[EXPLORATORY] t17_HostRum ~ EmpSens_z (standardized Empathetic Sensitivity, full dimension)\n")
supp5 <- lm(t17_HostRum ~ EmpSens_z, data = d)
print(summary(supp5))

cat("\n[EXPLORATORY] t17_HostRum ~ Person_Total_z (standardized Person Perception)\n")
supp2 <- lm(t17_HostRum ~ Person_Total_z, data = d)
print(summary(supp2))

cat("\n[EXPLORATORY] t17_HostRum ~ Alternative_Total_z (standardized Alternative Explanations)\n")
supp3 <- lm(t17_HostRum ~ Alternative_Total_z, data = d)
print(summary(supp3))

cat("\n[EXPLORATORY] t17_HostRum ~ Amb_Emot_Total_z (standardized Ambiguous-Toned Emotion Vocabulary, an Empathetic Sensitivity sub-component)\n")
supp1 <- lm(t17_HostRum ~ Amb_Emot_Total_z, data = d)
print(summary(supp1))

################################################################################
## APA-STYLE TABLES
## Purely for reporting: builds publication-ready tables from the model
## objects fitted above (h1a, h1b, h2a-h2d, h3_model1_nonpositive,
## h3_model2_positive, med_dg, med_don, supp1-5).
## No analyses are (re)run or modified in this section.
################################################################################

hr("APA TABLES: building and exporting Tables 1-5")

apa_pkgs <- c("flextable", "officer")
for (pkg in apa_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(flextable)
library(officer)

# Ensure a UTF-8 locale so special characters (e.g. the R-squared superscript)
# render correctly in the exported HTML/Word tables; no-op if already UTF-8.
if (!isTRUE(l10n_info()$`UTF-8`)) {
  for (loc in c("en_US.UTF-8", "en_US.utf8", "C.UTF-8", "C.utf8")) {
    if (nzchar(suppressWarnings(tryCatch(Sys.setlocale("LC_CTYPE", loc), error = function(e) "")))) break
  }
}

# ---- formatting helpers -----------------------------------------------------
# APA style: b/SE/t keep a leading zero; r, p, and R2 drop the leading zero.
fmt_num <- function(x, digits = 2) {
  s <- formatC(round(x, digits), format = "f", digits = digits)
  sub("^-((0\\.0+)|(0*\\.0+))$", "\\1", s)  # avoid displaying "-0.00" (negative zero)
}
fmt_noz <- function(x, digits = 2) sub("^(-?)0\\.", "\\1.", fmt_num(x, digits))
fmt_p   <- function(p) ifelse(p < .001, "< .001", fmt_noz(p, 3))
sig_stars <- function(p) ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "")))
b_stars <- function(b, p, digits = 2) paste0(fmt_num(b, digits), sig_stars(p))

safe_cor_test <- function(x, y) {
  ok <- stats::complete.cases(x, y)
  stats::cor.test(x[ok], y[ok])
}

set_flextable_defaults(font.family = "Times New Roman", font.size = 10,
                        table.layout = "autofit", border.color = "black")

# Standard APA-style top/bottom rules (no vertical lines, no full grid).
apa_borders <- function(ft) {
  std  <- fp_border(color = "black", width = 1.5)
  thin <- fp_border(color = "black", width = 0.75)
  ft <- border_remove(ft)
  ft <- hline_top(ft, part = "header", border = std)
  ft <- hline_bottom(ft, part = "header", border = thin)
  ft <- hline_bottom(ft, part = "body", border = std)
  ft
}

## ---------------------------------------------------------------------------
## TABLE 1: Descriptive statistics and Pearson correlation matrix
## ---------------------------------------------------------------------------
t1_vars <- c(
  "1. ToM"                = "t15_tom_all",
  "2. Positive Count"     = "Positive_Count",
  "3. Non-positive Count" = "NonPos_Count",
  "4. Negative Count"     = "Negative_Count",
  "5. Hostile Rumination" = "t17_HostRum",
  "6. Dictator Game"      = "t17_DG",
  "7. Donation Box Task"  = "t17_donation"
)
t1_data <- as.data.frame(d[, t1_vars])
names(t1_data) <- names(t1_vars)
k <- length(t1_vars)

t1_M  <- sapply(t1_data, mean, na.rm = TRUE)
t1_SD <- sapply(t1_data, sd, na.rm = TRUE)

t1_cor <- matrix("", nrow = k, ncol = k)
for (i in 1:k) {
  for (j in 1:k) {
    if (i > j) {
      ct <- safe_cor_test(t1_data[[i]], t1_data[[j]])
      t1_cor[i, j] <- paste0(fmt_noz(ct$estimate, 2), sig_stars(ct$p.value))
    } else if (i == j) {
      t1_cor[i, j] <- "—"
    }
  }
}
colnames(t1_cor) <- as.character(seq_len(k))

table1_df <- data.frame(
  Variable = names(t1_vars),
  M  = fmt_num(t1_M, 2),
  SD = fmt_num(t1_SD, 2),
  stringsAsFactors = FALSE
)
table1_df <- cbind(table1_df, as.data.frame(t1_cor, stringsAsFactors = FALSE))

cat("\n--- Table 1 (console preview) ---\n")
print(table1_df, row.names = FALSE)

ft1 <- flextable(table1_df)
ft1 <- set_caption(ft1, caption = as_paragraph(as_i("Table 1"),
  "\nDescriptive Statistics and Intercorrelations Among Study Variables"),
  fp_p = fp_par(text.align = "left"))
ft1 <- italic(ft1, j = c("M", "SD"), part = "header")
ft1 <- align(ft1, j = c("M", "SD", as.character(seq_len(k))), align = "center", part = "all")
ft1 <- align(ft1, j = "Variable", align = "left", part = "all")
ft1 <- add_footer_lines(ft1, values = "p1")
ft1 <- compose(ft1, i = 1, part = "footer", value = as_paragraph(
  as_i("Note. "), "N = 82 for all variables except the Donation Box Task (", as_i("n"), " = 79) due to missing donation data. ",
  "Values below the diagonal are Pearson product-moment correlations computed with pairwise deletion for missing data; the diagonal is not applicable (—)."))
ft1 <- add_footer_lines(ft1, values = "p2")
ft1 <- compose(ft1, i = 2, part = "footer", value = as_paragraph(
  "* ", as_i("p"), " < .05.  ** ", as_i("p"), " < .01.  *** ", as_i("p"), " < .001 (two-tailed)."))
ft1 <- apa_borders(ft1)
ft1 <- autofit(ft1)

## ---------------------------------------------------------------------------
## TABLE 2: Regression models predicting prosocial behavior (H1, H2)
## Organized by outcome (Dictator Game / Donation Box Task), each with Model 1
## (H1: ToM), Model 2 (H2: ToM x Non-positive Count, primary operationalization),
## Model 3 (H2: ToM x Positive Count, complementary operationalization), matching
## the Non-positive-Count-primary ordering used throughout the thesis (Table 3).
## ---------------------------------------------------------------------------
predictor_labels <- c(
  "(Intercept)"         = "Intercept",
  "ToM_c"               = "ToM (centered)",
  "PosCount_c"          = "Positive Count (centered)",
  "NonPosCount_c"       = "Non-positive Count (centered)",
  "ToM_c:PosCount_c"    = "ToM × Positive Count",
  "ToM_c:NonPosCount_c" = "ToM × Non-positive Count"
)

extract_model_block <- function(model, model_label) {
  s <- summary(model)
  co <- s$coefficients
  preds <- rownames(co)
  lbl <- ifelse(preds %in% names(predictor_labels), predictor_labels[preds], preds)
  rows <- data.frame(
    Model = model_label,
    Predictor = lbl,
    b  = mapply(function(bv, pv) b_stars(bv, pv), co[, "Estimate"], co[, "Pr(>|t|)"]),
    SE = fmt_num(co[, "Std. Error"], 2),
    t  = fmt_num(co[, "t value"], 2),
    p  = fmt_p(co[, "Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
  fstat <- s$fstatistic
  df1 <- unname(fstat["numdf"]); df2 <- unname(fstat["dendf"]); Fval <- unname(fstat["value"])
  p_omni <- pf(Fval, df1, df2, lower.tail = FALSE)
  fit_row <- data.frame(
    Model = model_label,
    Predictor = sprintf("Model fit: R² = %s, adj. R² = %s, F(%d, %d) = %s, p %s",
                         fmt_noz(s$r.squared, 2), fmt_noz(s$adj.r.squared, 2),
                         df1, df2, fmt_num(Fval, 2),
                         ifelse(p_omni < .001, "< .001", paste0("= ", fmt_noz(p_omni, 3)))),
    b = "", SE = "", t = "", p = "",
    stringsAsFactors = FALSE
  )
  rbind(rows, fit_row)
}

table2_df <- rbind(
  extract_model_block(h1a, "Dictator Game — Model 1 (H1): ToM"),
  extract_model_block(h2c, "Dictator Game — Model 2 (H2): ToM × Non-positive Count"),
  extract_model_block(h2a, "Dictator Game — Model 3 (H2): ToM × Positive Count"),
  extract_model_block(h1b, "Donation Box Task — Model 1 (H1): ToM"),
  extract_model_block(h2d, "Donation Box Task — Model 2 (H2): ToM × Non-positive Count"),
  extract_model_block(h2b, "Donation Box Task — Model 3 (H2): ToM × Positive Count")
)

## Traceability check: confirm each "Non-positive Count" labelled row in Table 2
## carries h2c/h2d's coefficients (not h2a/h2b's) and vice versa for "Positive
## Count", i.e. the Model 2/Model 3 relabeling above did not scramble which
## numbers are attached to which model.
stopifnot(
  identical(table2_df$b[table2_df$Model == "Dictator Game — Model 2 (H2): ToM × Non-positive Count" &
                         table2_df$Predictor == "ToM × Non-positive Count"],
            b_stars(coef(h2c)["ToM_c:NonPosCount_c"], summary(h2c)$coefficients["ToM_c:NonPosCount_c", "Pr(>|t|)"])),
  identical(table2_df$b[table2_df$Model == "Dictator Game — Model 3 (H2): ToM × Positive Count" &
                         table2_df$Predictor == "ToM × Positive Count"],
            b_stars(coef(h2a)["ToM_c:PosCount_c"], summary(h2a)$coefficients["ToM_c:PosCount_c", "Pr(>|t|)"])),
  identical(table2_df$b[table2_df$Model == "Donation Box Task — Model 2 (H2): ToM × Non-positive Count" &
                         table2_df$Predictor == "ToM × Non-positive Count"],
            b_stars(coef(h2d)["ToM_c:NonPosCount_c"], summary(h2d)$coefficients["ToM_c:NonPosCount_c", "Pr(>|t|)"])),
  identical(table2_df$b[table2_df$Model == "Donation Box Task — Model 3 (H2): ToM × Positive Count" &
                         table2_df$Predictor == "ToM × Positive Count"],
            b_stars(coef(h2b)["ToM_c:PosCount_c"], summary(h2b)$coefficients["ToM_c:PosCount_c", "Pr(>|t|)"]))
)
cat("[CHECK] Table 2 Model 2/Model 3 relabeling verified: Non-positive Count rows still carry h2c/h2d coefficients, Positive Count rows still carry h2a/h2b coefficients -> OK\n")

cat("\n--- Table 2 (console preview) ---\n")
print(table2_df, row.names = FALSE)

t2_grouped <- as_grouped_data(table2_df, groups = "Model")
model_rows <- which(!is.na(t2_grouped$Model))
fit_rows   <- which(!is.na(t2_grouped$Predictor) & grepl("^Model fit:", t2_grouped$Predictor))

# Identify the first model row of each outcome ("panel"), i.e. where the text
# before the em dash changes, so a thicker rule can mark the new DV section
# without repeating the outcome label on every model (as as_grouped_data would
# do if Outcome were passed as a second, nested grouping column).
panel_txt <- sub(" —.*$", "", t2_grouped$Model[model_rows])
new_panel_model_rows <- model_rows[!duplicated(panel_txt)]
panel_divider_rows <- sapply(new_panel_model_rows[-1], function(r) max(fit_rows[fit_rows < r]))

ft2 <- as_flextable(t2_grouped, hide_grouplabel = TRUE)
ft2 <- set_header_labels(ft2, Predictor = "Predictor", b = "b", SE = "SE", t = "t", p = "p")
ft2 <- italic(ft2, j = c("b", "SE", "t", "p"), part = "header")
ft2 <- bold(ft2, i = model_rows, bold = TRUE, part = "body")
ft2 <- bg(ft2, i = model_rows, bg = "#F2F2F2", part = "body")
ft2 <- italic(ft2, i = fit_rows, italic = TRUE, part = "body")
ft2 <- fontsize(ft2, i = fit_rows, size = 9, part = "body")
for (r in fit_rows) ft2 <- merge_at(ft2, i = r, j = 1:5, part = "body")
ft2 <- align(ft2, i = fit_rows, align = "left", part = "body")
ft2 <- align(ft2, j = c("b", "SE", "t", "p"), align = "center", part = "all")
ft2 <- hline(ft2, i = panel_divider_rows, border = fp_border(color = "black", width = 1.5), part = "body")
ft2 <- set_caption(ft2, caption = as_paragraph(as_i("Table 2"),
  "\nRegression Models Predicting Prosocial Behavior from Theory of Mind and Emotional Valence (H1 and H2)"),
  fp_p = fp_par(text.align = "left"))

ft2 <- add_footer_lines(ft2, values = "p1")
ft2 <- compose(ft2, i = 1, part = "footer", value = as_paragraph(
  as_i("Note. "), as_i("b"), " = unstandardized regression coefficient; ", as_i("SE"), " = standard error; ",
  as_i("t"), " = ", as_i("t"), " statistic for ", as_i("b"), "; ", as_i("p"), " = exact two-tailed ", as_i("p"), " value for ", as_i("b"), "."))
ft2 <- add_footer_lines(ft2, values = "p2")
ft2 <- compose(ft2, i = 2, part = "footer", value = as_paragraph(
  "ToM, Positive Count, and Non-positive Count were mean-centered prior to analysis; interaction terms (×) are products of the centered predictors."))
ft2 <- add_footer_lines(ft2, values = "p3")
ft2 <- compose(ft2, i = 3, part = "footer", value = as_paragraph(
  "Standardized coefficients (", as_i("β"), ") are not reported: Positive Count and Non-positive Count are theoretically meaningful raw story counts (range 0–2), and mean-centering (rather than standardization) was used specifically to support interpretation of the interaction terms; per Aiken and West (1991) and Cohen, Cohen, West, and Aiken (2003), standardizing predictors used to form product terms can distort interaction estimates."))
ft2 <- add_footer_lines(ft2, values = "p4")
ft2 <- compose(ft2, i = 4, part = "footer", value = as_paragraph(
  as_i("N"), " = 82 for Dictator Game models; ", as_i("N"), " = 79 for Donation Box Task models (3 participants had missing donation data)."))
ft2 <- add_footer_lines(ft2, values = "p5")
ft2 <- compose(ft2, i = 5, part = "footer", value = as_paragraph(
  "* ", as_i("p"), " < .05.  ** ", as_i("p"), " < .01.  *** ", as_i("p"), " < .001 (two-tailed)."))
ft2 <- apa_borders(ft2)
ft2 <- autofit(ft2)

## ---------------------------------------------------------------------------
## TABLE 3: Regression models predicting Hostile Rumination (H3)
## Model 1 = Non-positive Count (primary operationalization)
## Model 2 = Positive Count (complementary operationalization)
## ---------------------------------------------------------------------------
table3a_df <- rbind(
  extract_model_block(h3_model1_nonpositive, "Model 1: Non-positive Count"),
  extract_model_block(h3_model2_positive, "Model 2: Positive Count")
)

cat("\n--- Table 3 (console preview) ---\n")
print(table3a_df, row.names = FALSE)

t3a_grouped <- as_grouped_data(table3a_df, groups = "Model")
model_rows_3a <- which(!is.na(t3a_grouped$Model))
fit_rows_3a   <- which(!is.na(t3a_grouped$Predictor) & grepl("^Model fit:", t3a_grouped$Predictor))

ft3a <- as_flextable(t3a_grouped, hide_grouplabel = TRUE)
ft3a <- set_header_labels(ft3a, Predictor = "Predictor", b = "b", SE = "SE", t = "t", p = "p")
ft3a <- italic(ft3a, j = c("b", "SE", "t", "p"), part = "header")
ft3a <- bold(ft3a, i = model_rows_3a, bold = TRUE, part = "body")
ft3a <- italic(ft3a, i = fit_rows_3a, italic = TRUE, part = "body")
ft3a <- fontsize(ft3a, i = fit_rows_3a, size = 9, part = "body")
for (r in fit_rows_3a) ft3a <- merge_at(ft3a, i = r, j = 1:5, part = "body")
ft3a <- align(ft3a, i = fit_rows_3a, align = "left", part = "body")
ft3a <- align(ft3a, j = c("b", "SE", "t", "p"), align = "center", part = "all")
ft3a <- set_caption(ft3a, caption = as_paragraph(as_i("Table 3"),
  "\nRegression Models Predicting Hostile Rumination from Emotional Valence (H3)"),
  fp_p = fp_par(text.align = "left"))
ft3a <- add_footer_lines(ft3a, values = "p1")
ft3a <- compose(ft3a, i = 1, part = "footer", value = as_paragraph(
  as_i("Note. "), as_i("b"), " = unstandardized regression coefficient; ", as_i("SE"), " = standard error; ",
  as_i("t"), " = ", as_i("t"), " statistic for ", as_i("b"), "; ", as_i("p"), " = exact two-tailed ", as_i("p"), " value for ", as_i("b"), ". Outcome variable: Hostile Rumination."))
ft3a <- add_footer_lines(ft3a, values = "p2")
ft3a <- compose(ft3a, i = 2, part = "footer", value = as_paragraph(
  "Positive Count and Non-positive Count were mean-centered prior to analysis. ", as_i("N"), " = 82."))
ft3a <- add_footer_lines(ft3a, values = "p3")
ft3a <- compose(ft3a, i = 3, part = "footer", value = as_paragraph(
  "* ", as_i("p"), " < .05.  ** ", as_i("p"), " < .01.  *** ", as_i("p"), " < .001 (two-tailed)."))
ft3a <- apa_borders(ft3a)
ft3a <- autofit(ft3a)

## ---------------------------------------------------------------------------
## TABLE 4: Bootstrapped mediation analyses (H4)
## ---------------------------------------------------------------------------
extract_mediation_row <- function(med_df, outcome_label) {
  g <- function(effect_name) med_df[med_df$Effect == effect_name, ]
  acme  <- g("ACME (indirect: treat -> mediator -> outcome)")
  ade   <- g("ADE (direct: treat -> outcome | mediator)")
  total <- g("Total effect (treat -> outcome)")
  data.frame(
    Outcome  = outcome_label,
    ACME     = b_stars(acme$Estimate, acme$p_value),
    ACME_CI  = paste0("[", fmt_num(acme$CI_2.5, 2), ", ", fmt_num(acme$CI_97.5, 2), "]"),
    ACME_p   = fmt_p(acme$p_value),
    ADE      = b_stars(ade$Estimate, ade$p_value),
    ADE_CI   = paste0("[", fmt_num(ade$CI_2.5, 2), ", ", fmt_num(ade$CI_97.5, 2), "]"),
    ADE_p    = fmt_p(ade$p_value),
    Total    = b_stars(total$Estimate, total$p_value),
    Total_CI = paste0("[", fmt_num(total$CI_2.5, 2), ", ", fmt_num(total$CI_97.5, 2), "]"),
    Total_p  = fmt_p(total$p_value),
    stringsAsFactors = FALSE
  )
}

table3b_df <- rbind(
  extract_mediation_row(med_dg, "Dictator Game"),
  extract_mediation_row(med_don, "Donation Box Task")
)

cat("\n--- Table 4 (console preview) ---\n")
print(table3b_df, row.names = FALSE)

ft3b <- flextable(table3b_df)
ft3b <- set_header_labels(ft3b,
  Outcome = "Outcome", ACME = "b", ACME_CI = "95% CI", ACME_p = "p",
  ADE = "b", ADE_CI = "95% CI", ADE_p = "p",
  Total = "b", Total_CI = "95% CI", Total_p = "p")
ft3b <- add_header_row(ft3b,
  values = c("Outcome", "Indirect Effect (ACME, ab)", "Direct Effect (ADE, c′)", "Total Effect (c)"),
  colwidths = c(1, 3, 3, 3), top = TRUE)
ft3b <- merge_v(ft3b, j = "Outcome", part = "header")
ft3b <- italic(ft3b, j = c("ACME", "ADE", "Total"), part = "header")
ft3b <- italic(ft3b, i = 2, j = c("ACME_p", "ADE_p", "Total_p"), part = "header")
ft3b <- align(ft3b, align = "center", part = "all")
ft3b <- align(ft3b, j = "Outcome", align = "left", part = "all")
ft3b <- set_caption(ft3b, caption = as_paragraph(as_i("Table 4"),
  "\nBootstrapped Mediation Analysis: Non-positive Count → Hostile Rumination → Prosocial Behavior (H4)"),
  fp_p = fp_par(text.align = "left"))

ft3b <- add_footer_lines(ft3b, values = "p1")
ft3b <- compose(ft3b, i = 1, part = "footer", value = as_paragraph(
  as_i("Note. "), "ACME = average causal mediation effect (indirect effect of Non-positive Count on the outcome through Hostile Rumination, ",
  as_i("ab"), "); ADE = average direct effect of Non-positive Count on the outcome independent of Hostile Rumination (", as_i("c′"), "); ",
  "Total Effect = ", as_i("ab"), " + ", as_i("c′"), " (", as_i("c"), "). Non-positive Count (treatment) was mean-centered prior to analysis."))
ft3b <- add_footer_lines(ft3b, values = "p2")
ft3b <- compose(ft3b, i = 2, part = "footer", value = as_paragraph(
  "Estimates, 95% CIs, and ", as_i("p"), " values are based on 1,000 nonparametric percentile bootstrap resamples (Preacher & Hayes, 2004; Imai, Keele, & Tingley, 2010). ",
  "Indirect effects are conventionally interpreted as significant when the 95% CI excludes zero."))
ft3b <- add_footer_lines(ft3b, values = "p3")
ft3b <- compose(ft3b, i = 3, part = "footer", value = as_paragraph(
  "Proportion mediated is not tabulated because it is unstable when the total effect is small and non-significant, as observed here (Hayes, 2018)."))
ft3b <- add_footer_lines(ft3b, values = "p4")
ft3b <- compose(ft3b, i = 4, part = "footer", value = as_paragraph(
  as_i("N"), " = 82 for the Dictator Game model; ", as_i("N"), " = 79 for the Donation Box Task model (listwise deletion for missing donation data)."))
ft3b <- add_footer_lines(ft3b, values = "p5")
ft3b <- compose(ft3b, i = 5, part = "footer", value = as_paragraph(
  "* ", as_i("p"), " < .05.  ** ", as_i("p"), " < .01.  *** ", as_i("p"), " < .001 (two-tailed bootstrap ", as_i("p"), ")."))
ft3b <- apa_borders(ft3b)
ft3b <- autofit(ft3b)

## ---------------------------------------------------------------------------
## TABLE 5: Supplementary analyses (exploratory)
## ---------------------------------------------------------------------------
supp_labels <- c(
  "(Intercept)"         = "Intercept",
  "ConceptRT_z"         = "Conceptual Role-Taking (z)",
  "EmpSens_z"           = "Empathetic Sensitivity (z)",
  "Person_Total_z"      = "Person Perception (z)",
  "Alternative_Total_z" = "Alternative Explanations (z)",
  "Amb_Emot_Total_z"    = "Ambiguous-Toned Emotion Vocabulary (z)"
)
extract_supp_block <- function(model, model_label) {
  s <- summary(model)
  co <- s$coefficients
  preds <- rownames(co)
  lbl <- ifelse(preds %in% names(supp_labels), supp_labels[preds], preds)
  rows <- data.frame(
    Model = model_label, Predictor = lbl,
    b  = mapply(function(bv, pv) b_stars(bv, pv), co[, "Estimate"], co[, "Pr(>|t|)"]),
    SE = fmt_num(co[, "Std. Error"], 2), t = fmt_num(co[, "t value"], 2), p = fmt_p(co[, "Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
  fstat <- s$fstatistic
  df1 <- unname(fstat["numdf"]); df2 <- unname(fstat["dendf"]); Fval <- unname(fstat["value"])
  p_omni <- pf(Fval, df1, df2, lower.tail = FALSE)
  fit_row <- data.frame(
    Model = model_label,
    Predictor = sprintf("Model fit: R² = %s, adj. R² = %s, F(%d, %d) = %s, p %s",
                         fmt_noz(s$r.squared, 2), fmt_noz(s$adj.r.squared, 2), df1, df2, fmt_num(Fval, 2),
                         ifelse(p_omni < .001, "< .001", paste0("= ", fmt_noz(p_omni, 3)))),
    b = "", SE = "", t = "", p = "", stringsAsFactors = FALSE
  )
  rbind(rows, fit_row)
}

table4_df <- rbind(
  extract_supp_block(supp4, "Model 1: Conceptual Role-Taking"),
  extract_supp_block(supp5, "Model 2: Empathetic Sensitivity"),
  extract_supp_block(supp2, "Model 3: Person Perception"),
  extract_supp_block(supp3, "Model 4: Alternative Explanations"),
  extract_supp_block(supp1, "Model 5: Ambiguous-Toned Emotion Vocabulary (Empathetic Sensitivity subcomponent)")
)

cat("\n--- Table 5 (console preview) ---\n")
print(table4_df, row.names = FALSE)

t4_grouped <- as_grouped_data(table4_df, groups = "Model")
model_rows_4 <- which(!is.na(t4_grouped$Model))
fit_rows_4   <- which(!is.na(t4_grouped$Predictor) & grepl("^Model fit:", t4_grouped$Predictor))

ft4 <- as_flextable(t4_grouped, hide_grouplabel = TRUE)
ft4 <- set_header_labels(ft4, Predictor = "Predictor", b = "b", SE = "SE", t = "t", p = "p")
ft4 <- italic(ft4, j = c("b", "SE", "t", "p"), part = "header")
ft4 <- bold(ft4, i = model_rows_4, bold = TRUE, part = "body")
ft4 <- italic(ft4, i = fit_rows_4, italic = TRUE, part = "body")
ft4 <- fontsize(ft4, i = fit_rows_4, size = 9, part = "body")
for (r in fit_rows_4) ft4 <- merge_at(ft4, i = r, j = 1:5, part = "body")
ft4 <- align(ft4, i = fit_rows_4, align = "left", part = "body")
ft4 <- align(ft4, j = c("b", "SE", "t", "p"), align = "center", part = "all")
ft4 <- set_caption(ft4, caption = as_paragraph(as_i("Table 5"),
  "\nExploratory Analyses: Standardized ToM Dimensions and Subcomponents Predicting Hostile Rumination"), fp_p = fp_par(text.align = "left"))
ft4 <- add_footer_lines(ft4, values = "p1")
ft4 <- compose(ft4, i = 1, part = "footer", value = as_paragraph(
  as_i("Note. "), "These analyses are exploratory and were not pre-registered hypotheses. Outcome variable: Hostile Rumination. ",
  "Models 1-4 test the four ToM dimensions comprising the ToM composite used in H1-H4; Model 5 tests Ambiguous-Toned Emotion Vocabulary, a subcomponent score nested within the Empathetic Sensitivity dimension (Model 2), not a fifth independent dimension."))
ft4 <- add_footer_lines(ft4, values = "p2")
ft4 <- compose(ft4, i = 2, part = "footer", value = as_paragraph(
  "Predictors were standardized (", as_i("M"), " = 0, ", as_i("SD"), " = 1) prior to analysis, so ", as_i("b"),
  " reflects the raw-metric change in Hostile Rumination per 1-", as_i("SD"), " increase in the predictor. ",
  as_i("SE"), " = standard error; ", as_i("t"), " = ", as_i("t"), " statistic for ", as_i("b"), "; ", as_i("p"), " = exact two-tailed ", as_i("p"), " value for ", as_i("b"), "."))
ft4 <- add_footer_lines(ft4, values = "p3")
ft4 <- compose(ft4, i = 3, part = "footer", value = as_paragraph(
  as_i("N"), " = 81 for the Conceptual Role-Taking model (1 participant had a missing Conceptual Role-Taking score); ",
  as_i("N"), " = 82 for the Empathetic Sensitivity, Person Perception, and Ambiguous-Toned Emotion Vocabulary models; ", as_i("N"),
  " = 81 for the Alternative Explanations model (1 participant had a missing Alternative Explanations score)."))
ft4 <- add_footer_lines(ft4, values = "p4")
ft4 <- compose(ft4, i = 4, part = "footer", value = as_paragraph(
  "* ", as_i("p"), " < .05.  ** ", as_i("p"), " < .01.  *** ", as_i("p"), " < .001 (two-tailed)."))
ft4 <- apa_borders(ft4)
ft4 <- autofit(ft4)

## ---------------------------------------------------------------------------
## Export all tables to a single Word (.docx) and a single HTML file
## ---------------------------------------------------------------------------
save_as_docx(
  "Table 1" = ft1, "Table 2" = ft2, "Table 3" = ft3a, "Table 4" = ft3b, "Table 5" = ft4,
  path = "APA_Tables_Thesis.docx"
)
save_as_html(
  "Table 1" = ft1, "Table 2" = ft2, "Table 3" = ft3a, "Table 4" = ft3b, "Table 5" = ft4,
  path = "APA_Tables_Thesis.html"
)
cat("\nAPA tables exported to APA_Tables_Thesis.docx and APA_Tables_Thesis.html\n")

hr("END OF SCRIPT")
