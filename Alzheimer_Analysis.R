# OASIS longitudinal data: analysis for the graduation project
#
# How to run:
# 1. Place this script and oasis_longitudinal.xlsx in the same working folder.
# 2. For Excel input, install readxl once: install.packages("readxl")
# 3. Open this file in RStudio and click Source.
#    If the workbook is not found, a file-selection window will open.
#
# Command-line alternative:
# Rscript Alzheimer_Analysis.R oasis_longitudinal.xlsx OASIS_R_Results
#
# The script reads the supplied workbook; it does not download or simulate data.
# All tests are two-sided. Baseline comparisons use one record per participant.
# The outcome is baseline CDR > 0, not the follow-up Group label.
# CDR defines the study groups; it is not a separate predictor in the models.
# Results describe this sample and do not establish causation or future risk.

# 1. Input and output ----------------------------------------------------------
data_file <- "oasis_longitudinal.xlsx"
output_dir <- NULL
args <- commandArgs(trailingOnly = TRUE)
if (!interactive() && length(args) >= 1L) data_file <- args[1L]
if (!interactive() && length(args) >= 2L) output_dir <- args[2L]

if (!file.exists(data_file)) {
  if (interactive()) {
    data_file <- file.choose()
  } else {
    stop("Workbook not found. Supply its full path as the first argument.")
  }
}
data_file <- normalizePath(data_file, winslash = "/", mustWork = TRUE)
extension <- tolower(tools::file_ext(data_file))
if (extension %in% c("xlsx", "xls")) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop('Install the required package first: install.packages("readxl")')
  }
  visits <- as.data.frame(readxl::read_excel(data_file, sheet = 1,
                                            .name_repair = "minimal"))
} else if (extension == "csv") {
  visits <- read.csv(data_file, check.names = FALSE,
                     stringsAsFactors = FALSE, na.strings = c("", "NA"))
} else {
  stop("Select an Excel workbook or a CSV copy of the original visit data.")
}
if (is.null(output_dir)) {
  output_dir <- file.path(dirname(data_file), "OASIS_R_Results")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("The output folder could not be created.")
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
save_csv <- function(x, filename) {
  write.csv(x, file.path(output_dir, filename), row.names = FALSE,
            na = "", fileEncoding = "UTF-8")
}

# 2. Data checks and baseline selection ---------------------------------------
required <- c("Subject ID", "MRI ID", "Group", "Visit", "MR Delay", "M/F",
              "Hand", "Age", "EDUC", "SES", "MMSE", "CDR", "eTIV", "nWBV", "ASF")
if (!all(required %in% names(visits))) {
  stop("Missing columns: ", paste(setdiff(required, names(visits)), collapse = ", "))
}
numeric_columns <- c("Visit", "MR Delay", "Age", "EDUC", "SES", "MMSE",
                     "CDR", "eTIV", "nWBV", "ASF")
if (!all(vapply(visits[numeric_columns], is.numeric, logical(1)))) {
  stop("The measurement columns must contain numeric values.")
}
stopifnot(!anyNA(visits[c("Subject ID", "MRI ID", "Visit", "MR Delay")] ),
          !anyDuplicated(visits$`MRI ID`),
          !anyDuplicated(visits[c("Subject ID", "Visit")]))
visits <- visits[order(visits$`Subject ID`, visits$Visit, visits$`MR Delay`), ]
rownames(visits) <- NULL
baseline <- visits[!duplicated(visits$`Subject ID`), ]
last_visit <- visits[!duplicated(visits$`Subject ID`, fromLast = TRUE), ]
rownames(baseline) <- rownames(last_visit) <- NULL
stopifnot(nrow(visits) == 373L, nrow(baseline) == 150L,
          all(baseline$Visit == 1), all(baseline$`MR Delay` == 0),
          identical(baseline$`Subject ID`, last_visit$`Subject ID`),
          !anyNA(baseline[c("CDR", "M/F", "Age", "EDUC", "nWBV")]),
          all(baseline$`M/F` %in% c("F", "M")),
          all(baseline$CDR %in% c(0, 0.5, 1)),
          all(na.omit(baseline$SES) %in% 1:5))

# Model units: five years older, male versus female, one year of education,
# and a 0.01 lower normalized whole brain volume.
baseline$Dementia <- as.integer(baseline$CDR > 0)
baseline$Male <- as.integer(baseline$`M/F` == "M")
baseline$Age5 <- (baseline$Age - 75) / 5
baseline$Education <- baseline$EDUC - 14
baseline$Lower_nWBV <- (0.75 - baseline$nWBV) / 0.01
stopifnot(sum(baseline$Dementia == 0) == 85L,
          sum(baseline$Dementia == 1) == 65L)

missing_values <- data.frame(
  Variable = required,
  All_visits_missing = colSums(is.na(visits[required])),
  Baseline_missing = colSums(is.na(baseline[required])), row.names = NULL)
save_csv(missing_values, "missing_values.csv")
save_csv(data.frame(Measure = c("Records", "Participants", "CDR_0", "CDR_positive"),
                    Value = c(nrow(visits), nrow(baseline), 85, 65)), "sample_size.csv")
save_csv(as.data.frame(table(Visits = as.integer(table(visits$`Subject ID`)))),
         "visits_per_participant.csv")

# No imputation is used. SES is missing for eight baseline participants.
# This record has Group = Converted but CDR > 0 at its first visit.
group_check <- baseline[baseline$Group == "Converted" & baseline$CDR > 0,
                        c("Subject ID", "Group", "CDR")]
save_csv(group_check, "group_label_check.csv")

# 3. Descriptive statistics ---------------------------------------------------
describe <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) stop("No observed values for a requested summary.")
  data.frame(n = length(x), Mean = mean(x), SD = sd(x), Median = median(x),
             Q1 = unname(quantile(x, 0.25, type = 7)),
             Q3 = unname(quantile(x, 0.75, type = 7)),
             Minimum = min(x), Maximum = max(x))
}
quantitative <- c("Age", "EDUC", "MMSE", "eTIV", "nWBV", "ASF")
all_variables <- c("Age", "EDUC", "SES", "MMSE", "eTIV", "nWBV", "ASF")
descriptive_overall <- do.call(rbind, lapply(quantitative, function(v) {
  cbind(Variable = v, describe(baseline[[v]]))
}))
descriptive_by_group <- do.call(rbind, lapply(all_variables, function(v) {
  do.call(rbind, lapply(0:1, function(g) {
    s <- describe(baseline[[v]][baseline$Dementia == g])
    if (v == "SES") s[c("Mean", "SD")] <- NA_real_
    cbind(Variable = v, Dementia = g, s)
  }))
}))
save_csv(descriptive_overall, "descriptive_overall.csv")
save_csv(descriptive_by_group, "descriptive_by_group.csv")

frequency <- function(x, variable) {
  tab <- table(x, useNA = "ifany")
  data.frame(Variable = variable, Category = names(tab),
             Frequency = as.integer(tab), Percentage = 100 * as.numeric(tab) / sum(tab))
}
sample_profile <- do.call(rbind, list(
  frequency(baseline$`M/F`, "Sex"), frequency(baseline$Dementia, "Baseline status"),
  frequency(baseline$CDR, "CDR"), frequency(baseline$Hand, "Handedness"),
  frequency(ifelse(is.na(baseline$SES), "Missing", "Observed"), "SES availability")))
save_csv(sample_profile, "sample_profile.csv")

ses_distribution <- do.call(rbind, lapply(c("All", "0", "1"), function(g) {
  x <- if (g == "All") baseline$SES else baseline$SES[baseline$Dementia == as.integer(g)]
  observed <- sum(!is.na(x))
  counts <- as.integer(table(factor(x, levels = 1:5)))
  data.frame(Group = g, SES = c(as.character(1:5), "Missing"),
             Frequency = c(counts, sum(is.na(x))),
             Percentage_of_observed = c(100 * counts / observed, NA_real_),
             Observed_denominator = observed)
}))
save_csv(ses_distribution, "ses_distribution.csv")
sex_table <- table(Sex = factor(baseline$`M/F`, levels = c("F", "M")),
                    Dementia = factor(baseline$Dementia, levels = 0:1))
save_csv(as.data.frame(sex_table), "sex_counts.csv")
save_csv(as.data.frame(table(Group = baseline$Group, CDR = baseline$CDR)),
         "group_cdr_counts.csv")
save_csv(data.frame(Pair = "eTIV and ASF", Pearson_r = cor(baseline$eTIV, baseline$ASF)),
         "etiv_asf_correlation.csv")

# 4. Baseline hypothesis tests ------------------------------------------------
# H1 SES; H2 eTIV; H3 nWBV; H4 MMSE; H5 Age; H6 Sex; H11 EDUC.
# ASF is supplementary. All eight p-values form one Holm adjustment family.
# Mean differences and rank effects are clinical group minus nondemented group.
test_row <- function(v, hypothesis) {
  x <- na.omit(baseline[[v]][baseline$Dementia == 1])
  y <- na.omit(baseline[[v]][baseline$Dementia == 0])
  rank_test <- v %in% c("SES", "MMSE")
  if (rank_test) {
    test <- wilcox.test(x, y, alternative = "two.sided", exact = FALSE,
                        correct = TRUE)
    # For two independent samples, R's W equals U for the first sample.
    effect <- 2 * unname(test$statistic) / (length(x) * length(y)) - 1
  } else {
    test <- t.test(x, y, alternative = "two.sided", var.equal = FALSE)
    effect <- mean(x) - mean(y)
  }
  data.frame(Statistical_test = if (rank_test) "Mann-Whitney U" else "Welch t-test",
             Hypothesis = hypothesis, Variable = v, n0 = length(y), n1 = length(x),
             Statistic = unname(test$statistic),
             df = if (rank_test) NA_real_ else unname(test$parameter),
             Effect = effect,
             Effect_measure = if (rank_test) "Rank-biserial correlation" else "Mean difference",
             CI_low = if (rank_test) NA_real_ else test$conf.int[1],
             CI_high = if (rank_test) NA_real_ else test$conf.int[2],
             p_value = test$p.value)
}
baseline_tests <- do.call(rbind, Map(test_row,
  c("SES", "eTIV", "nWBV", "MMSE", "Age", "EDUC", "ASF"),
  c("H1", "H2", "H3", "H4", "H5", "H11", "Supplementary")))

chi_square <- chisq.test(sex_table, correct = FALSE)
stopifnot(min(chi_square$expected) >= 5)
sex_or <- sex_table["M", "1"] * sex_table["F", "0"] /
          (sex_table["M", "0"] * sex_table["F", "1"])
sex_se <- sqrt(sum(1 / sex_table))
sex_result <- data.frame(
  Statistical_test = "Pearson chi-square", Hypothesis = "H6", Variable = "Sex",
  n0 = sum(sex_table[, "0"]), n1 = sum(sex_table[, "1"]),
  Statistic = unname(chi_square$statistic), df = unname(chi_square$parameter),
  Effect = unname(sex_or), Effect_measure = "Odds ratio: male versus female",
  CI_low = unname(exp(log(sex_or) - 1.96 * sex_se)),
  CI_high = unname(exp(log(sex_or) + 1.96 * sex_se)), p_value = chi_square$p.value)
baseline_tests <- rbind(baseline_tests, sex_result)
baseline_tests <- baseline_tests[match(c("H1", "H2", "H3", "H4", "H5", "H6", "H11",
                                         "Supplementary"), baseline_tests$Hypothesis), ]
baseline_tests$p_Holm <- p.adjust(baseline_tests$p_value, method = "holm")
baseline_tests$Decision <- ifelse(baseline_tests$p_Holm < 0.05,
                                  "Reject H0", "Do not reject H0")
rownames(baseline_tests) <- NULL
save_csv(baseline_tests, "baseline_tests.csv")
chi_counts <- as.data.frame(sex_table)
names(chi_counts)[3] <- "Observed"
chi_counts$Expected <- as.vector(chi_square$expected)
save_csv(chi_counts, "chi_square_counts.csv")

# Normality is a supporting check, not an automatic test-selection rule.
shapiro_results <- do.call(rbind, lapply(all_variables, function(v) {
  do.call(rbind, lapply(0:1, function(g) {
    x <- na.omit(baseline[[v]][baseline$Dementia == g])
    s <- shapiro.test(x)
    data.frame(Variable = v, Dementia = g, n = length(x),
               W = unname(s$statistic), p_value = s$p.value)
  }))
}))
rank_sensitivity <- do.call(rbind, lapply(c("Age", "EDUC", "eTIV", "nWBV", "ASF"), function(v) {
  s <- wilcox.test(baseline[[v]][baseline$Dementia == 1],
                   baseline[[v]][baseline$Dementia == 0],
                   alternative = "two.sided", exact = FALSE, correct = TRUE)
  data.frame(Variable = v, U = unname(s$statistic), p_value = s$p.value)
}))
save_csv(shapiro_results, "shapiro_checks.csv")
save_csv(rank_sensitivity, "rank_sensitivity.csv")

# 5. Logistic regression ------------------------------------------------------
# Model 1: demographic characteristics. Model 2: adds lower brain volume.
# No stepwise selection, penalization, or imputation is used.
fit_logit <- function(formula, data) {
  fit <- glm(formula, data = data, family = binomial(link = "logit"),
              na.action = na.fail, control = glm.control(epsilon = 1e-12, maxit = 100))
  if (!fit$converged || anyNA(coef(fit))) stop("A logistic model did not converge.")
  fit
}
model1 <- fit_logit(Dementia ~ Age5 + Male + Education, baseline)
model2 <- fit_logit(Dementia ~ Age5 + Male + Education + Lower_nWBV, baseline)
null_model <- fit_logit(Dementia ~ 1, baseline)
coefficient_table <- function(fit) {
  s <- summary(fit)$coefficients
  data.frame(Term = rownames(s), Beta = s[, 1], SE = s[, 2], z = s[, 3],
             OR = exp(s[, 1]), CI_low = exp(s[, 1] - 1.96 * s[, 2]),
             CI_high = exp(s[, 1] + 1.96 * s[, 2]),
             p_value = s[, 4], row.names = NULL)
}
demographic_coefficients <- coefficient_table(model1)
main_coefficients <- coefficient_table(model2)
save_csv(demographic_coefficients, "demographic_logistic_results.csv")
save_csv(main_coefficients, "logistic_results.csv")
models <- list(Model_1 = model1, Model_2 = model2)
model_fit <- do.call(rbind, lapply(names(models), function(label) {
  fit <- models[[label]]
  ll <- as.numeric(logLik(fit))
  lr <- 2 * (ll - as.numeric(logLik(null_model)))
  df <- length(coef(fit)) - 1
  data.frame(Model = label, n = nobs(fit), Log_likelihood = ll, AIC = AIC(fit),
             LR_vs_intercept = lr, df = df, p_value = pchisq(lr, df, lower.tail = FALSE))
}))
save_csv(model_fit, "model_fit.csv")

# A second numerical fit checks the main model's fitted probabilities.
X <- model.matrix(model2)
y <- baseline$Dementia
negative_loglik <- function(beta) {
  eta <- drop(X %*% beta)
  sum(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta)
}
gradient <- function(beta) drop(crossprod(X, plogis(X %*% beta) - y))
numerical_check <- optim(rep(0, ncol(X)), negative_loglik, gradient,
                         method = "BFGS", control = list(reltol = 1e-12, maxit = 10000))
probability_difference <- max(abs(plogis(drop(X %*% numerical_check$par)) - fitted(model2)))
stopifnot(numerical_check$convergence == 0L, probability_difference < 1e-5)
save_csv(data.frame(Check = "Maximum fitted-probability difference",
                    Value = probability_difference), "numerical_model_check.csv")

# 6. Regression diagnostics and sensitivity analyses --------------------------
predictors <- c("Age5", "Male", "Education", "Lower_nWBV")
vif_results <- do.call(rbind, lapply(predictors, function(v) {
  fit <- lm(reformulate(setdiff(predictors, v), response = v), data = baseline)
  data.frame(Predictor = v, VIF = 1 / (1 - summary(fit)$r.squared))
}))
quadratic_model <- fit_logit(
  Dementia ~ Age5 + Male + Education + Lower_nWBV +
    I(Age5^2) + I(Education^2) + I(Lower_nWBV^2), baseline)
lr_test <- function(smaller, larger, label) {
  lr <- 2 * as.numeric(logLik(larger) - logLik(smaller))
  df <- length(coef(larger)) - length(coef(smaller))
  data.frame(Comparison = label, LR = lr, df = df,
             p_value = pchisq(lr, df, lower.tail = FALSE))
}
nested_tests <- rbind(lr_test(model1, model2, "Add nWBV to Model 1"),
                       lr_test(model2, quadratic_model, "Add squared terms to Model 2"))
save_csv(vif_results, "vif_results.csv")
save_csv(nested_tests, "nested_model_tests.csv")
sensitivity_samples <- list(
  Exclude_OAS2_0131 = baseline[baseline$`Subject ID` != "OAS2_0131", ],
  Exclude_all_Converted = baseline[baseline$Group != "Converted", ])
sensitivity_coefficients <- do.call(rbind, lapply(names(sensitivity_samples), function(label) {
  d <- sensitivity_samples[[label]]
  fit <- fit_logit(formula(model2), d)
  s <- coefficient_table(fit)
  cbind(Sample = label, n = nrow(d), Events = sum(d$Dementia), s[s$Term != "(Intercept)", ])
}))
save_csv(sensitivity_coefficients, "sensitivity_logistic_results.csv")

# 7. Five-fold stratified validation ------------------------------------------
# These participant assignments are the original project's fixed folds,
# generated with random seed 2026. Each fold has 17 CDR=0 and 13 CDR>0 cases.
# Reusing them reproduces the project's validation results across software.
# No outcome probabilities are stored here: every model is fitted below.
study_folds <- list(
  c("OAS2_0005", "OAS2_0007", "OAS2_0013", "OAS2_0022", "OAS2_0026",
    "OAS2_0046", "OAS2_0047", "OAS2_0049", "OAS2_0050", "OAS2_0052",
    "OAS2_0057", "OAS2_0058", "OAS2_0061", "OAS2_0064", "OAS2_0079",
    "OAS2_0088", "OAS2_0089", "OAS2_0094", "OAS2_0096", "OAS2_0106",
    "OAS2_0118", "OAS2_0122", "OAS2_0135", "OAS2_0147", "OAS2_0154",
    "OAS2_0164", "OAS2_0172", "OAS2_0179", "OAS2_0183", "OAS2_0186"),
  c("OAS2_0008", "OAS2_0009", "OAS2_0014", "OAS2_0020", "OAS2_0030",
    "OAS2_0039", "OAS2_0042", "OAS2_0044", "OAS2_0051", "OAS2_0055",
    "OAS2_0060", "OAS2_0078", "OAS2_0085", "OAS2_0103", "OAS2_0113",
    "OAS2_0114", "OAS2_0120", "OAS2_0127", "OAS2_0137", "OAS2_0138",
    "OAS2_0143", "OAS2_0144", "OAS2_0146", "OAS2_0149", "OAS2_0159",
    "OAS2_0165", "OAS2_0169", "OAS2_0171", "OAS2_0175", "OAS2_0178"),
  c("OAS2_0010", "OAS2_0017", "OAS2_0034", "OAS2_0037", "OAS2_0048",
    "OAS2_0053", "OAS2_0054", "OAS2_0062", "OAS2_0063", "OAS2_0066",
    "OAS2_0069", "OAS2_0070", "OAS2_0073", "OAS2_0076", "OAS2_0077",
    "OAS2_0087", "OAS2_0090", "OAS2_0092", "OAS2_0097", "OAS2_0098",
    "OAS2_0104", "OAS2_0105", "OAS2_0111", "OAS2_0116", "OAS2_0119",
    "OAS2_0124", "OAS2_0134", "OAS2_0141", "OAS2_0142", "OAS2_0160"),
  c("OAS2_0001", "OAS2_0002", "OAS2_0016", "OAS2_0018", "OAS2_0023",
    "OAS2_0028", "OAS2_0031", "OAS2_0032", "OAS2_0035", "OAS2_0040",
    "OAS2_0041", "OAS2_0067", "OAS2_0068", "OAS2_0081", "OAS2_0086",
    "OAS2_0091", "OAS2_0101", "OAS2_0102", "OAS2_0112", "OAS2_0121",
    "OAS2_0126", "OAS2_0128", "OAS2_0129", "OAS2_0150", "OAS2_0152",
    "OAS2_0157", "OAS2_0161", "OAS2_0177", "OAS2_0184", "OAS2_0185"),
  c("OAS2_0004", "OAS2_0012", "OAS2_0021", "OAS2_0027", "OAS2_0029",
    "OAS2_0036", "OAS2_0043", "OAS2_0045", "OAS2_0056", "OAS2_0071",
    "OAS2_0075", "OAS2_0080", "OAS2_0095", "OAS2_0099", "OAS2_0100",
    "OAS2_0108", "OAS2_0109", "OAS2_0117", "OAS2_0131", "OAS2_0133",
    "OAS2_0139", "OAS2_0140", "OAS2_0145", "OAS2_0156", "OAS2_0158",
    "OAS2_0162", "OAS2_0174", "OAS2_0176", "OAS2_0181", "OAS2_0182")
)
fold_map <- data.frame(Subject_ID = unlist(study_folds, use.names = FALSE),
                        Fold = rep(seq_along(study_folds), lengths(study_folds)))
stopifnot(!anyDuplicated(fold_map$Subject_ID),
          setequal(baseline$`Subject ID`, fold_map$Subject_ID))
baseline$CV_fold <- fold_map$Fold[match(baseline$`Subject ID`, fold_map$Subject_ID)]
fold_counts <- table(Fold = baseline$CV_fold, Dementia = baseline$Dementia)
stopifnot(all(fold_counts[, "0"] == 17L), all(fold_counts[, "1"] == 13L))
save_csv(as.data.frame(fold_counts), "cv_fold_counts.csv")

cv_predictions <- data.frame(Subject_ID = baseline$`Subject ID`, Dementia = y,
                             Fold = baseline$CV_fold)
for (label in names(models)) {
  probabilities <- rep(NA_real_, nrow(baseline))
  for (fold in 1:5) {
    test_rows <- baseline$CV_fold == fold
    fit <- fit_logit(formula(models[[label]]), baseline[!test_rows, ])
    probabilities[test_rows] <- predict(fit, newdata = baseline[test_rows, ], type = "response")
  }
  stopifnot(!anyNA(probabilities), all(probabilities >= 0 & probabilities <= 1))
  cv_predictions[[label]] <- probabilities
}

# AUC is computed from average ranks, giving half credit for tied scores.
# Accuracy, sensitivity and specificity are proportions; multiply by 100 for %.
performance <- function(observed, probability) {
  positive <- observed == 1
  predicted <- probability >= 0.50
  tp <- sum(positive & predicted)
  tn <- sum(!positive & !predicted)
  fp <- sum(!positive & predicted)
  fn <- sum(positive & !predicted)
  n1 <- sum(positive)
  n0 <- sum(!positive)
  auc <- (sum(rank(probability, ties.method = "average")[positive]) -
            n1 * (n1 + 1) / 2) / (n1 * n0)
  data.frame(AUC = auc, Accuracy = (tp + tn) / length(observed),
             Sensitivity = tp / (tp + fn), Specificity = tn / (tn + fp),
             Brier_score = mean((probability - observed)^2),
             TN = tn, FP = fp, FN = fn, TP = tp)
}
classification_metrics <- do.call(rbind, lapply(names(models), function(label) {
  rbind(cbind(Model = label, Evaluation = "Fitted sample", performance(y, fitted(models[[label]]))),
        cbind(Model = label, Evaluation = "Five-fold validation", performance(y, cv_predictions[[label]])))
}))
baseline$CV_probability <- cv_predictions$Model_2
cv_confusion <- table(Observed = factor(y, levels = 0:1),
                       Predicted = factor(as.integer(cv_predictions$Model_2 >= 0.5), levels = 0:1))
save_csv(classification_metrics, "classification_metrics.csv")
save_csv(cv_predictions, "cv_predictions.csv")
save_csv(as.data.frame(cv_confusion), "cv_confusion_matrix.csv")
save_csv(baseline, "baseline_data.csv")

# 8. First-to-last visit changes ----------------------------------------------
# Pair by participant ID; missing endpoints are removed only for that measure.
# The exact sign test compares decreases with increases, excluding unchanged
# pairs. Changes are last minus first, not annual rates of change.
paired_data <- data.frame(Subject_ID = baseline$`Subject ID`, Dementia_baseline = y,
                          Followup_years = (last_visit$`MR Delay` - baseline$`MR Delay`) / 365.25)
paired_results <- list()
paired_summaries <- list()
for (v in c("nWBV", "MMSE")) {
  first <- baseline[[v]]
  last <- last_visit[[v]]
  change <- round(last - first, digits = 6)
  complete <- complete.cases(first, last)
  delta <- change[complete]
  decreases <- sum(delta < 0)
  increases <- sum(delta > 0)
  unchanged <- sum(delta == 0)
  informative <- decreases + increases
  p <- if (informative > 0) binom.test(decreases, informative, p = 0.5,
                                       alternative = "two.sided")$p.value else NA_real_
  paired_results[[v]] <- data.frame(
    Statistical_test = "Exact paired sign test", Variable = v, Pairs = length(delta),
    Decrease = decreases, Increase = increases, Unchanged = unchanged,
    Informative_pairs = informative, Median_change = median(delta),
    Q1_change = unname(quantile(delta, 0.25, type = 7)),
    Q3_change = unname(quantile(delta, 0.75, type = 7)), p_value = p)
  paired_summaries[[v]] <- rbind(
    cbind(Variable = v, Measurement = "First", describe(first[complete])),
    cbind(Variable = v, Measurement = "Last", describe(last[complete])),
    cbind(Variable = v, Measurement = "Change", describe(delta)))
  paired_data[[paste0(v, "_first")]] <- first
  paired_data[[paste0(v, "_last")]] <- last
  paired_data[[paste0(v, "_change")]] <- change
}
paired_tests <- do.call(rbind, paired_results)
paired_tests$p_Holm <- p.adjust(paired_tests$p_value, method = "holm")
paired_descriptive <- do.call(rbind, paired_summaries)
save_csv(paired_tests, "paired_tests.csv")
save_csv(paired_descriptive, "paired_descriptive.csv")
save_csv(paired_data, "paired_data.csv")
save_csv(describe(paired_data$Followup_years), "followup_summary.csv")
save_csv(as.data.frame(table(First_CDR = baseline$CDR, Last_CDR = last_visit$CDR)),
         "cdr_transitions.csv")

# 9. Figures -----------------------------------------------------------------
# The figures use the original observations. PNG output is saved at 300 dpi.
group_colors <- c("#70869B", "#C58C69")
group_labels <- c("CDR = 0", "CDR > 0")
open_figure <- function(filename, width = 8, height = 4) {
  png(file.path(output_dir, filename), width = width, height = height,
      units = "in", res = 300, bg = "white")
  par(mar = c(4.2, 4.4, 2.1, 1), mgp = c(2.8, 0.8, 0), las = 1, bty = "l")
}
box_panels <- function(variables, axis_labels, filename) {
  open_figure(filename)
  on.exit(dev.off())
  par(mfrow = c(1, 2))
  set.seed(2026)
  for (j in seq_along(variables)) {
    values <- lapply(0:1, function(g) na.omit(baseline[[variables[j]]][y == g]))
    boxplot(values, names = group_labels, col = adjustcolor(group_colors, alpha.f = 0.45),
            border = group_colors, outline = FALSE, ylab = axis_labels[j],
            main = variables[j], boxwex = 0.45, ylim = range(unlist(values)))
    for (g in 1:2) {
      points(g + runif(length(values[[g]]), -0.12, 0.12), values[[g]],
             pch = 16, cex = 0.45, col = adjustcolor(group_colors[g], alpha.f = 0.65))
    }
  }
}
box_panels(c("Age", "EDUC"), c("Age in years", "Years of education"), "02_age_education.png")
box_panels(c("nWBV", "MMSE"), c("Normalized whole brain volume", "MMSE score"), "03_cognition_brain.png")
box_panels(c("eTIV", "ASF"), c("Estimated intracranial volume (cm^3)", "Atlas scaling factor"),
           "04_intracranial_scaling.png")

open_figure("01_sample_profile.png")
par(mfrow = c(1, 2))
cdr_counts <- table(factor(baseline$CDR, levels = c(0, 0.5, 1)))
bars <- barplot(cdr_counts, names.arg = c("CDR = 0", "CDR = 0.5", "CDR = 1"),
                 col = c(group_colors, "#9D6A50"), border = NA,
                 ylim = c(0, 110), ylab = "Participants", main = "Baseline CDR")
text(bars, cdr_counts + 7, labels = sprintf("%d (%.1f%%)", cdr_counts, 100 * cdr_counts / sum(cdr_counts)),
      cex = 0.75)
sex_pct <- t(prop.table(sex_table, margin = 2) * 100)
bars <- barplot(sex_pct, beside = TRUE, names.arg = c("Women", "Men"),
                 col = group_colors, border = NA, ylim = c(0, 110),
                 ylab = "Percentage within CDR group", main = "Sex")
text(bars, sex_pct + 4, labels = sprintf("%.1f%%", sex_pct), cex = 0.8)
legend("topright", legend = group_labels, fill = group_colors, bty = "n", cex = 0.75)
dev.off()

open_figure("05_ses_distribution.png", width = 7, height = 4)
ses_counts <- table(Dementia = factor(y, levels = 0:1), SES = factor(baseline$SES, levels = 1:5))
ses_pct <- prop.table(ses_counts, margin = 1) * 100
bars <- barplot(ses_pct, beside = TRUE, col = group_colors, border = NA,
                 names.arg = c("1 (highest)", "2", "3", "4", "5 (lowest)"),
                 ylim = c(0, 46), xlab = "SES category", ylab = "Percentage of observed SES values")
text(bars, ses_pct + 2, labels = sprintf("%.1f", ses_pct), cex = 0.8)
legend("topright", legend = paste0(group_labels, " (n = ", rowSums(ses_counts), ")"),
        fill = group_colors, bty = "n", cex = 0.85)
dev.off()

roc_points <- function(observed, probability) {
  ordering <- order(probability, decreasing = TRUE)
  scores <- probability[ordering]
  outcome <- observed[ordering]
  ends <- c(which(diff(scores) != 0), length(scores))
  data.frame(FPR = c(0, cumsum(outcome == 0)[ends] / sum(outcome == 0)),
              TPR = c(0, cumsum(outcome == 1)[ends] / sum(outcome == 1)))
}
open_figure("06_cv_roc.png", width = 6, height = 5)
plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i",
      xlab = "False positive rate", ylab = "True positive rate", main = "Five-fold validation")
abline(0, 1, col = "grey65", lty = 2)
roc_colors <- c("#9B948B", "#315E80")
for (j in seq_along(models)) {
  roc <- roc_points(y, cv_predictions[[names(models)[j]]])
  lines(roc$FPR, roc$TPR, col = roc_colors[j], lwd = 2)
}
auc_values <- vapply(names(models), function(label) performance(y, cv_predictions[[label]])$AUC, numeric(1))
legend("bottomright", legend = paste0(c("Model 1", "Model 2"), ": AUC = ", sprintf("%.3f", auc_values)),
        col = roc_colors, lwd = 2, bty = "n", cex = 0.85)
dev.off()

open_figure("07_paired_direction.png", width = 7, height = 4)
par(mar = c(4.2, 7.5, 2.1, 1))
direction_counts <- t(as.matrix(paired_tests[, c("Decrease", "Increase", "Unchanged")]))
direction_pct <- prop.table(direction_counts, margin = 2) * 100
direction_colors <- c("#315E80", "#C58C69", "#C7C7C7")
bar_centres <- barplot(direction_pct, horiz = TRUE, col = direction_colors, border = NA,
                       names.arg = paste0(paired_tests$Variable, " (", paired_tests$Pairs, " pairs)"),
                       xlim = c(0, 100), xlab = "Percentage of complete pairs")
for (j in seq_len(ncol(direction_pct))) {
  left <- 0
  for (i in seq_len(nrow(direction_pct))) {
    width <- direction_pct[i, j]
    if (width > 6) text(left + width / 2, bar_centres[j],
                        labels = sprintf("%d (%.1f%%)", direction_counts[i, j], width),
                        col = if (i == 1) "white" else "black", cex = 0.8)
    left <- left + width
  }
}
legend("top", inset = c(0, -0.13), xpd = NA, legend = rownames(direction_pct),
        fill = direction_colors, horiz = TRUE, bty = "n", cex = 0.8)
dev.off()

# 10. Display the main results and record software versions --------------------
print(baseline_tests, row.names = FALSE)
print(main_coefficients, row.names = FALSE)
print(classification_metrics, row.names = FALSE)
print(paired_tests, row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
cat("\nAnalysis completed. Tables and figures are in:\n", output_dir, "\n")R.