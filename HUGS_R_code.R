suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(gt)
  library(gtsummary)
  library(broom)
})

DATA_FILE <- "HUGS_pseudonymized.xlsx"
OUT_DIR <- "."

raw <- readxl::read_excel(DATA_FILE, sheet = "Data")

dat <- raw %>%
  transmute(
    hugs_id = hugs_id,
    arm = factor(arm, levels = c("PPL", "SG")),
    centre = factor(centre, levels = c("BCH", "BJN", "LRB", "SLS", "LMR")),
    age = as.numeric(age),
    sex = factor(sex, levels = c("Female", "Male")),
    dfasm = factor(dfasm, levels = c("DFASM1", "DFASM2", "DFASM3")),
    dfgsm_ineligible = ifelse(is.na(dfgsm_ineligible), FALSE, as.logical(dfgsm_ineligible)),
    d4 = factor(ifelse(is.na(dfasm), NA_character_,
                       ifelse(dfasm == "DFASM3", "Yes", "No")),
                levels = c("No", "Yes")),
    interval_days = as.numeric(interval_days),
    note17 = as.numeric(note17),
    note12 = as.numeric(note12),
    note5 = as.numeric(note5),
    qcm10 = as.numeric(qcm10),
    tcs = as.numeric(tcs),
    sat1 = as.numeric(sat1),
    sat2 = as.numeric(sat2),
    sat3 = as.numeric(sat3),
    sat4 = as.numeric(sat4),
    sat5 = as.numeric(sat5),
    sat6 = as.numeric(sat6),
    sat_mean = as.numeric(sat_mean),
    sat_ge4 = factor(sat_ge4, levels = c("No", "Yes"))
  )

itt <- dat %>% filter(!is.na(arm), !is.na(note17))

pp <- itt %>%
  filter(!is.na(note12), !is.na(sat_mean),
         is.na(interval_days) | interval_days >= 0)

pp_excluded <- itt %>%
  anti_join(pp, by = "hugs_id") %>%
  mutate(reason = case_when(
    is.na(note12) ~ "OSCE clinical aptitude score (/12) missing",
    is.na(sat_mean) ~ "Satisfaction entirely missing",
    !is.na(interval_days) & interval_days < 0 ~
      "Educational tool after the OSCE (negative interval)",
    TRUE ~ "Other"
  ))

fmt_p <- function(p) {
  ifelse(is.na(p), "-", ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
}

zap0 <- function(x) ifelse(!is.na(x) & abs(x) < 0.005, 0, x)

fmt_est_ci <- function(e, lo, hi) {
  ifelse(is.na(e), "-", sprintf("%+.2f (%.2f to %.2f)", zap0(e), zap0(lo), zap0(hi)))
}

fmt_n_pct <- function(x, level) {
  x <- x[!is.na(x)]
  sprintf("%d (%.1f%%)", sum(x == level), 100 * sum(x == level) / length(x))
}

skewness <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3) return(NA_real_)
  mean((x - mean(x))^3) / stats::sd(x)^3
}

rule_decision <- function(x1, x2) {
  n1 <- sum(!is.na(x1))
  n2 <- sum(!is.na(x2))
  s1 <- skewness(x1[!is.na(x1)])
  s2 <- skewness(x2[!is.na(x2)])
  if (n1 >= 30 && n2 >= 30 && abs(s1) < 1 && abs(s2) < 1) "Welch" else "Wilcoxon"
}

disp_q <- function(x, test) {
  x <- x[!is.na(x)]
  if (test == "Welch") {
    sprintf("%.2f (%.2f)", mean(x), stats::sd(x))
  } else {
    sprintf("%.2f [%.2f; %.2f]", median(x),
            unname(quantile(x, .25, type = 2)), unname(quantile(x, .75, type = 2)))
  }
}

save_gt <- function(gt_object, filename) {
  if (!inherits(gt_object, "gt_tbl")) gt_object <- gtsummary::as_gt(gt_object)
  gt::gtsave(gt_object, filename = file.path(OUT_DIR, filename), autonum = FALSE)
}

stat_age <- if (rule_decision(itt$age[itt$arm == "PPL"],
                              itt$age[itt$arm == "SG"]) == "Welch") {
  "{mean} ({sd})"
} else {
  "{median} [{p25}; {p75}]"
}

tbl1 <- itt %>%
  mutate(dfasm = factor(dfasm, levels = c("DFASM1", "DFASM2", "DFASM3"),
                        labels = c("4th (DFASM1)", "5th (DFASM2)", "6th (DFASM3)"))) %>%
  select(age, sex, centre, dfasm, interval_days, arm) %>%
  gtsummary::tbl_summary(
    by = arm,
    statistic = list(
      age ~ stat_age,
      interval_days ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    ),
    digits = list(age ~ 1, interval_days ~ 1),
    label = list(
      age = "Age (years)",
      sex = "Sex",
      centre = "Centre",
      dfasm = "Year of medical school",
      interval_days = "Training-to-OSCE interval (days)"
    ),
    missing = "no"
  ) %>%
  gtsummary::add_overall(last = FALSE) %>%
  gtsummary::modify_header(label = "**Characteristic**",
                           all_stat_cols() ~ "**{level}** (N = {n})")

perf_defs <- c(note17 = "OSCE total score (/17)",
               note12 = "OSCE clinical aptitude (/12)",
               note5 = "OSCE communication and attitudes (/5)",
               qcm10 = "MCQ score (/10)",
               tcs = "SCT score (/1)")

perf_row <- function(var, label) {
  x1 <- itt[[var]][itt$arm == "PPL"]
  x1 <- x1[!is.na(x1)]
  x2 <- itt[[var]][itt$arm == "SG"]
  x2 <- x2[!is.na(x2)]
  test <- rule_decision(x1, x2)
  if (test == "Welch") {
    tt <- stats::t.test(x2, x1, var.equal = FALSE)
    est <- unname(tt$estimate[1] - tt$estimate[2])
    lo <- tt$conf.int[1]
    hi <- tt$conf.int[2]
    p <- tt$p.value
  } else {
    wt <- suppressWarnings(stats::wilcox.test(x2, x1, conf.int = TRUE, exact = FALSE))
    est <- unname(wt$estimate)
    lo <- wt$conf.int[1]
    hi <- wt$conf.int[2]
    p <- wt$p.value
  }
  tibble(outcome = label, var = var, test = test,
         overall = disp_q(c(x1, x2), test),
         ppl = disp_q(x1, test), sg = disp_q(x2, test),
         est = est, lo = lo, hi = hi, p = p)
}

tbl2_df <- imap_dfr(perf_defs, function(label, var) perf_row(var, label))
tbl2_df$p_holm <- NA_real_
tbl2_df$p_holm[tbl2_df$var != "note17"] <- p.adjust(tbl2_df$p[tbl2_df$var != "note17"],
                                                   method = "holm")

tbl2_gt <- tbl2_df %>%
  transmute(
    Outcome = outcome,
    Overall = overall,
    PPL = ppl,
    SG = sg,
    `Estimate, SG – PPL (95% CI)` = fmt_est_ci(est, lo, hi),
    p = paste0(fmt_p(p), ifelse(test == "Welch", "\u00b9", "\u00b2")),
    `p (Holm-adjusted)` = ifelse(var == "note17", "-", fmt_p(p_holm))
  ) %>%
  gt::gt() %>%
  gt::cols_label(
    Overall = md(paste0("Overall<br>(n = ", nrow(itt), ")")),
    PPL = md(paste0("PPL<br>(n = ", sum(itt$arm == "PPL"), ")")),
    SG = md(paste0("SG<br>(n = ", sum(itt$arm == "SG"), ")"))
  ) %>%
  gt::cols_align(align = "center", columns = 1) %>%
  gt::tab_header(
    title = "Table 2. OSCE, MCQ and SCT ratings in the whole population and between groups"
  ) %>%
  gt::tab_source_note(
    source_note = paste(
      "\u00b9 Welch's t-test; \u00b2 Wilcoxon rank-sum test.",
      "Holm-adjusted p values for exploratory outcomes; the primary outcome is unadjusted.",
      "Data are mean (SD) or median [Q1; Q3] according to the distribution of each outcome.",
      "Estimates are SG \u2212 PPL with 95% CI (mean difference, or Hodges-Lehmann shift for \u00b2 outcomes);",
      "the Hodges-Lehmann confidence interval for the SCT score is degenerate because of heavy ties."
    )
  )

model_dat <- itt %>%
  filter(!is.na(centre), !is.na(d4)) %>%
  mutate(centre = droplevels(centre))

fit_primary <- lm(note17 ~ arm + d4 + centre, data = model_dat)

term_labels <- c("(Intercept)" = "Intercept",
                 "armSG" = "Arm: serious game vs PowerPoint lecture",
                 "d4Yes" = "Year of medical school: DFASM3 vs below",
                 "centreBJN" = "Centre: BJN vs BCH",
                 "centreLRB" = "Centre: LRB vs BCH",
                 "centreSLS" = "Centre: SLS vs BCH",
                 "centreLMR" = "Centre: LMR vs BCH")

tbl3_anova <- broom::tidy(fit_primary, conf.int = TRUE) %>%
  select(-std.error) %>%
  mutate(term_label = unname(term_labels[term])) %>%
  transmute(
    Term = term_label,
    Estimate = ifelse(term == "(Intercept)", sprintf("%.2f", estimate),
                      sprintf("%+.2f", zap0(estimate))),
    `95% CI` = sprintf("%.2f to %.2f", zap0(conf.low), zap0(conf.high)),
    p = fmt_p(p.value)
  ) %>%
  gt::gt() %>%
  gt::tab_header(
    title = "Table 3. Primary outcome: ANCOVA (OSCE total score, /17)",
    subtitle = paste(
      "OSCE total score as a function of arm, year of medical school (DFASM3 vs below)",
      "and centre (fixed effect). Reference levels are the PowerPoint lecture, DFASM1-2",
      "and BCH; each estimate is the adjusted difference from its reference."
    )
  ) %>%
  gt::tab_source_note(
    source_note = md(sprintf(
      paste("*The model was fitted on n = %d of the %d randomised students who attended the OSCE%s; R\u00b2 = %.3f, adjusted R\u00b2 = %.3f.*"),
      nobs(fit_primary), nrow(itt),
      if (sum(is.na(itt$centre)) == 0) "" else " (one or more students could not be assigned to a centre)",
      summary(fit_primary)$r.squared, summary(fit_primary)$adj.r.squared))
  )

sat_items <- c(sat1 = "Q1. Playful nature of the training",
               sat2 = "Q2. Overall quality of the training",
               sat3 = "Q3. Quality of skills acquired",
               sat4 = "Q4. Clarity of information provided",
               sat5 = "Q5. Improvement of skills after training",
               sat6 = "Q6. Interest in pursuing further courses using the same method")

sat_item_row <- function(var, label) {
  tab <- table(factor(itt[[var]], levels = 1:5), itt$arm)
  tibble(var = var, item = label,
         p = tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_))
}

sat_ge4_tab <- table(itt$sat_ge4, itt$arm)

sat_ge4_p <- tryCatch(fisher.test(sat_ge4_tab)$p.value, error = function(e) NA_real_)

sat_items_df <- imap_dfr(sat_items, ~ sat_item_row(.y, .x))
sat_family_holm <- p.adjust(c(sat_items_df$p, sat_ge4_p), method = "holm")
sat_items_df$p_holm <- sat_family_holm[seq_len(nrow(sat_items_df))]
sat_ge4_holm <- sat_family_holm[nrow(sat_items_df) + 1]

x1_sat <- itt$sat_mean[itt$arm == "PPL"]
x2_sat <- itt$sat_mean[itt$arm == "SG"]
sat_global_test <- rule_decision(x1_sat, x2_sat)
sat_global_p <- if (sat_global_test == "Welch") {
  stats::t.test(x2_sat, x1_sat, var.equal = FALSE)$p.value
} else {
  suppressWarnings(stats::wilcox.test(x2_sat, x1_sat, conf.int = TRUE,
                                      exact = FALSE))$p.value
}

sat_lvl_likert <- c("very dissatisfied (1)", "dissatisfied (2)",
                    "neither satisfied nor dissatisfied (3)", "satisfied (4)",
                    "very satisfied (5)")
sat_lvl_intent <- c("absolutely not (1)", "rather disagree (2)",
                    "no opinion (3)", "rather agree (4)", "totally agree (5)")
sat_s5_labels <- c(sat1 = "Q1. Playful nature of training",
                   sat2 = "Q2. Overall training quality",
                   sat3 = "Q3. Quality of the skills provided",
                   sat4 = "Q4. Clarity of the information provided",
                   sat5 = "Q5. Improving your skills after training",
                   sat6 = "Q6. Would you like to take further courses using this teaching method?")

sat_s5_items <- imap_dfr(sat_s5_labels, function(lab, var) {
  lv <- if (var == "sat6") sat_lvl_intent else sat_lvl_likert
  tibble(
    item = c(lab, paste0("\u00a0\u00a0", lv)),
    overall = c("", map_chr(1:5, ~ fmt_n_pct(itt[[var]], .x))),
    ppl = c("", map_chr(1:5, ~ fmt_n_pct(itt[[var]][itt$arm == "PPL"], .x))),
    sg = c("", map_chr(1:5, ~ fmt_n_pct(itt[[var]][itt$arm == "SG"], .x))),
    p = c(fmt_p(sat_items_df$p_holm[match(var, sat_items_df$var)]), rep("", 5)),
    mark = c("B", rep("", 5)),
    bold = c(TRUE, rep(FALSE, 5))
  )
})

sat_n <- c(overall = sum(!is.na(itt$sat_mean)),
           PPL = sum(!is.na(itt$sat_mean[itt$arm == "PPL"])),
           SG = sum(!is.na(itt$sat_mean[itt$arm == "SG"])))

sat_s5_tbl <- bind_rows(
  tibble(item = "Global satisfaction score",
         overall = disp_q(itt$sat_mean, sat_global_test),
         ppl = disp_q(itt$sat_mean[itt$arm == "PPL"], sat_global_test),
         sg = disp_q(itt$sat_mean[itt$arm == "SG"], sat_global_test),
         p = fmt_p(sat_global_p), mark = "A", bold = FALSE),
  tibble(item = "Satisfaction \u2265 4",
         overall = sprintf("%d (%.1f%%)", sum(sat_ge4_tab["Yes", ]),
                           100 * sum(sat_ge4_tab["Yes", ]) / sum(sat_ge4_tab)),
         ppl = sprintf("%d (%.1f%%)", sat_ge4_tab["Yes", "PPL"],
                       100 * sat_ge4_tab["Yes", "PPL"] / sum(sat_ge4_tab[, "PPL"])),
         sg = sprintf("%d (%.1f%%)", sat_ge4_tab["Yes", "SG"],
                      100 * sat_ge4_tab["Yes", "SG"] / sum(sat_ge4_tab[, "SG"])),
         p = fmt_p(sat_ge4_holm), mark = "B", bold = FALSE),
  sat_s5_items
)

tblS1_gt <- sat_s5_tbl %>%
  select(item, overall, ppl, sg, p) %>%
  gt::gt() %>%
  gt::cols_label(
    item = "Satisfaction",
    overall = paste0("Overall N = ", sat_n["overall"]),
    ppl = paste0("PPL N = ", sat_n["PPL"]),
    sg = paste0("SG N = ", sat_n["SG"]),
    p = "p-value"
  ) %>%
  gt::cols_align(align = "center", columns = c(overall, ppl, sg, p)) %>%
  gt::tab_style(
    style = gt::cell_text(weight = "bold"),
    locations = gt::cells_body(columns = item, rows = which(sat_s5_tbl$bold))
  ) %>%
  gt::opt_footnote_marks(marks = c("1", "A", "B")) %>%
  gt::tab_footnote(
    footnote = "Median [Q1; Q3]; n (%)",
    locations = gt::cells_column_labels(columns = c(overall, ppl, sg))
  ) %>%
  gt::tab_footnote(
    footnote = "Wilcoxon rank-sum test (global score, confirmatory outcome, unadjusted)",
    locations = gt::cells_body(columns = p, rows = which(sat_s5_tbl$mark == "A"))
  ) %>%
  gt::tab_footnote(
    footnote = paste("Fisher's exact test (dichotomised score and items),",
                     "Holm-adjusted over the seven exploratory tests.",
                     "PPL: PowerPoint lecture, SG: serious game."),
    locations = gt::cells_body(columns = p, rows = which(sat_s5_tbl$mark == "B"))
  )

x_ppl <- itt$note17[itt$arm == "PPL"]
x_ppl <- x_ppl[!is.na(x_ppl)]
x_sg <- itt$note17[itt$arm == "SG"]
x_sg <- x_sg[!is.na(x_sg)]
n_miss_ppl <- sum(dat$arm == "PPL" & is.na(dat$note17), na.rm = TRUE)
n_miss_sg <- sum(dat$arm == "SG" & is.na(dat$note17), na.rm = TRUE)

welch_on <- function(ppl_val, sg_val) {
  a <- c(x_ppl, rep(ppl_val, n_miss_ppl))
  b <- c(x_sg, rep(sg_val, n_miss_sg))
  tt <- stats::t.test(b, a, var.equal = FALSE)
  tibble(est = unname(tt$estimate[1] - tt$estimate[2]),
         lo = tt$conf.int[1], hi = tt$conf.int[2], p = tt$p.value)
}

tt_ref <- stats::t.test(x_sg, x_ppl, var.equal = FALSE)

ref_row <- tibble(scenario = "Observed data (all randomised students who attended the OSCE)",
                  n = length(x_ppl) + length(x_sg),
                  est = unname(tt_ref$estimate[1] - tt_ref$estimate[2]),
                  lo = tt_ref$conf.int[1], hi = tt_ref$conf.int[2],
                  p = tt_ref$p.value)

tt_complete <- stats::t.test(pp$note17[pp$arm == "SG"], pp$note17[pp$arm == "PPL"],
                             var.equal = FALSE)

complete_row <- tibble(
  scenario = sprintf("Complete-data population: all scores available and no protocol deviation (n = %d)",
                     nrow(pp)),
  n = nrow(pp),
  est = unname(tt_complete$estimate[1] - tt_complete$estimate[2]),
  lo = tt_complete$conf.int[1], hi = tt_complete$conf.int[2],
  p = tt_complete$p.value)

scen_row <- function(label, ppl_val, sg_val) {
  bind_cols(tibble(scenario = label,
                   n = length(x_ppl) + length(x_sg) + n_miss_ppl + n_miss_sg),
            welch_on(ppl_val, sg_val))
}

grid_vals <- seq(0, 17, 0.25)

tip_ppl_df <- purrr::map_dfr(grid_vals, function(m)
  bind_cols(tibble(assumed = m),
            welch_on(m, mean(x_sg))))
tip_sg_df <- purrr::map_dfr(grid_vals, function(m)
  bind_cols(tibble(assumed = m),
            welch_on(mean(x_ppl), m)))

tipping_ppl <- if (any(tip_ppl_df$p < 0.05)) max(tip_ppl_df$assumed[tip_ppl_df$p < 0.05]) else NA_real_
tipping_sg <- if (any(tip_sg_df$p < 0.05)) min(tip_sg_df$assumed[tip_sg_df$p < 0.05]) else NA_real_

miss_scen <- bind_rows(
  ref_row,
  complete_row,
  scen_row(sprintf("Extreme scenario favourable to the serious game (PPL missing given %.2f/17, their lowest observed score; SG missing given %.2f/17, their highest)",
                   min(x_ppl), max(x_sg)),
           min(x_ppl), max(x_sg)),
  scen_row(sprintf("Extreme scenario favourable to the PowerPoint lecture (PPL missing given %.2f/17, their highest observed score; SG missing given %.2f/17, their lowest)",
                   max(x_ppl), min(x_sg)),
           max(x_ppl), min(x_sg))
)

miss_gt <- miss_scen %>%
  transmute(
    Scenario = scenario,
    n,
    `Difference, SG - PPL (95% CI)` = sprintf("%+.2f (%.2f to %.2f)",
                                              zap0(est), zap0(lo), zap0(hi)),
    `p (Welch)` = fmt_p(p)
  ) %>%
  gt::gt() %>%
  gt::tab_header(
    title = "Supplementary table. Sensitivity analyses of the OSCE total score",
    subtitle = sprintf("Difference in points, SG minus PPL; %d randomised students had no OSCE score (%d PPL / %d SG, including %d ineligible DFGSM students)",
                       n_miss_ppl + n_miss_sg, n_miss_ppl, n_miss_sg,
                       sum(dat$dfgsm_ineligible))
  ) %>%
  gt::tab_source_note(
    source_note = sprintf("The complete-data population excludes %d of the %d students analysed for the primary outcome: %d with a negative training-to-OSCE interval, %d with a missing satisfaction score and %d with a missing clinical aptitude score.",
                          nrow(pp_excluded), nrow(itt),
                          sum(grepl("negative interval", pp_excluded$reason, fixed = TRUE)),
                          sum(grepl("Satisfaction entirely missing", pp_excluded$reason, fixed = TRUE)),
                          sum(grepl("(/12) missing", pp_excluded$reason, fixed = TRUE)))
  ) %>%
  gt::tab_source_note(
    source_note = paste(
      sprintf("The two extreme scenarios assign the lowest and highest scores actually observed in each arm to the %d students without an OSCE score, so they describe the limits of the observed distribution and involve no modelling assumption.",
              n_miss_ppl + n_miss_sg),
      sprintf("Tipping points: SG becomes significantly better only if the %d missing SG students had a mean score >= %.1f/17 (observed SG mean %.2f),",
              n_miss_sg, tipping_sg, mean(x_sg)),
      sprintf("or if the %d missing PPL students had a mean score <= %.1f/17 (observed PPL mean %.2f).",
              n_miss_ppl, tipping_ppl, mean(x_ppl)),
      "In none of the scenarios examined, including the one most hostile to the game, does the",
      "PowerPoint lecture gain a significant advantage. The result therefore changes only under a",
      "doubly extreme assumption about students who never took the exam: absence from the OSCE",
      "would have to be perfectly correlated with extreme performance, in opposite directions in",
      "the two arms.",
      sprintf("The OSCE score is not imputed for these students: they did not sit the examination, so no primary outcome exists for them. They do have MCQ, SCT and satisfaction data, but these are different, secondary outcomes, and %d observations are too few to model a missing OSCE score credibly from them.",
              n_miss_ppl + n_miss_sg)
    )
  )

osce_p <- tbl2_df$p[tbl2_df$var == "note17"]

fig1 <- ggplot(itt, aes(x = arm, y = note17)) +
  geom_point(alpha = 0.5, size = 3, colour = "darkblue",
             position = position_jitter(width = 0.1, seed = 20260212)) +
  geom_boxplot(aes(fill = arm), alpha = 0.3, outlier.shape = NA, width = 0.3) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 4, colour = "red") +
  annotate("segment", x = 1, xend = 2, y = 18, yend = 18, linewidth = 0.2) +
  annotate("segment", x = 1, xend = 1, y = 18, yend = 17.9, linewidth = 0.2) +
  annotate("segment", x = 2, xend = 2, y = 18, yend = 17.9, linewidth = 0.2) +
  annotate("text", x = 1.5, y = 18.3,
           label = paste0("p = ", sprintf("%.3f", osce_p)), size = 3.9) +
  labs(x = "Educational tool", y = "OSCE final ranking (/17)",
       fill = "Educational tool") +
  scale_fill_manual(values = c(PPL = "lightblue", SG = "lightgreen")) +
  theme_minimal() +
  theme(legend.position = "none")

sat_long <- itt %>%
  select(arm, all_of(names(sat_items))) %>%
  pivot_longer(-arm, names_to = "item", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(item = factor(item, levels = names(sat_items),
                       labels = paste0("Question #", seq_along(sat_items))))

sat_p <- sat_long %>%
  group_by(item) %>%
  group_modify(~ {
    tab <- table(factor(.x$value, levels = 1:5), .x$arm)
    tibble(p = tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_),
           y = max(as.numeric(tab)))
  }) %>%
  ungroup() %>%
  mutate(label = ifelse(p < 0.001, "p < 0.001",
                        paste0("p = ", sprintf("%.2f", p))),
         y = pmax(y, 50) + 1)

fig2 <- ggplot(sat_long, aes(x = factor(value), fill = arm)) +
  geom_bar(position = "dodge", colour = "black", linewidth = 0.1) +
  facet_wrap(~ item, scales = "free_x", ncol = 2) +
  geom_text(data = sat_p, aes(x = "3", y = y, label = label),
            inherit.aes = FALSE, size = 3.5) +
  labs(x = "Satisfaction", y = "Number of votes", fill = "Educational tool") +
  scale_fill_manual(values = c(PPL = "lightblue", SG = "lightgreen")) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.spacing = unit(1, "lines"),
        strip.text = element_text(face = "bold"),
        legend.position = "bottom",
        axis.title = element_text(face = "bold"))

n_reason_neg <- sum(grepl("negative interval", pp_excluded$reason, fixed = TRUE))
n_reason_sat <- sum(grepl("Satisfaction entirely missing", pp_excluded$reason, fixed = TRUE))
n_reason_12 <- sum(grepl("(/12) missing", pp_excluded$reason, fixed = TRUE))

n_randomised <- sum(!is.na(dat$arm))
n_dfgsm <- sum(dat$dfgsm_ineligible)
n_noshows <- sum(!is.na(dat$arm) & !dat$dfgsm_ineligible & is.na(dat$note17))

itt_centre_tab <- table(itt$centre)
pp_centre_tab <- table(pp$centre)
itt_centre_unknown <- sum(is.na(itt$centre))
pp_centre_unknown <- sum(is.na(pp$centre))

centre_detail_1 <- function(tab) {
  paste(sprintf("%s %d", names(tab)[1:3], tab[1:3]), collapse = " \u00b7 ")
}
centre_detail_2 <- function(tab, unknown) {
  out <- paste(sprintf("%s %d", names(tab)[4:5], tab[4:5]), collapse = " \u00b7 ")
  if (unknown > 0) out <- paste(out, sprintf("\u00b7 unknown %d", unknown))
  out
}

flow_boxes <- tibble(
  xmin = c(1.45, 1.45, 1.45, 6.05, 6.05),
  xmax = c(5.45, 5.45, 5.45, 10.25, 10.25),
  ymin = c(8.45, 5.40, 2.35, 7.60, 4.15),
  ymax = c(9.25, 7.50, 4.45, 8.85, 5.55)
)

flow_texts <- tibble(
  x = c(rep(3.45, 12), rep(8.15, 7)),
  y = c(9.02, 8.66, 7.15, 6.80, 6.45, 6.10, 5.75,
        4.10, 3.75, 3.40, 3.05, 2.70,
        8.57, 8.23, 7.89, 5.33, 5.01, 4.69, 4.37),
  face = c("bold", "plain", "bold", "plain", "plain", "plain", "plain",
           "bold", "plain", "plain", "plain", "plain",
           "bold", "plain", "plain", "bold", "plain", "plain", "plain"),
  size = c(3.1, 3.1, 3.1, 3.1, 2.7, 2.7, 2.7,
           3.1, 3.1, 2.7, 2.7, 2.7,
           3.1, 3.1, 3.1, 3.1, 3.1, 3.1, 3.1),
  label = c(
    "Randomised students",
    sprintf("n = %d (PPL %d / SG %d)",
            n_randomised, sum(dat$arm == "PPL", na.rm = TRUE),
            sum(dat$arm == "SG", na.rm = TRUE)),
    "Analysed population",
    sprintf("n = %d (PPL %d / SG %d)",
            nrow(itt), sum(itt$arm == "PPL"), sum(itt$arm == "SG")),
    "All randomised students who attended the OSCE",
    centre_detail_1(itt_centre_tab),
    centre_detail_2(itt_centre_tab, itt_centre_unknown),
    "Complete-data population",
    sprintf("n = %d (PPL %d / SG %d)",
            nrow(pp), sum(pp$arm == "PPL"), sum(pp$arm == "SG")),
    "All scores available, no protocol deviation",
    centre_detail_1(pp_centre_tab),
    centre_detail_2(pp_centre_tab, pp_centre_unknown),
    sprintf("Excluded after randomisation (n = %d)", n_randomised - nrow(itt)),
    sprintf("1st cycle medical student (n = %d)", n_dfgsm),
    sprintf("Did not attend the OSCE (n = %d)", n_noshows),
    sprintf("Excluded from the complete-data population (n = %d)", nrow(pp_excluded)),
    sprintf("Educational tool after OSCE (n = %d)", n_reason_neg),
    sprintf("Missing satisfaction (n = %d)", n_reason_sat),
    sprintf("Missing OSCE clinical aptitude score (/12) (n = %d)", n_reason_12)
  )
)

flow_arrows <- tibble(x = c(3.45, 3.45), y = c(8.45, 5.40),
                      xend = c(3.45, 3.45), yend = c(7.50, 4.45))
flow_connectors <- tibble(x = c(3.45, 3.45), y = c(8.09, 4.85),
                          xend = c(6.05, 6.05), yend = c(8.09, 4.85))

fig_flow <- ggplot() +
  geom_rect(data = flow_boxes,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = flow_texts,
            aes(x = x, y = y, label = label, fontface = face, size = size),
            lineheight = 0.95) +
  scale_size_identity() +
  geom_segment(data = flow_connectors,
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.4) +
  geom_segment(data = flow_arrows,
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.4,
               arrow = grid::arrow(length = grid::unit(0.11, "inches"),
                                   type = "closed")) +
  coord_fixed(xlim = c(1.3, 10.5), ylim = c(2.2, 9.3)) +
  theme_void()

flowA_centres <- c("BCH", "LRB", "LMR", "SLS", "BJN")
flowA_colx <- c(1.385, 3.845, 6.315, 8.845, 11.405)
flowA_trained <- table(dat$centre[!is.na(dat$arm)])[flowA_centres]
flowA_noosce <- table(dat$centre[!is.na(dat$arm) & is.na(dat$note17)])[flowA_centres]
flowA_itt <- table(itt$centre)[flowA_centres]
flowA_ppl <- table(itt$centre[itt$arm == "PPL"])[flowA_centres]
flowA_sg <- table(itt$centre[itt$arm == "SG"])[flowA_centres]
flowA_unknown_noosce <- sum(!is.na(dat$arm) & is.na(dat$note17) & is.na(dat$centre))
flowA_unknown_itt <- sum(is.na(itt$centre))
flowA_randomised <- sum(!is.na(dat$arm))
flowA_unknown <- sum(!is.na(dat$arm) & is.na(dat$centre))
flowA_shown <- sum(flowA_trained)

flowA_boxes <- bind_rows(
  tibble(xmin = flowA_colx - 1.025, xmax = flowA_colx + 1.025,
         ymin = 5.48, ymax = 6.60),
  tibble(xmin = flowA_colx + 0.42, xmax = flowA_colx + 1.78,
         ymin = 4.55, ymax = 5.28),
  tibble(xmin = flowA_colx - 0.835, xmax = flowA_colx + 0.835,
         ymin = 3.05, ymax = 4.40),
  tibble(xmin = flowA_colx - 1.085, xmax = flowA_colx - 0.195,
         ymin = 1.33, ymax = 2.04),
  tibble(xmin = flowA_colx + 0.195, xmax = flowA_colx + 1.085,
         ymin = 1.33, ymax = 2.04)
)

flowA_texts <- bind_rows(
  tibble(x = flowA_colx, y = 6.46, label = flowA_centres, size = 3.8),
  tibble(x = flowA_colx, y = 6.18, label = "Students who received", size = 3.4),
  tibble(x = flowA_colx, y = 5.94, label = "the training", size = 3.4),
  tibble(x = flowA_colx, y = 5.66, label = sprintf("n = %d", flowA_trained), size = 3.8),
  tibble(x = flowA_colx + 1.10, y = 5.12, label = "Did not attend", size = 3.2),
  tibble(x = flowA_colx + 1.10, y = 4.92, label = "the OSCE", size = 3.2),
  tibble(x = flowA_colx + 1.10, y = 4.72, label = sprintf("n = %d", flowA_noosce), size = 3.2),
  tibble(x = flowA_colx, y = 4.16, label = flowA_centres, size = 3.8),
  tibble(x = flowA_colx, y = 3.88, label = "Analysed", size = 3.4),
  tibble(x = flowA_colx, y = 3.64, label = "population", size = 3.4),
  tibble(x = flowA_colx, y = 3.38, label = sprintf("n = %d", flowA_itt), size = 3.8),
  tibble(x = flowA_colx - 0.64, y = 1.83, label = "PPL", size = 3.6),
  tibble(x = flowA_colx - 0.64, y = 1.55, label = sprintf("n = %d", flowA_ppl), size = 3.6),
  tibble(x = flowA_colx + 0.64, y = 1.83, label = "SG", size = 3.6),
  tibble(x = flowA_colx + 0.64, y = 1.55, label = sprintf("n = %d", flowA_sg), size = 3.6)
)

flowA_segments <- bind_rows(
  tibble(x = flowA_colx, y = 4.92, xend = flowA_colx + 0.42, yend = 4.92),
  tibble(x = flowA_colx, y = 3.05, xend = flowA_colx, yend = 2.52),
  tibble(x = flowA_colx - 0.64, y = 2.52, xend = flowA_colx + 0.64, yend = 2.52)
)

flowA_arrows <- bind_rows(
  tibble(x = flowA_colx, y = 5.48, xend = flowA_colx, yend = 4.40),
  tibble(x = flowA_colx - 0.64, y = 2.52, xend = flowA_colx - 0.64, yend = 2.04),
  tibble(x = flowA_colx + 0.64, y = 2.52, xend = flowA_colx + 0.64, yend = 2.04)
)

fig_flowA <- ggplot() +
  geom_rect(data = flowA_boxes,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "white", colour = "black", linewidth = 0.4) +
  geom_text(data = flowA_texts,
            aes(x = x, y = y, label = label, size = size),
            lineheight = 0.95) +
  scale_size_identity() +
  geom_segment(data = flowA_segments,
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.4) +
  geom_segment(data = flowA_arrows,
               aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 0.4,
               arrow = grid::arrow(length = grid::unit(0.11, "inches"),
                                   type = "closed")) +
  annotate("text", x = 6.665, y = 1.02, size = 3.2,
           label = if (flowA_unknown > 0) {
             sprintf("%d students were randomised; %d are shown above and %d had no recorded centre.",
                     flowA_randomised, flowA_shown, flowA_unknown)
           } else {
             sprintf("All %d randomised students had a recorded centre.", flowA_randomised)
           }) +
  annotate("text", x = 6.665, y = 0.72, size = 3.2,
           label = if (flowA_unknown > 0) {
             sprintf("Of these %d, %d did not attend the OSCE and %d entered the analysed population.",
                     flowA_unknown, flowA_unknown_noosce, flowA_unknown_itt)
           } else {
             ""
           }) +
  coord_cartesian(xlim = c(0, 13.33), ylim = c(0.2, 7.4), expand = FALSE) +
  theme_void()

save_gt(tbl1, "Table1_baseline.docx")
save_gt(tbl2_gt, "Table2_performance_OSCE_MCQ_SCT.docx")
save_gt(tbl3_anova, "Table3_ANCOVA_full_model.docx")
save_gt(tblS1_gt, "TableS1_satisfaction_detail.docx")
save_gt(miss_gt, "Supplementary_missing_sensitivity.docx")

ggplot2::ggsave(file.path(OUT_DIR, "Figure1_OSCE_by_group.tiff"), fig1,
                width = 8.7, height = 10.24, dpi = 600, compression = "lzw", bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Figure1_OSCE_by_group.png"), fig1,
                width = 8.7, height = 10.24, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Figure2_satisfaction.tiff"), fig2,
                width = 8.7, height = 10.24, dpi = 600, compression = "lzw", bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Figure2_satisfaction.png"), fig2,
                width = 8.7, height = 10.24, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Flow_diagram.png"), fig_flow,
                width = 9.2, height = 7.1, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Flow_diagram.tiff"), fig_flow,
                width = 9.2, height = 7.1, dpi = 600, compression = "lzw", bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Flow_recruitment_by_centre.png"), fig_flowA,
                width = 13.33, height = 7.2, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(OUT_DIR, "Flow_recruitment_by_centre.tiff"), fig_flowA,
                width = 13.33, height = 7.2, dpi = 600, compression = "lzw", bg = "white")
