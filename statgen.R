# -----------------------------------------------------------------------------
# Analyzing the Von Restorff (Isolation) Effect By Kyle Archer
# -----------------------------------------------------------------------------
library(tidyverse)
library(rstatix)
library(ggpubr)
library(readr)
# -----------------------------------------------------------------------------

## 1. Loading Data & Preprocessing

raw_data <- read.csv("VRData.csv")
pData <- read_csv("pData.csv")

# Reshape the data from "wide" to "long" format
long_data <- raw_data %>%
  pivot_longer(
    cols = -p,
    names_to = c("Condition", "Position"),
    names_pattern = "([a-z])([0-9]+)",
    values_to = "RecallScore"
  ) %>%
  mutate(
    Condition = recode(Condition, "c" = "Control", "i" = "Isolate"),
    # Convert key variables to factors for plotting and analysis
    Position = as.factor(as.integer(Position)),
    Condition = as.factor(Condition)
  )

# -----------------------------------------------------------------------------

## 2. Descriptive Statistics & Visualization

# Calculate mean, standard deviation (SD), and standard error (SE) for each position
summary_stats <- long_data %>%
  group_by(Condition, Position) %>%
  summarise(
    N = n(),
    Mean = mean(RecallScore),
    SD = sd(RecallScore),
    SE = SD / sqrt(N),
    .groups = 'drop'
  )

# Visualize the serial position curves for both conditions
serial_position_plot <- ggplot(summary_stats, aes(x = Position, y = Mean, group = Condition, color = Condition)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.2) +
  labs(
    title = "Figure 1: Serial Position Curve",
    subtitle = "Mean Recall Score by Position and Condition",
    x = "Character Position in Sequence",
    y = "Mean Recall Score",
    color = "Condition"
  ) +
  theme_minimal(base_size = 15) +
  theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5))

print(serial_position_plot)

# -----------------------------------------------------------------------------

## 3. Inferential Statistical Analysis

### Test 1: Von Restorff Effect (Isolate vs. Control at Position 6)
position_6_data <- long_data %>% filter(Position == 6)

ttest_pos6 <- position_6_data %>%
  t_test(RecallScore ~ Condition, paired = TRUE) %>%
  add_significance()

print("--- Paired t-test comparing recall at Position 6 ---")
print(ttest_pos6)

descriptive_stats <- position_6_data %>%
  group_by(Condition) %>%
  summarise(Mean = mean(RecallScore), SD = sd(RecallScore))

isolate_mean <- descriptive_stats$Mean[descriptive_stats$Condition == "Isolate"]
isolate_sd <- descriptive_stats$SD[descriptive_stats$Condition == "Isolate"]
control_mean <- descriptive_stats$Mean[descriptive_stats$Condition == "Control"]
control_sd <- descriptive_stats$SD[descriptive_stats$Condition == "Control"]

t_stat <- round(ttest_pos6$statistic, 2)
df <- ttest_pos6$df
p_val <- ttest_pos6$p

apa_template_sig <- paste0(
  "A paired-samples t-test indicated that recall scores for the isolated item at position 6 were significantly higher ",
  "in the Isolate condition (M = %.2f, SD = %.2f) than in the Control condition (M = %.2f, SD = %.2f), t(%d) = %.2f, p %s."
)
apa_template_nsig <- paste0(
  "A paired-samples t-test indicated that recall scores for the item at position 6 did not differ significantly ",
  "between the Isolate condition (M = %.2f, SD = %.2f) and the Control condition (M = %.2f, SD = %.2f), t(%d) = %.2f, p %s."
)

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, isolate_mean, isolate_sd, control_mean, control_sd, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, isolate_mean, isolate_sd, control_mean, control_sd, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot1 <- ggpaired(
  position_6_data, x = "Condition", y = "RecallScore",
  line.color = "gray", palette = "jco",
  xlab = "Condition", ylab = "Recall Score",
  title = "Recall at Position 6"
)

### Test 2: Primacy Effect (c1 vs. c6)
ttest_primacy <- t.test(raw_data$c1, raw_data$c6, paired = TRUE)
print("--- Paired t-test for Primacy Effect (Control c1 vs. c6) ---")
print(ttest_primacy)

pos1_mean <- mean(raw_data$c1, na.rm = TRUE)
pos1_sd <- sd(raw_data$c1, na.rm = TRUE)
pos6_mean <- mean(raw_data$c6, na.rm = TRUE)
pos6_sd <- sd(raw_data$c6, na.rm = TRUE)

t_stat <- round(ttest_primacy$statistic, 2)
df <- ttest_primacy$parameter
p_val <- ttest_primacy$p.value

apa_template_sig <- paste0(
  "To test for a primacy effect in the control condition, a paired-samples t-test was conducted between position 1 (M = %.2f, SD = %.2f) ",
  "and position 6 (M = %.2f, SD = %.2f). The results indicated a significant primacy effect, t(%d) = %.2f, p %s."
)
apa_template_nsig <- paste0(
  "To test for a primacy effect in the control condition, a paired-samples t-test was conducted between position 1 (M = %.2f, SD = %.2f) ",
  "and position 6 (M = %.2f, SD = %.2f). The results indicated no significant primacy effect, t(%d) = %.2f, p %s."
)

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, pos1_mean, pos1_sd, pos6_mean, pos6_sd, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, pos1_mean, pos1_sd, pos6_mean, pos6_sd, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot_data_t2 <- raw_data %>%
  select(p, c1, c6) %>%
  pivot_longer(cols = c(c1, c6), names_to = "Position", values_to = "RecallScore")

plot2 <- ggpaired(
  plot_data_t2, x = "Position", y = "RecallScore", order = c("c1", "c6"),
  line.color = "gray", palette = "jco",
  xlab = "Position", ylab = "Recall Score",
  title = "Primacy Effect (c1 vs c6)"
)

### Test 3: Recency Effect (c10 vs. c6)
ttest_recency <- t.test(raw_data$c10, raw_data$c6, paired = TRUE)
print("--- Paired t-test for Recency Effect (Control c10 vs. c6) ---")
print(ttest_recency)

pos10_mean <- mean(raw_data$c10, na.rm = TRUE)
pos10_sd <- sd(raw_data$c10, na.rm = TRUE)
pos6_mean <- mean(raw_data$c6, na.rm = TRUE)
pos6_sd <- sd(raw_data$c6, na.rm = TRUE)

t_stat <- round(ttest_recency$statistic, 2)
df <- ttest_recency$parameter
p_val <- ttest_recency$p.value

apa_template_sig <- paste0(
  "To test for a recency effect in the control condition, a paired-samples t-test was conducted between position 10 (M = %.2f, SD = %.2f) ",
  "and position 6 (M = %.2f, SD = %.2f). The results indicated a significant recency effect, t(%d) = %.2f, p %s."
)
apa_template_nsig <- paste0(
  "To test for a recency effect in the control condition, a paired-samples t-test was conducted between position 10 (M = %.2f, SD = %.2f) ",
  "and position 6 (M = %.2f, SD = %.2f). The results indicated no significant recency effect, t(%d) = %.2f, p %s."
)

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, pos10_mean, pos10_sd, pos6_mean, pos6_sd, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, pos10_mean, pos10_sd, pos6_mean, pos6_sd, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot_data_t3 <- raw_data %>%
  select(p, c10, c6) %>%
  pivot_longer(cols = c(c10, c6), names_to = "Position", values_to = "RecallScore")

plot3 <- ggpaired(
  plot_data_t3, x = "Position", y = "RecallScore", order = c("c6", "c10"),
  line.color = "gray", palette = "jco",
  xlab = "Position", ylab = "Recall Score",
  title = "Recency Effect (c10 vs c6)"
)

### Test 4: Primacy vs. Recency in Control (c1 vs. c10)
ttest_prim_v_rec <- t.test(raw_data$c1, raw_data$c10, paired = TRUE)
print("--- Paired t-test for Primacy vs. Recency (Control c1 vs. c10) ---")
print(ttest_prim_v_rec)

pos1_mean <- mean(raw_data$c1, na.rm = TRUE)
pos1_sd <- sd(raw_data$c1, na.rm = TRUE)
pos10_mean <- mean(raw_data$c10, na.rm = TRUE)
pos10_sd <- sd(raw_data$c10, na.rm = TRUE)

t_stat <- round(ttest_prim_v_rec$statistic, 2)
df <- ttest_prim_v_rec$parameter
p_val <- ttest_prim_v_rec$p.value

apa_template_sig <- "A paired-samples t-test comparing the first (M = %.2f, SD = %.2f) and last (M = %.2f, SD = %.2f) items in the control condition found a significant difference in recall, t(%d) = %.2f, p %s."
apa_template_nsig <- "A paired-samples t-test comparing the first (M = %.2f, SD = %.2f) and last (M = %.2f, SD = %.2f) items in the control condition found no significant difference in recall, t(%d) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, pos1_mean, pos1_sd, pos10_mean, pos10_sd, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, pos1_mean, pos1_sd, pos10_mean, pos10_sd, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot_data_t4 <- raw_data %>%
  select(p, c1, c10) %>%
  pivot_longer(cols = c(c1, c10), names_to = "Position", values_to = "RecallScore")

plot4 <- ggpaired(
  plot_data_t4, x = "Position", y = "RecallScore", order = c("c1", "c10"),
  line.color = "gray", palette = "jco",
  xlab = "Position", ylab = "Recall Score",
  title = "Primacy vs. Recency (Control)"
)

### Test 5: Primacy vs. Von Restorff (i1 vs. i6)
ttest_prim_v_iso <- t.test(raw_data$i1, raw_data$i6, paired = TRUE)
print("--- Paired t-test for Primacy vs. Von Restorff (Isolate i1 vs. i6) ---")
print(ttest_prim_v_iso)

pos1_mean_i <- mean(raw_data$i1, na.rm = TRUE)
pos1_sd_i <- sd(raw_data$i1, na.rm = TRUE)
pos6_mean_i <- mean(raw_data$i6, na.rm = TRUE)
pos6_sd_i <- sd(raw_data$i6, na.rm = TRUE)

t_stat <- round(ttest_prim_v_iso$statistic, 2)
df <- ttest_prim_v_iso$parameter
p_val <- ttest_prim_v_iso$p.value

apa_template_sig <- "A paired-samples t-test was used to compare the primacy effect (position 1: M = %.2f, SD = %.2f) with the Von Restorff effect (position 6: M = %.2f, SD = %.2f). A significant difference was found, t(%d) = %.2f, p %s."
apa_template_nsig <- "A paired-samples t-test was used to compare the primacy effect (position 1: M = %.2f, SD = %.2f) with the Von Restorff effect (position 6: M = %.2f, SD = %.2f). No significant difference was found, t(%d) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, pos1_mean_i, pos1_sd_i, pos6_mean_i, pos6_sd_i, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, pos1_mean_i, pos1_sd_i, pos6_mean_i, pos6_sd_i, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot_data_t5 <- raw_data %>%
  select(p, i1, i6) %>%
  pivot_longer(cols = c(i1, i6), names_to = "Position", values_to = "RecallScore")

plot5 <- ggpaired(
  plot_data_t5, x = "Position", y = "RecallScore", order = c("i1", "i6"),
  line.color = "gray", palette = "jco",
  xlab = "Position", ylab = "Recall Score",
  title = "Primacy vs. Von Restorff"
)

### Test 6: Recency vs. Von Restorff (i10 vs. i6)
ttest_rec_v_iso <- t.test(raw_data$i10, raw_data$i6, paired = TRUE)
print("--- Paired t-test for Recency vs. Von Restorff (Isolate i10 vs. i6) ---")
print(ttest_rec_v_iso)

pos10_mean_i <- mean(raw_data$i10, na.rm = TRUE)
pos10_sd_i <- sd(raw_data$i10, na.rm = TRUE)
pos6_mean_i <- mean(raw_data$i6, na.rm = TRUE)
pos6_sd_i <- sd(raw_data$i6, na.rm = TRUE)

t_stat <- round(ttest_rec_v_iso$statistic, 2)
df <- ttest_rec_v_iso$parameter
p_val <- ttest_rec_v_iso$p.value

apa_template_sig <- "A paired-samples t-test was used to compare the recency effect (position 10: M = %.2f, SD = %.2f) with the Von Restorff effect (position 6: M = %.2f, SD = %.2f). A significant difference was found, t(%d) = %.2f, p %s."
apa_template_nsig <- "A paired-samples t-test was used to compare the recency effect (position 10: M = %.2f, SD = %.2f) with the Von Restorff effect (position 6: M = %.2f, SD = %.2f). No significant difference was found, t(%d) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, pos10_mean_i, pos10_sd_i, pos6_mean_i, pos6_sd_i, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, pos10_mean_i, pos10_sd_i, pos6_mean_i, pos6_sd_i, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot_data_t6 <- raw_data %>%
  select(p, i10, i6) %>%
  pivot_longer(cols = c(i10, i6), names_to = "Position", values_to = "RecallScore")

plot6 <- ggpaired(
  plot_data_t6, x = "Position", y = "RecallScore", order = c("i6", "i10"),
  line.color = "gray", palette = "jco",
  xlab = "Position", ylab = "Recall Score",
  title = "Recency vs. Von Restorff"
)

### Test 7: Primacy vs. Recency in Isolate Condition (i1 vs. i10)
ttest_prim_v_rec_iso <- t.test(raw_data$i1, raw_data$i10, paired = TRUE)
print("--- Paired t-test for Primacy vs. Recency (Isolate i1 vs. i10) ---")
print(ttest_prim_v_rec_iso)

pos1_mean_i <- mean(raw_data$i1, na.rm = TRUE)
pos1_sd_i <- sd(raw_data$i1, na.rm = TRUE)
pos10_mean_i <- mean(raw_data$i10, na.rm = TRUE)
pos10_sd_i <- sd(raw_data$i10, na.rm = TRUE)

t_stat <- round(ttest_prim_v_rec_iso$statistic, 2)
df <- ttest_prim_v_rec_iso$parameter
p_val <- ttest_prim_v_rec_iso$p.value

apa_template_sig <- "A paired-samples t-test comparing the first (M = %.2f, SD = %.2f) and last (M = %.2f, SD = %.2f) items in the isolate condition found a significant difference in recall, t(%d) = %.2f, p %s."
apa_template_nsig <- "A paired-samples t-test comparing the first (M = %.2f, SD = %.2f) and last (M = %.2f, SD = %.2f) items in the isolate condition found no significant difference in recall, t(%d) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(apa_template_sig, pos1_mean_i, pos1_sd_i, pos10_mean_i, pos10_sd_i, df, t_stat, p_string)
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(apa_template_nsig, pos1_mean_i, pos1_sd_i, pos10_mean_i, pos10_sd_i, df, t_stat, p_string)
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot_data_t7 <- raw_data %>%
  select(p, i1, i10) %>%
  pivot_longer(cols = c(i1, i10), names_to = "Position", values_to = "RecallScore")

plot7 <- ggpaired(
  plot_data_t7, x = "Position", y = "RecallScore", order = c("i1", "i10"),
  line.color = "gray", palette = "jco",
  xlab = "Position", ylab = "Recall Score",
  title = "Primacy vs. Recency (Isolate)"
)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Figure 2: Consolidated Paired-Samples t-test Visualizations
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# This block arranges the 7 paired-sample plots generated above into a single figure.
consolidated_paired_plot <- ggarrange(
  plot1, plot2, plot3, plot4, plot5, plot6, plot7,
  labels = "AUTO",
  ncol = 3,
  nrow = 3
)

print(consolidated_paired_plot)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Test 8-11: Independent t-tests for Demographic Groups
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Prepare the data: This step is done once for all four tests.
full_data <- left_join(raw_data, pData, by = "p")

full_data <- full_data %>%
  mutate(
    gender = as.factor(recode(gender, `1` = "Male", `2` = "Female")),
    agegrp = as.factor(recode(agegrp, `1` = "20-29", `2` = "30-73"))
  )

### Test 8: Compare c6 recall between Genders
ttest_gender_c6 <- full_data %>%
  t_test(c6 ~ gender) %>%
  add_significance()

print("--- Independent t-test: c6 recall by Gender ---")
print(ttest_gender_c6)

descriptive_stats <- full_data %>%
  group_by(gender) %>%
  summarise(Mean = mean(c6, na.rm = TRUE), SD = sd(c6, na.rm = TRUE))

group1_mean <- descriptive_stats$Mean[1]
group1_sd <- descriptive_stats$SD[1]
group2_mean <- descriptive_stats$Mean[2]
group2_sd <- descriptive_stats$SD[2]

t_stat <- round(ttest_gender_c6$statistic, 2)
df <- ttest_gender_c6$df
p_val <- ttest_gender_c6$p

apa_template_sig <- "An independent-samples t-test revealed a significant difference in c6 recall scores between males (M = %.2f, SD = %.2f) and females (M = %.2f, SD = %.2f), t(%s) = %.2f, p %s."
apa_template_nsig <- "An independent-samples t-test revealed no significant difference in c6 recall scores between males (M = %.2f, SD = %.2f) and females (M = %.2f, SD = %.2f), t(%s) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(
    apa_template_sig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(
    apa_template_nsig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot8 <- ggboxplot(
  full_data, x = "gender", y = "c6",
  palette = "jco",
  xlab = "Gender", ylab = "Recall Score (c6)",
  title = "Control Recall by Gender"
)

### Test 9: Compare i6 recall between Genders
ttest_gender_i6 <- full_data %>%
  t_test(i6 ~ gender) %>%
  add_significance()

print("--- Independent t-test: i6 recall by Gender ---")
print(ttest_gender_i6)

descriptive_stats <- full_data %>%
  group_by(gender) %>%
  summarise(Mean = mean(i6, na.rm = TRUE), SD = sd(i6, na.rm = TRUE))

group1_mean <- descriptive_stats$Mean[1]
group1_sd <- descriptive_stats$SD[1]
group2_mean <- descriptive_stats$Mean[2]
group2_sd <- descriptive_stats$SD[2]

t_stat <- round(ttest_gender_i6$statistic, 2)
df <- ttest_gender_i6$df
p_val <- ttest_gender_i6$p

apa_template_sig <- "An independent-samples t-test revealed a significant difference in i6 recall scores between males (M = %.2f, SD = %.2f) and females (M = %.2f, SD = %.2f), t(%s) = %.2f, p %s."
apa_template_nsig <- "An independent-samples t-test revealed no significant difference in i6 recall scores between males (M = %.2f, SD = %.2f) and females (M = %.2f, SD = %.2f), t(%s) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(
    apa_template_sig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(
    apa_template_nsig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot9 <- ggboxplot(
  full_data, x = "gender", y = "i6",
  palette = "jco",
  xlab = "Gender", ylab = "Recall Score (i6)",
  title = "Isolate Recall by Gender"
)

### Test 10: Compare c6 recall between Age Groups
ttest_age_c6 <- full_data %>%
  t_test(c6 ~ agegrp) %>%
  add_significance()

print("--- Independent t-test: c6 recall by Age Group ---")
print(ttest_age_c6)

descriptive_stats <- full_data %>%
  group_by(agegrp) %>%
  summarise(Mean = mean(c6, na.rm = TRUE), SD = sd(c6, na.rm = TRUE))

group1_mean <- descriptive_stats$Mean[1]
group1_sd <- descriptive_stats$SD[1]
group2_mean <- descriptive_stats$Mean[2]
group2_sd <- descriptive_stats$SD[2]

t_stat <- round(ttest_age_c6$statistic, 2)
df <- ttest_age_c6$df
p_val <- ttest_age_c6$p

apa_template_sig <- "An independent-samples t-test revealed a significant difference in c6 recall scores between the 20-29 (M = %.2f, SD = %.2f) and 30-73 (M = %.2f, SD = %.2f) age groups, t(%s) = %.2f, p %s."
apa_template_nsig <- "An independent-samples t-test revealed no significant difference in c6 recall scores between the 20-29 (M = %.2f, SD = %.2f) and 30-73 (M = %.2f, SD = %.2f) age groups, t(%s) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(
    apa_template_sig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(
    apa_template_nsig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot10 <- ggboxplot(
  full_data, x = "agegrp", y = "c6",
  palette = "jco",
  xlab = "Age Group", ylab = "Recall Score (c6)",
  title = "Control Recall by Age Group"
)

### Test 11: Compare i6 recall between Age Groups
ttest_age_i6 <- full_data %>%
  t_test(i6 ~ agegrp) %>%
  add_significance()

print("--- Independent t-test: i6 recall by Age Group ---")
print(ttest_age_i6)

descriptive_stats <- full_data %>%
  group_by(agegrp) %>%
  summarise(Mean = mean(i6, na.rm = TRUE), SD = sd(i6, na.rm = TRUE))

group1_mean <- descriptive_stats$Mean[1]
group1_sd <- descriptive_stats$SD[1]
group2_mean <- descriptive_stats$Mean[2]
group2_sd <- descriptive_stats$SD[2]

t_stat <- round(ttest_age_i6$statistic, 2)
df <- ttest_age_i6$df
p_val <- ttest_age_i6$p

apa_template_sig <- "An independent-samples t-test revealed a significant difference in i6 recall scores between the 20-29 (M = %.2f, SD = %.2f) and 30-73 (M = %.2f, SD = %.2f) age groups, t(%s) = %.2f, p %s."
apa_template_nsig <- "An independent-samples t-test revealed no significant difference in i6 recall scores between the 20-29 (M = %.2f, SD = %.2f) and 30-73 (M = %.2f, SD = %.2f) age groups, t(%s) = %.2f, p %s."

if (p_val < 0.05) {
  p_string <- ifelse(p_val < 0.001, "< .001", paste("=", format(round(p_val, 3), nsmall = 3)))
  final_statement <- sprintf(
    apa_template_sig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
} else {
  p_string <- paste("=", format(round(p_val, 3), nsmall = 3))
  final_statement <- sprintf(
    apa_template_nsig, group1_mean, group1_sd, group2_mean, group2_sd,
    format(df, digits = 2), t_stat, p_string
  )
}
cat("\n--- APA Formatted Statistical Statement ---\n")
cat(final_statement, "\n\n")

plot11 <- ggboxplot(
  full_data, x = "agegrp", y = "i6",
  palette = "jco",
  xlab = "Age Group", ylab = "Recall Score (i6)",
  title = "Isolate Recall by Age Group"
)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
### Figure 3: Consolidated Independent-Samples t-test Visualizations
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# This block arranges the 4 independent-sample plots into a single 2x2 figure.
consolidated_independent_plot <- ggarrange(
  plot8, plot9, plot10, plot11,
  labels = "AUTO",
  ncol = 2,
  nrow = 2
)

print(consolidated_independent_plot)

# -----------------------------------------------------------------------------