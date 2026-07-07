cat("\f")
rm(list = ls())
graphics.off()

# 1) Libraries
library(MASS)
library(afex)
library(phia)
library(doBy)
library(effsize)
library(lmerTest)
library(dplyr)
library(sjPlot)
library(ggplot2)
library(tidyr)
library(stats)
library(broom)
library(splines)
library(scico)
library(emmeans)

# 2) Read & filter data
file_name <- "../data/permutation_statistics_high_threshold_with_durations_100_calls.csv"
data <- read.table(file_name, header = TRUE, sep = ",")
data <- data[data$target_cts == 0, ]
data <- data[data$threshold < 150, ]
data <- data[data$min_duration < 0.15, ]

nb_artificial_clusters <- as.numeric(data$nb_artificial_clusters)
nb_real_clusters       <- as.numeric(data$nb_real_clusters)
nb_artificially_created_control_vocalisations <- as.numeric(data$nb_artificially_created_control_vocalisations)
nb_chorus_vocalisations <- as.numeric(data$nb_chorus_vocalisations)

min_duration <- as.numeric(data$min_duration)
threshold    <- as.numeric(data$threshold)

all_data <- data.frame(
  nb_artificial_clusters,
  nb_real_clusters,
  nb_artificially_created_control_vocalisations,
  nb_chorus_vocalisations,
  min_duration,
  threshold
)

# 3) Long format
long_df <- all_data %>%
  select(
    nb_real_clusters,
    nb_artificial_clusters,
    nb_chorus_vocalisations,
    nb_artificially_created_control_vocalisations,
    threshold,
    min_duration
  ) %>%
  pivot_longer(
    cols = c("nb_real_clusters", "nb_artificial_clusters"),
    names_to = "variable",
    values_to = "count"
  ) %>%
  mutate(
    condition = if_else(variable == "nb_real_clusters", 1, 0),
    offset = if_else(
      variable == "nb_real_clusters",
      nb_chorus_vocalisations,
      nb_artificially_created_control_vocalisations
    )
  )

long_df$min_duration <- factor(long_df$min_duration)
long_df$condition    <- factor(long_df$condition)

# 4) Poisson GLM with splines
model_spline <- glm(
  formula = count ~ condition * ns(threshold, df = 25) * min_duration + offset(log(offset)),
  data = long_df,
  family = poisson(link = "log")
)
summary(model_spline)

# 5) Reference grid
thr_seq <- seq(min(long_df$threshold), max(long_df$threshold), length.out = 50)
md_levels <- levels(long_df$min_duration)

ref <- ref_grid(
  model_spline,
  at = list(threshold = thr_seq, min_duration = md_levels, offset = 1),
  type = "response"
)
ref@grid$threshold <- thr_seq  # keep threshold numeric

# 6) EMMs for condition
em_condition <- emmeans(
  ref,
  specs = ~ condition | threshold + min_duration,
  type  = "response"
)

# 7) Differences (cond1 - cond0)
em_condition_diff <- contrast(
  em_condition,
  method = "revpairwise",  # yields "1 - 0" differences
  type   = "response"
)
pairs_condition <- summary(em_condition_diff, adjust = "holm")  # or "none","fdr","bonferroni"
pairs_df <- as.data.frame(pairs_condition)

pairs_df <- pairs_df %>%
  mutate(
    threshold = as.numeric(as.character(threshold)),
    min_duration = factor(as.character(min_duration), levels = md_levels)
  ) %>%
  filter(contrast == "condition 1 / condition") %>%
  rename(p_value = p.value)

# 8) Data for the heatmap
newdata <- expand.grid(
  threshold = thr_seq,
  min_duration = md_levels,
  condition = levels(long_df$condition)
)
newdata$offset <- 1
newdata$predicted <- predict(model_spline, newdata, type = "response")

newdata_wide <- newdata %>%
  pivot_wider(
    names_from = condition,
    values_from = predicted,
    names_prefix = "cond_"
  ) %>%
  mutate(diff = cond_1 - cond_0)

# 9) Merge significance
plot_data <- newdata_wide %>%
  left_join(pairs_df, by = c("threshold", "min_duration"))

# 10) Plot
alpha_level <- 0.05
ggplot(plot_data, aes(x = min_duration, y = threshold, fill = diff)) +
  geom_tile() +
  scale_fill_scico(palette = "managua", direction = -1) +
  labs(
    x = "Min Duration",
    y = "Threshold",
    title = "Difference in Predicted Count (Condition 1 - Condition 0)",
    fill = "Difference"
  ) +
  geom_point(
    data = subset(plot_data, p_value < alpha_level),
    aes(x = min_duration, y = threshold),
    shape = 15,
    size = 3,
    color = "red",
    inherit.aes = FALSE
  ) +
  theme_minimal()