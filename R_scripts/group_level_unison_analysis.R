cat("\f")
rm(list = ls())
graphics.off()

# Load required libraries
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
library(ggplot2)
library(scico)
library(ggeffects)


# Set working directory (adjust if needed)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Import data
file_name <- "../data/permutation_statistics_high_threshold_with_durations_100_calls.csv"
data <- read.table(file_name, header = TRUE, sep = ',')
data <- data[data$target_cts == 0, ]
data <- data[data$threshold < 150, ]
data <- data[data$min_duration < 0.15, ]
head(data)

# Define outcomes (as numeric)
nb_artificial_clusters <- as.numeric(data$nb_artificial_clusters)
nb_real_clusters       <- as.numeric(data$nb_real_clusters)
nb_artificially_created_control_vocalisations <- as.numeric(data$nb_artificially_created_control_vocalisations)
nb_chorus_vocalisations <- as.numeric(data$nb_chorus_vocalisations)

# Define predictors (originally numeric)
min_duration <- as.numeric(data$min_duration)
threshold    <- as.numeric(data$threshold)

# Create a data frame
all_data <- data.frame(nb_artificial_clusters,
                       nb_real_clusters,
                       nb_artificially_created_control_vocalisations,
                       nb_chorus_vocalisations,
                       min_duration,
                       threshold)
head(all_data)

## ----- Format data: Pivot from wide to long

long_df <- all_data %>%
  select(nb_real_clusters,
         nb_artificial_clusters,
         nb_chorus_vocalisations,
         nb_artificially_created_control_vocalisations,
         threshold,
         min_duration) %>%
  pivot_longer(cols = c("nb_real_clusters", "nb_artificial_clusters"),
               names_to = "variable",
               values_to = "count") %>%
  mutate(
    # Create condition: 1 for real clusters, 0 for artificial clusters.
    condition = if_else(variable == "nb_real_clusters", 1, 0),
    # Use the appropriate offset based on the variable.
    offset = if_else(variable == "nb_real_clusters",
                     nb_chorus_vocalisations,
                     nb_artificially_created_control_vocalisations)
  )

# Convert min_duration and condition to factors
long_df$min_duration <- factor(long_df$min_duration)
long_df$condition    <- factor(long_df$condition)

## ----- Fit Model 2: A flexible model with splines for threshold
model_spline <- glm(formula = count ~ condition * ns(threshold, df = 5) * min_duration + offset(log(offset)),
                    data = long_df,
                    family = poisson(link = "log"))
summary(model_spline)

## A simpler model
model_simple <- glm(
  count ~ condition * ns(threshold, df = 5) + condition * min_duration + ns(threshold, df = 5) * min_duration +
    offset(log(offset)),
  data = long_df,
  family = poisson(link = "log")
)
summary(model_simple)

## ----- Create a New Data Grid for Predictions
# For plotting differences between conditions, we create a grid over threshold and min_duration.
# We use a sequence of threshold values (50 points) and all levels of min_duration and condition.
newdata <- expand.grid(threshold = seq(min(long_df$threshold), max(long_df$threshold), length.out = 100),
                       min_duration = levels(long_df$min_duration),
                       condition = levels(long_df$condition))
# For prediction, set offset to 1 (log(1) = 0) so that differences are comparable.
newdata$offset <- 1

# Obtain predicted counts from the spline model.
# (We use type = "response" so that predictions are on the original count scale.)
pred_vals <- predict(model_spline, newdata, type = "response")
newdata$predicted <- pred_vals

## ----- Reshape Data to Compare Conditions

# Pivot the data wider so that each condition's prediction is in a separate column.
newdata_wide <- newdata %>%
  pivot_wider(names_from = condition, values_from = predicted, names_prefix = "cond_")

# Check that columns "cond_0" and "cond_1" exist.
print(names(newdata_wide))

# Compute the difference (predicted count in condition 1 minus condition 0)
newdata_wide <- newdata_wide %>%
  mutate(diff = cond_1 - cond_0)

## ----- Plot a Heatmap of the Difference
ggplot(newdata_wide, aes(x = min_duration, y = threshold, fill = diff)) +
  geom_tile() +
  scale_fill_scico(palette = "managua", direction = -1) +
  labs(x = "Min Duration",
       y = "Threshold",
       title = "Difference in Predicted Count (Condition 1 minus Condition 0)",
       fill = "Difference\n(cond1 - cond0)") +
  theme_minimal()


ggplot(newdata_wide, aes(x = min_duration, y = threshold, fill = diff)) +
  geom_tile() +
  scale_fill_gradientn(
    colors = c("black", "blue", "white"),
    name = "Difference\n(cond1 - cond0)"
  ) +
  labs(x = "Min Duration",
       y = "Threshold",
       title = "Difference in Predicted Count (Condition 1 minus Condition 0)") +
  theme_minimal()


library(ggplot2)
library(dplyr)

long_df$predicted <- predict(model_spline, type = "response")

ggplot(long_df, aes(x = threshold, y = predicted)) +
  geom_line() +
  geom_point(aes(y = count), alpha = 0.3) +
  theme_minimal()


ggplot(long_df, aes(x = threshold, y = predicted, color = condition, group = interaction(condition, min_duration))) +
  geom_line() +
  geom_point(aes(y = count), alpha = 0.3) +
  theme_minimal()

## Plot different thresholds
library(ggeffects)
library(ggplot2)
# Specify a set of representative min_duration values,
# for example, the lower quartile, median, and upper quartile, or just a few values
min_durations_to_plot <- c(0.01, 0.02, 0.03)  # adjust as appropriate to your data

# Obtain predicted marginal effects for each condition across the range of threshold
# For each selected min_duration, get a prediction grid
predictions_list <- lapply(min_durations_to_plot, function(md) {
  ggpredict(model_simple, terms = c("threshold [all]", "condition"), condition = list(min_duration = md))
})

# Combine predictions and add a column for min_duration
for(i in seq_along(predictions_list)) {
  predictions_list[[i]]$min_duration <- min_durations_to_plot[i]
}
predictions_all <- do.call(rbind, predictions_list)

# Plot the predictions
ggplot(predictions_all, aes(x = x, y = predicted, color = group, linetype = factor(min_duration))) +
  geom_line(size = 1) +
  labs(x = "Threshold",
       y = "Predicted Count",
       color = "Condition",
       linetype = "Min Duration") +
  theme_minimal() +
  ggtitle("Predicted Counts by Condition over Threshold for Selected Window Sizes")

##
## Plot the rates directly, instead of the count
##
long_df$predicted_rate <- predict(model_simple, type = "response") / long_df$offset
library(ggplot2)
ggplot(long_df, aes(x = threshold, y = predicted_rate, color = condition, 
                    group = interaction(condition, min_duration))) +
  geom_line() +
  geom_point(aes(y = count / offset), alpha = 0.3) +
  theme_minimal() +
  labs(x = "Threshold", y = "Proportion/Rate of Events",
       color = "Condition", linetype = "Window Size")



##
## Plot independent window sizes to pdf directly
##
# (Assuming long_df is in your workspace and model_simple is fit as below)
# model_simple <- glm(count ~ condition * ns(threshold, df = 5) +
#                      condition * min_duration + ns(threshold, df = 5) * min_duration +
#                      offset(log(offset)),
#                      data = long_df,
#                      family = poisson(link = "log"))

# Get the unique window sizes (min_duration levels)
unique_windows <- levels(long_df$min_duration)

# Loop over each window size level, produce a plot, and save it
for(md in unique_windows) {
  
  # Get predicted marginal effects over threshold and condition for this min_duration level.
  # Note: Because min_duration is a factor, we pass the level as a character value.
  preds <- ggpredict(model_simple, terms = c("threshold [all]", "condition"),
                     condition = list(min_duration = md))
  
  # Create a plot for this window size.
  p <- ggplot(preds, aes(x = x, y = predicted, color = group)) +
    geom_line(size = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group), alpha = 0.2, color = NA) +
    labs(title = paste("Predicted Rate by Condition (min_duration =", md, ")"),
         x = "Threshold", y = "Predicted Count (Rate) per Unit Offset",
         color = "Condition", fill = "Condition") +
    theme_minimal()
  
  # Create the plots/ folder if it doesn't exist
  if (!dir.exists("plots")) {
    dir.create("plots")
  }
  
  # Save the plot to a PDF file
  pdf_filename <- paste0("plots/predicted_min_duration_", md, ".pdf")
  ggsave(filename = pdf_filename, plot = p, width = 8, height = 6)
}




# Examine effects using the effects package
library(effects)

# Calculate the effect of threshold given condition and min_duration fixed at a value (say, 0.02)
effect_plot <- Effect(c("threshold", "condition"), model_simple, 
                      xlevels = list(threshold = seq(min(long_df$threshold), max(long_df$threshold), length.out = 100)),
                      fixed.predictors = list(min_duration = 0.01))
plot(effect_plot, multiline = TRUE, 
     main = "Effect of Threshold on Predicted Count (min_duration = 0.01)",
     xlab = "Threshold", ylab = "Predicted Count")


##
## Cross validation loop to understand how well data is fitted depending on dfs
## 
# Load necessary libraries
library(splines)
library(caret)

df_values <- c(1, 2, 3, 5, 7, 10, 15, 30)
train_control <- trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 2
)

cv_results <- data.frame(df = df_values, RMSE = NA, Rsquared = NA)

for(i in seq_along(df_values)) {
  current_df <- df_values[i]
  
  # Construct the formula as a character string
  frm_str <- paste0(
    "count ~ condition * ns(threshold, df = ", current_df, ") * min_duration + offset(log(offset))"
  )
  
  set.seed(123)
  model_cv <- train(
    as.formula(frm_str),
    data = long_df,
    method = "glm",
    trControl = train_control,
    family = poisson(link = "log")
  )
  
  cv_results$RMSE[i] <- model_cv$results$RMSE
  cv_results$Rsquared[i] <- model_cv$results$Rsquared
}

print(cv_results)

##
## Posthoc
##
## 	Compute predicted marginal effects over threshold for a few representative min_duration values:
library(ggeffects)
library(ggplot2)

# Define a vector of representative min_duration values (e.g., low, medium, high)
min_durations <- c(0.01, 0.02, 0.03, 0.04)

# Get predictions for each selected min_duration:
predictions_list <- lapply(min_durations, function(md) {
  ggpredict(model_simple, terms = c("threshold [all]", "condition"),
            condition = list(min_duration = md))
})

# Add a column for min_duration
for (i in seq_along(predictions_list)) {
  predictions_list[[i]]$min_duration <- min_durations[i]
}

# Combine the predictions into one data frame:
predictions_all <- do.call(rbind, predictions_list)

# Plot the predicted rates versus threshold:
ggplot(predictions_all, aes(x = x, y = predicted, color = group, linetype = factor(min_duration))) +
  geom_line(size = 1) +
  labs(x = "Threshold",
       y = "Predicted Count (Rate) per Unit Offset",
       color = "Condition",
       linetype = "Min Duration") +
  theme_minimal() +
  ggtitle("Predicted Rates by Condition Over Threshold for Selected Window Sizes")

##
## posthoc with emmeans
##

# Load the required packages
library(emmeans)
library(ggplot2)

# Create a reference grid from the simpler model using type = "response"
rg <- ref_grid(model_simple, type = "response", nesting = NULL)

# Compute estimated marginal means for 'condition' by 'threshold'
# Here, we fix min_duration at "0.02" – be sure that "0.02" is one of the levels in long_df$min_duration.
emm_by_thresh <- emmeans(rg, ~ condition, by = "threshold",
                         at = list(
                           threshold = seq(min(as.numeric(as.character(long_df$threshold))),
                                           150, length.out = 10),
                           min_duration = "0.02"
                         ))

# Compute pairwise contrasts (comparing condition0 vs condition1) for each threshold
# Use Tukey adjustment for multiple comparisons.
contrast_results <- contrast(emm_by_thresh, method = "pairwise", adjust = "tukey")
contrasts_df <- as.data.frame(contrast_results)
print(contrasts_df)

# Plot the results:
# Use the "ratio" column (not "estimate") and set the horizontal reference line at 1.
ggplot(contrasts_df, aes(x = threshold, y = ratio)) +
  geom_line(size = 1) +
  geom_point(aes(color = p.value < 0.05), size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(title = "Contrast: Condition Difference Across Thresholds\n(min_duration = 0.02)",
       x = "Threshold",
       y = "Ratio (Condition0 / Condition1)",
       color = "p < 0.05") +
  theme_minimal() +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "black"))








library(emmeans)
library(ggplot2)

# 1) Create a reference grid for your simpler model, on the response scale
rg <- ref_grid(model_simple, type = "response", nesting = NULL)

# 2) Decide how many threshold points you want in your grid
threshold_seq <- seq(
  min(as.numeric(as.character(long_df$threshold))), 
  150,
  length.out = 10
)

# 3) Retrieve *all* factor levels of min_duration
#    so we can compute predictions for each one
all_min_dur_levels <- levels(long_df$min_duration)

# 4) Compute EMMs for 'condition' BY both 'threshold' and 'min_duration'
emm_by_all <- emmeans(
  rg,
  ~ condition,  # factor of interest
  by = c("threshold", "min_duration"),
  at = list(
    threshold = threshold_seq,
    min_duration = all_min_dur_levels
  )
)

# 5) Compute pairwise contrasts (condition0 vs. condition1) for each threshold × min_duration
contrasts_all <- contrast(emm_by_all, method = "pairwise", adjust = "tukey")
contrasts_all_df <- as.data.frame(contrasts_all)
head(contrasts_all_df)

ggplot(contrasts_all_df, aes(x = threshold, y = ratio, color = min_duration, group = min_duration)) +
  geom_line(size = 1) +
  # Mark points, coloring them by significance
  geom_point(aes(shape = p.value < 0.05), size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    title = "Contrast: Condition Differences Across Thresholds & Window Sizes",
    x = "Threshold",
    y = "Ratio (Condition0 / Condition1)",
    color = "Window Size",
    shape = "p < 0.05"
  ) +
  theme_minimal() +
  scale_shape_manual(values = c("TRUE" = 19, "FALSE" = 1))


ggplot(contrasts_all_df, aes(x = threshold, y = ratio, color = min_duration, group = min_duration)) +
  geom_line(size = 1) +
  # Mark points, coloring them by significance
  geom_point(aes(shape = p.value < 0.05), size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    title = "Contrast: Condition Differences Across Thresholds & Window Sizes",
    x = "Threshold",
    y = "Ratio (Condition0 / Condition1)",
    color = "Window Size",
    shape = "p < 0.05"
  ) +
  theme_minimal() +
  scale_shape_manual(values = c("TRUE" = 19, "FALSE" = 1))



ggplot(contrasts_all_df, aes(x = threshold, y = ratio)) +
  geom_line(aes(color = p.value < 0.05, group = 1), size = 1) +
  geom_point(aes(color = p.value < 0.05), size = 3) +
  facet_wrap(~ min_duration, scales = "free_y") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    title = "Contrast: Condition Differences Across Thresholds (by Window Size)",
    x = "Threshold",
    y = "Ratio (Condition0 / Condition1)",
    color = "p < 0.05"
  ) +
  theme_minimal() +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "black"))









# Load necessary packages
library(dplyr)
library(tidyr)
library(ggplot2)

# Define a grid for prediction:
# Use a sequence for threshold; and all levels for min_duration and condition.
threshold_seq <- seq(
  min(long_df$threshold),  # threshold is numeric
  150,
  length.out = 10
)

grid_df <- expand.grid(
  threshold = threshold_seq,
  min_duration = levels(long_df$min_duration),
  condition = levels(long_df$condition)
)

# Set the offset to 1 so that both conditions are comparable (since the offset would cancel in ratios)
grid_df$offset <- 1

# Predict the response (rate) using the simpler model on the new grid.
# type = "response" returns predictions on the original response scale.
grid_df$predicted <- predict(model_simple, newdata = grid_df, type = "response")

# Reshape data so that we get one row per combination of threshold and min_duration,
# with separate columns for each condition's prediction.
ratio_df <- grid_df %>%
  select(threshold, min_duration, condition, predicted) %>%
  pivot_wider(
    names_from = condition,
    values_from = predicted,
    names_prefix = "cond"
  ) %>%
  # Compute the ratio between conditions; here we use ratio = cond0 / cond1
  mutate(ratio = cond0 / cond1)

# Print the head of the data frame to check:
head(ratio_df)

# Now, plot the ratio vs. threshold.
# A ratio of 1 means no difference between conditions.
ggplot(ratio_df, aes(x = threshold, y = ratio, color = min_duration, group = min_duration)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    title = "Contrast: Condition Differences Across Thresholds & Window Sizes",
    x = "Threshold",
    y = "Ratio (Condition0 / Condition1)",
    color = "Window Size"
  ) +
  theme_minimal()











all_min_dur <- levels(long_df$min_duration)
emm_by_all <- emmeans(rg, ~ condition, by = c("min_duration", "threshold"),
                      at = list(
                        threshold = threshold_seq,
                        min_duration = all_min_dur
                      ))
contrast_all <- contrast(emm_by_all, method = "pairwise", adjust = "tukey")
contrasts_all_df <- as.data.frame(contrast_all)
head(contrasts_all_df)



library(emmeans)

# Create a reference grid from the simpler model on the response scale.
rg <- ref_grid(model_simple, type = "response", nesting = NULL)

# Define a grid for threshold. (Adjust length.out as desired.)
threshold_seq <- seq(
  min(as.numeric(as.character(long_df$threshold))),
  150,
  length.out = 10
)

# Retrieve all window size levels from your factor
all_min_dur <- levels(long_df$min_duration)

# Compute estimated marginal means for condition by both threshold and min_duration.
emm_by_all <- emmeans(rg, 
                      ~ condition, 
                      by = c("min_duration", "threshold"),
                      at = list(
                        threshold = threshold_seq,
                        min_duration = all_min_dur
                      ))

# Compute pairwise contrasts comparing condition0 vs condition1 
# with Tukey adjustment for multiple comparisons.
contrast_all <- contrast(emm_by_all, method = "pairwise", adjust = "tukey")
contrasts_df <- as.data.frame(contrast_all)
print(contrasts_df)





library(dplyr)
library(ggplot2)

# Convert 'threshold' from factor to numeric, then create a new factor for plotting
plot_df <- contrasts_df %>%
  mutate(threshold_numeric = as.numeric(as.character(threshold)),
         threshold_f = factor(round(threshold_numeric, 1)))

# Now create the heatmap
ggplot(plot_df, aes(x = threshold_f, y = min_duration, fill = ratio)) +
  geom_tile(color = "gray") +
  geom_text(aes(label = ifelse(p.value < 0.05,
                               paste0(sprintf("%.2f", ratio), "*"),
                               sprintf("%.2f", ratio))),
            color = "black", size = 4) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       midpoint = 1,
                       name = "Ratio (cond0/cond1)") +
  labs(title = "Matrix of Condition Differences Across Thresholds and Window Sizes",
       x = "Threshold",
       y = "Window Size") +
  theme_minimal()





library(splines)
library(dplyr)
library(tidyr)
library(ggplot2)

# 1) Create a grid for threshold, min_duration, condition
threshold_seq <- seq(38, 150, length.out = 10)  # 10 points from ~min to 150
all_durations <- levels(long_df$min_duration)
all_conditions <- levels(long_df$condition)     # "0", "1"

grid_df <- expand.grid(
  threshold = threshold_seq,
  min_duration = all_durations,
  condition = all_conditions
)

# 2) Provide a consistent offset (e.g., 1) so the ratio is purely about the predicted rates
grid_df$offset <- 1

# 3) Because your model uses ns(threshold, df=5), you must ensure
#    that the same spline transformation is applied to 'threshold' in newdata.
#    R automatically does this if 'threshold' is numeric and your formula uses ns(...).

# 4) Predict from your fitted model
grid_df$predicted <- predict(model_simple, newdata = grid_df, type = "response")

# 5) Pivot so that each row has predicted0 and predicted1 side by side
ratio_df <- grid_df %>%
  select(threshold, min_duration, condition, predicted) %>%
  pivot_wider(names_from = condition, values_from = predicted, names_prefix = "cond") %>%
  mutate(ratio = cond0 / cond1)

head(ratio_df)

# 6) Plot the ratio as a heatmap (threshold vs min_duration). A ratio of 1 means no difference.
ggplot(ratio_df, aes(
  x = factor(round(threshold,1)),  # factor for discrete x-axis
  y = min_duration,
  fill = ratio
)) +
  geom_tile(color = "gray") +
  geom_text(aes(label = sprintf("%.2f", ratio)), color = "black", size = 4) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red",
                       midpoint = 1,
                       name = "Ratio (cond0/cond1)") +
  labs(
    title = "Matrix of Condition Differences (Manual Prediction)\nAcross Thresholds and Window Sizes",
    x = "Threshold",
    y = "Window Size"
  ) +
  theme_minimal()

