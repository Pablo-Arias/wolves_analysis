cat("\f")
rm(list=ls())

# Init
graphics.off()
library("MASS")
library(afex)
library(phia)
library(doBy)
library(effsize)
library(lmerTest);
library(dplyr);
library("sjPlot")
library(ggplot2)
library(ggeffects)
library(dplyr)
library(sjPlot)

library(dplyr)
library(tidyr)
library(stats)
library(broom)


setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#Import data
file_name = "../data/permutation_statistics_high_threshold_with_durations_100_calls.csv"

#read data
data = read.table(file_name, header=TRUE,sep=',')
data <- data[data$target_cts == 0, ]
data <- data[data$min_duration == 0.01, ]
head(data)

#defining outcomes
nb_artificial_clusters		<-as.numeric(data$nb_artificial_clusters)
nb_real_clusters			    <-as.numeric(data$nb_real_clusters)
nb_artificially_created_control_vocalisations     <-    as.numeric(data$nb_artificially_created_control_vocalisations)
nb_chorus_vocalisations                           <-    as.numeric(data$nb_chorus_vocalisations)


#defining predictors (categorical)
min_duration 	<- as.numeric(data$min_duration)
threshold 	  <- as.numeric(data$threshold)

#Create dataframe
all_data=data.frame( nb_artificial_clusters, nb_real_clusters, nb_artificially_created_control_vocalisations, nb_chorus_vocalisations, min_duration, threshold)

head(data)

## ----- Format data 

# 1) Pivot from wide to long
long_df <- all_data %>%
  # For convenience, keep the columns we need
  select(
    nb_real_clusters,
    nb_artificial_clusters,
    nb_chorus_vocalisations,
    nb_artificially_created_control_vocalisations,
    threshold,
    min_duration
  ) %>%
  # pivot
  pivot_longer(
    cols = c("nb_real_clusters", "nb_artificial_clusters"),
    names_to = "variable",
    values_to = "count"
  ) %>%
  mutate(
    condition = if_else(variable == "nb_real_clusters", 1, 0),
    offset    = if_else(variable == "nb_real_clusters",
                        nb_chorus_vocalisations,
                        nb_artificially_created_control_vocalisations
    )
  )


# 2) Fit a Poisson GLM
# We'll do a simple linear effect of threshold + Condition + their interaction
# Condition is numeric (0 or 1), you might prefer factor(Condition) ~ ...
# We'll incorporate offset as offset(log(offset)) in the formula.
model <- glm(formula = count ~ factor(condition) * threshold + offset(log(offset)), data = long_df, family = poisson(link = "log"))

summary(model)


# Generate predictions across threshold values for each condition level.
predictions <- ggpredict(model, terms = c("threshold", "condition"))

# Plot the predictions.
plot(predictions) +
  labs(
    x = "Threshold",
    y = "Predicted Count",
    color = "Condition"
  ) +
  theme_minimal()



# A More complex model with splines
library(splines)

model_spline <- glm(
  formula = count ~ factor(condition) * ns(threshold, df=15) + offset(log(offset)),
  data = long_df,
  family = poisson(link = "log")
)
summary(model_spline)

# Generate predictions from the spline model for each level of condition over threshold
predictions_spline <- ggpredict(model_spline, terms = c("threshold", "condition"))

# Plot the predictions
plot(predictions_spline) +
  labs(
    x = "Threshold",
    y = "Predicted Count",
    color = "Condition"
  ) +
  theme_minimal()


