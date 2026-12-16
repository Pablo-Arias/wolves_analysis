cat("\f")
rm(list=ls())

# Init
graphics.off()
library(lme4)
library(dplyr)

#Run from RStudio (folder of this script) or from R_scripts/ with Rscript
if (rstudioapi::isAvailable()) setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#Names of the eight measures (columns written by "2- Descriptive statistics.ipynb")
measures <- c("f0_mean", "f0_std", "f0_range", "voc_length", "f0_min", "f0_max", "co_fv", "co_fm")


## ------------------------------------------------------------- ##
## Function : one LMM per measure, chorus vs solo                 ##
## ------------------------------------------------------------- ##
#random_part is the random structure, e.g. "(1 | individual)"
#The effect of condition is tested with a likelihood ratio test (model with vs without condition)
#estimate = chorus - solo (solo is the reference level), with its SE and Wald 95% CI
test_measures <- function(data, random_part) {
  data$condition <- relevel(as.factor(data$condition), ref = "solo")
  results <- data.frame()
  for (m in measures) {
    data$measure <- as.numeric(data[[m]])

    nul <- lmer(as.formula(paste("measure ~ 1 +", random_part)), data = data, REML = FALSE)
    v0  <- lmer(as.formula(paste("measure ~ condition +", random_part)), data = data, REML = FALSE)
    aov.out <- anova(nul, v0)

    estimate <- fixef(v0)["conditionchorus"]
    se       <- sqrt(vcov(v0)["conditionchorus", "conditionchorus"])

    results <- rbind(results, data.frame(measure  = m
                                         , estimate = estimate
                                         , se       = se
                                         , ci_low   = estimate - 1.96 * se
                                         , ci_high  = estimate + 1.96 * se
                                         , chisq    = aov.out$Chisq[2]
                                         , df       = aov.out$Df[2]
                                         , p        = aov.out$`Pr(>Chisq)`[2]))
  }
  rownames(results) <- NULL
  return(results)
}


## ------------------------------------------------------------- ##
## Main analysis : one value per contour, 17 wolves (Table 1)     ##
## ------------------------------------------------------------- ##
data <- read.table("../data/descriptive_measures.csv", header = TRUE, sep = ',')

#Make sure you are working with the correct dataset (121 solo and 178 chorus contours, 17 wolves)
table(data$condition)
length(unique(data$individual))

#Random intercept per wolf
main_results <- test_measures(data, "(1 | individual)")
print(main_results, digits = 3)
write.csv(main_results, "results/descriptive_statistics.csv", row.names = FALSE)


## ------------------------------------------------------------- ##
## Control : sub-vocalisations (Table S5)                         ##
## ------------------------------------------------------------- ##
data_sub <- read.table("../data/descriptive_measures_sub_vocalisations.csv", header = TRUE, sep = ',')
table(data_sub$condition)

#Fragments of the same contour are not independent : random intercept per contour, nested in wolf
control_results <- test_measures(data_sub, "(1 | individual/contour_id)")
print(control_results, digits = 3)
write.csv(control_results, "results/descriptive_statistics_sub_vocalisations.csv", row.names = FALSE)
