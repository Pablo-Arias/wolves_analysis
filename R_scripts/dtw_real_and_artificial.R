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

#Run from RStudio (folder of this script) or from R_scripts/ with Rscript
if (rstudioapi::isAvailable()) setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#---SELECT THE METHOD -- everything else is autmatic
#method = "main_method" 
method = "method_leader_follower"

#With Rscript, the method can also be given as argument : Rscript dtw_real_and_artificial.R main_method
args = commandArgs(trailingOnly = TRUE)
if (length(args) > 0) method = args[1]

#Import data

file_name = paste("../data/dtw_artificial_vs_real_for_individual_statistics_",method, ".csv", sep="")


#read data
data = read.table(file_name, header=TRUE,sep=',')
head(data)

#Make sure you are working with the correct dataset
tapply(data$rec_id, data$condition, function(x) length(unique(x)))
tapply(data$unique_id, data$condition, function(x) length(unique(x)))

unique(data$ind)

#defining outcomes
measure			    <-as.numeric(data$dtw_norm_path)

#defining predictors (categorical)
u_id 	          <- as.factor(data$unique_id)
rec_id 	        <- as.factor(data$rec_id)
individual 		  <- as.factor(data$ind)
partner 		    <- as.factor(data$partner)
dyad 		        <- as.factor(data$dyad)
condition		    <- as.factor(data$condition)

#Create dataframe
all_data=data.frame( individual, partner, dyad, condition, u_id, rec_id, measure)


head(data)
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
## Main GLMM Analysis at the group level - one measure per dyad, per recording  ##
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##

# One value per recording: mean of the real chorus, and mean of its artificial controls
# (the csv has each pair twice, once per individual, so keep each artificial/real vocalisation once)
reduced_df <- all_data %>%
  dplyr::distinct(u_id, .keep_all = TRUE) %>%
  dplyr::group_by(condition, dyad, rec_id) %>%
  dplyr::summarise(measure = mean(measure, na.rm = TRUE), .groups = "drop") %>%
  dplyr::ungroup()

# Control as reference level, so the estimate is natural minus artificial
reduced_df$condition <- relevel(factor(reduced_df$condition), ref = "control")

# Random intercepts for dyad and for recording within dyad (the real and control values of a recording are paired)
nul<- lmer( measure ~ 1            + (1 | dyad/rec_id) , data= reduced_df, REML = FALSE )
v0 <- lmer( measure ~ condition    + (1 | dyad/rec_id) , data= reduced_df, REML = FALSE )

aov.out = anova(nul,v0)
aov.out

summary(v0)

## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
## GLMM Analysis - Individual statisitics ---------------------- ##
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
#Import data specifically done for individual statistics
file_name = paste("../data/dtw_artificial_vs_real_for_individual_statistics_",method,".csv", sep="")
data = read.table(file_name, header=TRUE,sep=',')

head(data)

#Make sure you are working with the correct dataset
tapply(data$rec_id, data$condition, function(x) length(unique(x)))
tapply(data$unique_id, data$condition, function(x) length(unique(x)))

#defining outcomes
measure			    <-as.numeric(data$dtw_norm_path)

#defining predictors (categorical)
rec_id 	        <- as.factor(data$rec_id)
u_id 	          <- as.factor(data$unique_id)
individual 		  <- as.factor(data$ind)
partner 		    <- as.factor(data$partner)
dyad 		        <- as.factor(data$dyad)
condition		    <- as.factor(data$condition)
condition       <- relevel(condition, ref = "control")

#Create dataframe
all_data=data.frame( individual, partner, dyad, condition, rec_id, u_id, measure)
head(all_data)

# Define a function to assign significance codes based on p-value
sig_code <- function(p) {
  if (p <= 0.001) {
    return("***")
  } else if (p <= 0.01) {
    return("**")
  } else if (p <= 0.05) {
    return("*")
  } else if (p <= 0.1) {
    return(".")
  } else {
    return("")
  }
}

# Initialize an empty data frame to store results
results_df <- data.frame(
  individual   = character(),
  chisq        = numeric(),
  df           = numeric(),
  p_value      = numeric(),
  significance = character(),
  estimate     = numeric(),
  std_error    = numeric(),
  stringsAsFactors = FALSE
)

t_results_df <- data.frame(
  individual     = character(),
  ttest_p        = numeric(),
  ttest_e        = numeric(),
  significance   = character()
)

# Loop over each unique individual
for (indiv in unique(all_data$individual)) {
  # Subset the data for the current individual
  df_sub <- subset(all_data, individual == indiv)
  
  # Summarize (group by condition2, rec_id1) and get mean
  df_sub <- df_sub %>%
    dplyr::group_by(condition, rec_id) %>%
    dplyr::summarise(measure = mean(measure, na.rm = TRUE), .groups = "drop") %>%
    dplyr::ungroup()
  
  # Check the number of levels for 'rec_id1'
  rec_id <- length(unique(df_sub$rec_id))
  if (rec_id < 2) {
    warning(paste("Not enough rec_id levels for random effects in individual:", indiv))
    next
  }
  
  #---------------------------
  # Fit Null Model with Warnings+Errors handled
  #---------------------------
  m_sub_null <- tryCatch(
    withCallingHandlers(
      {
        lmer(
          measure ~ 1 + (1 | rec_id),
          data = df_sub,
          REML = FALSE
        )
      },
      warning = function(w) {
        # Convert warnings to messages so you can skip if you like
        message(paste("Warning in Null model for", indiv, ":", conditionMessage(w)))
      }
    ),
    error = function(e) {
      warning(paste("Null model failed for individual:", indiv, "\n", e))
      return(NULL)
    }
  )
  
  # Skip if the null model was not fitted successfully
  if (is.null(m_sub_null)) next
  
  # Also check if the null model is singular
  if (lme4::isSingular(m_sub_null, tol = 1e-4)) {
    warning(paste("Null model is singular for individual:", indiv))
    next
  }
  
  #---------------------------
  # Fit Full Model with Warnings+Errors handled
  #---------------------------
  m_sub_full <- tryCatch(
    withCallingHandlers(
      {
        lmer(
          measure ~ condition + (1 | rec_id),
          data = df_sub,
          REML = FALSE
        )
      },
      warning = function(w) {
        # Convert warnings to messages so you can skip if you like
        message(paste("Warning in Full model for", indiv, ":", conditionMessage(w)))
      }
    ),
    error = function(e) {
      warning(paste("Full model failed for individual:", indiv, "\n", e))
      return(NULL)
    }
  )
  
  # Skip if the full model was not fitted successfully
  if (is.null(m_sub_full)) next
  
  # Check if the full model is singular
  if (lme4::isSingular(m_sub_full, tol = 1e-4)) {
    warning(paste("Full model is singular for individual:", indiv))
    next
  }
  
  # Compare the Null and Full Models using Likelihood Ratio Test (LRT)
  test_sub <- anova(m_sub_null, m_sub_full)
  
  # Extract the test statistics from the second row (Full model)
  chi_sq <- round(test_sub[2, "Chisq"], 2)
  df_val <- test_sub[2, "Df"]
  raw_p  <- test_sub[2, "Pr(>Chisq)"]
  p_val  <- round(raw_p, 3)
  
  # Get the significance level (stars)
  sig    <- sig_code(raw_p)
  
  # Get the estimate and standard error for 'condition2'
  coef_full <- summary(m_sub_full)$coefficients
  cat("\nCoefficients for individual", indiv, ":\n")
  print(rownames(coef_full))
  
  if ("conditionchorus" %in% rownames(coef_full)) {
    est <- round(coef_full["conditionchorus", "Estimate"], 2)
    se  <- round(coef_full["conditionchorus", "Std. Error"], 2)
  } else {
    est <- NA
    se  <- NA
    warning(paste("Predictor 'conditioncontrol' not found in coefficients for individual:", indiv))
  }
  
  
  ## ---- t-test ---------------
  # Pivot to wide format so each subject's two conditions are side by side
  df_wide <- df_sub %>%
    pivot_wider(
      id_cols       = rec_id,
      names_from    = condition,
      values_from   = measure
    )
  # Perform the paired t-test
  t_result <- t.test(df_wide$control, df_wide$chorus, paired = TRUE)
  ttest_p = t_result$p.value
  ttest_e = unname(t_result$estimate)
  t_sig    <- sig_code(raw_p)
  
  t_results_df <- rbind(t_results_df, 
                      data.frame(
                          individual   = indiv,
                          ttest_p      = ttest_p,
                          ttest_e      = ttest_e,
                          significance = t_sig
                       )
                  )
  
  # Append the results to the data frame
  results_df <- rbind(
    results_df,
    data.frame(
      individual   = indiv,
      chisq        = chi_sq,
      df           = df_val,
      p_value      = p_val,
      estimate     = est,
      std_error    = se,
      significance = sig,
      ttest_p      = ttest_p,
      ttest_e      = ttest_e,
      stringsAsFactors = FALSE
    )
  )
}
warnings() 

# Sort and print
results_df <- results_df[order(results_df$estimate), ]
print(results_df)

print(t_results_df)

# Write the results to a CSV file
write.csv(results_df, paste("results/artificial_vs_chorus_results_method_",method,".csv", sep=""), row.names = FALSE)







