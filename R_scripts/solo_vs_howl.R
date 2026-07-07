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


setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#Import data
file_name = "../data/each_one_df.csv"

#read data
data = read.table(file_name, header=TRUE,sep=',')

#defining outcomes
mi			    <-as.numeric(data$mi)

#defining predictors (categorical)
rec_id 	                <- as.factor(data$rec_id)
individual 		          <- as.factor(data$individual)
condition1		          <- as.factor(data$condition_1)
condition2              <- relevel(as.factor(data$condition_2), ref = "solo")


#Create dataframe
all_data=data.frame( mi, individual, condition1, condition2, rec_id)

#Filter to keep only required set
all_data <- all_data %>% filter(condition1 == "chorus")
all_data$condition <- all_data$condition1 == all_data$condition2


# Extract rec_id1
all_data$rec_id <- as.character(all_data$rec_id)
all_data$rec_id1 <- sapply(all_data$rec_id, function(x) {
  parts <- strsplit(x, "_")[[1]]
  paste(parts[1:3], collapse = "_")
})

#Extract rec_id2
all_data$rec_id2 <- sapply(all_data$rec_id, function(x) {
  parts <- strsplit(x, "_")[[1]]
  paste(parts[4:6], collapse = "_")
})

head(all_data)
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
## Main GLMM Analysis at the group level------------------------ ##
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##

nul<- lmer( mi ~ 1             + (1 + condition2 | individual) + (1 | individual:rec_id1) , data= all_data, REML = FALSE )
v0 <- lmer( mi ~ condition2    + (1 + condition2 | individual) + (1 | individual:rec_id1) , data= all_data, REML = FALSE )

aov.out = anova(nul,v0)
aov.out

## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
## Individual statistics with GLMM------------------------------ ##
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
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

# Loop over each unique individual
for (indiv in unique(all_data$individual)) {
  
  # Subset the data for the current individual
  df_sub <- subset(all_data, individual == indiv)
  
  # Ensure that 'rec_id1' is a factor within the subset
  df_sub$rec_id1 <- as.factor(df_sub$rec_id1)
  
  # Summarize (group by condition2, rec_id1) and get mean
  df_sub <- df_sub %>%
    dplyr::group_by(condition2, rec_id1) %>%
    dplyr::summarise(mi = mean(mi, na.rm = TRUE), .groups = "drop") %>%
    dplyr::ungroup()
  
  # Check the number of levels for 'rec_id1'
  num_rec_id1 <- length(unique(df_sub$rec_id1))
  if (num_rec_id1 < 2) {
    warning(paste("Not enough levels for random effects in individual:", indiv))
    next
  }
  
  #---------------------------
  # Fit Null Model with Warnings+Errors handled
  #---------------------------
  m_sub_null <- tryCatch(
    withCallingHandlers(
      {
        lmer(
          mi ~ 1 + (1 | rec_id1),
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
          mi ~ condition2 + (1 | rec_id1),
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
  p_val  <- raw_p
  
  # Get the significance level (stars)
  sig    <- sig_code(raw_p)
  
  # Get the estimate and standard error for 'condition2'
  coef_full <- summary(m_sub_full)$coefficients
  cat("\nCoefficients for individual", indiv, ":\n")
  print(rownames(coef_full))
  
  if ("condition2chorus" %in% rownames(coef_full)) {
    est <- round(coef_full["condition2chorus", "Estimate"], 2)
    se  <- round(coef_full["condition2chorus", "Std. Error"], 2)
  } else {
    est <- NA
    se  <- NA
    warning(paste("Predictor 'condition2chorus' not found in coefficients for individual:", indiv))
  }
  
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
      stringsAsFactors = FALSE
    )
  )
}

# Sort and print
results_df <- results_df[order(results_df$estimate), ]
print(results_df)

# Write the results to a CSV file
write.csv(results_df, "results/solo_vs_chorus_results.csv", row.names = FALSE)



