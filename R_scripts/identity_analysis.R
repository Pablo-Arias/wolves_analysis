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

#Run from RStudio (folder of this script) or from R_scripts/ with Rscript
if (rstudioapi::isAvailable()) setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#Import data
file_name = "../data/pack_mi_df.csv"

#read data
data = read.table(file_name, header=TRUE,sep=',')
head(data)

#defining outcomes
measure			                <- as.numeric(data$dtw_norm_path)

#The two calls of each comparison: call_group_id is "<call A>_<call B>", each call id has 3 parts (e.g. ama_solo_1)
call_a <- sapply(as.character(data$call_group_id), function(x) paste(strsplit(x, "_")[[1]][1:3], collapse = "_"))
call_b <- sapply(as.character(data$call_group_id), function(x) paste(strsplit(x, "_")[[1]][4:6], collapse = "_"))

#rec_id is the call of ind1 (names are sorted alphabetically), so the call of ind2 is the other one
call_ind1 <- as.character(data$rec_id)
call_ind2 <- ifelse(call_a == call_ind1, call_b, call_a)

#Each comparison is entered once for each of the two wolves (with that wolf's own call),
#otherwise a wolf only gets the between-individual comparisons with wolves later in the alphabet (e.g. yuk gets none)
side_1 <- data.frame(measure, individual = data$ind1, partner = data$ind2, rec_id1 = call_ind1, same_individual = data$same_individual, same_pack = data$same_pack)
side_2 <- data.frame(measure, individual = data$ind2, partner = data$ind1, rec_id1 = call_ind2, same_individual = data$same_individual, same_pack = data$same_pack)

#create new dataframe
all_data <- rbind(side_1, side_2)
all_data$individual      <- as.factor(all_data$individual)
all_data$partner         <- as.factor(all_data$partner)
all_data$same_individual <- as.factor(all_data$same_individual)
all_data$same_pack       <- as.factor(all_data$same_pack)

# Keep it minimal
reduced_df <- all_data %>%
  dplyr::group_by(same_individual, individual) %>%
  dplyr::summarise(measure = mean(measure, na.rm = TRUE), .groups = "drop") %>%
  dplyr::ungroup()


## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
## Main GLMM Analysis at the group level------------------------ ##
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##

nul<- lmer( measure ~ 1            	     + (1 | individual) , data= reduced_df, REML = FALSE )
v0 <- lmer( measure ~ same_individual    + (1 | individual) , data= reduced_df, REML = FALSE )

aov.out = anova(nul,v0)
aov.out

library(sjPlot)
plot_model(v0, type = "pred", terms = "same_individual")

## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
## Individual statistics with GLMM------------------------------ ##
## ------------------------------------------------------------- ##
## ------------------------------------------------------------- ##
# Initialize an empty list to store results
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
  individual    = character(),
  chisq         = numeric(),
  df            = numeric(),
  p_value       = numeric(),
  significance  = character(),
  estimate      = numeric(),
  std_error     = numeric(),
  stringsAsFactors = FALSE
)

# Loop over each unique individual
for (indiv in unique(all_data$individual)) {
  
  # Subset the data for the current individual
  df_sub <- subset(all_data, individual == indiv)
  
  df_sub <- df_sub %>%
    group_by(same_individual, rec_id1) %>%
    summarise(measure = mean(measure, na.rm = TRUE), .groups = "drop") %>%
    ungroup()
  
  # Ensure that 'rec_id1' is a factor within the subset
  df_sub$rec_id1 <- as.factor(df_sub$rec_id1)
  
  # Check the number of levels for 'rec_id1'
  num_rec_id1 <- length(unique(df_sub$rec_id1))
  
  # Ensure there are enough levels to justify random effects
  if (num_rec_id1 < 2) {
    warning(paste("Not enough levels for random effects in individual:", indiv))
    next  # Skip to the next iteration if insufficient levels
  }
  
  # Fit the Null Model: Intercept + Random Effects
  m_sub_null <- tryCatch(
    lmer(
      measure ~ 1 + (1 | rec_id1),       # random intercept per rec_id1 
      data = df_sub, 
      REML = FALSE
    ),
    error = function(e) { 
      warning(paste("Null model failed for individual:", indiv, "\n", e))
      return(NULL) 
    }
  )
  
  # Proceed only if the null model was fitted successfully
  if (is.null(m_sub_null)) next
  
  # Fit the Full Model: same_individual + Random Effects
  m_sub_full <- tryCatch(
    lmer(
      measure ~ same_individual + (1 | rec_id1),      # random intercept per rec_id1 
      data = df_sub, 
      REML = FALSE
    ),
    error = function(e) { 
      warning(paste("Full model failed for individual:", indiv, "\n", e))
      return(NULL) 
    }
  )
  
  # Proceed only if the full model was fitted successfully
  if (is.null(m_sub_full)) next
  
  # Compare the Null and Full Models using Likelihood Ratio Test (LRT)
  test_sub <- anova(m_sub_null, m_sub_full)
  
  # Extract the test statistics from the second row (Full model)
  chi_sq <- round(test_sub[2, "Chisq"], 2)
  df_val <- test_sub[2, "Df"]
  # Capture the raw p-value before rounding for significance coding
  raw_p  <- test_sub[2, "Pr(>Chisq)"]
  p_val  <- round(raw_p, 8)
  
  # Get the significance level (stars)
  sig    <- sig_code(raw_p)
  
  # Get the estimate and standard error for the predictor 'same_individual'
  coef_full <- summary(m_sub_full)$coefficients
  
  # Check the row names to see how your predictor is labeled.
  # If your predictor is a factor, its coefficient might have a different name.
  print(paste("Coefficients for individual", indiv, ":"))
  print(rownames(coef_full))
  
  # Adjust the row name below if necessary. In this case, we use "same_individualTrue"
  if ("same_individualTrue" %in% rownames(coef_full)) {
    est <- round(coef_full["same_individualTrue", "Estimate"], 2)
    se  <- round(coef_full["same_individualTrue", "Std. Error"], 2)
  } else {
    est <- NA
    se  <- NA
    warning(paste("Predictor 'same_individual' not found in coefficients for individual:", indiv))
  }
  
  # Append the results to the data frame
  results_df <- rbind(
    results_df,
    data.frame(
      individual    = indiv,
      chisq         = chi_sq,
      df            = df_val,
      p_value       = p_val,
      estimate      = est,
      std_error     = se,
      significance  = sig,
      stringsAsFactors = FALSE
    )
  )
}

results_df <- results_df[order(results_df$estimate), ]
results_df
# Write the results to a CSV file
write.csv(results_df, "results/identity_results.csv", row.names = FALSE)

