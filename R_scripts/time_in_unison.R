cat("\f")
rm(list=ls())

# Init
graphics.off()
library(lme4)

#Run from RStudio (folder of this script) or from R_scripts/ with Rscript
if (rstudioapi::isAvailable()) setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

## ------------------------------------------------------------- ##
## Time in unison at 15 cents : real vs artificial vocalisations  ##
## ------------------------------------------------------------- ##
#Tables written by notebooks 4 (same-individual control) and 5 (leader-follower control) : one row per vocalisation
#n_overlap = frames where both wolves vocalise, n_unison = frames among them where the wolves are within 15 cents
#Binomial GLMM on (n_unison, n_overlap - n_unison) : random intercepts for the natural chorus (rec_id) nested in dyad,
#and one random intercept per vocalisation (obs) for overdispersion. Effect of condition tested with a likelihood ratio test.

results <- data.frame()
for (dataset in c("same_individual", "leader_follower")) {
  data <- read.table(paste("../data/time_in_unison_", dataset, ".csv", sep = ""), header = TRUE, sep = ',')

  #Make sure you are working with the correct dataset
  print(table(data$condition))

  data$condition <- relevel(as.factor(data$condition), ref = "control")
  data$dyad      <- as.factor(data$dyad)
  data$rec_id    <- as.factor(data$rec_id)
  data$obs       <- as.factor(seq_len(nrow(data)))

  v0  <- glmer(cbind(n_unison, n_overlap - n_unison) ~ condition + (1 | dyad / rec_id) + (1 | obs), data = data, family = binomial
               , control = glmerControl(optimizer = "bobyqa"), nAGQ = 1)
  nul <- update(v0, . ~ . - condition)

  aov.out <- anova(nul, v0)
  print(aov.out)

  estimate <- fixef(v0)["conditionchorus"]
  se       <- sqrt(vcov(v0)["conditionchorus", "conditionchorus"])

  results <- rbind(results, data.frame(dataset      = dataset
                                       , threshold    = 15
                                       , n_real       = sum(data$condition == "chorus")
                                       , n_artificial = sum(data$condition == "control")
                                       , estimate     = estimate
                                       , se           = se
                                       , odds_ratio   = exp(estimate)
                                       , chisq        = aov.out$Chisq[2]
                                       , df           = aov.out$Df[2]
                                       , p            = aov.out$`Pr(>Chisq)`[2]))
}
rownames(results) <- NULL
print(results, digits = 3)
write.csv(results, "results/time_in_unison.csv", row.names = FALSE)
