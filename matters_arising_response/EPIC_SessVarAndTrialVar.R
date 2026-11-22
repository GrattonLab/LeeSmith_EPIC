###############################################################################
# SINGLE-TRIAL SUBJECT-LEVEL MIXED MODEL ANALYSIS 
###############################################################################

library(lme4)

task_files <- c("Flanker_RT_TrialLevel.csv", "PrimeProbe_RT_TrialLevel.csv", "STROOP_RT_TrialLevel.csv")
task_names <- c("Flanker", "PrimeProbe", "STROOP")

all_models <- list()
summary_results <- data.frame()

for(task_index in seq_along(task_files)) {
  cat("\n====================================================\n")
  cat("PROCESSING TASK:", task_names[task_index], "\n")
  
  dat <- read.csv(task_files[task_index])
  dat$SubjectID <- factor(dat$SubjectID)
  dat$Session   <- factor(dat$Session)
  
  subjects <- unique(dat$SubjectID)
  
  for(subj in subjects) {
    cat("Fitting Single-Subject Model for Subject:", as.character(subj), "\n")
    subdat <- subset(dat, SubjectID == subj)

    # Coerce session indexing to continuous vs categorical blocks
    subdat$SessionNum <- as.numeric(as.character(subdat$Session)) 
    subdat$Session    <- factor(subdat$Session)                  

    # Fit Single-Trial Hierarchical Model using REML for Unbiased Covariances
    # CongruencyEC * SessionNum isolates across-session practice/learning effects
    fit <- lmer(
      RT ~ CongruencyEC * SessionNum + TrialSequence + (1 + CongruencyEC | Session),
      data = subdat,
      REML = TRUE
    )
    
    model_name <- paste(task_names[task_index], subj, sep = "_")
    all_models[[model_name]] <- fit
    
    # Extract Fixed Estimates and Covariances
    fe <- fixef(fit)
    vc <- VarCorr(fit)
    
    session_intercept_variance <- attr(vc$Session, "stddev")[1]^2
    congruency_slope_variance   <- attr(vc$Session, "stddev")[2]^2
    intercept_slope_correlation <- attr(vc$Session, "correlation")[1,2]
    residual_variance           <- sigma(fit)^2
    
    # Build a comprehensive row tracking all variables safely
    temp <- data.frame(
      Task = task_names[task_index],
      SubjectID = as.character(subj),
      
      # Fixed Effects Coefficients
      Intercept = unname(fe["(Intercept)"]),
      CongruencyFixedEffect = unname(fe["CongruencyEC"]),
      SessionNumFixedEffect = unname(fe["SessionNum"]),
      Congruency_x_SessionNumFixedEffect = unname(fe["CongruencyEC:SessionNum"]),
      TrialSequenceFixedEffect = unname(fe["TrialSequence"]),
      
      # Isolated Variance Parameters
      SessionInterceptVariance = session_intercept_variance,
      CongruencySlopeVariance = congruency_slope_variance,
      SessionInterceptSlopeCorrelation = intercept_slope_correlation,
      ResidualVariance = residual_variance
    )
    summary_results <- rbind(summary_results, temp)
  }
}

# Export outputs safely to workspace
saveRDS(all_models, file = "All_Subject_Models.rds")
write.csv(summary_results, file = "Subject_Level_Model_Summary.csv", row.names = FALSE)
cat("\nAnalysis complete. Outputs saved successfully.\n")