# The following code provides an example illustrating the procedure used to harmonize
# global and domain-specific cognitive scores within individual CHARGE cohorts, as described in our paper
# "Associations of MRI Biomarkers of Brain Aging, Neurodegeneration, and Vascular Injury With Cognitive Performance and Decline Across the Adult Lifespan: A Racially and Ethnically Diverse Neuroimaging Sample from the CHARGE Consortium”

# Load required libraries
libraries <- c(
  'tidyverse',
  'lavaan',
  'psych'
  )

invisible(lapply(libraries, require, character.only = TRUE))

rm(libraries)

#//----- Variable Dictionary -----
# cog_df = source cohort cognitive dataset
# stid = source cohort-specific ID
# scdt = assessment date
# diag = source cohort cognitive diagnosis variable (diag = 0 denotes cognitively unimpaired participants)
# nrm_cog_logmem = Logical Memory – total number of story units recalled
# nrm_cog_logdel = Logical Memory IIA – Delayed
# nrm_cog_crafti = Craft Story Immediate
# nrm_cog_craftd = Craft Story Delayed
# nrm_cog_digb = Digit Span Backward score
# nrm_cog_spanb = Number Span Test: Backward
# nrm_cog_anim = Animal naming score
# nrm_cog_traila = Trail Making Test Part A (inverted)
# nrm_cog_trailb = Trail Making Test Part B (inverted)
# nrm_cog_avlt_total_correctma6c = AVLT Immediate
# nrm_cog_avlt_delayed_totalma6c = AVLT Delayed

# Character vector of cognitive battery variables
raw_cog <- colnames(cog_df %>% dplyr::select(starts_with("cog_")))

# Participant assessment number
cog_df <- cog_df %>%
  arrange(stid, scdt) %>%
  group_by(stid) %>%
  mutate(assess_nm = row_number()) %>%
  ungroup()

cog_df <- as.data.frame(cog_df)

# This function applies a CU-anchored inverse-normal transform with a mid-p (midrank) CDF
rank_INT_anchor_CU <- function(test, data, diag, assessment) {
  # 1. Isolate the reference group scores (baseline cognitively unimpaired population)
  x <- data[,test]
  
  if (!is.numeric(x)) stop("non-numeric input to rank_INT_anchor_CU: ", test)

  x_cu <- data[which(data[,diag] == 0 & data[,assessment] == 1 & !is.na(data[,test])),test]

  n_cu <- length(x_cu)
  
  if (n_cu < 2) return(rep(NA_real_, length(x)))
  
  # 2. Calculate average rank of x as if it were in the x_cu group
  r_avg <- sapply(x, function(val) {
    if (is.na(val)) return(NA)
    sum(x_cu < val) + 0.5 * (sum(x_cu == val) + 1)
  })
  
  # 3. Apply Blom Formula using CU sample size
  u_adj <- (r_avg - 0.375) / (n_cu + 0.25)

  return(qnorm(u_adj))
}

# Cognitive battery transformation function
norm <- function(var, data, diag, assessment){
  for (test in var){
    data[,paste("nrm", test, sep = "_")] <- rank_INT_anchor_CU(test = test, data = data, diag = diag, assessment = assessment)
  }
  return(data)
  }

# Apply cognitive score transformation
cog_df <- norm(var = raw_cog, data = cog_df, diag = "diag", assessment = "assess_nm")

# Normalized cognitive battery variables
norm_cog <- colnames(cog_df %>% dplyr::select(starts_with("nrm_cog_")))

# Number of tests used in global cognitive score calculation
cog_df$ntest <- rowSums(!is.na(cog_df[, norm_cog]))

# This function calculates a PCA-weighted global cognitive score
pc_comp <- function(data, bat, diag, assessment){

  # Create dataframe for correlation matrix calculation
  dat_cor <- data[which(data[ ,diag] == 0 & data[,assessment] == 1), bat]
  
  dat_cor <- dat_cor[(rowSums(!is.na(dat_cor[ ,bat])) >0), ]

  # Compute cognitive score correlation matrix using full information maximum likelihood for missing values
  cor <- lavaan::lavCor(dat_cor, missing = "fiml", output = "cor")
  
  # Perform PCA
  pc <- psych::pca(cor, rotate = "none", nfactors = 1)
  print(pc$loadings, digits = 2)
  
  missing_ld <- setdiff(bat, rownames(pc$loadings))
  if (length(missing_ld) > 0) {
    stop("no PC1 loading returned for: ", paste(missing_ld, collapse = ", "),
         " check for zero-variance or all-NA in the CU baseline subset")
  }
  if (any(is.na(pc$loadings[bat, 1]))) {
    stop("NA PC1 loadings for: ",
         paste(bat[is.na(pc$loadings[bat, 1])], collapse = ", "))
  }
  
  if (any(pc$loadings[bat, 1] < 0))
    stop("negative PC1 loadings: ",
            paste0(
              bat[pc$loadings[bat, 1] < 0],
              "=",
              round(pc$loadings[bat[pc$loadings[bat, 1] < 0], 1], 2),
              collapse = ", "))

  for (i in bat){
    data[, paste("pc", i, sep = "_")] <-  data[ ,i]*pc$loadings[i, 1] # this calculates PC1-weighted variables
  }

  ld   <- pc$loadings[bat, 1] # this extracts the PC1 loadings
  wght <- as.vector((!is.na(as.matrix(data[, bat, drop = FALSE]))) %*% ld) # this performs a Boolean matrix*vector multiplication to calculate weight sums for available variables
  wght[wght == 0] <- NA_real_ # sets zero weight sums to missing (to avoid division by 0)
  data[ , paste("pc", "weight", sep = "_")] <- wght
  
  var_comp <- colnames(data)[colnames(data) %in% paste("pc", bat, sep = "_")] # variables to be included in composite calculation
  
  pc_avg <- rowSums(data[ ,var_comp], na.rm = TRUE)/data[ ,paste("pc", "weight", sep = "_")] # this calculates the composite score as a weighted average
  
  return(pc_avg)
}

# Calculate PCA-weighted global cognitive score
cog_df$pc_avg <- pc_comp(data = cog_df, bat = norm_cog, diag = "diag", assessment = "assess_nm")

# Global cognitive score calculation (requires at least 3 available cognitive scores)
cog_df$PC1 <- ifelse(cog_df$ntest >=3, cog_df$pc_avg, NA_real_)

# Global cognitive score normalization (using baseline CU as reference)
cog_df$gcog <- (cog_df$PC1 - mean(cog_df[which(cog_df$diag == 0 & cog_df$assess_nm == 1), ]$PC1, na.rm = TRUE))/
  sd(cog_df[which(cog_df$diag == 0 & cog_df$assess_nm == 1), ]$PC1, na.rm = TRUE)

# Create normalized cognitive domain scores
# This function calculates cognitive domain scores as unweighted averages of individual test scores and then normalizes them relative to the CU subsample
avg <- function(tests, data, diag, assessment){

  dom_score <- NA_real_ # initialize the domain score
  
  if(length(tests) == 1){
    dom_score <- data[,tests] # if only one test included we use the test itself
  }
  
  else{
    nm <- rowSums(!is.na(data[, tests, drop = FALSE]))
    dom_score <- rowSums(data[, tests, drop = FALSE], na.rm = TRUE) / nm # if multiple tests included we calculate an unweighted average
    dom_score[nm == 0] <- NA_real_
  }

  mean_nrm <- mean(dom_score[which(data[,diag] == 0 & data[,assessment] == 1)], na.rm = TRUE) # mean for normalization
  sd_nrm <- sd(dom_score[which(data[,diag] == 0 & data[,assessment] == 1)], na.rm = TRUE) # sd for normalization

  nrm_score <- (dom_score - mean_nrm)/sd_nrm # we normalize with respect to baseline cognitively unimpaired population
  
  return(nrm_score)
}

# Create Story Recall Score
cog_df$nrm_story <- avg(tests = c("nrm_cog_logmem", "nrm_cog_logdel", "nrm_cog_crafti", "nrm_cog_craftd"), data = cog_df, diag = "diag", assessment = "assess_nm")

# Create Working Memory Score
cog_df$nrm_wmem <- avg(tests = c("nrm_cog_digb", "nrm_cog_spanb"), data = cog_df, diag = "diag", assessment = "assess_nm")

# Create Verbal Fluency Score
cog_df$nrm_vflu <- avg(tests = c("nrm_cog_anim"), data = cog_df, diag = "diag", assessment = "assess_nm")

# Create Attention/Processing Speed Score
cog_df$nrm_atps <- avg(tests = c("nrm_cog_traila"), data = cog_df, diag = "diag", assessment = "assess_nm")

# Create Executive Score
cog_df$nrm_exc <- avg(tests = c("nrm_cog_trailb"), data = cog_df, diag = "diag", assessment = "assess_nm")

# Create List Learning Score
cog_df$nrm_list <- avg(tests = c("nrm_cog_avlt_total_correctma6c", "nrm_cog_avlt_delayed_totalma6c"), data = cog_df, diag = "diag", assessment = "assess_nm")
