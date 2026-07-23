##### SETUP #####

# install cmedR package
devtools::install_github("causalMedAnalysis/cmedR")
library(cmedR)

# load data
load(url("https://github.com/causalMedAnalysis/causalMedWorkshop/raw/refs/heads/main/data/nlsy.rda", open = "rb"))

# specify variables
C <- c("female", "black", "hispan", "famsize", "afqt3", "paredu", "parinc_prank")
D <- "att22"
M <- "ever_unemp_age3539"
Y <- "std_cesd_age40"

# remove cases missing data
nlsy <- nlsy[complete.cases(nlsy[, c(C, D, M, Y)]), ]

# define a formula rhs helper function
rhs <- function(xs) paste(xs, collapse = "+")

### QUESTION 1 ###
linOut <- linmed(data = nlsy, D = D, M = M, Y = Y, C = C, interaction_DC = TRUE,  
                boot = TRUE, boot_reps = 200, boot_seed = 1234)

print(c(linOut$ATE, linOut$NIE, linOut$NDE))
print(c(linOut$pvalue_ATE, linOut$pvalue_NIE, linOut$pvalue_NDE))

### QUESTION 2 ###
dform_reduced  <-  paste(D, "~", rhs(C))
dform_expanded <-  paste(D, "~", rhs(c(C, M)))

ipwOut <- ipwmed(data = nlsy, D = D, M = M, Y = Y, 
                 formula1_string = dform_reduced, 
                 formula2_string = dform_expanded, 
                 boot = TRUE, boot_reps = 200, boot_seed = 1234)

print(c(ipwOut$ATE, ipwOut$NIE, ipwOut$NDE))
print(c(ipwOut$pvalue_ATE, ipwOut$pvalue_NIE, ipwOut$pvalue_NDE))

### QUESTION 3 ###
yform_reduced <- as.formula(paste(Y, "~", rhs(c(D, C))))
yform_expanded <- as.formula(paste(Y, "~", rhs(c(D, M, paste0(D, ":", M), C))))

ymod_reduced  <- lm(yform_reduced,  data = nlsy)
ymod_expanded <- lm(yform_expanded, data = nlsy)

impOut <- impmed(data = nlsy, D = D, M = M, Y = Y, 
                 Y_models = list(ymod_reduced, ymod_expanded),
                 boot = TRUE, boot_reps = 200, boot_seed = 1234)

print(impOut$summary_df)

### QUESTION 4 ###
dform_reduced  <- as.formula(paste(D, "~", rhs(C)))           
dform_expanded <- as.formula(paste(D, "~", rhs(c(C, M)))) 
yform <- as.formula(paste(Y, "~", rhs(c(C, D, M))))
aux_form <- as.formula(paste(Y, "~", rhs(c(C, D))))   

dmlOut <- dmlmed(data = nlsy, D = D, M = M, Y = Y, C = C, d = 1, dstar = 0,
                 D_C_model = dform_reduced,
                 D_MC_model = dform_expanded,
                 Y_DMC_model = yform,
                 Y_DC_model = aux_form,
                 SL.library = c("SL.mean", "SL.glmnet", "SL.ranger"),
                 seed = 1234)

print(dmlOut$Estimand)
print(dmlOut$out)

### QUESTION 5 ###
M1 <- "ever_unemp_age3539"
M2 <- "log_faminc_adj_age3539"
nlsy <- nlsy[complete.cases(nlsy[, M2]), ]

linMne <- linmed(data = nlsy, D = D, M = list(M1, M2), Y = Y, C = C,
                 boot = TRUE, boot_reps = 200, boot_seed = 1234)

print(c(linMne$ATE, linMne$NIE, linMne$NDE))
print(c(linMne$pvalue_ATE, linMne$pvalue_NIE, linMne$pvalue_NDE))

dform_expanded_multM <- as.formula(paste(D, "~", rhs(c(C, M1, M2))))
yform_multM <- as.formula(paste(Y, "~", rhs(c(C, D, M1, M2))))

dmlMne <- dmlmed(data = nlsy, D = D, M = list(M1, M2), Y = Y, C = C, d = 1, dstar = 0,
                 D_C_model = dform_reduced,
                 D_MC_model = dform_expanded_multM,
                 Y_DMC_model = yform_multM,
                 Y_DC_model = aux_form,
                 SL.library = c("SL.mean", "SL.glmnet", "SL.ranger"),
                 seed = 1234)

print(dmlMne$Estimand)
print(dmlMne$out)

### QUESTION 6 ###
linpathOut <- linpath(data = nlsy, D = D, M = list(M1, M2), Y = Y, C = C,
                      boot = TRUE, boot_reps = 200, boot_seed = 1234)

print(linpathOut$PSE)
print(linpathOut$pvalue_PSE)

dmlPse <- dmlpath(data = nlsy, D = D, M = list(M1, M2), Y = Y, C = C, d = 1, dstar = 0,
                  SL.library = c("SL.mean", "SL.glmnet", "SL.ranger"), seed = 1234)

print(dmlPse$Estimand)
print(dmlPse$out)

### QUESTION 7 ###
# There is considerable evidence that income mediates the effects of college 
# attendance on depression, but not unemployment.

# The main threat to the credibility of these inferences is unobserved 
# confounding of the treatment-outcome, treatment-mediator, and 
# mediator-outcome relationships