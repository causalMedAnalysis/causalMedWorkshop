##### SETUP #####

# install cmedR package
devtools::install_github("causalMedAnalysis/cmedR")
library(cmedR)

# load data
load(url("https://github.com/causalMedAnalysis/causalMedWorkshop/raw/refs/heads/main/data/immigration.rda", open = "rb"))

# specify variables
Y <- "immigr"
M <- "p_harm"
D <- "tone_eth"
C <- c("ppage", "female", "hs", "sc", "ba", "ppincimp")

# define a formula rhs helper function
rhs <- function(xs) paste(xs, collapse = "+")

##### NATURAL EFFECTS THROUGH A SINGLE MEDIATOR #####

### LINEAR MODELING ###

#compute linmod estimates
linOut <- linmed(data = Brader, D = D, M = M, Y = Y, C = C,
                 boot = TRUE, boot_reps = 100, boot_seed = 1234)

### SIMULATION ###

# specify models for the mediator and outcome
ne_spec <- list(
  list(
    func    = "polr",
    args    = list(method = "logistic"),
    formula = as.formula(paste(M, "~", rhs(c(D, C))))
  ),
  list(
    func    = "polr",
    args    = list(method = "logistic"),
    formula = as.formula(paste(Y, "~", rhs(c(paste0("as.numeric(", M, ")"), D, C))))
  )
)

# compute sim estimates
simOut <- medsim(data = Brader, treatment = D, model_spec = ne_spec, 
                 num_sim = 100, boot = TRUE, boot_reps = 10, seed = 1234)

### INVERSE PROBABILITY WEIGHTING ###

# specify formulas for exposure models
dform_reduced  <-  paste(D, "~", rhs(C))
dform_expanded <-  paste(D, "~", rhs(c(C, M)))

# compute IPW estimates
ipwOut <- ipwmed(data = Brader, D = D, M = M, Y = Y, 
                 formula1_string = dform_reduced, 
                 formula2_string = dform_expanded, 
                 boot = TRUE, boot_reps = 100, boot_seed = 1234)

### REGRESSION IMPUTATION ###

# specify outcome models
yform_reduced <- as.formula(
  paste(Y, "~", rhs(c(D, C, "I(ppage^2)")))
)

yform_expanded <- as.formula(
  paste(Y, "~", rhs(c(D, M, paste0(D, ":", M), C, "I(ppage^2)")))
)

ymod_reduced  <- lm(yform_reduced,  data = Brader)
ymod_expanded <- lm(yform_expanded, data = Brader)

# compute RI estimates
impOut <- impmed(data = Brader, D = D, M = M, Y = Y, 
                 Y_models = list(ymod_reduced, ymod_expanded),
                 boot = TRUE, boot_reps = 100, boot_seed = 1234)

### MR ESTIMATION ###

# specify exposure models
dform_reduced  <- as.formula(paste(D, "~", rhs(C)))           
dform_expanded <- as.formula(paste(D, "~", rhs(c(C, M)))) 

# specify outcome model
yform <- as.formula(paste(Y, "~", rhs(c(C, D, M))))

# specify auxiliary model
aux_form <- as.formula(paste(Y, "~", rhs(c(C, D))))   

# compute multiply robust estimates
mrOut <- mrmed(data = Brader, D = D, Y = Y, M = M, C = C, d = 1, dstar = 0,
               D_C_model = dform_reduced, 
               D_MC_model = dform_expanded, 
               Y_DMC_model = yform, 
               Y_DC_model = aux_form,
               boot = TRUE, boot_reps = 100, boot_seed = 1234)

### DML ESTIMATION ###

# compute DML estimates
dmlOut <- dmlmed(data = Brader, D = D, M = M, Y = Y, C = C, d = 1, dstar = 0,
                 D_C_model = dform_reduced,
                 D_MC_model = dform_expanded,
                 Y_DMC_model = yform,
                 Y_DC_model = aux_form,
                 SL.library = c("SL.mean", "SL.glmnet", "SL.ranger"),
                 seed = 1234)

##### NATURAL EFFECTS THROUGH MULTIPLE MEDIATORS #####

### STEUP ###

# specify mediators
M1 <- "p_harm"
M2 <- "emo"

### LINEAR MODELING ###

# compute estimates
linMne <- linmed(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C,
                 boot = TRUE, boot_reps = 100, boot_seed = 1234)

### SIMULATION ###

# specify models for each mediator and the outcome
mne_spec <- list(
  list(func = "polr",
    args    = list(method = "logistic"),
    formula = as.formula(paste(M1, "~", rhs(c(D, C))))
  ),
  list(func = "polr",
    args    = list(method = "logistic"),
    formula = as.formula(paste(M2, "~", rhs(c(D, paste0("as.numeric(", M1, ")"), C))))
  ),
  list(func = "polr",
    args    = list(method = "logistic"),
    formula = as.formula(paste(Y, "~", rhs(c(D, paste0("as.numeric(", M1, ")"),
               paste0("as.numeric(", M2, ")"), C))))
  )
)

# compute simulation estimates
simMne <- medsim(data = Brader, treatment = D, model_spec = mne_spec,
                 num_sim = 100, boot = TRUE, boot_reps = 10, seed = 1234)

### INVERSE PROBABILITY WEIGHTING ###

# specify formulas for exposure models
dform_reduced  <-  paste(D, "~", rhs(C))
dform_expanded_multM <- paste(D, "~", rhs(c(M1, M2, C)))

# compute IPW estimates
ipwMne <- ipwmed(data = Brader, D = D, M = list(M1, M2), Y = Y,
                 formula1_string = dform_reduced,
                 formula2_string = dform_expanded_multM,
                 boot = TRUE, boot_reps = 100, boot_seed = 1234)

### REGRESSION IMPUTATION ###

# specify expanded outcome model with both mediators
yform_expanded_multM <- as.formula(
  paste(Y, "~", rhs(c(D, M1, M2, paste0(D, ":", M1),
                      paste0(D, ":", M2), C, "I(ppage^2)")))
)

ymod_expanded_multM <- lm(yform_expanded_multM, data = Brader)

# compute regression-imputation estimates
impMne <- impmed(data = Brader, D = D, M = list(M1, M2), Y = Y,
                 Y_models = list(ymod_reduced, ymod_expanded_multM),
                 boot = TRUE , boot_reps = 100, boot_seed = 1234)

### MR ESTIMATION ###

# specify expanded exposure model with both mediators
dform_expanded_multM <- as.formula(paste(D, "~", rhs(c(C, M1, M2))))

# specify outcome model with both mediators
yform_multM <- as.formula(paste(Y, "~", rhs(c(C, D, M1, M2))))

# compute multiply robust estimates
mrMne <- mrmed(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C, d = 1, dstar = 0,
               D_C_model = dform_reduced,
               D_MC_model = dform_expanded_multM,
               Y_DMC_model = yform_multM,
               Y_DC_model = aux_form,
               boot = TRUE, boot_reps = 100, boot_seed = 1234)

### DML ESTIMATION ###

# compute DML estimates
dmlMne <- dmlmed(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C, d = 1, dstar = 0,
                 D_C_model = dform_reduced,
                 D_MC_model = dform_expanded_multM,
                 Y_DMC_model = yform_multM,
                 Y_DC_model = aux_form,
                 SL.library = c("SL.mean", "SL.glmnet", "SL.ranger"),
                 seed = 1234)

##### PATH-SPECIFIC EFFECTS #####

### LINEAR MODELING ###
linpathOut <- linpath(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C,
                      boot = TRUE, boot_reps = 100, boot_seed = 1234)

### SIMULATION ###
simPse <- medsim(data = Brader, treatment = D, model_spec = mne_spec,
                 num_sim = 100, boot = TRUE, boot_reps = 10, seed = 1234)

### INVERSE PROBABILITY WEIGHTING ###
ipwPse <- ipwpath(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C,
                  boot = TRUE, boot_reps = 100, boot_seed = 1234)

### MR ESTIMATION ###
mrPse <- mrpath(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C, d = 1, dstar = 0,
                boot = TRUE, boot_reps = 100, boot_seed = 1234)

### DML ESTIMATION ###
dmlPse <- dmlpath(data = Brader, D = D, M = list(M1, M2), Y = Y, C = C, d = 1, dstar = 0,
                  SL.library = c("SL.mean", "SL.glmnet", "SL.ranger"),
                  seed = 1234)
