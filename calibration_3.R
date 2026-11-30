###################  Calibration Specifications  ###################

# Model: Asthma Markov Model
# Inputs to be calibrated:
#     SOC: p_PP_SOC_3, p_PS_SOC_3
#     MART: p_PP_MART_3, p_PS_MART_3

# Targets: 1yr State Occupancy in Step 3 Well state, 1yr exacerbation rate for Step 3

# Search method: Directed search using Nelder-mead
# Goodness-of-fit measure: Sum of Log-Likelihood

####################################################################
######  Run file Asthma_Model_calib_3.R ####
####################################################################

####################################################################
######  Run file calib_targets_from_trials.R ####
####################################################################


####################################################################
######  Load packages and function files  ####
####################################################################
# calibration functionality
library(lhs)

# - inputs are parameters to be estimated through calibration
# - outputs correspond to the target data


# Check that it works
v_params_test_SOC <- c(
  p_PP_SOC_3   = 0.73,
  p_PS_SOC_3   = 0.01
)

step3_model(params = v_params_test_SOC, data = l_data, SOC = TRUE)

v_params_test_MART <- c(
  p_PP_MART_3   = 0.73,
  p_PS_MART_3   = 0.01
)

step3_model(params = v_params_test_MART, data = l_data, SOC = FALSE)


####################################################################
######  Specify calibration parameters  ######
####################################################################
# Specify seed (for reproducible sequence of random numbers)
set.seed(13579)

# number of initial starting points
n_init <- 100

# names and number of input parameters to be calibrated
v_param_names_SOC <- c("p_PP_SOC_3","p_PS_SOC_3")
n_param_SOC <- length(v_param_names_SOC)
v_param_names_MART <- c("p_PP_MART_3", "p_PS_MART_3")
n_param_MART <- length(v_param_names_MART)

# range on input search space
lb_SOC <- c(p_PP_SOC_3 = 0.4, p_PS_SOC_3 = 0.001) # lower bound
ub_SOC <- c(p_PP_SOC_3 = 0.95, p_PS_SOC_3 = 0.2)   # upper bound

lb_MART <- c(p_PP_MART_3 = 0.4, p_PS_MART_3 = 0.001) # lower bound
ub_MART <- c(p_PP_MART_3 = 0.95, p_PS_MART_3 = 0.2)   # upper bound

# number of calibration targets
v_target_names_SOC <- c("SOC_Exac_Rate", "SOC_W_Time")
n_target_SOC <- length(v_target_names_SOC)

v_target_names_MART <- c("MART_Exac_Rate", "MART_W_Time")
n_target_MART <- length(v_target_names_MART)

### Calibration functions
# Write goodness-of-fit function to pass to Nelder-Mead algorithm

# SOC:
f_gof_SOC <- function(v_params, base_params = l_base_params, data = l_data, targets = l_targets) {
  
  # Run model for parametr set "v_params"
  params_run <- modifyList(base_params, as.list(v_params))
  model_res  <- step3_model(params = params_run, data = data, SOC = TRUE)
  
  # Calculate goodness-of-fit of model outputs to targets
  v_GOF <- numeric(n_target_SOC)

  # TARGET 1: Yr1 Exacerbation Rate ("SOC_Exac_Rate")
  # log likelihood  
  v_GOF[1] <- sum(dnorm(x = l_targets$SOC_3_Yr1_Rate$value,
                        mean = model_res$SOC_Yr1_Exac_Rate,
                        sd = l_targets$SOC_3_Yr1_Rate$se,
                        log = T))
  # TARGET 2: Yr1 Proportion in Well State ("SOC_W_Time")
  v_GOF[2] <- sum(dnorm(x = l_targets$SOC_3_Yr1_Prop_W$value,
                        mean = model_res$SOC_Yr1_Time_W,
                        sd = l_targets$SOC_3_Yr1_Prop_W$se,
                        log = T))
  
  # OVERALL
  # can give different targets different weights
  v_weights <- rep(1,n_target_SOC)
  # weighted sum
  GOF_overall <- sum(v_GOF[1:n_target_SOC] * v_weights)
  
  # return GOF
  return(GOF_overall)
}

# MART:
f_gof_MART <-  function(v_params, base_params = l_base_params, data = l_data, targets = l_targets) {
  
  # Run model for parametr set "v_params"
  params_run <- modifyList(base_params, as.list(v_params))
  model_res  <- step3_model(params = params_run, data = data, SOC = FALSE)
  
  # Calculate goodness-of-fit of model outputs to targets
  v_GOF <- numeric(n_target_MART)
  
  # TARGET 1: Yr1 Exacerbation Rate ("SOC_Exac_Rate")
  # log likelihood  
  v_GOF[1] <- sum(dnorm(x = l_targets$MART_3_Yr1_Rate$value,
                        mean = model_res$MART_Yr1_Exac_Rate,
                        sd = l_targets$MART_3_Yr1_Rate$se,
                        log = T))
  # TARGET 2: Yr1 Proportion in Well State ("SOC_W_Time")
  v_GOF[2] <- sum(dnorm(x = l_targets$MART_3_Yr1_Prop_W$value,
                        mean = model_res$MART_Yr1_Time_W,
                        sd = l_targets$MART_3_Yr1_Prop_W$se,
                        log = T))
  
  # OVERALL
  # can give different targets different weights
  v_weights <- rep(1,n_target_MART)
  # weighted sum
  GOF_overall <- sum(v_GOF[1:n_target_MART] * v_weights)
  
  # return GOF
  return(GOF_overall)
}


####################################################################
######  Calibrate SOC!  ######
####################################################################
# record start time of calibration
t_init_SOC <- Sys.time()

###  Sample multiple random starting values for Nelder-Mead  ###
v_params_init_SOC <- matrix(nrow = n_init, ncol = n_param_SOC)

for (i in 1:n_param_SOC) {
  v_params_init_SOC[,i] <- runif(n_init, min = lb_SOC[i],max = ub_SOC[i])
}

pb_SOC <- txtProgressBar(min = 0, max = n_init, style = 3)
on.exit(close(pb_SOC), add = TRUE)


colnames(v_params_init_SOC) <- v_param_names_SOC

###  Run Nelder-Mead for each starting point  ###
m_calib_res_SOC <- matrix(nrow = n_init, ncol = n_param_SOC + 1)
colnames(m_calib_res_SOC) <- c(v_param_names_SOC, "Overall_fit")
for (j in 1:n_init) { # j <- 1
  
  ### use optim() as Nelder-Mead ###
  fit_nm <- optim(par = v_params_init_SOC[j,], 
                  fn = f_gof_SOC,
                  method = "Nelder-Mead",
                  control = list(fnscale = -1, maxit = 1000), hessian = T) # switches from minimization to maximization
  m_calib_res_SOC[j,] <- c(fit_nm$par, fit_nm$value)
  
  setTxtProgressBar(pb_SOC, j)
 
}

close(pb_SOC)
# Calculate computation time
comp_time_SOC <- Sys.time() - t_init_SOC
comp_time_SOC

####################################################################
######  Exploring best-fitting input sets for SOC  ######
####################################################################

# Arrange parameter sets in order of fit
m_calib_res_SOC <- m_calib_res_SOC[order(-m_calib_res_SOC[,"Overall_fit"]),]

# Examine the top 10 best-fitting sets
m_calib_res_SOC[1:10, ]

best_SOC_3  <- m_calib_res_SOC[which.max(m_calib_res_SOC[, "Overall_fit"]), ]
best_SOC_3

# Plot the top 10 (top 10%)
plot(m_calib_res_SOC[1:10, 1], m_calib_res_SOC[1:10, 2],
     xlim = c(lb_SOC[1], ub_SOC[1]), ylim = c(lb_SOC[2], ub_SOC[2]),
     xlab = colnames(m_calib_res_SOC)[1], ylab = colnames(m_calib_res_SOC)[2])

p_PP_SOC_3 <- best_SOC_3[1] #update inside the base list of the full model
p_PS_SOC_3 <- best_SOC_3[2] #update inside the base list of the full model

####################################################################
######  Calibrate MART  ######
####################################################################
# record start time of calibration
t_init_MART <- Sys.time()

###  Sample multiple random starting values for Nelder-Mead  ###
v_params_init_MART <- matrix(nrow = n_init, ncol = n_param_MART)

for (i in 1:n_param_MART) {
  v_params_init_MART[,i] <- runif(n_init, min = lb_MART[i],max = ub_MART[i])
}

pb_MART <- txtProgressBar(min = 0, max = n_init, style = 3)
on.exit(close(pb_MART), add = TRUE)


colnames(v_params_init_MART) <- v_param_names_MART

###  Run Nelder-Mead for each starting point  ###
m_calib_res_MART <- matrix(nrow = n_init, ncol = n_param_MART + 1)
colnames(m_calib_res_MART) <- c(v_param_names_MART, "Overall_fit")
for (j in 1:n_init) { # j <- 1
  
  ### use optim() as Nelder-Mead ###
  fit_nm <- optim(par = v_params_init_MART[j,], 
                  fn = f_gof_MART,
                  method = "Nelder-Mead",
                  control = list(fnscale = -1, maxit = 1000), hessian = T) # switches from minimization to maximization
  m_calib_res_MART[j,] <- c(fit_nm$par, fit_nm$value)
  
  setTxtProgressBar(pb_MART, j)
  
}

close(pb_MART)
# Calculate computation time
comp_time_MART <- Sys.time() - t_init_MART
comp_time_MART

####################################################################
######  Exploring best-fitting input sets for MART  ######
####################################################################

# Arrange parameter sets in order of fit
m_calib_res_MART <- m_calib_res_MART[order(-m_calib_res_MART[,"Overall_fit"]),]

# Examine the top 10 best-fitting sets
m_calib_res_MART[1:10, ]

best_MART_3  <- m_calib_res_MART[which.max(m_calib_res_MART[, "Overall_fit"]), ]
best_MART_3

# Plot the top 10 (top 10%)
plot(m_calib_res_MART[1:10, 1], m_calib_res_MART[1:10, 2],
     xlim = c(lb_MART[1], ub_MART[1]), ylim = c(lb_MART[2], ub_MART[2]),
     xlab = colnames(m_calib_res_MART)[1], ylab = colnames(m_calib_res_MART)[2])

p_PP_MART_3 <- best_MART_3[1] #update inside the base list of the full model
p_PS_MART_3 <- best_MART_3[2] #update inside the base list of the full model