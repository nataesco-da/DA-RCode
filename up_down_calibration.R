###################  Calibration Specifications  ###################

# Model: Asthma Markov Model
# Inputs to be calibrated:
#     SOC: p_SP4_SOC_3, p_W4W_SOC_4

# Targets: (1) by year 3.4, 20.4% of the cohort step-up
#          (2) by year 3.5, 42.1% step down

# Search method: Directed search using Nelder-mead
# Goodness-of-fit measure: Sum of Log-Likelihood

####################################################################
######  Run file Asthma_Model_calib_up_down.R ####
####################################################################

####################################################################
######  Calibration Targets ####
####################################################################

#Mommers 2023 Table 3
l_targets_up_down <- list(
  n_up   = 2946,
  k_up   = 600,
  n_down = 2977,
  k_down = 1252
)

####################################################################
######  Load packages and function files  ####
####################################################################
# calibration functionality
library(lhs)

# - inputs are parameters to be estimated through calibration
# - outputs correspond to the target data


# Check that it works
v_params_test_SOC <- c(
  p_SP4_SOC_3   = 0.335,
  p_W4W_SOC_4   = 0.537
)

asthma_model(params = v_params_test_SOC, data = l_data)


####################################################################
######  Specify calibration parameters  ######
####################################################################
# Specify seed (for reproducible sequence of random numbers)
set.seed(13579)

# number of initial starting points
n_init <- 100

# names and number of input parameters to be calibrated
v_param_names_SOC <- c("p_SP4_SOC_3","p_W4W_SOC_4")
n_param_SOC <- length(v_param_names_SOC)

# range on input search space
lb_SOC <- c(p_SP4_SOC_3 = 0.1, p_W4W_SOC_4 = 0.1) # lower bound
ub_SOC <- c(p_SP4_SOC_3 = 0.5, p_W4W_SOC_4 = 1)   # upper bound

# number of calibration targets
v_target_names_SOC <- c("Step_Up_Proportion", "Step_Down_Proportion")
n_target_SOC <- length(v_target_names_SOC)

### Calibration functions
# Write goodness-of-fit function to pass to Nelder-Mead algorithm

# SOC:
f_gof_SOC <- function(v_params, base_params = l_base_params, data = l_data, targets = l_targets_up_down) {
  
  # Run model for parametr set "v_params"
  params_run <- modifyList(base_params, as.list(v_params))
  model_res  <- asthma_model(params = params_run, data = data)
  
  # Calculate goodness-of-fit of model outputs to targets
  v_GOF <- numeric(n_target_SOC)

  # TARGET 1: 20.4% Step Up by Year 3.4 ("Step_Up_Proportion")
  # log likelihood  
  v_GOF[1] <- sum(dbinom(x    = l_targets_up_down$k_up,
                         size = l_targets_up_down$n_up,
                         prob = model_res$stepup_3_4,
                         log  = T))
  # TARGET 2: 42.1% Step Down by Year 3.5 (among those who stepped up) ("Step_Down_Proportion")
  v_GOF[2] <- sum(dbinom(x    = l_targets_up_down$k_down,
                         size = l_targets_up_down$n_down,
                         prob = model_res$stepdown_3_5,
                         log  = T))
  
  # OVERALL
  # can give different targets different weights
  v_weights <- rep(1,n_target_SOC)
  # weighted sum
  GOF_overall <- sum(v_GOF[1:n_target_SOC] * v_weights)
  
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


#results
#base case (n_up   = 2946, k_up   = 600, n_down = 2977, k_down = 1252): 
#          step up 0.335; 
#          step down 0.538

#ranges for sens analysis: (change the proportions of k in the targets)
#decrease proportion stepping up to 10% (k_up = 295):
#          step up ; 
#          step down ;

#increase proportion stepping up to 30% (k_up = 884):
#          step up ; 
#          step down ;

#decrease proportion stepping down to 30% (k_down = 893):
#          step up ; 
#          step down ; 

#increase proportion stepping down to x% (k_down = 1488):
#          step up ; 
#          step down 1;
#the tunnel is too long to increase the proportion stepping down to 50% 
