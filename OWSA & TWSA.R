#OWSA & TWSA
#Run the Asthma_Model.R file

v_names_str <- c("SOC","MART")

asthma_model_sens <- function(params, ...) {
  asthma_model(
    params      = params,
    data        = l_data,
    eff_MART    = l_eff_MART,
    sensitivity = TRUE
  )}


#run if debugging
#df_params_OWSA_debug <- data.frame(pars = c("prop_hosp", "prop_SCS_sens",
#                                            "rr_LB_UB_3", "rr_LB_UB_4", 
#                                            "p_SP4_SOC_3", "p_SP4_MART_3", 
#                                            "p_W4W_SOC_4", "p_W4W_MART_4", 
#                                            "prop_rec_W",
#                                            "dis_well", "dis_partly", "dis_SCS", "dis_ED", "dis_hosp",
#                                            "price_reduction",
#                                            "c_SCS", "c_ED", "c_hosp"),
#                             min  = c(0, 0, 
#                                      0, 0, 
#                                      0, 0, 
#                                      0, 0, 
#                                      0,
#                                      0, 0, 0, 0, 0,
#                                      0,
#                                      0, 0, 0),  
#                             max  = c(1, 2,
#                                      2, 2, 
#                                      1, 1, 
#                                      1, 1, 
#                                      1,
#                                      1, 1, 1, 1, 1,
#                                      1,
#                                      500, 2000, 25000))
#

df_params_OWSA <- data.frame(pars = c("prop_hosp", "prop_SCS_sens",
                                            "rr_LB_UB_3", "rr_LB_UB_4", 
                                            "p_SP4_SOC_3", "p_SP4_MART_3", 
                                            "p_W4W_SOC_4", "p_W4W_MART_4", 
                                            "prop_rec_W", 
                                            "dis_well", "dis_partly", "dis_SCS", "dis_ED", "dis_hosp",
                                            "price_reduction",
                                            "c_SCS", "c_ED", "c_hosp"),
                                   min  = c(0.1, 0.7,
                                            l_eff_MART$MART_3_Yr1_Rate$rr_lower, l_eff_MART$MART_4_Yr1_Rate$rr_lower, 
                                            0.15, 0.15, 
                                            0.5, 0.5, 
                                            0,
                                            0, 0.05, 0.05, 0.1, 0.15,
                                            0.75,
                                            124, 437, 7887),  
                                   max  = c(0.3, 1.3,
                                            l_eff_MART$MART_3_Yr1_Rate$rr_upper, l_eff_MART$MART_4_Yr1_Rate$rr_upper, 
                                            0.5, 0.5, 
                                            1, 1, 
                                            0.5,
                                            0.1, 0.15, 0.5, 0.6, 0.7,
                                            1,
                                            230, 811, 14630))

df_params_OWSA_3 <- data.frame(pars = c("prop_hosp", "prop_SCS_sens",
                                      "rr_LB_UB_3", 
                                      "prop_rec_W", 
                                      "dis_well", "dis_partly", "dis_SCS", "dis_ED", "dis_hosp",
                                      "price_reduction",
                                      "c_SCS", "c_ED", "c_hosp"),
                             min  = c(0.05, 0.7,
                                      l_eff_MART$MART_3_Yr1_Rate$rr_lower, 
                                      0,
                                      0, 0.05, 0.05, 0.1, 0.15,
                                      0.75,
                                      124, 437, 7887), 
                             max  = c(0.35, 1.3,
                                      l_eff_MART$MART_3_Yr1_Rate$rr_upper,
                                      1,
                                      0.1, 0.15, 0.5, 0.6, 0.7,
                                      1,
                                      230, 811, 14630))

df_params_OWSA_4 <- data.frame(pars = c("prop_hosp", "prop_SCS_sens",
                                        "rr_LB_UB_4", 
                                        "prop_rec_W", 
                                        "dis_well", "dis_partly", "dis_SCS", "dis_ED", "dis_hosp",
                                        "price_reduction",
                                        "c_SCS", "c_ED", "c_hosp"),
                               min  = c(0.05, 0.7, 
                                        l_eff_MART$MART_4_Yr1_Rate$rr_lower, 
                                        0,
                                        0, 0.05, 0.05, 0.1, 0.15,
                                        0.5,
                                        124, 437, 7887), 
                               max  = c(0.35, 1.3,
                                        l_eff_MART$MART_4_Yr1_Rate$rr_upper,
                                        1,
                                        0.1, 0.15, 0.5, 0.6, 0.7,
                                        1,
                                        230, 811, 14630))



#OWSA for QALYs
owsa_qalys  <- run_owsa_det(params_range     = df_params_OWSA,  
                            params_basecase  = l_base_params,   
                            nsamp            = 20,             
                            FUN              = asthma_model_sens,    
                            outcomes         = "QALY",          
                            strategies       = v_names_str)    

plot(owsa_qalys, txtsize = 10)
owsa_tornado(owsa_qalys)


#OWSA for INMB
owsa_inmb <- run_owsa_det(params_range    = df_params_OWSA,
                         params_basecase = l_base_params,
                         nsamp           = 20,
                         FUN             = asthma_model_sens,
                         outcomes        = "INMB",
                         strategies      = v_names_str)

plot(owsa_inmb, txtsize = 12)
owsa_tornado(owsa_inmb)

#most interesting to investigate: (1) effectiveness in Step 3 and Step 4; (2) p_hosp + c_hosp; (3) p_SP4_SOC_3 + p_SP4_MART_3;  
#                                 (4) dis_well + dis_partly (QALY plot); (5) step 3 effectiveness + prop of SCS; 
#                                 (6) prop of SCS (outpatient) + prop of hosp (how many ED visits result in hospitalization)
#                                 (7) step 4 only - price reduction + effectiveness





# (1) Effectiveness - 95% CI for RR
df_params_TWSA_effectiveness <- subset(df_params_OWSA, pars %in% c("rr_LB_UB_3", "rr_LB_UB_4"))

twsa_inmb_eff <- run_twsa_det(
  params_range    = df_params_TWSA_effectiveness,
  params_basecase = l_base_params,
  nsamp           = 40,
  FUN             = asthma_model_sens,
  outcomes        = "INMB",
  strategies      = v_names_str
)

plot(twsa_inmb_eff,  basecase = l_base_params[c("rr_LB_UB_3", "rr_LB_UB_4")], txtsize = 12)

#run OWSA to see in more detail
owsa_inmb_eff <- run_owsa_det(params_range    = df_params_TWSA_effectiveness,
                          params_basecase = l_base_params,
                          nsamp           = 50,
                          FUN             = asthma_model_sens,
                          outcomes        = "INMB",
                          strategies      = v_names_str)

plot(owsa_inmb_eff, txtsize = 12)
owsa_opt_strat(owsa_inmb_eff)
owsa_tornado(owsa_inmb_eff)

#MART threshold in OWSA is 0.66



# (2) Probability of Hospitalization + Cost of Hosp
df_params_TWSA_p_c_hosp <- subset(df_params_OWSA, pars %in% c("prop_hosp", "c_hosp"))

twsa_inmb_p_c_hosp <- run_twsa_det(
  params_range    = df_params_TWSA_p_c_hosp,
  params_basecase = l_base_params,
  nsamp           = 40,
  FUN             = asthma_model_sens,
  outcomes        = "INMB",
  strategies      = v_names_str
)

p1 <- plot(twsa_inmb_p_c_hosp,  basecase = l_base_params[c("prop_hosp", "c_hosp")], txtsize = 12)
p1 + coord_flip()

#run OWSA to see in more detail
owsa_inmb_p_c_hosp <- run_owsa_det(params_range    = df_params_TWSA_p_c_hosp,
                              params_basecase = l_base_params,
                              nsamp           = 50,
                              FUN             = asthma_model_sens,
                              outcomes        = "INMB",
                              strategies      = v_names_str)

plot(owsa_inmb_p_c_hosp, txtsize = 12)
owsa_opt_strat(owsa_inmb_p_c_hosp)




# (3) Probability of Step Up in SOC and MART
df_params_TWSA_step_up <- subset(df_params_OWSA, pars %in% c("p_SP4_SOC_3", "p_SP4_MART_3"))

twsa_inmb_step_up <- run_twsa_det(
  params_range    = df_params_TWSA_step_up,
  params_basecase = l_base_params,
  nsamp           = 40,
  FUN             = asthma_model_sens,
  outcomes        = "INMB",
  strategies      = v_names_str
)

p_step_up <- plot(twsa_inmb_step_up,  basecase = l_base_params[c("p_SP4_SOC_3", "p_SP4_MART_3")], txtsize = 12)
p_step_up + coord_flip()



# (4) Disutility of Well and Partly Controlled Asthma - checked as there was an impact on QALYs
df_params_TWSA_dis_w_p <- subset(df_params_OWSA, pars %in% c("dis_well", "dis_partly"))

twsa_inmb_dis_w_p <- run_twsa_det(
  params_range    = df_params_TWSA_dis_w_p,
  params_basecase = l_base_params,
  nsamp           = 20,
  FUN             = asthma_model_sens,
  outcomes        = "INMB",
  strategies      = v_names_str
)

plot(twsa_inmb_dis_w_p,  basecase = l_base_params[c("dis_well", "dis_partly")], txtsize = 12)

#run OWSA to see in more detail
owsa_inmb_dis_w_p <- run_owsa_det(params_range    = df_params_TWSA_dis_w_p,
                                  params_basecase = l_base_params,
                                  nsamp           = 50,
                                  FUN             = asthma_model_sens,
                                  outcomes        = "QALY",
                                  strategies      = v_names_str)

plot(owsa_inmb_dis_w_p, txtsize = 12)
owsa_opt_strat(owsa_inmb_dis_w_p)


# (5) step 3 effectiveness + prop of SCS;
df_params_TWSA_3_eff_prop_SCS <- subset(df_params_OWSA, pars %in% c("rr_LB_UB_3", "prop_SCS_sens"))

twsa_inmb_3_eff_prop_SCS <- run_twsa_det(
  params_range    = df_params_TWSA_3_eff_prop_SCS,
  params_basecase = l_base_params,
  nsamp           = 40,
  FUN             = asthma_model_sens,
  outcomes        = "INMB",
  strategies      = v_names_str
)

plot(twsa_inmb_3_eff_prop_SCS,  basecase = l_base_params[c("rr_LB_UB_3", "prop_SCS_sens")], txtsize = 12)

#run OWSA to see in more detail
owsa_inmb_3_eff_prop_SCS <- run_owsa_det(params_range    = df_params_TWSA_3_eff_prop_SCS,
                                  params_basecase = l_base_params,
                                  nsamp           = 100,
                                  FUN             = asthma_model_sens,
                                  outcomes        = "INMB",
                                  strategies      = v_names_str)

plot(owsa_inmb_3_eff_prop_SCS, txtsize = 12)
owsa_opt_strat(owsa_inmb_3_eff_prop_SCS)




# (6) TWSA for prop_SCS_sens and prop_hosp
df_params_TWSA_prop_SCS_hosp <- subset(df_params_OWSA, pars %in% c("prop_SCS_sens", "prop_hosp"))

twsa_inmb_prop_SCS_hosp   <- run_twsa_det(params_range    = df_params_TWSA_prop_SCS_hosp,
                                          params_basecase = l_base_params,
                                          nsamp           = 50,
                                          FUN             = asthma_model_sens,
                                          outcomes        = "INMB",
                                          strategies      = v_names_str)

prop_SCS_hosp <- plot(twsa_inmb_prop_SCS_hosp, basecase = l_base_params[c("prop_SCS_sens", "prop_hosp")],  txtsize = 12)
prop_SCS_hosp + coord_flip()



# (7) Step 4 - Price Reduction + MART Effectiveness (change WTP to 100,000)
# Go back to the model file, put all the cohort in P4, update the probabilities of step-down to zero, re-run the model file
# and the asthma_model_sens function at the beginning of this file
df_params_TWSA_4_price_eff <- subset(df_params_OWSA_4, pars %in% c("rr_LB_UB_4", "price_reduction"))

twsa_inmb_4_price_eff <- run_twsa_det(params_range    = df_params_TWSA_4_price_eff,
                                      params_basecase = l_base_params,
                                      nsamp           = 50,
                                      FUN             = asthma_model_sens,
                                      outcomes        = "INMB",
                                      strategies      = v_names_str)

price_eff_4 <- plot(twsa_inmb_4_price_eff,  basecase = l_base_params[c("rr_LB_UB_4", "price_reduction")], txtsize = 12)
price_eff_4 + coord_flip()

# (8) Make INMB Tornado Plots for Step 3 (WTP = 50,000)
# Go back to the model file, put all the cohort in P, update the probabilities of step-down to zero, re-run the model file
# and the asthma_model_sens function at the beginning of this file
owsa_inmb_3 <- run_owsa_det(params_range    = df_params_OWSA_3,
                            params_basecase = l_base_params,
                            nsamp           = 50,
                            FUN             = asthma_model_sens,
                            outcomes        = "INMB",
                            strategies      = v_names_str)

owsa_tornado(owsa_inmb_3)


# (9) Make INMB Tornado Plots for Step 4 (WTP = 100,000)
# Go back to the model file, put all the cohort in P4, update the probabilities of step-down to zero, re-run the model file
# and the asthma_model_sens function at the beginning of this file
owsa_inmb_4 <- run_owsa_det(params_range    = df_params_OWSA_4,
                                      params_basecase = l_base_params,
                                      nsamp           = 50,
                                      FUN             = asthma_model_sens,
                                      outcomes        = "INMB",
                                      strategies      = v_names_str)

plot(owsa_inmb_4, txtsize = 12)