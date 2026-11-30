library(metafor)

z <- qnorm(0.975)

# trial data
l_calib_data <- list(
  # SOC event rates 
  df_ev_pt_yr_step3 = data.frame(Study   = c("Rabe", "O'Byrne", "Atienza"),
                                 Events  = c(377, 330, 363),
                                 Rate_Yr = c(0.37, 0.4, 0.307)),
  
  df_ev_pt_yr_step4 = data.frame(Study   = c("Bousquet", "Kuna Fixed Bud/Form", "Patel"),
                                 Events  = c(173, 173, 66),   
                                 Rate_Yr = c(0.31, 0.32, 0.97)),
  
  # MART event rates 
  df_ev_pt_yr_step3_MART = data.frame(Study   = c("Rabe", "O'Byrne", "Atienza"),
                                      Events  = c(194, 158, 259),
                                      Rate_Yr = c(0.19, 0.19, 0.214)),
  
  df_ev_pt_yr_step4_MART = data.frame(Study   = c("Bousquet", "Kuna Fixed Bud/Form", "Patel"),
                                      Events  = c(137, 125, 35),
                                      Rate_Yr = c(0.25, 0.24, 0.53)),
  
  # Proportion of time in Well: SOC arm 
  df_W_time_step3_SOC = data.frame(Study     = c("Rabe", "O'Byrne", "Atienza"),
                                   Patient_N = c(1138, 909, 1042),
                                   Time_pct  = c(0.376, 0.44, 0.379)),
  
  df_W_time_step4_SOC = data.frame(Study     = c("Bousquet", "Kuna Fixed Bud/Form"),
                                   Patient_N = c(1153, 1105),
                                   Time_pct  = c(0.449, 0.422)),
  
  # Mean difference MART - SOC (percentage points)
  df_eff_W_step3_SOC = data.frame(Study     = c("Rabe", "O'Byrne", "Atienza"),
                                  Patient_N = c(1107, 925, 1034),
                                  md        = c(1.9, 1, 4.2),
                                  lower     = c(-0.7, -3.2, 1.3),
                                  upper     = c(4.6, 5.2, 7.1)),
  
  df_eff_W_step4_SOC = data.frame(Study     = c("Bousquet", "Kuna Fixed Bud/Form"),
                                  Patient_N = c(1151, 1107),
                                  md        = c(-1.3, -0.7),
                                  lower     = c(-4.1, -3.6),
                                  upper     = c(1.5, 2.1))
)

# RATE TARGETS 
calc_rate_arm <- function(df, label = "arm") {
  pt_yr  <- df$Events / df$Rate_Yr
  ev_tot <- sum(df$Events)
  
  value <- ev_tot / sum(pt_yr)
  se    <- sqrt(ev_tot) / sum(pt_yr)
  
  list(value = value, se = se)
}

calc_rate_target <- function(df_ev_soc, df_ev_mart) {
  list(
    soc  = calc_rate_arm(df_ev_soc,  "SOC rate data"),
    mart = calc_rate_arm(df_ev_mart, "MART rate data")
  )
}

# PROPORTION OF TIME IN WELL STATE TARGETS
# Per-study arm SE is obtained from the 95% CI of mean difference
# here the assumption was that the SD is equal between arms; sample size is quite equal 

calc_prop_target <- function(df_time_soc, df_eff) {
  md      <- df_eff$md / 100
  se_diff <- (df_eff$upper - df_eff$lower) / (2 * z) / 100
  var_arm <- se_diff^2 / 2
  
  # SOC proportion
  w_s     <- df_time_soc$Patient_N
  a_s     <- w_s / sum(w_s)
  soc     <- sum(a_s * df_time_soc$Time_pct)
  var_soc <- sum(a_s^2 * var_arm)
  
  # Pooled mean difference
  fit    <- rma(yi = md, sei = se_diff, method = "FE")
  b_w    <- (1 / se_diff^2) / sum(1 / se_diff^2)
  var_md <- fit$se^2
  
  cov_soc_md <- -sum(a_s * b_w * var_arm)
  var_mart   <- var_soc + var_md + 2 * cov_soc_md
  mart_val   <- soc + as.numeric(fit$beta)
  
  list(soc  = list(value = soc,      se = sqrt(var_soc)),
       mart = list(value = mart_val, se = sqrt(var_mart),
                   md_check = as.numeric(fit$beta)))   
}


# TARGETS
get_calib_targets <- function(calib_data = l_calib_data) {
  with(calib_data, {
    r3 <- calc_rate_target(df_ev_pt_yr_step3, df_ev_pt_yr_step3_MART)
    r4 <- calc_rate_target(df_ev_pt_yr_step4, df_ev_pt_yr_step4_MART)
    p3 <- calc_prop_target(df_W_time_step3_SOC, df_eff_W_step3_SOC)
    p4 <- calc_prop_target(df_W_time_step4_SOC, df_eff_W_step4_SOC)
    
    list(
      SOC_3_Yr1_Rate    = r3$soc,
      SOC_4_Yr1_Rate    = r4$soc,
      MART_3_Yr1_Rate   = r3$mart,
      MART_4_Yr1_Rate   = r4$mart,
      SOC_3_Yr1_Prop_W  = p3$soc,
      SOC_4_Yr1_Prop_W  = p4$soc,
      MART_3_Yr1_Prop_W = p3$mart,
      MART_4_Yr1_Prop_W = p4$mart
    )
  })
}

l_targets <- get_calib_targets(calib_data = l_calib_data)