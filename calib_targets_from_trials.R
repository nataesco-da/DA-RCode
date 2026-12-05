library(metafor)

z <- qnorm(0.975)

# 1. DATA

# Trial data (events, rates, time in Well)
l_calib_data <- list(
  # SOC event rates
  df_ev_pt_yr_step3 = data.frame(Study   = c("Rabe", "O'Byrne", "Atienza"),
                                 Events  = c(377, 330, 363),
                                 Rate_Yr = c(0.37, 0.4, 0.307)),
  
  df_ev_pt_yr_step4 = data.frame(Study   = c("Bousquet", "Kuna Fixed Bud/Form", "Patel"),
                                 Events  = c(173, 173, 66),
                                 Rate_Yr = c(0.31, 0.32, 0.97)),
  
  # MART event rates (observed, kept for reference)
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

# Published rate ratios (MART vs SOC)
l_rr_data <- list(
  df_rr_step3 = data.frame(study = c("Rabe 2006", "O'Byrne 2005", "Atienza 2013"),
                           rr    = c(0.52, 0.47, 0.7),
                           lower = c(0.44, 0.39, 0.59),
                           upper = c(0.62, 0.57, 0.82)),
  
  df_rr_step4 = data.frame(study = c("Bousquet 2007", "Kuna Bud/Form 2007", "Patel 2013"),
                           rr    = c(0.79, 0.72, 0.54),
                           lower = c(0.63, 0.57, 0.36),
                           upper = c(0.99, 0.9, 0.82))
)

# 2. RATE TARGETS 

calc_rate_arm <- function(df) {
  pt_yr  <- df$Events / df$Rate_Yr
  ev_tot <- sum(df$Events)
  
  value <- ev_tot / sum(pt_yr)
  se    <- sqrt(ev_tot) / sum(pt_yr)
  
  list(value = value, se = se, se_log = se / value)
}

# 3. RATE RATIO (random-effects meta-analysis)

calc_rr_CI <- function(df_rr, z = qnorm(0.975)) {
  sei <- (log(df_rr$upper) - log(df_rr$lower)) / (2 * z)
  fit <- rma(yi = log(df_rr$rr), sei = sei, method = "REML")
  pred <- predict(fit, transf = exp)
  
  list(
    rr       = pred$pred,
    rr_lower = pred$ci.lb,
    rr_upper = pred$ci.ub,
    pi_lower = pred$pi.lb,
    pi_upper = pred$pi.ub,
    mu_log   = as.numeric(fit$beta),
    se_log   = fit$se,
    tau2     = fit$tau2,
    I2       = fit$I2
  )
}

get_eff_data <- function(rr_data = l_rr_data) {
  list(
    MART_3_Yr1_Rate = calc_rr_CI(rr_data$df_rr_step3),
    MART_4_Yr1_Rate = calc_rr_CI(rr_data$df_rr_step4)
  )
}

# MART rate target = SOC rate x pooled RR
mart_rate_from_rr <- function(soc, eff) {
  val    <- soc$value * exp(eff$mu_log)
  se_log <- sqrt(soc$se_log^2 + eff$se_log^2)   
  list(value = val, se = val * se_log, se_log = se_log)
}

# 4. PROPORTION OF TIME IN WELL STATE TARGETS
# Per-study arm SE is obtained from the 95% CI of the mean difference.
# Assumes equal SD between arms and roughly equal arm sizes.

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

# 5. ALL TARGETS

get_calib_targets <- function(calib_data = l_calib_data, eff = l_eff_MART) {
  with(calib_data, {
    r3_soc <- calc_rate_arm(df_ev_pt_yr_step3)
    r4_soc <- calc_rate_arm(df_ev_pt_yr_step4)
    p3     <- calc_prop_target(df_W_time_step3_SOC, df_eff_W_step3_SOC)
    p4     <- calc_prop_target(df_W_time_step4_SOC, df_eff_W_step4_SOC)
    
    list(
      SOC_3_Yr1_Rate    = r3_soc,
      SOC_4_Yr1_Rate    = r4_soc,
      MART_3_Yr1_Rate   = mart_rate_from_rr(r3_soc, eff$MART_3_Yr1_Rate),
      MART_4_Yr1_Rate   = mart_rate_from_rr(r4_soc, eff$MART_4_Yr1_Rate),
      SOC_3_Yr1_Prop_W  = p3$soc,
      SOC_4_Yr1_Prop_W  = p4$soc,
      MART_3_Yr1_Prop_W = p3$mart,
      MART_4_Yr1_Prop_W = p4$mart
    )
  })
}

l_eff_MART <- get_eff_data(l_rr_data)
l_targets  <- get_calib_targets(l_calib_data, l_eff_MART)