library(pacman)
p_load("dampack", "metafor", "dplyr", "readxl")                                               
p_load_gh("DARTH-git/darthtools")

#Run the Function
load_data <- function(dir = "/Users/serge/Desktop/ICS-LABA/Code/Asthma CUA/Data") {
  list(
    df_p_death_annual   = read.csv(file.path(dir, "p_death_annual_24.csv")),
    df_r_death_asthma   = read.csv(file.path(dir, "asthma_mortality_rate.csv"))
  )
}

l_data <- load_data()

#Run the List of Base Parameters
l_base_params <- list(
  cycle_length   = 1/52,       # weekly cycles
  n_age_init     = 12,         # start at age 12
  n_age_max      = 16,         # to cover the calibration timeline
  v_names_str     = c("SOC", "MART"),
  
  n_tunnel_size_W4       = 9,  #assume a step down can happen after 9 weeks 
  n_tunnel_size_S        = 2,  #2 week tunnel after an exacerbation
  n_tunnel_size_S4       = 2,  #2 week tunnel after an exacerbation
  
  prop_hosp = 0.2, #proportion of ED visits that result in hospitalizations (20% base case similar to Pham 2026)
  
  #SOC
  #from well
  p_WW_SOC_3    = 0.7511,  #weekly probability of remaining in Well State
  p_WS_SOC_3    = 0.0009, #weekly probability of moving from Well to Severe Exacerbation
  
  #from poor
  p_PP_SOC_3  = 0.81653281, #weekly probability of remaining in Poor State
  p_PS_SOC_3  = 0.01077362, #weekly probability of moving from Poor to Severe Exacerbation
  
  #from severe
  p_SP4_SOC_3   = 0.265,  #to be estimated
  
  #from well 4
  p_W4W4_SOC_4  = 0.7412,  #weekly probability of remaining in Well State
  p_W4S4_SOC_4  = 0.0018, #weekly probability of moving from Well to Severe Exacerbation
  p_W4W_SOC_4   = 0.9, #to be estimated
  
  #from poor 4
  p_P4P4_SOC_4  = 0.77812242, #weekly probability of remaining in Poor State
  p_P4S4_SOC_4  = 0.01076213, #weekly probability of moving from Poor to Severe Exacerbation
  
  
  #MART
  #from well
  p_WW_MART_3  = 0.7394,  #weekly probability of remaining in Well State
  p_WS_MART_3  = 0.0016, #weekly probability of moving from Well to Exacerbation
  
  #from poor
  p_PP_MART_3  = 0.795266741, #weekly probability of remaining in Poor State
  p_PS_MART_3  = 0.005254431, #weekly probability of moving from Poor to Severe Exacerbation 
  
  #from severe
  p_SP4_MART_3 = 0.265, #to be estimated
  
  #from well
  p_W4W4_MART_4  = 0.7322,   #weekly probability of remaining in Well State
  p_W4S4_MART_4  = 0.0008, #weekly probability of moving from Well to Severe Exacerbation
  p_W4W_MART_4   = 0.58,   #to be estimated
  
  #from poor 4
  p_P4P4_MART_4  = 0.783655386, #weekly probability of remaining in Poor State
  p_P4S4_MART_4  = 0.007972328, #weekly probability of moving from Poor to Severe Exacerbation
  
  prop_rec_W = 0.154,
  
  step_3_SOC = data.frame(
    study = c("O'Byrne 2005", "Rabe 2006", "Atienza 2013"),
    n_total = c(909, 1138, 1042),
    rate_steroid = c(0.31, 0.3, 0.057), 
    rate_ed_hosp = c(0.09, 0.08, 0.25)  
  ),
  
  step_3_MART = data.frame(
    study = c("O'Byrne 2005", "Rabe 2006", "Atienza 2013"),
    n_total = c(925, 1107, 1049),
    rate_steroid = c(0.15, 0.15, 0.054),
    rate_ed_hosp = c(0.04, 0.04, 0.16)
  ),
  
  step_4_SOC = data.frame(
    study = c("Bousquet 2007", "Kuna 2007 Bud/Form", "Patel 2013"),
    n_total = c(1153, 1105, 152),
    rate_steroid = c(0.18, 0.22, 0.79),
    rate_ed_hosp = c(0.13, 0.1, 0.18)
  ),
  
  step_4_MART = data.frame(
    study = c("Bousquet 2007", "Kuna 2007", "Patel 2013"),
    n_total = c(1151, 1107, 151),
    rate_steroid = c(0.16, 0.14, 0.38),
    rate_ed_hosp = c(0.09, 0.1, 0.15)),
  
  #sensitivity analysis placeholders
  price_reduction = 1, #to vary in sens analysis
  prop_SCS_sens   = 1  #to vary in sens analysis
)



asthma_model <- function(params = l_base_params, data = l_data) {
  if (is.atomic(params) && !is.null(names(params))) {
    params <- modifyList(l_base_params, as.list(params)) }
  with(params, {
    with(data, {
  
  t_horizon      <- n_age_max - n_age_init
  n_cycles       <- t_horizon / cycle_length
  n_str          <- length(v_names_str)
  v_W4_tunnel            <- paste("W4_Wk_", seq(1, n_tunnel_size_W4), sep = "")
  v_S_tunnel             <- paste("S_Wk", seq(1, n_tunnel_size_S), sep = "")
  v_S4_tunnel            <- paste("S4_Wk", seq(1, n_tunnel_size_S4), sep = "")
  v_names_states         <- c("W", "P", v_S_tunnel, v_W4_tunnel, "P4", v_S4_tunnel, "D")
  n_states               <- length(v_names_states)
  
  # function to process exacerbation data frames
  process_exacerbations <- function(df_step_strategy, 
                                    prop_hosp.     = prop_hosp, 
                                    prop_SCS_sens. = prop_SCS_sens) {
    df_step_strategy %>%
      mutate(
        rate_total       = rate_ed_hosp + rate_steroid,
        prop_scs_base    = rate_steroid / rate_total,
        prop_steroid     = pmin(prop_scs_base * prop_SCS_sens., 1),
        prop_ed_hosp     = 1 - prop_steroid,
        prop_hosp_result = prop_ed_hosp * prop_hosp.,
        prop_ed          = prop_ed_hosp * (1 - prop_hosp.)
      )
  }
  
  # function to pool proportions of each type of exacerbation
  pool_proportions <- function(df_step_strategy) {
    df_step_strategy %>%
      summarise(
        pooled_prop_steroid = sum(prop_steroid     * n_total) / sum(n_total),
        pooled_prop_ed      = sum(prop_ed          * n_total) / sum(n_total),
        pooled_prop_hosp    = sum(prop_hosp_result * n_total) / sum(n_total),
        total_patients      = sum(n_total),
        sum_pooled_props    = pooled_prop_steroid + pooled_prop_ed + pooled_prop_hosp
      )
  }
  
  #function for asthma mortality
  calc_weekly_asthma_mort <- function(p_SCS,
                                      p_ED, 
                                      prop_hosp_S,
                                      data          = df_r_death_asthma,
                                      v_p_AnyD_age. = v_p_AnyD_age,
                                      cycle_length. = cycle_length) {
    data <- data %>%
      filter(Age >= n_age_init & Age < n_age_max)
    
    v_r_annual_SCS <- as.matrix(data["SCS"]) %>% 
      rep(each = 1 / cycle_length.)
    v_p_weekly_SCS <- rate_to_prob(v_r_annual_SCS, time = cycle_length.)
    
    v_r_annual_ED <- as.matrix(data["ED"]) %>% 
      rep(each = 1 / cycle_length.)
    v_p_weekly_ED <- rate_to_prob(v_r_annual_ED, time = cycle_length.)
    
    v_r_annual_hosp <- as.matrix(data["Hosp"]) %>% 
      rep(each = 1 / cycle_length.)
    v_p_weekly_hosp <- rate_to_prob(v_r_annual_hosp, time = cycle_length.)
    
    v_p_SD <- (v_p_weekly_SCS  * p_SCS + 
                 v_p_weekly_ED   * p_ED  + 
                 v_p_weekly_hosp * prop_hosp_S) + v_p_AnyD_age.
  }
  
  #process exacerbation data
  df_S_proportion <- bind_rows(
    Step_3_SOC  = pool_proportions(process_exacerbations(step_3_SOC)),
    Step_3_MART = pool_proportions(process_exacerbations(step_3_MART)),
    Step_4_SOC  = pool_proportions(process_exacerbations(step_4_SOC)),
    Step_4_MART = pool_proportions(process_exacerbations(step_4_MART)),
    .id = "Strategy"
  ) %>%
    rename(
      SCS  = pooled_prop_steroid,
      ED   = pooled_prop_ed,
      Hosp = pooled_prop_hosp
    )
  
  rownames(df_S_proportion) <- df_S_proportion$Strategy
  
  #probabilities of each exacerbation event SOC
  p_SCS_SOC_3     <- df_S_proportion["Step_3_SOC", "SCS"]
  p_ED_SOC_3      <- df_S_proportion["Step_3_SOC", "ED"]
  p_hosp_SOC_3    <- df_S_proportion["Step_3_SOC", "Hosp"]
  
  p_SCS_SOC_4     <- df_S_proportion["Step_4_SOC", "SCS"]
  p_ED_SOC_4      <- df_S_proportion["Step_4_SOC", "ED"]
  p_hosp_SOC_4    <- df_S_proportion["Step_4_SOC", "Hosp"]
  
  #probabilities of each exacerbation event MART
  p_SCS_MART_3    <- df_S_proportion["Step_3_MART", "SCS"]
  p_ED_MART_3     <- df_S_proportion["Step_3_MART", "ED"]
  p_hosp_MART_3   <- df_S_proportion["Step_3_MART", "Hosp"]
  
  p_SCS_MART_4    <- df_S_proportion["Step_4_MART", "SCS"]
  p_ED_MART_4     <- df_S_proportion["Step_4_MART", "ED"]
  p_hosp_MART_4   <- df_S_proportion["Step_4_MART", "Hosp"]
  
  
  #process mortality data - general and exacerbation-related
  v_r_death_annual <- df_p_death_annual%>%
    filter(Age >= n_age_init & Age < n_age_max) %>%
    select(Total) %>%
    as.matrix() %>%
    prob_to_rate() %>%
    rep(each = 1/cycle_length)
  v_p_AnyD_age <- rate_to_prob(v_r_death_annual, time = cycle_length)
  
  # Exacerbation mortality
  v_p_SD_SOC_3  <- calc_weekly_asthma_mort(p_SCS  = p_SCS_SOC_3, 
                                           p_ED   = p_ED_SOC_3, 
                                           prop_hosp_S = p_hosp_SOC_3)
  
  v_p_SD_MART_3 <- calc_weekly_asthma_mort(p_SCS  = p_SCS_MART_3, 
                                           p_ED   = p_ED_MART_3, 
                                           prop_hosp_S = p_hosp_MART_3)
  
  v_p_SD_SOC_4  <- calc_weekly_asthma_mort(p_SCS  = p_SCS_SOC_4, 
                                           p_ED   = p_ED_SOC_4, 
                                           prop_hosp_S = p_hosp_SOC_4)
  
  v_p_SD_MART_4 <- calc_weekly_asthma_mort(p_SCS  = p_SCS_MART_4, 
                                           p_ED   = p_ED_MART_4, 
                                           prop_hosp_S = p_hosp_MART_4)
  
  #initialize cohort traces
  v_s_init <- c("W" = 0, "P" = 1, rep(0, n_tunnel_size_S), rep(0, n_tunnel_size_W4), "P4" = 0, rep(0, n_tunnel_size_S4), "D" =0)
  
  m_M_SOC <- matrix(0, 
                    nrow = (n_cycles + 1), ncol = n_states, 
                    dimnames = list(0:n_cycles, v_names_states))
  m_M_SOC[1, ] <- v_s_init
  m_M_MART <- m_M_SOC 
  
  a_P_SOC  <- array(0, dim = c(n_states, n_states, n_cycles),
                    dimnames = list(v_names_states, v_names_states, 0:(n_cycles - 1))) 
  
  ### Fill in array for SOC
  #from well
  a_P_SOC["W", "W", ]  <- (1 - v_p_AnyD_age) * p_WW_SOC_3
  a_P_SOC["W", "P", ]  <- (1 - v_p_AnyD_age) * (1 - (p_WW_SOC_3 + p_WS_SOC_3))
  a_P_SOC["W", v_S_tunnel[1], ]  <- (1 - v_p_AnyD_age) * p_WS_SOC_3
  a_P_SOC["W", "D", ]  <- v_p_AnyD_age  
  
  #from poor
  a_P_SOC["P", "W", ]  <- (1 - v_p_AnyD_age) * (1 - (p_PP_SOC_3 + p_PS_SOC_3))
  a_P_SOC["P", "P", ]  <- (1 - v_p_AnyD_age) * p_PP_SOC_3
  a_P_SOC["P", v_S_tunnel[1], ]  <- (1 - v_p_AnyD_age) * p_PS_SOC_3
  a_P_SOC["P", "D", ]  <- v_p_AnyD_age  
  
  #from severe 
  for(i in 1:n_tunnel_size_S) {
    if(i == 1) {
      a_P_SOC[v_S_tunnel[i], "D", ]  <- v_p_SD_SOC_3 
      a_P_SOC[v_S_tunnel[i], v_S_tunnel[i + 1], ] <- (1 - v_p_SD_SOC_3) 
    }
    else if(i == n_tunnel_size_S) {
      a_P_SOC[v_S_tunnel[i], "D", ]  <- v_p_AnyD_age 
      a_P_SOC[v_S_tunnel[i], "W", ]  <- (1 - v_p_AnyD_age) * (1 - p_SP4_SOC_3) * prop_rec_W
      a_P_SOC[v_S_tunnel[i], "P", ]  <- (1 - v_p_AnyD_age) * (1 - p_SP4_SOC_3) * (1 - prop_rec_W)
      a_P_SOC[v_S_tunnel[i], "P4", ] <- (1 - v_p_AnyD_age) * p_SP4_SOC_3
    }
    else {
      a_P_SOC[v_S_tunnel[i], "D", ]  <- v_p_AnyD_age
      a_P_SOC[v_S_tunnel[i], v_S_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
    }
  }
  
  #from well 4
  for(i in 1:n_tunnel_size_W4) {
    a_P_SOC[v_W4_tunnel[i], "P4", ] <- (1 - v_p_AnyD_age) * (1 - (p_W4S4_SOC_4 + p_W4W4_SOC_4))
    a_P_SOC[v_W4_tunnel[i], v_S4_tunnel[1], ] <- (1 - v_p_AnyD_age) * p_W4S4_SOC_4
    a_P_SOC[v_W4_tunnel[i], "D", ]  <- v_p_AnyD_age 
    if(i == n_tunnel_size_W4) {
      a_P_SOC[v_W4_tunnel[i], "W", ] <- (1 - v_p_AnyD_age) * p_W4W4_SOC_4 * p_W4W_SOC_4
      a_P_SOC[v_W4_tunnel[i], v_W4_tunnel[i], ] <- (1 - v_p_AnyD_age) * p_W4W4_SOC_4 * (1 - p_W4W_SOC_4)
    }
    else {
      a_P_SOC[v_W4_tunnel[i], v_W4_tunnel[i + 1], ] <- (1 - v_p_AnyD_age) * p_W4W4_SOC_4
    }
  }
  
  #from poor 4
  a_P_SOC["P4", v_W4_tunnel[1], ] <- (1 - v_p_AnyD_age) * (1 - (p_P4P4_SOC_4 + p_P4S4_SOC_4))
  a_P_SOC["P4", "P4", ] <- (1 - v_p_AnyD_age) * p_P4P4_SOC_4
  a_P_SOC["P4", v_S4_tunnel[1], ] <- (1 - v_p_AnyD_age) * p_P4S4_SOC_4
  a_P_SOC["P4", "D", ]  <- v_p_AnyD_age
  
  # From Severe 4 (S4) SOC
  for(i in 1:n_tunnel_size_S4) {
    if(i == 1) {
      a_P_SOC[v_S4_tunnel[i], "D", ]  <- v_p_SD_SOC_4 
      a_P_SOC[v_S4_tunnel[i], v_S4_tunnel[i + 1], ] <- (1 - v_p_SD_SOC_4) 
    }
    else if(i == n_tunnel_size_S4) {
      a_P_SOC[v_S4_tunnel[i], "D", ]  <- v_p_AnyD_age 
      a_P_SOC[v_S4_tunnel[i], v_W4_tunnel[1], ]  <- (1 - v_p_AnyD_age) * prop_rec_W
      a_P_SOC[v_S4_tunnel[i], "P4", ]  <- (1 - v_p_AnyD_age) * (1 - prop_rec_W)
    }
    else {
      a_P_SOC[v_S4_tunnel[i], "D", ]  <- v_p_AnyD_age
      a_P_SOC[v_S4_tunnel[i], v_S4_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
    }
  }
  
  # from dead
  a_P_SOC["D", "D", ]   <- 1
  
  
  ## Create transition probability array for MART
  a_P_MART <- a_P_SOC
  
  ### Fill in array for MART
  #from well
  a_P_MART["W", "W", ]  <- (1 - v_p_AnyD_age) * p_WW_MART_3
  a_P_MART["W", "P", ]  <- (1 - v_p_AnyD_age) * (1 - (p_WW_MART_3 + p_WS_MART_3))
  a_P_MART["W", v_S_tunnel[1], ]  <- (1 - v_p_AnyD_age) * p_WS_MART_3
  a_P_MART["W", "D", ]  <- v_p_AnyD_age  
  
  #from poor
  a_P_MART["P", "W", ]  <- (1 - v_p_AnyD_age) * (1 - (p_PP_MART_3 + p_PS_MART_3))
  a_P_MART["P", "P", ]  <- (1 - v_p_AnyD_age) * p_PP_MART_3
  a_P_MART["P", v_S_tunnel[1], ]  <- (1 - v_p_AnyD_age) * p_PS_MART_3
  a_P_MART["P", "D", ]  <- v_p_AnyD_age  
  
  #from severe 
  for(i in 1:n_tunnel_size_S) {
    if(i == 1) {
      a_P_MART[v_S_tunnel[i], "D", ]  <- v_p_SD_MART_3 
      a_P_MART[v_S_tunnel[i], v_S_tunnel[i + 1], ] <- (1 - v_p_SD_MART_3) 
    }
    else if(i == n_tunnel_size_S) {
      a_P_MART[v_S_tunnel[i], "D", ]  <- v_p_AnyD_age 
      a_P_MART[v_S_tunnel[i], "W", ]  <- (1 - v_p_AnyD_age) * (1 - p_SP4_MART_3) * prop_rec_W
      a_P_MART[v_S_tunnel[i], "P", ]  <- (1 - v_p_AnyD_age) * (1 - p_SP4_MART_3) * (1 - prop_rec_W)
      a_P_MART[v_S_tunnel[i], "P4", ] <- (1 - v_p_AnyD_age) * p_SP4_MART_3
    }
    else {
      a_P_MART[v_S_tunnel[i], "D", ]  <- v_p_AnyD_age
      a_P_MART[v_S_tunnel[i], v_S_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
    }
  }
  
  #from well 4
  for(i in 1:n_tunnel_size_W4) {
    a_P_MART[v_W4_tunnel[i], "P4", ] <- (1 - v_p_AnyD_age) * (1 - (p_W4S4_MART_4 + p_W4W4_MART_4))
    a_P_MART[v_W4_tunnel[i], v_S4_tunnel[1], ] <- (1 - v_p_AnyD_age) * p_W4S4_MART_4
    a_P_MART[v_W4_tunnel[i], "D", ]  <- v_p_AnyD_age 
    if(i == n_tunnel_size_W4) {
      a_P_MART[v_W4_tunnel[i], "W", ] <- (1 - v_p_AnyD_age) * p_W4W4_MART_4 * p_W4W_MART_4
      a_P_MART[v_W4_tunnel[i], v_W4_tunnel[i], ] <- (1 - v_p_AnyD_age) * p_W4W4_MART_4 * (1 - p_W4W_MART_4)
    }
    else {
      a_P_MART[v_W4_tunnel[i], v_W4_tunnel[i + 1], ] <- (1 - v_p_AnyD_age) * p_W4W4_MART_4
    }
  }
  
  #from poor 4
  a_P_MART["P4", v_W4_tunnel[1], ] <- (1 - v_p_AnyD_age) * (1 - (p_P4P4_MART_4 + p_P4S4_MART_4))
  a_P_MART["P4", "P4", ] <- (1 - v_p_AnyD_age) * p_P4P4_MART_4
  a_P_MART["P4", v_S4_tunnel[1], ] <- (1 - v_p_AnyD_age) * p_P4S4_MART_4
  a_P_MART["P4", "D", ]  <- v_p_AnyD_age
  
  # From Severe 4 (S4) MART
  for(i in 1:n_tunnel_size_S4) {
    if(i == 1) {
      a_P_MART[v_S4_tunnel[i], "D", ]  <- v_p_SD_MART_4
      a_P_MART[v_S4_tunnel[i], v_S4_tunnel[i + 1], ] <- (1 - v_p_SD_MART_4)
    }
    else if(i == n_tunnel_size_S4) {
      a_P_MART[v_S4_tunnel[i], "D", ]  <- v_p_AnyD_age 
      a_P_MART[v_S4_tunnel[i], v_W4_tunnel[1], ]  <- (1 - v_p_AnyD_age) * prop_rec_W
      a_P_MART[v_S4_tunnel[i], "P4", ]  <- (1 - v_p_AnyD_age) * (1 - prop_rec_W)
    }
    else {
      a_P_MART[v_S4_tunnel[i], "D", ]  <- v_p_AnyD_age
      a_P_MART[v_S4_tunnel[i], v_S4_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
    }
  }

  
  #Run the Model
  for (t in 1:n_cycles){  
    
    #For ICS/LABA (SOC)
    m_M_SOC[t + 1, ] <- m_M_SOC[t, ] %*% a_P_SOC[ , , t] 
    
    #For MART
    m_M_MART[t + 1, ] <- m_M_MART[t, ] %*% a_P_MART[ , , t] 
  }
  
  #combine tunnel states 
  m_M_SOC_sum <- cbind(W       = m_M_SOC[, "W"], 
                       P       = m_M_SOC[, "P"], 
                       S_Wk1   = m_M_SOC[, v_S_tunnel[1]],
                       S_Wk2   = m_M_SOC[, v_S_tunnel[2]],
                       W4      = rowSums(m_M_SOC[, v_W4_tunnel]),
                       P4      = m_M_SOC[, "P4"], 
                       S4_Wk1  = m_M_SOC[, v_S4_tunnel[1]],
                       S4_Wk2  = m_M_SOC[, v_S4_tunnel[2]],  
                       D       = m_M_SOC[, "D"])
  
  m_M_MART_sum <- cbind(W      = m_M_MART[, "W"], 
                        P       = m_M_MART[, "P"], 
                        S_Wk1   = m_M_MART[, v_S_tunnel[1]],
                        S_Wk2   = m_M_MART[, v_S_tunnel[2]],
                        W4      = rowSums(m_M_MART[, v_W4_tunnel]),
                        P4      = m_M_MART[, "P4"], 
                        S4_Wk1  = m_M_MART[, v_S4_tunnel[1]],
                        S4_Wk2  = m_M_MART[, v_S4_tunnel[2]],  
                        D       = m_M_MART[, "D"])
  
  # collapsed trace for calibration targets
  v_years       <- seq(0, t_horizon, by = cycle_length)
  m_M_SOC_check <- cbind(
    W  = m_M_SOC[, "W"],
    P  = m_M_SOC[, "P"],
    S  = rowSums(m_M_SOC[, v_S_tunnel, drop = FALSE]),
    W4 = rowSums(m_M_SOC[, v_W4_tunnel, drop = FALSE]),
    P4 = m_M_SOC[, "P4"],
    S4 = rowSums(m_M_SOC[, v_S4_tunnel, drop = FALSE]),
    D  = m_M_SOC[, "D"]
  )
  df_SOC <- cbind(Time = v_years, as.data.frame(m_M_SOC_check))
  
  # Target 1: proportion in Step 4 by year 3.4 (target = 0.204)
  idx_3_4     <- which.min(abs(df_SOC$Time - 3.4))
  stepup_3_4  <- df_SOC$W4[idx_3_4] + df_SOC$P4[idx_3_4] + df_SOC$S4[idx_3_4]
  
  # Target 2: cumulative step-downs by year 3.5 among those who moved up by year 3.4 (target = 0.421)
  idx_3_5     <- which.min(abs(df_SOC$Time - 3.5))
  s_last      <- v_S_tunnel[n_tunnel_size_S]
  w4_last     <- v_W4_tunnel[n_tunnel_size_W4]
  
  cum_moved_up_3_4 <- sum(
    m_M_SOC[seq_len(idx_3_4 - 1), s_last] * (1 - v_p_AnyD_age[seq_len(idx_3_4 - 1)]) * p_SP4_SOC_3
  )
  
  cum_stepdown_3_5 <- sum(
    m_M_SOC[seq_len(idx_3_5 - 1), w4_last] * (1 - v_p_AnyD_age[seq_len(idx_3_5 - 1)]) * p_W4W4_SOC_4 * p_W4W_SOC_4
  )
  
  stepdown_3_5 <- cum_stepdown_3_5 / cum_moved_up_3_4
  
  return(list(
    stepup_3_4   = stepup_3_4,
    stepdown_3_5 = stepdown_3_5))
      })
  })
}



# Use the model 
asthma_model(l_base_params, l_data)  
out <- asthma_model(l_base_params, l_data)   

