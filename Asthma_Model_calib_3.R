library(pacman)
p_load("dampack", "metafor", "dplyr", "readxl")                                               
p_load_gh("DARTH-git/darthtools")

load_data <- function(dir = "") {
  list(
    df_p_death_annual   = read.csv(file.path(dir, "p_death_annual_24.csv")),
    df_r_death_asthma   = read.csv(file.path(dir, "asthma_mortality_rate.csv"))
  )
}

l_data <- load_data()

l_base_params <- list(
  cycle_length   = 1/52,       # weekly cycles
  n_age_init     = 12,         # start at age 12
  n_age_max      = 13,         # calibration over 1 yr
  v_names_str     = c("SOC", "MART"),
  
  n_tunnel_size_W4       = 11, #assume a step down can happen after 11 weeks
  n_tunnel_size_S        = 2,  #2 week tunnel after an exacerbation
  n_tunnel_size_S4       = 2,  #2 week tunnel after an exacerbation
  
  p_hosp = 0.2,
  
  #SOC
  #from well
  p_WW_SOC_3    = 0.7511,  #weekly probability of remaining in Well State
  p_WS_SOC_3    = 0.0009, #weekly probability of moving from Well to Severe Exacerbation
  p_PP_SOC_3    = 0.73, #default
  p_PS_SOC_3    = 0.01, #default
  
  #MART
  #from well
  p_WW_MART_3  = 0.7394, #weekly probability of remaining in Well State
  p_WS_MART_3  = 0.0018, #weekly probability of moving from Well to Exacerbation
  p_PP_MART_3    = 0.73, #default
  p_PS_MART_3    = 0.01, #default

  #for SOC and MART
  prop_rec_W = 0.154,  
  prop_rec_P = 0.846,
  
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
  )
)


step3_model <- function(params = l_base_params, data = l_data, SOC = TRUE) {
  if (is.atomic(params) && !is.null(names(params))) {
    params <- modifyList(l_base_params, as.list(params)) }
  with(params, {
    with(data, {
  
  cycle_length   <- cycle_length
  t_horizon      <- n_age_max - n_age_init
  n_cycles       <- t_horizon / cycle_length
  v_names_cycles <- paste0("cycle_", 0:n_cycles)
  n_str          <- length(v_names_str)
  v_cycles_tunnel_S      <- 1:n_tunnel_size_S
  v_S_tunnel             <- paste("S_Wk", seq(1, n_tunnel_size_S), sep = "")
  v_names_states         <- c("W", "P", v_S_tunnel, "D")
  n_states               <- length(v_names_states)
  
  process_exacerbations <- function(df_step_strategy, p_hosp. = p_hosp) {
    df_step_strategy %>%
      mutate(
        rate_total   = rate_ed_hosp + rate_steroid,
        rate_hosp    = rate_ed_hosp * p_hosp.,
        rate_ed      = rate_ed_hosp * (1 - p_hosp.),
        prop_steroid = rate_steroid / rate_total,
        prop_ed      = rate_ed      / rate_total,
        prop_hosp    = rate_hosp    / rate_total
      )
  }
  
  pool_proportions <- function(df_step_strategy) {
    df_step_strategy %>%
      summarise(
        pooled_prop_steroid = sum(prop_steroid * n_total) / sum(n_total),
        pooled_prop_ed      = sum(prop_ed      * n_total) / sum(n_total),
        pooled_prop_hosp    = sum(prop_hosp    * n_total) / sum(n_total),
        total_patients      = sum(n_total),
        sum_pooled_props    = pooled_prop_steroid + pooled_prop_ed + pooled_prop_hosp
      )
  }
  
  
  #process exacerbation data
  df_S_proportion <- bind_rows(
    Step_3_SOC  = pool_proportions(process_exacerbations(step_3_SOC)),
    Step_3_MART = pool_proportions(process_exacerbations(step_3_MART)),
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
  
  #probabilities of each exacerbation event MART
  p_SCS_MART_3    <- df_S_proportion["Step_3_MART", "SCS"]
  p_ED_MART_3     <- df_S_proportion["Step_3_MART", "ED"]
  p_hosp_MART_3   <- df_S_proportion["Step_3_MART", "Hosp"]
  

  calc_weekly_asthma_mort <- function(p_SCS,
                                      p_ED, 
                                      p_hosp,
                                      data          = df_r_death_asthma,
                                      v_p_AnyD_age. = v_p_AnyD_age,
                                      cycle_length. = cycle_length) {
    data <- data %>%
      filter(Age >= n_age_init & Age < n_age_max)
    
    #probability of death due to an outpatient exacerbation requiring steroids
    v_r_annual_SCS <- as.matrix(data["SCS"]) %>% 
      rep(each = 1 / cycle_length.)
    v_p_weekly_SCS <- rate_to_prob(v_r_annual_SCS, time = cycle_length)
    
    #probability of death due to an exacerbation requiring ED visit
    v_r_annual_ED <- as.matrix(data["ED"]) %>% 
      rep(each = 1 / cycle_length.)
    v_p_weekly_ED <- rate_to_prob(v_r_annual_ED, time = cycle_length)
    
    #probability of death due to an exacerbation requiring hospitalization
    v_r_annual_hosp <- as.matrix(data["Hosp"]) %>% 
      rep(each = 1 / cycle_length.)
    v_p_weekly_hosp <- rate_to_prob(v_r_annual_hosp, time = cycle_length)
    
    #calculate probability of death due to an exacerbation based on the probability of each exacerbation type
    v_p_SD <- (v_p_weekly_SCS  * p_SCS + 
                 v_p_weekly_ED   * p_ED  + 
                 v_p_weekly_hosp * p_hosp) + v_p_AnyD_age.
  }
  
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
                                           p_hosp = p_hosp_SOC_3)
  
  v_p_SD_MART_3 <- calc_weekly_asthma_mort(p_SCS  = p_SCS_MART_3, 
                                           p_ED   = p_ED_MART_3, 
                                           p_hosp = p_hosp_MART_3)
  
  #initialize cohort traces
  v_s_init <- c("W" = 0, "P" = 1, rep(0, n_tunnel_size_S), "D" =0)
  
  
  if(SOC == TRUE){ 
    m_M_SOC <- matrix(0, 
                      nrow = (n_cycles + 1), ncol = n_states, 
                      dimnames = list(0:n_cycles, v_names_states))
    m_M_SOC[1, ]  <- v_s_init
    exac_yr1_SOC  <- 0
    
    #array for SOC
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
        a_P_SOC[v_S_tunnel[i], "W", ]  <- (1 - v_p_AnyD_age) * prop_rec_W
        a_P_SOC[v_S_tunnel[i], "P", ]  <- (1 - v_p_AnyD_age) * prop_rec_P
      }
      else {
        a_P_SOC[v_S_tunnel[i], "D", ]  <- v_p_AnyD_age
        a_P_SOC[v_S_tunnel[i], v_S_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
      }
    }
    
    # from dead
    a_P_SOC["D", "D", ]   <- 1
    
    for (t in 1:n_cycles){  
      
      new_S_SOC  <- sum(m_M_SOC[t, ] * a_P_SOC[, v_S_tunnel[1], t])
      exac_yr1_SOC <- exac_yr1_SOC + new_S_SOC
      
      #For ICS/LABA (SOC)
      m_M_SOC[t + 1, ] <- m_M_SOC[t, ] %*% a_P_SOC[ , , t] 
    }
    
    #combine tunnel states 
    m_M_SOC_sum <- cbind(W  = m_M_SOC[, "W"], 
                         P  = m_M_SOC[, "P"], 
                         S  = rowSums(m_M_SOC[, v_S_tunnel]),
                         D  = m_M_SOC[, "D"])
    
    yr1_rows        <- 2:(n_cycles + 1)
    time_W_yr1_SOC  <- sum(m_M_SOC_sum[yr1_rows, "W"])  * cycle_length
    
    list(
      SOC_Yr1_Exac_Rate  = exac_yr1_SOC,
      SOC_Yr1_Time_W     = time_W_yr1_SOC
    )
    }
  else {m_M_MART <- matrix(0, 
                           nrow = (n_cycles + 1), ncol = n_states, 
                           dimnames = list(0:n_cycles, v_names_states))
  m_M_MART[1, ]  <- v_s_init
  exac_yr1_MART <- 0
  
  a_P_MART  <- array(0, dim = c(n_states, n_states, n_cycles),
                    dimnames = list(v_names_states, v_names_states, 0:(n_cycles - 1))) 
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
      a_P_MART[v_S_tunnel[i], "W", ]  <- (1 - v_p_AnyD_age) * prop_rec_W
      a_P_MART[v_S_tunnel[i], "P", ]  <- (1 - v_p_AnyD_age) * prop_rec_P
    }
    else {
      a_P_MART[v_S_tunnel[i], "D", ]  <- v_p_AnyD_age
      a_P_MART[v_S_tunnel[i], v_S_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
    }
  }
  
  # from dead
  a_P_MART["D", "D", ]   <- 1
  
  for (t in 1:n_cycles){  
    
    new_S_MART  <- sum(m_M_MART[t, ] * a_P_MART[, v_S_tunnel[1], t])
    exac_yr1_MART <- exac_yr1_MART + new_S_MART
    
    #For MART
    m_M_MART[t + 1, ] <- m_M_MART[t, ] %*% a_P_MART[ , , t] 
  }
  
  #combine tunnel states 
  m_M_MART_sum <- cbind(W  = m_M_MART[, "W"], 
                        P  = m_M_MART[, "P"], 
                        S  = rowSums(m_M_MART[, v_S_tunnel]), 
                        D  = m_M_MART[, "D"])
  
  yr1_rows        <- 2:(n_cycles + 1)
  time_W_yr1_MART  <- sum(m_M_MART_sum[yr1_rows, "W"])  * cycle_length
  
  list(
    MART_Yr1_Exac_Rate = exac_yr1_MART,
    MART_Yr1_Time_W    = time_W_yr1_MART
  )
  }
    })
  })
}

