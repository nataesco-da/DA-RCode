library(pacman)
p_load("dampack", "dplyr", "readxl")                                               
p_load_gh("DARTH-git/darthtools")

load_data <- function(dir = "/Users/serge/Desktop/ICS-LABA/Code/Asthma CUA/Data") {
  list(
    df_p_death_annual   = read.csv(file.path(dir, "p_death_annual_24.csv")),
    df_r_death_asthma   = read.csv(file.path(dir, "asthma_mortality_rate.csv"))
  )
}

l_data <- load_data()

l_base_params_4 <- list(
  cycle_length   = 1/52,       # weekly cycles
  n_age_init     = 12,         # start at age 12
  n_age_max      = 13,         # calibration over 1 yr
  v_names_str     = c("SOC", "MART"),
  
  n_tunnel_size_W4       = 11, #assume a step down can happen after 11 weeks
  n_tunnel_size_S        = 2,  #2 week tunnel after an exacerbation
  n_tunnel_size_S4       = 2,  #2 week tunnel after an exacerbation
  
  p_hosp = 0.2,
  
  #SOC
  p_W4W4_SOC_4  = 0.7412,  #weekly probability of remaining in Well State
  p_W4S4_SOC_4  = 0.0018, #weekly probability of moving from Well to Severe Exacerbation
  p_P4P4_SOC_4    = 0.73, #default
  p_P4S4_SOC_4    = 0.01, #default
  
  #MART
  p_W4W4_MART_4  = 0.7322,   #weekly probability of remaining in Well State
  p_W4S4_MART_4  = 0.0008, #weekly probability
  p_P4P4_MART_4    = 0.73, #default
  p_P4S4_MART_4    = 0.007887689, #updated by applying the RR to the rate of P4S4
  
  prop_rec_W = 0.154,  
  prop_rec_P = 0.846,
  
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
    rate_ed_hosp = c(0.09, 0.1, 0.15)
  )
)


step_4_model <- function(params = l_base_params_4, data = l_data, SOC = TRUE) {
  if (is.atomic(params) && !is.null(names(params))) {
    params <- modifyList(l_base_params_4, as.list(params)) }
  with(params, {
    with(data, {
  
  cycle_length   <- cycle_length
  t_horizon      <- n_age_max - n_age_init
  n_cycles       <- t_horizon / cycle_length
  n_str          <- length(v_names_str)
  v_W4_tunnel            <- paste("W4_Wk_", seq(1, n_tunnel_size_W4), sep = "")
  v_S4_tunnel            <- paste("S4_Wk", seq(1, n_tunnel_size_S4), sep = "")
  v_names_states         <- c(v_W4_tunnel, "P4", v_S4_tunnel, "D")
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
  p_SCS_SOC_4     <- df_S_proportion["Step_4_SOC", "SCS"]
  p_ED_SOC_4      <- df_S_proportion["Step_4_SOC", "ED"]
  p_hosp_SOC_4    <- df_S_proportion["Step_4_SOC", "Hosp"]
  
  #probabilities of each exacerbation event MART
  p_SCS_MART_4    <- df_S_proportion["Step_4_MART", "SCS"]
  p_ED_MART_4     <- df_S_proportion["Step_4_MART", "ED"]
  p_hosp_MART_4   <- df_S_proportion["Step_4_MART", "Hosp"]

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
  v_p_SD_SOC_4  <- calc_weekly_asthma_mort(p_SCS  = p_SCS_SOC_4, 
                                           p_ED   = p_ED_SOC_4, 
                                           p_hosp = p_hosp_SOC_4)
  
  v_p_SD_MART_4 <- calc_weekly_asthma_mort(p_SCS  = p_SCS_MART_4, 
                                           p_ED   = p_ED_MART_4, 
                                           p_hosp = p_hosp_MART_4)
  
  #initialize cohort traces
  v_s_init <- c(rep(0, n_tunnel_size_W4), "P4" = 1, rep(0, n_tunnel_size_S4), "D" =0)
  
  if(SOC == TRUE) { 
  m_M_SOC <- matrix(0, 
                      nrow = (n_cycles + 1), ncol = n_states, 
                      dimnames = list(0:n_cycles, v_names_states))
  m_M_SOC[1, ] <- v_s_init
  exac_yr1_SOC  <- 0
  
  #array for SOC
  a_P_SOC  <- array(0, dim = c(n_states, n_states, n_cycles),
                    dimnames = list(v_names_states, v_names_states, 0:(n_cycles - 1))) 
  
  ### Fill in array for SOC
  #from well 4
  for(i in 1:n_tunnel_size_W4) {
    a_P_SOC[v_W4_tunnel[i], "P4", ] <- (1 - v_p_AnyD_age) * (1 - (p_W4S4_SOC_4 + p_W4W4_SOC_4))
    a_P_SOC[v_W4_tunnel[i], v_S4_tunnel[1], ] <- (1 - v_p_AnyD_age) * p_W4S4_SOC_4
    a_P_SOC[v_W4_tunnel[i], "D", ]  <- v_p_AnyD_age 
    if(i == n_tunnel_size_W4) {
      a_P_SOC[v_W4_tunnel[i], v_W4_tunnel[i], ] <- (1 - v_p_AnyD_age) * p_W4W4_SOC_4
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
      a_P_SOC[v_S4_tunnel[i], "P4", ]  <- (1 - v_p_AnyD_age) * prop_rec_P
    }
    else {
      a_P_SOC[v_S4_tunnel[i], "D", ]  <- v_p_AnyD_age
      a_P_SOC[v_S4_tunnel[i], v_S4_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
    }
  }
  
  # from dead
  a_P_SOC["D", "D", ]   <- 1
  
  for (t in 1:n_cycles){  
    
    new_S4_SOC <- sum(m_M_SOC[t, ] * a_P_SOC[, v_S4_tunnel[1], t])
    exac_yr1_SOC <- exac_yr1_SOC + new_S4_SOC
    
    #For ICS/LABA (SOC)
    m_M_SOC[t + 1, ] <- m_M_SOC[t, ] %*% a_P_SOC[ , , t] 
    
  }
  
  #combine tunnel states 
  m_M_SOC_sum <- cbind(W4 = rowSums(m_M_SOC[, v_W4_tunnel]),
                       P4 = m_M_SOC[, "P4"], 
                       S4 = rowSums(m_M_SOC[, v_S4_tunnel]),  
                       D  = m_M_SOC[, "D"])
  
  yr1_rows        <- 2:(n_cycles + 1)
  time_W4_yr1_SOC <- sum(m_M_SOC_sum[yr1_rows, "W4"]) * cycle_length
  
  list(
    SOC_Yr1_Exac_Rate  = exac_yr1_SOC,
    SOC_Yr1_Time_W4    = time_W4_yr1_SOC
  )
  
  }
  else {
    m_M_MART <- matrix(0, 
                      nrow = (n_cycles + 1), ncol = n_states, 
                      dimnames = list(0:n_cycles, v_names_states))
    m_M_MART[1, ] <- v_s_init
    exac_yr1_MART  <- 0  
    
    a_P_MART  <- array(0, dim = c(n_states, n_states, n_cycles),
                      dimnames = list(v_names_states, v_names_states, 0:(n_cycles - 1)))   
    
    
    ### Fill in array for MART
    #from well 4
    for(i in 1:n_tunnel_size_W4) {
      a_P_MART[v_W4_tunnel[i], "P4", ] <- (1 - v_p_AnyD_age) * (1 - (p_W4S4_MART_4 + p_W4W4_MART_4))
      a_P_MART[v_W4_tunnel[i], v_S4_tunnel[1], ] <- (1 - v_p_AnyD_age) * p_W4S4_MART_4
      a_P_MART[v_W4_tunnel[i], "D", ]  <- v_p_AnyD_age 
      if(i == n_tunnel_size_W4) {
        a_P_MART[v_W4_tunnel[i], v_W4_tunnel[i], ] <- (1 - v_p_AnyD_age) * p_W4W4_MART_4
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
        a_P_MART[v_S4_tunnel[i], "P4", ]  <- (1 - v_p_AnyD_age) * prop_rec_P
      }
      else {
        a_P_MART[v_S4_tunnel[i], "D", ]  <- v_p_AnyD_age
        a_P_MART[v_S4_tunnel[i], v_S4_tunnel[i + 1], ] <- (1 - v_p_AnyD_age)
      }
    }
    
    # from dead
    a_P_MART["D", "D", ]   <- 1
    
    #Run the Model
    for (t in 1:n_cycles){  
    
      new_S4_MART <- sum(m_M_MART[t, ] * a_P_MART[, v_S4_tunnel[1], t])
      exac_yr1_MART <- exac_yr1_MART + new_S4_MART #count the exacerbations
      
      #For MART
      m_M_MART[t + 1, ] <- m_M_MART[t, ] %*% a_P_MART[ , , t] 
    }
    
    #combine tunnel states 
    m_M_MART_sum <- cbind(W4 = rowSums(m_M_MART[, v_W4_tunnel]),
                          P4 = m_M_MART[, "P4"], 
                          S4 = rowSums(m_M_MART[, v_S4_tunnel]),   
                          D  = m_M_MART[, "D"])
    
    yr1_rows        <- 2:(n_cycles + 1)
    time_W4_yr1_MART <- sum(m_M_MART_sum[yr1_rows, "W4"]) * cycle_length
    
    list(
      MART_Yr1_Exac_Rate = exac_yr1_MART,
      MART_Yr1_Time_W4   = time_W4_yr1_MART
    )
    
  }
  
    })
  })
}



