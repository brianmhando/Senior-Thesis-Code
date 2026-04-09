library(odin2)
library(odin)
library(dust2)
library(lhs)
library(dplyr)
library(ggplot2)
library(tidyr)
library(cowplot)

rm(list = ls())
gc()
############ Set Column Colors ###################
cols_sen_T <- c(T1="#FFD1A3",T2="#FFB366",T3="#FF9A33",T4="#FF8000",T5="#E67300",T6="#CC6600",T7="#B35900",T8="#994C00",T9="#804000",T10="#663300")
cols_sen_W <- c(W1="#CCE6FF",W2="#99CCFF",W3="#66B2FF",W4="#3399FF",W5="#007FFF",W6="#0066CC",W7="#0059B3",W8="#004C99",W9="#003F80",W10="#003366")
cols_sen_P <- c(P1 = "#66CC66", P2 = "#33B233", P3 = "#009900", P4 = "#007700", P5 = "#005500", P6 = "#003300")

cols_inf <- c(U = "#1b9e77", I = "#e6ab02")
cols_symp <- c( A = "#7570b3", S = "#e7298a")
cols_treat <- c(T = "#66a61e", W = "#8B0000")
cols_prev <- c( Low = "#8ee000", High = "#922935",  Total = "#233939")

############################ Model Creation ############################
gono_model_generator_v3 <- odin2::odin({
  
  beta_mf_h  <- Trs_f * Con_f_h #transmission rate men to women high risk
  beta_mf_l  <- Trs_f * Con_f_l #transmission rate men to women low risk
  beta_fm_h  <- Trs_m * Con_m_h #transmission rate women to men high risk
  beta_fm_l  <- Trs_m * Con_m_l #transmission rate women to men low risk 
  ## Core equations for transitions between compartments:
  #add a parameter for small flow of infection from population or justify your reasoning for not having an influx 
 
  ##################### Female Low ################################################
  deriv(U_f_l) <- entrants_l - nf_UI_l - exr * U_f_l +
    nf_AU_l + nf_SU_l + nf_TU_l + nf_WU_l
  
  deriv(I_f_l) <- nf_UI_l - (sigma_f + exr) * I_f_l
  
  deriv(A_f_l) <- (1 - psi_f) * sigma_f * I_f_l - 
    nf_AU_l - exr * A_f_l 
  
  deriv(S_f_l) <- psi_f * sigma_f * I_f_l - nf_SH_l - #SH - Symtomatic to healthseeking
    exr * S_f_l - nf_SU_l
  #set rates to 0 and solve
  deriv(T_f_l) <- nf_ST_l - exr * T_f_l - nf_TU_l
  
  deriv(W_f_l) <- nf_SW_l - exr * W_f_l - nf_WU_l 
  
  
  ################################## Female High #####################################
  deriv(U_f_h) <- entrants_h - nf_UI_h - exr * U_f_h +
    nf_AU_h + nf_SU_h + nf_TU_h + nf_WU_h
  
  deriv(I_f_h) <- nf_UI_h - (sigma_f + exr) * I_f_h
  
  deriv(A_f_h) <- (1 - psi_f) * sigma_f * I_f_h - 
    nf_AU_h - exr * A_f_h 
  
  deriv(S_f_h) <- psi_f * sigma_f * I_f_h - nf_SH_h - #SH - Symtomatic to healthseeking
    exr * S_f_h - nf_SU_h
  #set rates to 0 and solve
  deriv(T_f_h) <- nf_ST_h - exr * T_f_h - nf_TU_h
  
  deriv(W_f_h) <- nf_SW_h - exr * W_f_h - nf_WU_h 
  
  
  ################################## Male Low #####################################
  deriv(U_m_l) <- entrants_l - nm_UI_l - exr * U_m_l +
    nm_AU_l + nm_SU_l + nm_TU_l + nm_WU_l
  
  deriv(I_m_l) <- nm_UI_l - (sigma_m + exr) * I_m_l
  
  deriv(A_m_l) <- (1 - psi_m) * sigma_m * I_m_l - 
    nm_AU_l - exr * A_m_l 
  
  deriv(S_m_l) <- psi_m * sigma_m * I_m_l - nm_SH_l - #SH - Symtomatic to healthseeking
    exr * S_m_l - nm_SU_l
  
  deriv(T_m_l) <- nm_ST_l - exr * T_m_l - nm_TU_l
  
  deriv(W_m_l) <- nm_SW_l - exr * W_m_l - nm_WU_l
  
  
  ################################## Male High #####################################
  deriv(U_m_h) <- entrants_h - nm_UI_h - exr * U_m_h +
    nm_AU_h + nm_SU_h + nm_TU_h + nm_WU_h
  
  deriv(I_m_h) <- nm_UI_h - (sigma_m + exr) * I_m_h
  
  deriv(A_m_h) <- (1 - psi_m) * sigma_m * I_m_h - 
    nm_AU_h - exr * A_m_h 
  
  deriv(S_m_h) <- psi_m * sigma_m * I_m_h - nm_SH_h - #SH - Symtomatic to healthseeking
    exr * S_m_h - nm_SU_h
  
  deriv(T_m_h) <- nm_ST_h - exr * T_m_h - nm_TU_h
  
  deriv(W_m_h) <- nm_SW_h - exr * W_m_h - nm_WU_h
  
  
  ## Update population size
  N_f_l <- U_f_l + I_f_l + A_f_l + S_f_l + T_f_l + W_f_l
  N_f_h <- U_f_h + I_f_h + A_f_h + S_f_h + T_f_h + W_f_h
  N_f   <- N_f_l + N_f_h
  
  N_m_l <- U_m_l + I_m_l + A_m_l + S_m_l + T_m_l + W_m_l
  N_m_h <- U_m_h + I_m_h + A_m_h + S_m_h + T_m_h + W_m_h
  N_m   <- N_m_l + N_m_h
  
  N <- N_f + N_m
  N_l <- N_f_l + N_m_l
  N_h <- N_f_h + N_m_h
  entrants_h <- enr1
  entrants_l <- enr2 
  
  # calculate force of infection
  # female
  C_f_l <- I_f_l + T_f_l + A_f_l + S_f_l + W_f_l
  C_f_h <- I_f_h + T_f_h + A_f_h + S_f_h + W_f_h
  C_f   <- C_f_l + C_f_h
  
  prop_Cf_l <- C_f_l / N_f_l
  prop_Cf_h <- C_f_h / N_f_h
  prop_Cf   <- C_f / N_f
  
  
  # male
  C_m_l <- I_m_l + T_m_l + A_m_l + S_m_l + W_m_l
  C_m_h <- I_m_h + T_m_h + A_m_h + S_m_h + W_m_h
  C_m   <- C_m_l + C_m_h
  
  prop_Cm_l <- C_m_l / N_m_l
  prop_Cm_h <- C_m_h / N_m_h
  prop_Cm   <- C_m / N_m
  
  
  # total
  C <- C_f + C_m
  C_l <- C_f_l + C_m_l
  C_h <- C_f_h + C_m_h
  prop_tot <- C / N
  prop_tot_l <- C_l/N_l
  prop_tot_h <- C_h/N_h
 
  ########### High ################## 
  # FOI for females
  lambda_mf_h <- beta_mf_h * (prop_Cm_h * tau_h + prop_Cm_l * (1-tau_h))
  
  
  # FOI for males
  lambda_fm_h <- beta_fm_h * (prop_Cf_h * tau_h + prop_Cf_l * (1-tau_h))
  
  #female
  nf_UI_h    <- lambda_mf_h * U_f_h
  nf_AU_h    <-  nu_f * A_f_h  
  nf_SH_h    <- mu_f * S_f_h
  nf_SW_h    <- (1 - epsilon_f_h) * nf_SH_h
  nf_ST_h    <- epsilon_f_h * nf_SH_h
  nf_TU_h    <- rho_f * T_f_h
  nf_WU_h    <- K_f * W_f_h
  nf_SU_h    <- S_f_h * eta_f
  
  #male
  nm_UI_h    <- lambda_fm_h * U_m_h
  nm_AU_h    <-  nu_m * A_m_h  
  nm_SH_h    <- mu_m * S_m_h
  nm_SW_h    <- (1 - epsilon_m_h) * nm_SH_h
  nm_ST_h    <- epsilon_m_h * nm_SH_h
  nm_TU_h    <- rho_m * T_m_h
  nm_WU_h    <- K_m * W_m_h
  nm_SU_h    <- S_m_h * eta_m  
  
  
  ##################### Low ####################
  
  # FOI for females
  lambda_mf_l <- beta_mf_l * (prop_Cm_l * tau_l + prop_Cm_h * (1-tau_l))

  
  # FOI for males
  lambda_fm_l <- beta_fm_l * (prop_Cf_l * tau_l + prop_Cf_h * (1-tau_l))

  #female
  nf_UI_l    <- lambda_mf_l * U_f_l
  nf_AU_l    <-  nu_f * A_f_l  
  nf_SH_l    <- mu_f * S_f_l
  nf_SW_l    <- (1 - epsilon_f_l) * nf_SH_l
  nf_ST_l    <- epsilon_f_l * nf_SH_l
  nf_TU_l    <- rho_f * T_f_l
  nf_WU_l    <- K_f * W_f_l
  nf_SU_l    <- S_f_l * eta_f
  
  #male
  nm_UI_l    <- lambda_fm_l * U_m_l
  nm_AU_l    <-  nu_m * A_m_l  
  nm_SH_l    <- mu_m * S_m_l
  nm_SW_l    <- (1 - epsilon_m_l) * nm_SH_l
  nm_ST_l    <- epsilon_m_l * nm_SH_l
  nm_TU_l    <- rho_m * T_m_l
  nm_WU_l    <- K_m * W_m_l
  nm_SU_l    <- S_m_l * eta_m 
  
  #add background rate of treatment for asymptomatic cases. sensitivity analysis to assess misuse
  #potentially quantify overtreatment 
  #is there evidence in the liturature of likelihood of completing course of medication?
  #is it worse to have suboptimal use in small populations? or overtreatment of a population?
  #data is limited on Asymptomatic to PID estimates (why gates grant is relevant)
  
  
  # Female - Low risk
  initial(U_f_l) <- U0_f_l
  initial(I_f_l) <- I0_f_l
  initial(A_f_l) <- A0_f_l
  initial(S_f_l) <- S0_f_l
  initial(T_f_l) <- T0_f_l
  initial(W_f_l) <- W0_f_l
  
  U0_f_l <- parameter()
  I0_f_l <- parameter()
  A0_f_l <- parameter()
  S0_f_l <- parameter()
  T0_f_l <- parameter()
  W0_f_l <- parameter()
  
  
  # Female - High risk
  initial(U_f_h) <- U0_f_h
  initial(I_f_h) <- I0_f_h
  initial(A_f_h) <- A0_f_h
  initial(S_f_h) <- S0_f_h
  initial(T_f_h) <- T0_f_h
  initial(W_f_h) <- W0_f_h
  
  U0_f_h <- parameter()
  I0_f_h <- parameter()
  A0_f_h <- parameter()
  S0_f_h <- parameter()
  T0_f_h <- parameter()
  W0_f_h <- parameter()
  
  
  # Male - Low risk
  initial(U_m_l) <- U0_m_l
  initial(I_m_l) <- I0_m_l
  initial(A_m_l) <- A0_m_l
  initial(S_m_l) <- S0_m_l
  initial(T_m_l) <- T0_m_l
  initial(W_m_l) <- W0_m_l
  
  U0_m_l <- parameter()
  I0_m_l <- parameter()
  A0_m_l <- parameter()
  S0_m_l <- parameter()
  T0_m_l <- parameter()
  W0_m_l <- parameter()
  
  
  # Male - High risk
  initial(U_m_h) <- U0_m_h
  initial(I_m_h) <- I0_m_h
  initial(A_m_h) <- A0_m_h
  initial(S_m_h) <- S0_m_h
  initial(T_m_h) <- T0_m_h
  initial(W_m_h) <- W0_m_h
  
  U0_m_h <- parameter()
  I0_m_h <- parameter()
  A0_m_h <- parameter()
  S0_m_h <- parameter()
  T0_m_h <- parameter()
  W0_m_h <- parameter()
  
  
  ## Parameters
  ## General
  enr1      <- parameter() # Rate of entry into population high
  enr2      <- parameter()# Rate of entry into population low
  exr       <- parameter() # Rate of exit from population
  tau_l     <- parameter() # Assortivity low risk
  tau_h     <- parameter() # Assortivity high risk
  
  # female
  epsilon_f_h   <- sensitivity_f_h  # Proportion of correct treatment Symptomatic (sensitivity)
  epsilon_f_l   <- sensitivity_f_l  # Proportion of correct treatment Symptomatic (sensitivity)
  sensitivity_f_h <- parameter()
  sensitivity_f_l <- parameter()
  sigma_f     <- parameter() # Rate of developing symptoms
  psi_f       <- parameter() # Proportion of infections that develop symptoms
  nu_f        <- parameter() # Rate of natural recovery from asymptomatic infection
  eta_f       <- parameter() # Rate of natural recovery from symptomatic infection
  mu_f        <- parameter() # Rate of treatment seeking symptomatic
  rho_f       <- parameter() # Rate of recovery after treatment
  K_f         <- parameter() # Rate of recovery after failed treatment
  Trs_f       <- parameter() #transmission rate likelihood to women
  Con_f_l     <- parameter() #contact rate frequency for women low
  Con_f_h     <- parameter() #contact rate frequency for women high

  
  # male
  epsilon_m_h   <- sensitivity_m_h # Proportion of correct treatment Symptomatic (sensitivity)
  epsilon_m_l   <- sensitivity_m_l # Proportion of correct treatment Symptomatic (sensitivity)
  sensitivity_m_h <- parameter()
  sensitivity_m_l <- parameter()
  sigma_m     <- parameter() # Rate of developing symptoms
  psi_m       <- parameter() # Proportion of infections that develop symptoms
  nu_m        <- parameter() # Rate of natural recovery from asymptomatic infection
  eta_m       <- parameter() # Rate of natural recovery from symptomatic infection
  mu_m        <- parameter() # Rate of treatment seeking symptomatic
  rho_m       <- parameter() # Rate of recovery after treatment
  K_m         <- parameter() # Rate of recovery after failed treatment
  Trs_m       <- parameter() #transmission rate likelihood to men
  Con_m_l     <- parameter() #contact rate frequency for men low
  Con_m_h     <- parameter() #contact rate frequency for men high

  
  #outputs
  output(prop_Cf)    <- TRUE
  output(prop_Cm)    <- TRUE
  output(prop_tot_l) <- TRUE
  output(prop_tot_h) <- TRUE
  output(prop_tot)   <- TRUE
  output(prop_Cf_l)    <- TRUE
  output(prop_Cf_h)    <- TRUE
  output(prop_Cm_l)    <- TRUE
  output(prop_Cm_h)    <- TRUE
  
})

########################## Latin Hypercube Sampling ##########################
#Return to contact rates in discussion 

# Setting number of LHS iterations for the parameters I am analyzing
n_samples <- 60000
uk_parameters <- data.frame(
  
  # FEMALE parameters
  Trs_f = c(0.5, 0.7),         # women transmission likelihood 
  Con_f = c(0,.5),                # women contact rate 
  sigma_f   = c(1/9, 1/8),     # Rate of leaving incubation period
  psi_f     = c(0.14, 0.5),    # Proportion symptomatic 
  nu_f = c(1/214, 1/54),  # Natural clearance rate (asymptomatic) 
  eta_f = c(1/113, -log(1 - 0.205) / 10), # Natural clearance rate (symptomatic)
  
  
  # MALE parameters
  Trs_m = c(0.2, 0.4),            # men transmission likelihood 
  Con_m = c(0,.5),                # men contact rate 
  sigma_m   = c(1/5, 1/2),        # Rate of leaving incubation period
  psi_m     = c(0.45, 0.99),      # Proportion symptomatic 
  nu_m = c(1/236, 1/59), # Natural clearance rate (asymptomatic) 
  eta_m     = c(1/98, -log(1 - 0.205) / 10), # Natural clearance rate (symptomatic)
  
  #other parameters
  tau_l = c(0, 1),                # Assortivity low
  tau_h = c(0, 1)                 # Assortivity high
)

# Running LHS
set.seed(77)
LHS <- randomLHS(n_samples, ncol(uk_parameters))

# Setting parameters on dataframe
LHS_params <-  data.frame(
  #FEMALE parameters
  Trs_f = LHS[,1] * diff(uk_parameters$Trs_f) + uk_parameters$Trs_f[1], # women transmission likelihood
  Con_f_l = (LHS[,2] * diff(uk_parameters$Con_f) + uk_parameters$Con_f[1]), # women contact freq low
  Con_f_h = 5*(LHS[,2] * diff(uk_parameters$Con_f) + uk_parameters$Con_f[1]), # women contact freq high
  sigma_f = LHS[,3] * diff(uk_parameters$sigma_f) + uk_parameters$sigma_f[1], # Rate of leaving incubation period
  psi_f   = LHS[,4] * diff(uk_parameters$psi_f) + uk_parameters$psi_f[1],     # Proportion symptomatic
  nu_f      = LHS[,5] * diff(uk_parameters$nu_f) + uk_parameters$nu_f[1],  # Natural clearance rate (asymptomatic) 
  eta_f     = LHS[,6] * diff(uk_parameters$eta_f) + uk_parameters$eta_f[1],  # Natural clearance rate (symptomatic)
  mu_f      = - log(1 - 0.57) / 11,    # Treatment-seeking rate (symptomatic)
  sensitivity_f_h = .5,
  sensitivity_f_l = .5,
  rho_f     = 1/7,     # Recovery after treatment
  K_f       = LHS[,6] * diff(uk_parameters$eta_f) + uk_parameters$eta_f[1],  # Natural clearance rate (symptomatic),   # Recovery from failed treatment
  
  
  #MALE parameters
  Trs_m = LHS[,7] * diff(uk_parameters$Trs_m) + uk_parameters$Trs_m[1], # men transmission likelihood
  Con_m_l = (LHS[,8] * diff(uk_parameters$Con_m) + uk_parameters$Con_m[1]), # men contact freq low  
  Con_m_h = 5*(LHS[,8] * diff(uk_parameters$Con_m) + uk_parameters$Con_m[1]), # men contact freq high 
  sigma_m = LHS[,9] * diff(uk_parameters$sigma_m) + uk_parameters$sigma_m[1], # Rate of leaving incubation period
  psi_m   = LHS[,10] * diff(uk_parameters$psi_m) + uk_parameters$psi_m[1],     # Proportion symptomatic
  nu_m      = LHS[,11] * diff(uk_parameters$nu_m) + uk_parameters$nu_m[1],  # Natural clearance rate (asymptomatic) 
  eta_m     = LHS[,12] * diff(uk_parameters$eta_m) + uk_parameters$eta_m[1],  # Natural clearance rate (symptomatic)
  mu_m      = - log(1 - 0.55) / 11,     # Treatment-seeking rate (symptomatic)
  sensitivity_m_h = .391,
  sensitivity_m_l = .391,
  rho_m     = 1/7,     # Recovery after treatment
  K_m       = LHS[,12] * diff(uk_parameters$eta_m) + uk_parameters$eta_m[1],  # Natural clearance rate (symptomatic),    # Recovery from failed treatment
  
  tau_l = LHS[,13],                # Assortivity low
  tau_h = LHS[,14],               # Assortivity high
  
  
  # Entry/exit
  enr1 = 30 * .23,
  enr2 = 30 * .77,
  exr = 0.0000989,
  
  # Initial female compartments low
  U0_f_l = 150000*.77,
  I0_f_l = 150000*.77,
  A0_f_l = 0,
  S0_f_l = 0,
  T0_f_l = 0,
  W0_f_l = 0,
 
  # Initial female compartments high
  U0_f_h = 150000*.23,
  I0_f_h = 150000*.23,
  A0_f_h = 0,
  S0_f_h = 0,
  T0_f_h = 0,
  W0_f_h = 0,
  
  # Initial male compartments low
  U0_m_l = 150000*.77,
  I0_m_l = 150000*.77,
  A0_m_l = 0,
  S0_m_l = 0,
  T0_m_l = 0,
  W0_m_l = 0,
  
  # Initial male compartments high
  U0_m_h = 150000*.23,
  I0_m_h = 150000*.23,
  A0_m_h = 0,
  S0_m_h = 0,
  T0_m_h = 0,
  W0_m_h = 0
  
) 


#Plot and run LHS simulation
simulation <- nrow(LHS_params)
outputs <- vector("list", simulation)

for (i in seq_len(simulation)) {
  params <- as.list(LHS_params[i, ])
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time <- seq(0, 10000, by = 100 )
  y <- dust_system_simulate(sys, time)
  outputs[[i]] <- y
}

# Extracting the prevalence and averaging the particle runs 
prev_LHS_l <- sapply(outputs, function(x) x[27, , length(time)])
prev_LHS_h <- sapply(outputs, function(x) x[28, , length(time)])
prev_LHS_t <- sapply(outputs, function(x) x[29, , length(time)])

Avg_prev_est_l <- as.vector(colMeans(prev_LHS_l))
Avg_prev_est_h <- as.vector(colMeans(prev_LHS_h))
Avg_prev_est_t <- as.vector(colMeans(prev_LHS_t))

plot(as.vector(Avg_prev_est_l),
     ylim = c(0, 1),   
     pch = 16,           
     cex = 0.5          
)

plot(as.vector(Avg_prev_est_h),
     ylim = c(0, 1),   
     pch = 16,           
     cex = 0.5          
)

plot(as.vector(Avg_prev_est_t),
     ylim = c(0, 1),   
     pch = 16,           
     cex = 0.5,
     main = "Latin Hypercube Samples - Heterogeneous Community Model",  
     xlab = "Simulation Number",            
     ylab = "Prevalence at Equilibrium",              
)




# Finding all runs that have a prevalence of approximately 6%
Avg_prev_est_t[Avg_prev_est_t > 0.065 & Avg_prev_est_t < .068]

# Adding values to table 
LHS_params_final <- LHS_params %>% 
  mutate(Prevelance = Avg_prev_est_t) %>% 
  filter(Prevelance > 0.06695521 & Prevelance < 0.06695523)

#LHS_params_final <- LHS_params_final %>%  mutate(enr1 = 30 * .23, enr2 =  30 * .77)


################################################################################

# LHS_params_final <- LHS_params_final %>% 
#   mutate(U0_m_h = 299900*.23, I0_m_h = 100*.23, U0_f_h = 299900*.23, I0_f_h = 100*.23,U0_m_l = 299900*.23, I0_m_l = 100*.23, U0_f_l = 299900*.23, I0_f_l = 100*.23,) 
################### Running LHS Parameters ################### 
params <- as.list(LHS_params_final)
par(mfrow = c(1,1), mar = c(5,4,4,2) + 0.1, oma = c(0,0,0,0))

sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
dust_system_set_state_initial(sys)
time <- seq(0, 1000, by = 1 )
y <- dust_system_simulate(sys, time)
y_mean <- apply(y, c(1, 3), mean)


par(
  mfrow = c(2,2),  
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)
# female compartment low
matplot(time, y_mean[1,], col = cols_inf[["U"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 300000),
        xlab = "Time", ylab = "Compartment Count (Women)")
matlines(time, y_mean[2,], col = cols_inf[["I"]], lty = 1)
legend("topright", lwd = 1, col = cols_inf, legend = names(cols_inf), bty = "n")
mtext("A", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# female compartment high
matplot(time, y_mean[7,], col = cols_inf[["U"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 300000),
        xlab = "Time", ylab = "Compartment Count (Women)")
matlines(time, y_mean[8,], col = cols_inf[["I"]], lty = 1)
legend("topright", lwd = 1, col = cols_inf, legend = names(cols_inf), bty = "n")
mtext("B", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# male compartment low
matplot(time, y_mean[13,], col = cols_inf[["U"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 300000),
        xlab = "Time", ylab = "Compartment Count (Men)")
matlines(time, y_mean[14,], col = cols_inf[["I"]], lty = 1)
legend("topright", lwd = 1, col = cols_inf, legend = names(cols_inf), bty = "n")
mtext("C", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# male compartment high
matplot(time, y_mean[19,], col = cols_inf[["U"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 300000),
        xlab = "Time", ylab = "Compartment Count (Men)")
matlines(time, y_mean[20,], col = cols_inf[["I"]], lty = 1)
legend("topright", lwd = 1, col = cols_inf, legend = names(cols_inf), bty = "n")
mtext("D", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)




par(
  mfrow = c(2,2),  
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)
options(scipen = 999)
# female compartment low
matplot(time, y_mean[3,], col = cols_symp[["A"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 100000),
        xlab = "Time", ylab = "Compartment Count (Women)")
matlines(time, y_mean[4,], col = cols_symp[["S"]], lty = 1)
legend("topright", lwd = 1, col = cols_symp, legend = names(cols_symp), bty = "n")
mtext("A", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# female compartment high
matplot(time, y_mean[9,], col = cols_symp[["A"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 100000),
        xlab = "Time", ylab = "Compartment Count (Women)")
matlines(time, y_mean[10,], col = cols_symp[["S"]], lty = 1)
legend("topright", lwd = 1, col = cols_symp, legend = names(cols_symp), bty = "n")
mtext("B", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# male compartment low
matplot(time, y_mean[15,], col = cols_symp[["A"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 100000),
        xlab = "Time", ylab = "Compartment Count (Men)")
matlines(time, y_mean[16,], col = cols_symp[["S"]], lty = 1)
legend("topright", lwd = 1, col = cols_symp, legend = names(cols_symp), bty = "n")
mtext("C", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# male compartment high
matplot(time, y_mean[21,], col = cols_symp[["A"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 100000),
        xlab = "Time", ylab = "Compartment Count (Men)")
matlines(time, y_mean[22,], col = cols_symp[["S"]], lty = 1)
legend("topright", lwd = 1, col = cols_symp, legend = names(cols_symp), bty = "n")
mtext("D", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)



par(
  mfrow = c(2,2),  
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)
# female compartment low
matplot(time, y_mean[5,], col = cols_treat[["T"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 60000),
        xlab = "Time", ylab = "Compartment Count (Women)")
matlines(time, y_mean[6,], col = cols_treat[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols_treat, legend = names(cols_treat), bty = "n")
mtext("A", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# female compartment high
matplot(time, y_mean[11,], col = cols_treat[["T"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 60000),
        xlab = "Time", ylab = "Compartment Count (Women)")
matlines(time, y_mean[12,], col = cols_treat[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols_treat, legend = names(cols_treat), bty = "n")
mtext("B", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# male compartment low
matplot(time, y_mean[17,], col = cols_treat[["T"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 60000),
        xlab = "Time", ylab = "Compartment Count (Men)")
matlines(time, y_mean[18,], col = cols_treat[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols_treat, legend = names(cols_treat), bty = "n")
mtext("C", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)

# male compartment high
matplot(time, y_mean[23,], col = cols_treat[["T"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 60000),
        xlab = "Time", ylab = "Compartment Count (Men)")
matlines(time, y_mean[24,], col = cols_treat[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols_treat, legend = names(cols_treat), bty = "n")
mtext("D", side = 3, line = 0.5, adj = 0, cex = 1, font = 2)



par(mfrow = c(1,1), mar = c(5,4,4,2) + 0.1, oma = c(0,0,0,0))

# prevalence total population
matplot(time, y_mean[27,], col = cols_prev[["Low"]], lty = 1, type = "l",
        xlim = c(0, 10000), ylim = c(0, 1),
        xlab = "Time", ylab = "Prevalence of Infectives",
        main = "Prevalence of Infectives in Heterogeneous Latin Hypercube Sampled Model -  Total Population")
matlines(time, y_mean[28,], col = cols_prev[["High"]], lty = 1)
matlines(time, y_mean[29,], col = cols_prev[["Total"]], lty = 1)
legend("topright", lwd = 1, col = cols_prev, legend = names(cols_prev), bty = "n")

#prevalence female population
matplot(time, y_mean[30,], col = cols_prev[["Low"]], lty = 1, type = "l",
        xlim = c(0, 10000), ylim = c(0, 1),
        xlab = "Time", ylab = "Prevalence of Female Infectives",
        main = "Prevalence of Infectives in Heterogeneous Latin Hypercube Sampled Model - Females Only")
matlines(time, y_mean[31,], col = cols_prev[["High"]], lty = 1)
matlines(time, y_mean[25,], col = cols_prev[["Total"]], lty = 1)
legend("topright", lwd = 1, col = cols_prev, legend = names(cols_prev), bty = "n")

#prevalence male population
matplot(time, y_mean[32,], col = cols_prev[["Low"]], lty = 1, type = "l",
        xlim = c(0, 10000), ylim = c(0, 1),
        xlab = "Time", ylab = "Prevalence of Male Infectives",
        main = "Prevalence of Infectives in Heterogeneous Latin Hypercube Sampled Model - Males Only")
matlines(time, y_mean[33,], col = cols_prev[["High"]], lty = 1)
matlines(time, y_mean[26,], col = cols_prev[["Total"]], lty = 1)
legend("topright", lwd = 1, col = cols_prev, legend = names(cols_prev), bty = "n")



##################### Next Gen Matrix ##########################
#### Adapted from Models and Data Using R (2023) - Ottar N. Bjørnstad

#Gained new infections
F1  = quote(((Trs_f * Con_f_l) * (((I_m_l + A_m_l + S_m_l + W_m_l + T_m_l)/N_m_l) * tau_l + ((I_m_h + A_m_h + S_m_h + W_m_h + T_m_h)/N_m_h) * (1-tau_l))) * U_f_l)
F2  = 0
F3  = 0
F4  = 0
F5  = 0

F6  = quote(((Trs_f * Con_f_h) * (((I_m_h + A_m_h + S_m_h + W_m_h + T_m_h)/N_m_h) * tau_h + ((I_m_l + A_m_l + S_m_l + W_m_l + T_m_l)/N_m_l) * (1 - tau_h))) * U_f_h)
F7  = 0
F8  = 0
F9  = 0
F10 = 0

F11 = quote(((Trs_m * Con_m_l) * (((I_f_l + A_f_l + S_f_l + W_f_l + T_f_l)/N_f_l) * tau_l + ((I_f_h + A_f_h + S_f_h + W_f_h + T_f_h)/N_f_h) * (1 - tau_l))) * U_m_l)
F12 = 0
F13 = 0
F14 = 0
F15 = 0

F16 = quote(((Trs_m * Con_m_h) * (((I_f_h + A_f_h + S_f_h + W_f_h + T_f_h)/N_f_h) * tau_h + ((I_f_l + A_f_l + S_f_l + W_f_l + T_f_l)/N_f_l) * (1 - tau_h))) * U_m_h)
F17 = 0
F18 = 0
F19 = 0
F20 = 0


#Losses
Vm1  = quote((sigma_f + exr) * I_f_l)
Vm2  = quote((nu_f + exr) * A_f_l)
Vm3  = quote((mu_f + exr + eta_f) * S_f_l)
Vm4  = quote((K_f + exr) * W_f_l)
Vm5  = quote((rho_f + exr) * T_f_l)

Vm6  = quote((sigma_f + exr) * I_f_h)
Vm7  = quote((nu_f + exr) * A_f_h)
Vm8  = quote((mu_f + exr + eta_f) * S_f_h)
Vm9  = quote((K_f + exr) * W_f_h)
Vm10 = quote((rho_f + exr) * T_f_h)

Vm11 = quote((sigma_m + exr) * I_m_l)
Vm12 = quote((nu_m + exr) * A_m_l)
Vm13 = quote((mu_m + exr + eta_m) * S_m_l)
Vm14 = quote((K_m + exr) * W_m_l)
Vm15 = quote((rho_m + exr) * T_m_l)

Vm16 = quote((sigma_m + exr) * I_m_h)
Vm17 = quote((nu_m + exr) * A_m_h)
Vm18 = quote((mu_m + exr + eta_m) * S_m_h)
Vm19 = quote((K_m + exr) * W_m_h)
Vm20 = quote((rho_m + exr) * T_m_h)


#All gained transfers
Vp1  = 0
Vp2  = quote((1 - psi_f) * sigma_f * I_f_l)
Vp3  = quote(psi_f * sigma_f * I_f_l)
Vp4  = quote((1 - epsilon_f_l) * mu_f * S_f_l)
Vp5  = quote(epsilon_f_l * mu_f * S_f_l)

Vp6  = 0
Vp7  = quote((1 - psi_f) * sigma_f * I_f_h)
Vp8  = quote(psi_f * sigma_f * I_f_h)
Vp9  = quote((1 - epsilon_f_h) * mu_f * S_f_h)
Vp10 = quote(epsilon_f_h * mu_f * S_f_h)

Vp11 = 0
Vp12 = quote((1 - psi_m) * sigma_m * I_m_l)
Vp13 = quote(psi_m * sigma_m * I_m_l)
Vp14 = quote((1 - epsilon_m_l) * mu_m * S_m_l)
Vp15 = quote(epsilon_m_l * mu_m * S_m_l)

Vp16 = 0
Vp17 = quote((1 - psi_m) * sigma_m * I_m_h)
Vp18 = quote(psi_m * sigma_m * I_m_h)
Vp19 = quote((1 - epsilon_m_h) * mu_m * S_m_h)
Vp20 = quote(epsilon_m_h * mu_m * S_m_h)


#Subtract Vp from Vm
V1  = substitute(a - b, list(a = Vm1,  b = Vp1))
V2  = substitute(a - b, list(a = Vm2,  b = Vp2))
V3  = substitute(a - b, list(a = Vm3,  b = Vp3))
V4  = substitute(a - b, list(a = Vm4,  b = Vp4))
V5  = substitute(a - b, list(a = Vm5,  b = Vp5))

V6  = substitute(a - b, list(a = Vm6,  b = Vp6))
V7  = substitute(a - b, list(a = Vm7,  b = Vp7))
V8  = substitute(a - b, list(a = Vm8,  b = Vp8))
V9  = substitute(a - b, list(a = Vm9,  b = Vp9))
V10 = substitute(a - b, list(a = Vm10, b = Vp10))

V11 = substitute(a - b, list(a = Vm11, b = Vp11))
V12 = substitute(a - b, list(a = Vm12, b = Vp12))
V13 = substitute(a - b, list(a = Vm13, b = Vp13))
V14 = substitute(a - b, list(a = Vm14, b = Vp14))
V15 = substitute(a - b, list(a = Vm15, b = Vp15))

V16 = substitute(a - b, list(a = Vm16, b = Vp16))
V17 = substitute(a - b, list(a = Vm17, b = Vp17))
V18 = substitute(a - b, list(a = Vm18, b = Vp18))
V19 = substitute(a - b, list(a = Vm19, b = Vp19))
V20 = substitute(a - b, list(a = Vm20, b = Vp20))

#Jacobian

#F1
f11  = D(F1,"I_f_l");  f12  = D(F1,"A_f_l");  f13  = D(F1,"S_f_l");  f14  = D(F1,"W_f_l");  f15  = D(F1,"T_f_l")
f16  = D(F1,"I_f_h");  f17  = D(F1,"A_f_h");  f18  = D(F1,"S_f_h");  f19  = D(F1,"W_f_h");  f110 = D(F1,"T_f_h")
f1_11 = D(F1,"I_m_l");  f1_12 = D(F1,"A_m_l");  f1_13 = D(F1,"S_m_l");  f1_14 = D(F1,"W_m_l");  f1_15 = D(F1,"T_m_l")
f1_16 = D(F1,"I_m_h");  f1_17 = D(F1,"A_m_h");  f1_18 = D(F1,"S_m_h");  f1_19 = D(F1,"W_m_h");  f120 = D(F1,"T_m_h")

#F2
f21  = D(F2,"I_f_l");  f22  = D(F2,"A_f_l");  f23  = D(F2,"S_f_l");  f24  = D(F2,"W_f_l");  f25  = D(F2,"T_f_l")
f26  = D(F2,"I_f_h");  f27  = D(F2,"A_f_h");  f28  = D(F2,"S_f_h");  f29  = D(F2,"W_f_h");  f210 = D(F2,"T_f_h")
f211 = D(F2,"I_m_l");  f212 = D(F2,"A_m_l");  f213 = D(F2,"S_m_l");  f214 = D(F2,"W_m_l");  f215 = D(F2,"T_m_l")
f216 = D(F2,"I_m_h");  f217 = D(F2,"A_m_h");  f218 = D(F2,"S_m_h");  f219 = D(F2,"W_m_h");  f220 = D(F2,"T_m_h")

#F3
f31  = D(F3,"I_f_l");  f32  = D(F3,"A_f_l");  f33  = D(F3,"S_f_l");  f34  = D(F3,"W_f_l");  f35  = D(F3,"T_f_l")
f36  = D(F3,"I_f_h");  f37  = D(F3,"A_f_h");  f38  = D(F3,"S_f_h");  f39  = D(F3,"W_f_h");  f310 = D(F3,"T_f_h")
f311 = D(F3,"I_m_l");  f312 = D(F3,"A_m_l");  f313 = D(F3,"S_m_l");  f314 = D(F3,"W_m_l");  f315 = D(F3,"T_m_l")
f316 = D(F3,"I_m_h");  f317 = D(F3,"A_m_h");  f318 = D(F3,"S_m_h");  f319 = D(F3,"W_m_h");  f320 = D(F3,"T_m_h")

#F4
f41  = D(F4,"I_f_l");  f42  = D(F4,"A_f_l");  f43  = D(F4,"S_f_l");  f44  = D(F4,"W_f_l");  f45  = D(F4,"T_f_l")
f46  = D(F4,"I_f_h");  f47  = D(F4,"A_f_h");  f48  = D(F4,"S_f_h");  f49  = D(F4,"W_f_h");  f410 = D(F4,"T_f_h")
f411 = D(F4,"I_m_l");  f412 = D(F4,"A_m_l");  f413 = D(F4,"S_m_l");  f414 = D(F4,"W_m_l");  f415 = D(F4,"T_m_l")
f416 = D(F4,"I_m_h");  f417 = D(F4,"A_m_h");  f418 = D(F4,"S_m_h");  f419 = D(F4,"W_m_h");  f420 = D(F4,"T_m_h")

#F5
f51  = D(F5,"I_f_l");  f52  = D(F5,"A_f_l");  f53  = D(F5,"S_f_l");  f54  = D(F5,"W_f_l");  f55  = D(F5,"T_f_l")
f56  = D(F5,"I_f_h");  f57  = D(F5,"A_f_h");  f58  = D(F5,"S_f_h");  f59  = D(F5,"W_f_h");  f510 = D(F5,"T_f_h")
f511 = D(F5,"I_m_l");  f512 = D(F5,"A_m_l");  f513 = D(F5,"S_m_l");  f514 = D(F5,"W_m_l");  f515 = D(F5,"T_m_l")
f516 = D(F5,"I_m_h");  f517 = D(F5,"A_m_h");  f518 = D(F5,"S_m_h");  f519 = D(F5,"W_m_h");  f520 = D(F5,"T_m_h")

#F6
f61  = D(F6,"I_f_l");  f62  = D(F6,"A_f_l");  f63  = D(F6,"S_f_l");  f64  = D(F6,"W_f_l");  f65  = D(F6,"T_f_l")
f66  = D(F6,"I_f_h");  f67  = D(F6,"A_f_h");  f68  = D(F6,"S_f_h");  f69  = D(F6,"W_f_h");  f610 = D(F6,"T_f_h")
f611 = D(F6,"I_m_l");  f612 = D(F6,"A_m_l");  f613 = D(F6,"S_m_l");  f614 = D(F6,"W_m_l");  f615 = D(F6,"T_m_l")
f616 = D(F6,"I_m_h");  f617 = D(F6,"A_m_h");  f618 = D(F6,"S_m_h");  f619 = D(F6,"W_m_h");  f620 = D(F6,"T_m_h")

#F7
f71  = D(F7,"I_f_l");  f72  = D(F7,"A_f_l");  f73  = D(F7,"S_f_l");  f74  = D(F7,"W_f_l");  f75  = D(F7,"T_f_l")
f76  = D(F7,"I_f_h");  f77  = D(F7,"A_f_h");  f78  = D(F7,"S_f_h");  f79  = D(F7,"W_f_h");  f710 = D(F7,"T_f_h")
f711 = D(F7,"I_m_l");  f712 = D(F7,"A_m_l");  f713 = D(F7,"S_m_l");  f714 = D(F7,"W_m_l");  f715 = D(F7,"T_m_l")
f716 = D(F7,"I_m_h");  f717 = D(F7,"A_m_h");  f718 = D(F7,"S_m_h");  f719 = D(F7,"W_m_h");  f720 = D(F7,"T_m_h")

#F8
f81  = D(F8,"I_f_l");  f82  = D(F8,"A_f_l");  f83  = D(F8,"S_f_l");  f84  = D(F8,"W_f_l");  f85  = D(F8,"T_f_l")
f86  = D(F8,"I_f_h");  f87  = D(F8,"A_f_h");  f88  = D(F8,"S_f_h");  f89  = D(F8,"W_f_h");  f810 = D(F8,"T_f_h")
f811 = D(F8,"I_m_l");  f812 = D(F8,"A_m_l");  f813 = D(F8,"S_m_l");  f814 = D(F8,"W_m_l");  f815 = D(F8,"T_m_l")
f816 = D(F8,"I_m_h");  f817 = D(F8,"A_m_h");  f818 = D(F8,"S_m_h");  f819 = D(F8,"W_m_h");  f820 = D(F8,"T_m_h")

#F9
f91  = D(F9,"I_f_l");  f92  = D(F9,"A_f_l");  f93  = D(F9,"S_f_l");  f94  = D(F9,"W_f_l");  f95  = D(F9,"T_f_l")
f96  = D(F9,"I_f_h");  f97  = D(F9,"A_f_h");  f98  = D(F9,"S_f_h");  f99  = D(F9,"W_f_h");  f910 = D(F9,"T_f_h")
f911 = D(F9,"I_m_l");  f912 = D(F9,"A_m_l");  f913 = D(F9,"S_m_l");  f914 = D(F9,"W_m_l");  f915 = D(F9,"T_m_l")
f916 = D(F9,"I_m_h");  f917 = D(F9,"A_m_h");  f918 = D(F9,"S_m_h");  f919 = D(F9,"W_m_h");  f920 = D(F9,"T_m_h")

#F10
f101  = D(F10,"I_f_l");  f102  = D(F10,"A_f_l");  f103  = D(F10,"S_f_l");  f104  = D(F10,"W_f_l");  f105  = D(F10,"T_f_l")
f106  = D(F10,"I_f_h");  f107  = D(F10,"A_f_h");  f108  = D(F10,"S_f_h");  f109  = D(F10,"W_f_h");  f1010 = D(F10,"T_f_h")
f1011 = D(F10,"I_m_l");  f1012 = D(F10,"A_m_l");  f1013 = D(F10,"S_m_l");  f1014 = D(F10,"W_m_l");  f1015 = D(F10,"T_m_l")
f1016 = D(F10,"I_m_h");  f1017 = D(F10,"A_m_h");  f1018 = D(F10,"S_m_h");  f1019 = D(F10,"W_m_h");  f1020 = D(F10,"T_m_h")

#F11
f111  = D(F11,"I_f_l");  f112  = D(F11,"A_f_l");  f113  = D(F11,"S_f_l");  f114  = D(F11,"W_f_l");  f115  = D(F11,"T_f_l")
f116  = D(F11,"I_f_h");  f117  = D(F11,"A_f_h");  f118  = D(F11,"S_f_h");  f119  = D(F11,"W_f_h");  f1110 = D(F11,"T_f_h")
f1111 = D(F11,"I_m_l");  f1112 = D(F11,"A_m_l");  f1113 = D(F11,"S_m_l");  f1114 = D(F11,"W_m_l");  f1115 = D(F11,"T_m_l")
f1116 = D(F11,"I_m_h");  f1117 = D(F11,"A_m_h");  f1118 = D(F11,"S_m_h");  f1119 = D(F11,"W_m_h");  f1120 = D(F11,"T_m_h")


#F12
f121  = D(F12,"I_f_l");  f122  = D(F12,"A_f_l");  f123  = D(F12,"S_f_l");  f124  = D(F12,"W_f_l");  f125  = D(F12,"T_f_l")
f126  = D(F12,"I_f_h");  f127  = D(F12,"A_f_h");  f128  = D(F12,"S_f_h");  f129  = D(F12,"W_f_h");  f1210 = D(F12,"T_f_h")
f1211 = D(F12,"I_m_l");  f1212 = D(F12,"A_m_l");  f1213 = D(F12,"S_m_l");  f1214 = D(F12,"W_m_l");  f1215 = D(F12,"T_m_l")
f1216 = D(F12,"I_m_h");  f1217 = D(F12,"A_m_h");  f1218 = D(F12,"S_m_h");  f1219 = D(F12,"W_m_h");  f1220 = D(F12,"T_m_h")

#F13
f131  = D(F13,"I_f_l");  f132  = D(F13,"A_f_l");  f133  = D(F13,"S_f_l");  f134  = D(F13,"W_f_l");  f135  = D(F13,"T_f_l")
f136  = D(F13,"I_f_h");  f137  = D(F13,"A_f_h");  f138  = D(F13,"S_f_h");  f139  = D(F13,"W_f_h");  f1310 = D(F13,"T_f_h")
f1311 = D(F13,"I_m_l");  f1312 = D(F13,"A_m_l");  f1313 = D(F13,"S_m_l");  f1314 = D(F13,"W_m_l");  f1315 = D(F13,"T_m_l")
f1316 = D(F13,"I_m_h");  f1317 = D(F13,"A_m_h");  f1318 = D(F13,"S_m_h");  f1319 = D(F13,"W_m_h");  f1320 = D(F13,"T_m_h")

#F14
f141  = D(F14,"I_f_l");  f142  = D(F14,"A_f_l");  f143  = D(F14,"S_f_l");  f144  = D(F14,"W_f_l");  f145  = D(F14,"T_f_l")
f146  = D(F14,"I_f_h");  f147  = D(F14,"A_f_h");  f148  = D(F14,"S_f_h");  f149  = D(F14,"W_f_h");  f1410 = D(F14,"T_f_h")
f1411 = D(F14,"I_m_l");  f1412 = D(F14,"A_m_l");  f1413 = D(F14,"S_m_l");  f1414 = D(F14,"W_m_l");  f1415 = D(F14,"T_m_l")
f1416 = D(F14,"I_m_h");  f1417 = D(F14,"A_m_h");  f1418 = D(F14,"S_m_h");  f1419 = D(F14,"W_m_h");  f1420 = D(F14,"T_m_h")

#F15
f151  = D(F15,"I_f_l");  f152  = D(F15,"A_f_l");  f153  = D(F15,"S_f_l");  f154  = D(F15,"W_f_l");  f155  = D(F15,"T_f_l")
f156  = D(F15,"I_f_h");  f157  = D(F15,"A_f_h");  f158  = D(F15,"S_f_h");  f159  = D(F15,"W_f_h");  f1510 = D(F15,"T_f_h")
f1511 = D(F15,"I_m_l");  f1512 = D(F15,"A_m_l");  f1513 = D(F15,"S_m_l");  f1514 = D(F15,"W_m_l");  f1515 = D(F15,"T_m_l")
f1516 = D(F15,"I_m_h");  f1517 = D(F15,"A_m_h");  f1518 = D(F15,"S_m_h");  f1519 = D(F15,"W_m_h");  f1520 = D(F15,"T_m_h")

#F16
f161  = D(F16,"I_f_l");  f162  = D(F16,"A_f_l");  f163  = D(F16,"S_f_l");  f164  = D(F16,"W_f_l");  f165  = D(F16,"T_f_l")
f166  = D(F16,"I_f_h");  f167  = D(F16,"A_f_h");  f168  = D(F16,"S_f_h");  f169  = D(F16,"W_f_h");  f1610 = D(F16,"T_f_h")
f1611 = D(F16,"I_m_l");  f1612 = D(F16,"A_m_l");  f1613 = D(F16,"S_m_l");  f1614 = D(F16,"W_m_l");  f1615 = D(F16,"T_m_l")
f1616 = D(F16,"I_m_h");  f1617 = D(F16,"A_m_h");  f1618 = D(F16,"S_m_h");  f1619 = D(F16,"W_m_h");  f1620 = D(F16,"T_m_h")

#F17
f171  = D(F17,"I_f_l");  f172  = D(F17,"A_f_l");  f173  = D(F17,"S_f_l");  f174  = D(F17,"W_f_l");  f175  = D(F17,"T_f_l")
f176  = D(F17,"I_f_h");  f177  = D(F17,"A_f_h");  f178  = D(F17,"S_f_h");  f179  = D(F17,"W_f_h");  f1710 = D(F17,"T_f_h")
f1711 = D(F17,"I_m_l");  f1712 = D(F17,"A_m_l");  f1713 = D(F17,"S_m_l");  f1714 = D(F17,"W_m_l");  f1715 = D(F17,"T_m_l")
f1716 = D(F17,"I_m_h");  f1717 = D(F17,"A_m_h");  f1718 = D(F17,"S_m_h");  f1719 = D(F17,"W_m_h");  f1720 = D(F17,"T_m_h")

#F18
f181  = D(F18,"I_f_l");  f182  = D(F18,"A_f_l");  f183  = D(F18,"S_f_l");  f184  = D(F18,"W_f_l");  f185  = D(F18,"T_f_l")
f186  = D(F18,"I_f_h");  f187  = D(F18,"A_f_h");  f188  = D(F18,"S_f_h");  f189  = D(F18,"W_f_h");  f1810 = D(F18,"T_f_h")
f1811 = D(F18,"I_m_l");  f1812 = D(F18,"A_m_l");  f1813 = D(F18,"S_m_l");  f1814 = D(F18,"W_m_l");  f1815 = D(F18,"T_m_l")
f1816 = D(F18,"I_m_h");  f1817 = D(F18,"A_m_h");  f1818 = D(F18,"S_m_h");  f1819 = D(F18,"W_m_h");  f1820 = D(F18,"T_m_h")

#F19
f191  = D(F19,"I_f_l");  f192  = D(F19,"A_f_l");  f193  = D(F19,"S_f_l");  f194  = D(F19,"W_f_l");  f195  = D(F19,"T_f_l")
f196  = D(F19,"I_f_h");  f197  = D(F19,"A_f_h");  f198  = D(F19,"S_f_h");  f199  = D(F19,"W_f_h");  f1910 = D(F19,"T_f_h")
f1911 = D(F19,"I_m_l");  f1912 = D(F19,"A_m_l");  f1913 = D(F19,"S_m_l");  f1914 = D(F19,"W_m_l");  f1915 = D(F19,"T_m_l")
f1916 = D(F19,"I_m_h");  f1917 = D(F19,"A_m_h");  f1918 = D(F19,"S_m_h");  f1919 = D(F19,"W_m_h");  f1920 = D(F19,"T_m_h")

#F20
f201  = D(F20,"I_f_l");  f202  = D(F20,"A_f_l");  f203  = D(F20,"S_f_l");  f204  = D(F20,"W_f_l");  f205  = D(F20,"T_f_l")
f206  = D(F20,"I_f_h");  f207  = D(F20,"A_f_h");  f208  = D(F20,"S_f_h");  f209  = D(F20,"W_f_h");  f2010 = D(F20,"T_f_h")
f2011 = D(F20,"I_m_l");  f2012 = D(F20,"A_m_l");  f2013 = D(F20,"S_m_l");  f2014 = D(F20,"W_m_l");  f2015 = D(F20,"T_m_l")
f2016 = D(F20,"I_m_h");  f2017 = D(F20,"A_m_h");  f2018 = D(F20,"S_m_h");  f2019 = D(F20,"W_m_h");  f2020 = D(F20,"T_m_h")

#v matrix
#Jacobian v matrix 
#V1
v11  = D(V1,"I_f_l");  v12  = D(V1,"A_f_l");  v13  = D(V1,"S_f_l");  v14  = D(V1,"W_f_l");  v15  = D(V1,"T_f_l")
v16  = D(V1,"I_f_h");  v17  = D(V1,"A_f_h");  v18  = D(V1,"S_f_h");  v19  = D(V1,"W_f_h");  v110 = D(V1,"T_f_h")
v1_11 = D(V1,"I_m_l");  v1_12 = D(V1,"A_m_l");  v1_13 = D(V1,"S_m_l");  v1_14 = D(V1,"W_m_l");  v1_15 = D(V1,"T_m_l")
v1_16 = D(V1,"I_m_h");  v1_17 = D(V1,"A_m_h");  v1_18 = D(V1,"S_m_h");  v1_19 = D(V1,"W_m_h");  v120 = D(V1,"T_m_h")

#V2
v21  = D(V2,"I_f_l");  v22  = D(V2,"A_f_l");  v23  = D(V2,"S_f_l");  v24  = D(V2,"W_f_l");  v25  = D(V2,"T_f_l")
v26  = D(V2,"I_f_h");  v27  = D(V2,"A_f_h");  v28  = D(V2,"S_f_h");  v29  = D(V2,"W_f_h");  v210 = D(V2,"T_f_h")
v211 = D(V2,"I_m_l");  v212 = D(V2,"A_m_l");  v213 = D(V2,"S_m_l");  v214 = D(V2,"W_m_l");  v215 = D(V2,"T_m_l")
v216 = D(V2,"I_m_h");  v217 = D(V2,"A_m_h");  v218 = D(V2,"S_m_h");  v219 = D(V2,"W_m_h");  v220 = D(V2,"T_m_h")

#V3
v31  = D(V3,"I_f_l");  v32  = D(V3,"A_f_l");  v33  = D(V3,"S_f_l");  v34  = D(V3,"W_f_l");  v35  = D(V3,"T_f_l")
v36  = D(V3,"I_f_h");  v37  = D(V3,"A_f_h");  v38  = D(V3,"S_f_h");  v39  = D(V3,"W_f_h");  v310 = D(V3,"T_f_h")
v311 = D(V3,"I_m_l");  v312 = D(V3,"A_m_l");  v313 = D(V3,"S_m_l");  v314 = D(V3,"W_m_l");  v315 = D(V3,"T_m_l")
v316 = D(V3,"I_m_h");  v317 = D(V3,"A_m_h");  v318 = D(V3,"S_m_h");  v319 = D(V3,"W_m_h");  v320 = D(V3,"T_m_h")

#V4
v41  = D(V4,"I_f_l");  v42  = D(V4,"A_f_l");  v43  = D(V4,"S_f_l");  v44  = D(V4,"W_f_l");  v45  = D(V4,"T_f_l")
v46  = D(V4,"I_f_h");  v47  = D(V4,"A_f_h");  v48  = D(V4,"S_f_h");  v49  = D(V4,"W_f_h");  v410 = D(V4,"T_f_h")
v411 = D(V4,"I_m_l");  v412 = D(V4,"A_m_l");  v413 = D(V4,"S_m_l");  v414 = D(V4,"W_m_l");  v415 = D(V4,"T_m_l")
v416 = D(V4,"I_m_h");  v417 = D(V4,"A_m_h");  v418 = D(V4,"S_m_h");  v419 = D(V4,"W_m_h");  v420 = D(V4,"T_m_h")

#V5
v51  = D(V5,"I_f_l");  v52  = D(V5,"A_f_l");  v53  = D(V5,"S_f_l");  v54  = D(V5,"W_f_l");  v55  = D(V5,"T_f_l")
v56  = D(V5,"I_f_h");  v57  = D(V5,"A_f_h");  v58  = D(V5,"S_f_h");  v59  = D(V5,"W_f_h");  v510 = D(V5,"T_f_h")
v511 = D(V5,"I_m_l");  v512 = D(V5,"A_m_l");  v513 = D(V5,"S_m_l");  v514 = D(V5,"W_m_l");  v515 = D(V5,"T_m_l")
v516 = D(V5,"I_m_h");  v517 = D(V5,"A_m_h");  v518 = D(V5,"S_m_h");  v519 = D(V5,"W_m_h");  v520 = D(V5,"T_m_h")

#V6
v61  = D(V6,"I_f_l");  v62  = D(V6,"A_f_l");  v63  = D(V6,"S_f_l");  v64  = D(V6,"W_f_l");  v65  = D(V6,"T_f_l")
v66  = D(V6,"I_f_h");  v67  = D(V6,"A_f_h");  v68  = D(V6,"S_f_h");  v69  = D(V6,"W_f_h");  v610 = D(V6,"T_f_h")
v611 = D(V6,"I_m_l");  v612 = D(V6,"A_m_l");  v613 = D(V6,"S_m_l");  v614 = D(V6,"W_m_l");  v615 = D(V6,"T_m_l")
v616 = D(V6,"I_m_h");  v617 = D(V6,"A_m_h");  v618 = D(V6,"S_m_h");  v619 = D(V6,"W_m_h");  v620 = D(V6,"T_m_h")

#V7
v71  = D(V7,"I_f_l");  v72  = D(V7,"A_f_l");  v73  = D(V7,"S_f_l");  v74  = D(V7,"W_f_l");  v75  = D(V7,"T_f_l")
v76  = D(V7,"I_f_h");  v77  = D(V7,"A_f_h");  v78  = D(V7,"S_f_h");  v79  = D(V7,"W_f_h");  v710 = D(V7,"T_f_h")
v711 = D(V7,"I_m_l");  v712 = D(V7,"A_m_l");  v713 = D(V7,"S_m_l");  v714 = D(V7,"W_m_l");  v715 = D(V7,"T_m_l")
v716 = D(V7,"I_m_h");  v717 = D(V7,"A_m_h");  v718 = D(V7,"S_m_h");  v719 = D(V7,"W_m_h");  v720 = D(V7,"T_m_h")

#V8
v81  = D(V8,"I_f_l");  v82  = D(V8,"A_f_l");  v83  = D(V8,"S_f_l");  v84  = D(V8,"W_f_l");  v85  = D(V8,"T_f_l")
v86  = D(V8,"I_f_h");  v87  = D(V8,"A_f_h");  v88  = D(V8,"S_f_h");  v89  = D(V8,"W_f_h");  v810 = D(V8,"T_f_h")
v811 = D(V8,"I_m_l");  v812 = D(V8,"A_m_l");  v813 = D(V8,"S_m_l");  v814 = D(V8,"W_m_l");  v815 = D(V8,"T_m_l")
v816 = D(V8,"I_m_h");  v817 = D(V8,"A_m_h");  v818 = D(V8,"S_m_h");  v819 = D(V8,"W_m_h");  v820 = D(V8,"T_m_h")

#V9
v91  = D(V9,"I_f_l");  v92  = D(V9,"A_f_l");  v93  = D(V9,"S_f_l");  v94  = D(V9,"W_f_l");  v95  = D(V9,"T_f_l")
v96  = D(V9,"I_f_h");  v97  = D(V9,"A_f_h");  v98  = D(V9,"S_f_h");  v99  = D(V9,"W_f_h");  v910 = D(V9,"T_f_h")
v911 = D(V9,"I_m_l");  v912 = D(V9,"A_m_l");  v913 = D(V9,"S_m_l");  v914 = D(V9,"W_m_l");  v915 = D(V9,"T_m_l")
v916 = D(V9,"I_m_h");  v917 = D(V9,"A_m_h");  v918 = D(V9,"S_m_h");  v919 = D(V9,"W_m_h");  v920 = D(V9,"T_m_h")

#V10
v101  = D(V10,"I_f_l");  v102  = D(V10,"A_f_l");  v103  = D(V10,"S_f_l");  v104  = D(V10,"W_f_l");  v105  = D(V10,"T_f_l")
v106  = D(V10,"I_f_h");  v107  = D(V10,"A_f_h");  v108  = D(V10,"S_f_h");  v109  = D(V10,"W_f_h");  v1010 = D(V10,"T_f_h")
v1011 = D(V10,"I_m_l");  v1012 = D(V10,"A_m_l");  v1013 = D(V10,"S_m_l");  v1014 = D(V10,"W_m_l");  v1015 = D(V10,"T_m_l")
v1016 = D(V10,"I_m_h");  v1017 = D(V10,"A_m_h");  v1018 = D(V10,"S_m_h");  v1019 = D(V10,"W_m_h");  v1020 = D(V10,"T_m_h")

#V11
v111  = D(V11,"I_f_l");  v112  = D(V11,"A_f_l");  v113  = D(V11,"S_f_l");  v114  = D(V11,"W_f_l");  v115  = D(V11,"T_f_l")
v116  = D(V11,"I_f_h");  v117  = D(V11,"A_f_h");  v118  = D(V11,"S_f_h");  v119  = D(V11,"W_f_h");  v1110 = D(V11,"T_f_h")
v1111 = D(V11,"I_m_l");  v1112 = D(V11,"A_m_l");  v1113 = D(V11,"S_m_l");  v1114 = D(V11,"W_m_l");  v1115 = D(V11,"T_m_l")
v1116 = D(V11,"I_m_h");  v1117 = D(V11,"A_m_h");  v1118 = D(V11,"S_m_h");  v1119 = D(V11,"W_m_h");  v1120 = D(V11,"T_m_h")

#V12
v121  = D(V12,"I_f_l");  v122  = D(V12,"A_f_l");  v123  = D(V12,"S_f_l");  v124  = D(V12,"W_f_l");  v125  = D(V12,"T_f_l")
v126  = D(V12,"I_f_h");  v127  = D(V12,"A_f_h");  v128  = D(V12,"S_f_h");  v129  = D(V12,"W_f_h");  v1210 = D(V12,"T_f_h")
v1211 = D(V12,"I_m_l");  v1212 = D(V12,"A_m_l");  v1213 = D(V12,"S_m_l");  v1214 = D(V12,"W_m_l");  v1215 = D(V12,"T_m_l")
v1216 = D(V12,"I_m_h");  v1217 = D(V12,"A_m_h");  v1218 = D(V12,"S_m_h");  v1219 = D(V12,"W_m_h");  v1220 = D(V12,"T_m_h")

#V13
v131  = D(V13,"I_f_l");  v132  = D(V13,"A_f_l");  v133  = D(V13,"S_f_l");  v134  = D(V13,"W_f_l");  v135  = D(V13,"T_f_l")
v136  = D(V13,"I_f_h");  v137  = D(V13,"A_f_h");  v138  = D(V13,"S_f_h");  v139  = D(V13,"W_f_h");  v1310 = D(V13,"T_f_h")
v1311 = D(V13,"I_m_l");  v1312 = D(V13,"A_m_l");  v1313 = D(V13,"S_m_l");  v1314 = D(V13,"W_m_l");  v1315 = D(V13,"T_m_l")
v1316 = D(V13,"I_m_h");  v1317 = D(V13,"A_m_h");  v1318 = D(V13,"S_m_h");  v1319 = D(V13,"W_m_h");  v1320 = D(V13,"T_m_h")

#V14
v141  = D(V14,"I_f_l");  v142  = D(V14,"A_f_l");  v143  = D(V14,"S_f_l");  v144  = D(V14,"W_f_l");  v145  = D(V14,"T_f_l")
v146  = D(V14,"I_f_h");  v147  = D(V14,"A_f_h");  v148  = D(V14,"S_f_h");  v149  = D(V14,"W_f_h");  v1410 = D(V14,"T_f_h")
v1411 = D(V14,"I_m_l");  v1412 = D(V14,"A_m_l");  v1413 = D(V14,"S_m_l");  v1414 = D(V14,"W_m_l");  v1415 = D(V14,"T_m_l")
v1416 = D(V14,"I_m_h");  v1417 = D(V14,"A_m_h");  v1418 = D(V14,"S_m_h");  v1419 = D(V14,"W_m_h");  v1420 = D(V14,"T_m_h")

#V15
v151  = D(V15,"I_f_l");  v152  = D(V15,"A_f_l");  v153  = D(V15,"S_f_l");  v154  = D(V15,"W_f_l");  v155  = D(V15,"T_f_l")
v156  = D(V15,"I_f_h");  v157  = D(V15,"A_f_h");  v158  = D(V15,"S_f_h");  v159  = D(V15,"W_f_h");  v1510 = D(V15,"T_f_h")
v1511 = D(V15,"I_m_l");  v1512 = D(V15,"A_m_l");  v1513 = D(V15,"S_m_l");  v1514 = D(V15,"W_m_l");  v1515 = D(V15,"T_m_l")
v1516 = D(V15,"I_m_h");  v1517 = D(V15,"A_m_h");  v1518 = D(V15,"S_m_h");  v1519 = D(V15,"W_m_h");  v1520 = D(V15,"T_m_h")

#V16
v161  = D(V16,"I_f_l");  v162  = D(V16,"A_f_l");  v163  = D(V16,"S_f_l");  v164  = D(V16,"W_f_l");  v165  = D(V16,"T_f_l")
v166  = D(V16,"I_f_h");  v167  = D(V16,"A_f_h");  v168  = D(V16,"S_f_h");  v169  = D(V16,"W_f_h");  v1610 = D(V16,"T_f_h")
v1611 = D(V16,"I_m_l");  v1612 = D(V16,"A_m_l");  v1613 = D(V16,"S_m_l");  v1614 = D(V16,"W_m_l");  v1615 = D(V16,"T_m_l")
v1616 = D(V16,"I_m_h");  v1617 = D(V16,"A_m_h");  v1618 = D(V16,"S_m_h");  v1619 = D(V16,"W_m_h");  v1620 = D(V16,"T_m_h")

#V17
v171  = D(V17,"I_f_l");  v172  = D(V17,"A_f_l");  v173  = D(V17,"S_f_l");  v174  = D(V17,"W_f_l");  v175  = D(V17,"T_f_l")
v176  = D(V17,"I_f_h");  v177  = D(V17,"A_f_h");  v178  = D(V17,"S_f_h");  v179  = D(V17,"W_f_h");  v1710 = D(V17,"T_f_h")
v1711 = D(V17,"I_m_l");  v1712 = D(V17,"A_m_l");  v1713 = D(V17,"S_m_l");  v1714 = D(V17,"W_m_l");  v1715 = D(V17,"T_m_l")
v1716 = D(V17,"I_m_h");  v1717 = D(V17,"A_m_h");  v1718 = D(V17,"S_m_h");  v1719 = D(V17,"W_m_h");  v1720 = D(V17,"T_m_h")

#V18
v181  = D(V18,"I_f_l");  v182  = D(V18,"A_f_l");  v183  = D(V18,"S_f_l");  v184  = D(V18,"W_f_l");  v185  = D(V18,"T_f_l")
v186  = D(V18,"I_f_h");  v187  = D(V18,"A_f_h");  v188  = D(V18,"S_f_h");  v189  = D(V18,"W_f_h");  v1810 = D(V18,"T_f_h")
v1811 = D(V18,"I_m_l");  v1812 = D(V18,"A_m_l");  v1813 = D(V18,"S_m_l");  v1814 = D(V18,"W_m_l");  v1815 = D(V18,"T_m_l")
v1816 = D(V18,"I_m_h");  v1817 = D(V18,"A_m_h");  v1818 = D(V18,"S_m_h");  v1819 = D(V18,"W_m_h");  v1820 = D(V18,"T_m_h")

#V19
v191  = D(V19,"I_f_l");  v192  = D(V19,"A_f_l");  v193  = D(V19,"S_f_l");  v194  = D(V19,"W_f_l");  v195  = D(V19,"T_f_l")
v196  = D(V19,"I_f_h");  v197  = D(V19,"A_f_h");  v198  = D(V19,"S_f_h");  v199  = D(V19,"W_f_h");  v1910 = D(V19,"T_f_h")
v1911 = D(V19,"I_m_l");  v1912 = D(V19,"A_m_l");  v1913 = D(V19,"S_m_l");  v1914 = D(V19,"W_m_l");  v1915 = D(V19,"T_m_l")
v1916 = D(V19,"I_m_h");  v1917 = D(V19,"A_m_h");  v1918 = D(V19,"S_m_h");  v1919 = D(V19,"W_m_h");  v1920 = D(V19,"T_m_h")

#V20
v201  = D(V20,"I_f_l");  v202  = D(V20,"A_f_l");  v203  = D(V20,"S_f_l");  v204  = D(V20,"W_f_l");  v205  = D(V20,"T_f_l")
v206  = D(V20,"I_f_h");  v207  = D(V20,"A_f_h");  v208  = D(V20,"S_f_h");  v209  = D(V20,"W_f_h");  v2010 = D(V20,"T_f_h")
v2011 = D(V20,"I_m_l");  v2012 = D(V20,"A_m_l");  v2013 = D(V20,"S_m_l");  v2014 = D(V20,"W_m_l");  v2015 = D(V20,"T_m_l")
v2016 = D(V20,"I_m_h");  v2017 = D(V20,"A_m_h");  v2018 = D(V20,"S_m_h");  v2019 = D(V20,"W_m_h");  v2020 = D(V20,"T_m_h")

#Parameters 
NGMParams <- LHS_params_final %>% 
  select(-U0_f_l, -I0_f_l, -A0_f_l, -S0_f_l, -T0_f_l, -W0_f_l,
         -U0_f_h, -I0_f_h, -A0_f_h, -S0_f_h, -T0_f_h, -W0_f_h,
         -U0_m_l, -I0_m_l, -A0_m_l, -S0_m_l, -T0_m_l, -W0_m_l,
         -U0_m_h, -I0_m_h, -A0_m_h, -S0_m_h, -T0_m_h, -W0_m_h) %>% 
             mutate(
                Con_m_l = Con_m_l + (0*Con_m_l),
                Con_m_h = Con_m_h + (0*Con_m_h),
                Con_f_l = Con_f_l + (0*Con_f_l),
                Con_f_h = Con_f_h + (0*Con_f_h)
               ) %>% 
    mutate(
       tau_h = tau_h + (.55 * tau_h), 
       tau_l = tau_l + (1.5 * tau_l)
     )


# Female compartments
NGMParams$U_f_l <- 300000 * .77
NGMParams$U_f_h <- 300000 * .23
NGMParams$I_f_l <- 0
NGMParams$I_f_h <- 0
NGMParams$A_f_l <- 0
NGMParams$A_f_h <- 0
NGMParams$S_f_l <- 0
NGMParams$S_f_h <- 0
NGMParams$T_f_l <- 0
NGMParams$T_f_h <- 0
NGMParams$W_f_l <- 0
NGMParams$W_f_h <- 0
NGMParams$N_f_l <- 300000 * .77
NGMParams$N_f_h <- 300000 * .23

# Male compartments
NGMParams$U_m_l <- 300000 * .77
NGMParams$U_m_h <- 300000 * .23
NGMParams$I_m_l <- 0
NGMParams$I_m_h <- 0
NGMParams$A_m_l <- 0
NGMParams$A_m_h <- 0
NGMParams$S_m_l <- 0
NGMParams$S_m_h <- 0
NGMParams$T_m_l <- 0
NGMParams$T_m_h <- 0
NGMParams$W_m_l <- 0
NGMParams$W_m_h <- 0
NGMParams$N_m_l <- 300000 * .77
NGMParams$N_m_h <- 300000 * .23

colnames(NGMParams)[colnames(NGMParams)== "sensitivity_f_h"] <- "epsilon_f_h"
colnames(NGMParams)[colnames(NGMParams)== "sensitivity_m_h"] <- "epsilon_m_h"
colnames(NGMParams)[colnames(NGMParams)== "sensitivity_f_l"] <- "epsilon_f_l"
colnames(NGMParams)[colnames(NGMParams)== "sensitivity_m_l"] <- "epsilon_m_l"

NGMParams <- as.list(NGMParams)


#DFE
f = with(NGMParams, matrix(c(
  eval(f11),  eval(f12),  eval(f13),  eval(f14),  eval(f15),
  eval(f16),  eval(f17),  eval(f18),  eval(f19),  eval(f110),
  eval(f1_11), eval(f1_12), eval(f1_13), eval(f1_14), eval(f1_15),
  eval(f1_16), eval(f1_17), eval(f1_18), eval(f1_19), eval(f120),
  
  eval(f21),  eval(f22),  eval(f23),  eval(f24),  eval(f25),
  eval(f26),  eval(f27),  eval(f28),  eval(f29),  eval(f210),
  eval(f211), eval(f212), eval(f213), eval(f214), eval(f215),
  eval(f216), eval(f217), eval(f218), eval(f219), eval(f220),
  
  eval(f31),  eval(f32),  eval(f33),  eval(f34),  eval(f35),
  eval(f36),  eval(f37),  eval(f38),  eval(f39),  eval(f310),
  eval(f311), eval(f312), eval(f313), eval(f314), eval(f315),
  eval(f316), eval(f317), eval(f318), eval(f319), eval(f320),
  
  eval(f41),  eval(f42),  eval(f43),  eval(f44),  eval(f45),
  eval(f46),  eval(f47),  eval(f48),  eval(f49),  eval(f410),
  eval(f411), eval(f412), eval(f413), eval(f414), eval(f415),
  eval(f416), eval(f417), eval(f418), eval(f419), eval(f420),
  
  eval(f51),  eval(f52),  eval(f53),  eval(f54),  eval(f55),
  eval(f56),  eval(f57),  eval(f58),  eval(f59),  eval(f510),
  eval(f511), eval(f512), eval(f513), eval(f514), eval(f515),
  eval(f516), eval(f517), eval(f518), eval(f519), eval(f520),
  
  eval(f61),  eval(f62),  eval(f63),  eval(f64),  eval(f65),
  eval(f66),  eval(f67),  eval(f68),  eval(f69),  eval(f610),
  eval(f611), eval(f612), eval(f613), eval(f614), eval(f615),
  eval(f616), eval(f617), eval(f618), eval(f619), eval(f620),
  
  eval(f71),  eval(f72),  eval(f73),  eval(f74),  eval(f75),
  eval(f76),  eval(f77),  eval(f78),  eval(f79),  eval(f710),
  eval(f711), eval(f712), eval(f713), eval(f714), eval(f715),
  eval(f716), eval(f717), eval(f718), eval(f719), eval(f720),
  
  eval(f81),  eval(f82),  eval(f83),  eval(f84),  eval(f85),
  eval(f86),  eval(f87),  eval(f88),  eval(f89),  eval(f810),
  eval(f811), eval(f812), eval(f813), eval(f814), eval(f815),
  eval(f816), eval(f817), eval(f818), eval(f819), eval(f820),
  
  eval(f91),  eval(f92),  eval(f93),  eval(f94),  eval(f95),
  eval(f96),  eval(f97),  eval(f98),  eval(f99),  eval(f910),
  eval(f911), eval(f912), eval(f913), eval(f914), eval(f915),
  eval(f916), eval(f917), eval(f918), eval(f919), eval(f920),
  
  eval(f101), eval(f102), eval(f103), eval(f104), eval(f105),
  eval(f106), eval(f107), eval(f108), eval(f109), eval(f1010),
  eval(f1011), eval(f1012), eval(f1013), eval(f1014), eval(f1015),
  eval(f1016), eval(f1017), eval(f1018), eval(f1019), eval(f1020),
  
  eval(f111), eval(f112), eval(f113), eval(f114), eval(f115),
  eval(f116), eval(f117), eval(f118), eval(f119), eval(f1110),
  eval(f1111), eval(f1112), eval(f1113), eval(f1114), eval(f1115),
  eval(f1116), eval(f1117), eval(f1118), eval(f1119), eval(f1120),
  
  eval(f121), eval(f122), eval(f123), eval(f124), eval(f125),
  eval(f126), eval(f127), eval(f128), eval(f129), eval(f1210),
  eval(f1211), eval(f1212), eval(f1213), eval(f1214), eval(f1215),
  eval(f1216), eval(f1217), eval(f1218), eval(f1219), eval(f1220),
  
  eval(f131), eval(f132), eval(f133), eval(f134), eval(f135),
  eval(f136), eval(f137), eval(f138), eval(f139), eval(f1310),
  eval(f1311), eval(f1312), eval(f1313), eval(f1314), eval(f1315),
  eval(f1316), eval(f1317), eval(f1318), eval(f1319), eval(f1320),
  
  eval(f141), eval(f142), eval(f143), eval(f144), eval(f145),
  eval(f146), eval(f147), eval(f148), eval(f149), eval(f1410),
  eval(f1411), eval(f1412), eval(f1413), eval(f1414), eval(f1415),
  eval(f1416), eval(f1417), eval(f1418), eval(f1419), eval(f1420),
  
  eval(f151), eval(f152), eval(f153), eval(f154), eval(f155),
  eval(f156), eval(f157), eval(f158), eval(f159), eval(f1510),
  eval(f1511), eval(f1512), eval(f1513), eval(f1514), eval(f1515),
  eval(f1516), eval(f1517), eval(f1518), eval(f1519), eval(f1520),
  
  eval(f161), eval(f162), eval(f163), eval(f164), eval(f165),
  eval(f166), eval(f167), eval(f168), eval(f169), eval(f1610),
  eval(f1611), eval(f1612), eval(f1613), eval(f1614), eval(f1615),
  eval(f1616), eval(f1617), eval(f1618), eval(f1619), eval(f1620),
  
  eval(f171), eval(f172), eval(f173), eval(f174), eval(f175),
  eval(f176), eval(f177), eval(f178), eval(f179), eval(f1710),
  eval(f1711), eval(f1712), eval(f1713), eval(f1714), eval(f1715),
  eval(f1716), eval(f1717), eval(f1718), eval(f1719), eval(f1720),
  
  eval(f181), eval(f182), eval(f183), eval(f184), eval(f185),
  eval(f186), eval(f187), eval(f188), eval(f189), eval(f1810),
  eval(f1811), eval(f1812), eval(f1813), eval(f1814), eval(f1815),
  eval(f1816), eval(f1817), eval(f1818), eval(f1819), eval(f1820),
  
  eval(f191), eval(f192), eval(f193), eval(f194), eval(f195),
  eval(f196), eval(f197), eval(f198), eval(f199), eval(f1910),
  eval(f1911), eval(f1912), eval(f1913), eval(f1914), eval(f1915),
  eval(f1916), eval(f1917), eval(f1918), eval(f1919), eval(f1920),
  
  eval(f201), eval(f202), eval(f203), eval(f204), eval(f205),
  eval(f206), eval(f207), eval(f208), eval(f209), eval(f2010),
  eval(f2011), eval(f2012), eval(f2013), eval(f2014), eval(f2015),
  eval(f2016), eval(f2017), eval(f2018), eval(f2019), eval(f2020)
), nrow = 20, byrow = TRUE))

v = with(NGMParams, matrix(c(
  eval(v11),  eval(v12),  eval(v13),  eval(v14),  eval(v15),
  eval(v16),  eval(v17),  eval(v18),  eval(v19),  eval(v110),
  eval(v1_11), eval(v1_12), eval(v1_13), eval(v1_14), eval(v1_15),
  eval(v1_16), eval(v1_17), eval(v1_18), eval(v1_19), eval(v120),
  
  eval(v21),  eval(v22),  eval(v23),  eval(v24),  eval(v25),
  eval(v26),  eval(v27),  eval(v28),  eval(v29),  eval(v210),
  eval(v211), eval(v212), eval(v213), eval(v214), eval(v215),
  eval(v216), eval(v217), eval(v218), eval(v219), eval(v220),
  
  eval(v31),  eval(v32),  eval(v33),  eval(v34),  eval(v35),
  eval(v36),  eval(v37),  eval(v38),  eval(v39),  eval(v310),
  eval(v311), eval(v312), eval(v313), eval(v314), eval(v315),
  eval(v316), eval(v317), eval(v318), eval(v319), eval(v320),
  
  eval(v41),  eval(v42),  eval(v43),  eval(v44),  eval(v45),
  eval(v46),  eval(v47),  eval(v48),  eval(v49),  eval(v410),
  eval(v411), eval(v412), eval(v413), eval(v414), eval(v415),
  eval(v416), eval(v417), eval(v418), eval(v419), eval(v420),
  
  eval(v51),  eval(v52),  eval(v53),  eval(v54),  eval(v55),
  eval(v56),  eval(v57),  eval(v58),  eval(v59),  eval(v510),
  eval(v511), eval(v512), eval(v513), eval(v514), eval(v515),
  eval(v516), eval(v517), eval(v518), eval(v519), eval(v520),
  
  eval(v61),  eval(v62),  eval(v63),  eval(v64),  eval(v65),
  eval(v66),  eval(v67),  eval(v68),  eval(v69),  eval(v610),
  eval(v611), eval(v612), eval(v613), eval(v614), eval(v615),
  eval(v616), eval(v617), eval(v618), eval(v619), eval(v620),
  
  eval(v71),  eval(v72),  eval(v73),  eval(v74),  eval(v75),
  eval(v76),  eval(v77),  eval(v78),  eval(v79),  eval(v710),
  eval(v711), eval(v712), eval(v713), eval(v714), eval(v715),
  eval(v716), eval(v717), eval(v718), eval(v719), eval(v720),
  
  eval(v81),  eval(v82),  eval(v83),  eval(v84),  eval(v85),
  eval(v86),  eval(v87),  eval(v88),  eval(v89),  eval(v810),
  eval(v811), eval(v812), eval(v813), eval(v814), eval(v815),
  eval(v816), eval(v817), eval(v818), eval(v819), eval(v820),
  
  eval(v91),  eval(v92),  eval(v93),  eval(v94),  eval(v95),
  eval(v96),  eval(v97),  eval(v98),  eval(v99),  eval(v910),
  eval(v911), eval(v912), eval(v913), eval(v914), eval(v915),
  eval(v916), eval(v917), eval(v918), eval(v919), eval(v920),
  
  eval(v101), eval(v102), eval(v103), eval(v104), eval(v105),
  eval(v106), eval(v107), eval(v108), eval(v109), eval(v1010),
  eval(v1011), eval(v1012), eval(v1013), eval(v1014), eval(v1015),
  eval(v1016), eval(v1017), eval(v1018), eval(v1019), eval(v1020),
  
  eval(v111), eval(v112), eval(v113), eval(v114), eval(v115),
  eval(v116), eval(v117), eval(v118), eval(v119), eval(v1110),
  eval(v1111), eval(v1112), eval(v1113), eval(v1114), eval(v1115),
  eval(v1116), eval(v1117), eval(v1118), eval(v1119), eval(v1120),
  
  eval(v121), eval(v122), eval(v123), eval(v124), eval(v125),
  eval(v126), eval(v127), eval(v128), eval(v129), eval(v1210),
  eval(v1211), eval(v1212), eval(v1213), eval(v1214), eval(v1215),
  eval(v1216), eval(v1217), eval(v1218), eval(v1219), eval(v1220),
  
  eval(v131), eval(v132), eval(v133), eval(v134), eval(v135),
  eval(v136), eval(v137), eval(v138), eval(v139), eval(v1310),
  eval(v1311), eval(v1312), eval(v1313), eval(v1314), eval(v1315),
  eval(v1316), eval(v1317), eval(v1318), eval(v1319), eval(v1320),
  
  eval(v141), eval(v142), eval(v143), eval(v144), eval(v145),
  eval(v146), eval(v147), eval(v148), eval(v149), eval(v1410),
  eval(v1411), eval(v1412), eval(v1413), eval(v1414), eval(v1415),
  eval(v1416), eval(v1417), eval(v1418), eval(v1419), eval(v1420),
  
  eval(v151), eval(v152), eval(v153), eval(v154), eval(v155),
  eval(v156), eval(v157), eval(v158), eval(v159), eval(v1510),
  eval(v1511), eval(v1512), eval(v1513), eval(v1514), eval(v1515),
  eval(v1516), eval(v1517), eval(v1518), eval(v1519), eval(v1520),
  
  eval(v161), eval(v162), eval(v163), eval(v164), eval(v165),
  eval(v166), eval(v167), eval(v168), eval(v169), eval(v1610),
  eval(v1611), eval(v1612), eval(v1613), eval(v1614), eval(v1615),
  eval(v1616), eval(v1617), eval(v1618), eval(v1619), eval(v1620),
  
  eval(v171), eval(v172), eval(v173), eval(v174), eval(v175),
  eval(v176), eval(v177), eval(v178), eval(v179), eval(v1710),
  eval(v1711), eval(v1712), eval(v1713), eval(v1714), eval(v1715),
  eval(v1716), eval(v1717), eval(v1718), eval(v1719), eval(v1720),
  
  eval(v181), eval(v182), eval(v183), eval(v184), eval(v185),
  eval(v186), eval(v187), eval(v188), eval(v189), eval(v1810),
  eval(v1811), eval(v1812), eval(v1813), eval(v1814), eval(v1815),
  eval(v1816), eval(v1817), eval(v1818), eval(v1819), eval(v1820),
  
  eval(v191), eval(v192), eval(v193), eval(v194), eval(v195),
  eval(v196), eval(v197), eval(v198), eval(v199), eval(v1910),
  eval(v1911), eval(v1912), eval(v1913), eval(v1914), eval(v1915),
  eval(v1916), eval(v1917), eval(v1918), eval(v1919), eval(v1920),
  
  eval(v201), eval(v202), eval(v203), eval(v204), eval(v205),
  eval(v206), eval(v207), eval(v208), eval(v209), eval(v2010),
  eval(v2011), eval(v2012), eval(v2013), eval(v2014), eval(v2015),
  eval(v2016), eval(v2017), eval(v2018), eval(v2019), eval(v2020)
), nrow = 20, byrow = TRUE))

max(eigen(f %*% solve(v))$values)


#R0 is 1.171152 for standard params (1.586862 at mixing shift)
#R0 is 1.46394 for 25% increase (1.983577 at mixing shift)
#R0 is 1.756728 for 50% increase (2.380292 at mixing shift)
#R0 is 2.342304 for 100% increase (3.173723 at mixing shift)



############### Sensitivity Analysis ################

#Increase in Sensitivity 
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_m_l = pmin(sensitivity_m_l + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}


# Extracting the Treatment
Treatment_sen_l <- lapply(results, function(x) x[c(5,6,11,12,17,18,23,24,27,28,29),]) 


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_l[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 500),
        xlab = "Time", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_l[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")

#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_l[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_l[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")

#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_l[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 500),
        xlab = "Time", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_l[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")

#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_l[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_l[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")

#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_l[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_l[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")

#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_l[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 40000),
        xlab = "Time", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_l[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")

#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_l[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 2000),
        xlab = "Time", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_l[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")

#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_l[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 40000),
        xlab = "Time", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_l[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)

legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")
# 
# #Prevalence low
# matplot(time_sen, Treatment_sen[[1]][9,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
#         xlim = c(0, 50000), ylim = c(0, 1),
#         xlab = "Time", ylab = "Prevalence")
# matlines(time_sen, Treatment_sen[[2]][9,], col = cols_sen_P[["P2"]], lty = 1)
# matlines(time_sen, Treatment_sen[[3]][9,], col = cols_sen_P[["P3"]], lty = 1)
# matlines(time_sen, Treatment_sen[[4]][9,], col = cols_sen_P[["P4"]], lty = 1)
# matlines(time_sen, Treatment_sen[[5]][9,], col = cols_sen_P[["P5"]], lty = 1)
# matlines(time_sen, Treatment_sen[[6]][9,], col = cols_sen_P[["P6"]], lty = 1)
# legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")
# 
# #prevalence high
# matplot(time_sen, Treatment_sen[[1]][10,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
#         xlim = c(0, 50000), ylim = c(0, 1),
#         xlab = "Time", ylab = "Prevalence")
# matlines(time_sen, Treatment_sen[[2]][10,], col = cols_sen_P[["P2"]], lty = 1)
# matlines(time_sen, Treatment_sen[[3]][10,], col = cols_sen_P[["P3"]], lty = 1)
# matlines(time_sen, Treatment_sen[[4]][10,], col = cols_sen_P[["P4"]], lty = 1)
# matlines(time_sen, Treatment_sen[[5]][10,], col = cols_sen_P[["P5"]], lty = 1)
# matlines(time_sen, Treatment_sen[[6]][10,], col = cols_sen_P[["P6"]], lty = 1)
# legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")
# 
# #prevalence total
# matplot(time_sen, Treatment_sen[[1]][11,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
#         xlim = c(0, 50000), ylim = c(0, .1),
#         xlab = "Time", ylab = "Prevalence",
#         main = "Sensitivity Analysis: Prevalence estimate as Screening Specificity Increases")
# matlines(time_sen, Treatment_sen[[2]][11,], col = cols_sen_P[["P2"]], lty = 1)
# matlines(time_sen, Treatment_sen[[3]][11,], col = cols_sen_P[["P3"]], lty = 1)
# matlines(time_sen, Treatment_sen[[4]][11,], col = cols_sen_P[["P4"]], lty = 1)
# matlines(time_sen, Treatment_sen[[5]][11,], col = cols_sen_P[["P5"]], lty = 1)
# matlines(time_sen, Treatment_sen[[6]][11,], col = cols_sen_P[["P6"]], lty = 1)
# legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")

############################## Graphs Final ###################################
par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_l[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_l[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_l[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0,1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_l[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


legend(x = grconvertX(-.3, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)


########################################## MISTREATMENT

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_l[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_l[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_l[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_l[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)
############################## gender swap ###################################

#Increase in Sensitivity 
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}


# Extracting the Treatment
Treatment_sen_l <- lapply(results, function(x) x[c(5,6,11,12,17,18,23,24,27,28,29),]) 


par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_l[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_l[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_l[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0,1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_l[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


legend(x = grconvertX(-.3, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)


########################################## MISTREATMENT

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_l[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_l[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_l[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_l[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_l[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_l[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_l[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = .7)



############################## Graphs Final PT2 ###################################
for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_m_h = pmin(sensitivity_m_h + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}

# Extracting the Treatment
Treatment_sen_h <- lapply(results, function(x) x[c(5,6,11,12,17,18,23,24,27,28,29),]) 

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_h[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_h[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_h[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_h[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)



########################################## MISTREATMENT

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_h[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_h[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_h[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_h[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)

############################## gender swap ###################################
for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}

# Extracting the Treatment
Treatment_sen_h <- lapply(results, function(x) x[c(5,6,11,12,17,18,23,24,27,28,29),]) 

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_h[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_h[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_h[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_h[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = .7)



########################################## MISTREATMENT

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_h[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_h[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_h[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_h[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_h[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_h[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_h[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = .7)



############################## Graphs Final (BOTH) ###################################

#Increase in Sensitivity 
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99),
           sensitivity_m_h = pmin(sensitivity_m_h + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}


# Extracting the Treatment
Treatment_sen_B_H <- lapply(results, function(x) x[c(5,6,11,12,17,18,23,24,27,28,29),]) 

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_B_H[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_B_H[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_B_H[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_B_H[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_B_H[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0,1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_B_H[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_B_H[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_B_H[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


legend(x = grconvertX(-.3, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)


########################################## MISTREATMENT

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_B_H[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_B_H[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_B_H[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_B_H[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_B_H[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_B_H[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_B_H[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_B_H[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_H[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)



############################## Sen_B_L ###################################
#Increase in Sensitivity 
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99),
           sensitivity_m_l = pmin(sensitivity_m_l + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator_v3(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}


# Extracting the Treatment
Treatment_sen_B_L <- lapply(results, function(x) x[c(5,6,11,12,17,18,23,24,27,28,29),]) 



par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_B_L[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_B_L[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_B_L[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_B_L[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment low
matplot(time_sen, Treatment_sen_B_L[[1]][5,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0,1700),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_B_L[[2]][5,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][5,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][5,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][5,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][5,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][5,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][5,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][5,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][5,], col = cols_sen_T[["T10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Treatment high
matplot(time_sen, Treatment_sen_B_L[[1]][7,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 1700),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_B_L[[2]][7,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][7,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][7,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][7,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][7,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][7,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][7,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][7,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][7,], col = cols_sen_T[["T10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


legend(x = grconvertX(-.3, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = 0.7)


########################################## MISTREATMENT

par(
  mfrow = c(2,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)


#female compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_B_L[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Women)")
matlines(time_sen, Treatment_sen_B_L[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
mtext("A", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#female compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_B_L[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Women)")
matlines(time_sen, Treatment_sen_B_L[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
mtext("B", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment low
matplot(time_sen, Treatment_sen_B_L[[1]][6,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (Low-Risk Men)")
matlines(time_sen, Treatment_sen_B_L[[2]][6,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][6,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][6,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][6,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][6,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][6,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][6,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][6,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][6,], col = cols_sen_W[["W10"]], lty = 1)
mtext("C", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)


#male compartment zoomed in on Mistreatment high
matplot(time_sen, Treatment_sen_B_L[[1]][8,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 10000),
        xlab = "Time", ylab = "Screening Population (High-Risk Men)")
matlines(time_sen, Treatment_sen_B_L[[2]][8,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[3]][8,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[4]][8,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[5]][8,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[6]][8,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[7]][8,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[8]][8,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[9]][8,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B_L[[10]][8,], col = cols_sen_W[["W10"]], lty = 1)
mtext("D", side = 3, adj = 0, font = 2, cex = 1.2, line = 0.3)

legend(x = grconvertX(-.35, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5, cex = .7)

############################## Graphs Final PT3 ###################################

########################################### Sen Increase male low

Sen_increase_male <- seq(0, 2, 0.01)
results_male <- vector("list", length(Sen_increase_male))
results2_male <- vector("list", length(Sen_increase_male))

for (j in seq_along(Sen_increase_male)) {
  i <- Sen_increase_male[j]
  
  Screening_male <- LHS_params_final %>% 
    mutate(sensitivity_m_l = pmin(sensitivity_m_l + i, .99))
  
  params_male <- as.list(Screening_male)
  sys_male <- dust_system_create(gono_model_generator_v3(), params_male, n_particles = 10)
  dust_system_set_state_initial(sys_male)
  time_sen_male <- seq(0, 10000, by = 100 )
  y_sen_male <- dust_system_simulate(sys_male, time_sen_male)
  y_sen_mean_male <- apply(y_sen_male, c(1, 3), mean)
  
  results_male[[j]] <- y_sen_mean_male
  results2_male[[j]] <- params_male
}

Treatment_sen_org_male <- lapply(results_male, function(x) x[29,]) 
Treatment_sen_prev_org_male <- sapply(Treatment_sen_org_male, function(mat) mat[101])
Treatment_sen_prev_df1_male_l <- data.frame(Prevalence = Treatment_sen_prev_org_male, id = 1:201)

R0_increase_male <- c(.25,.5,1)
results3_male <- vector("list", length(R0_increase_male))
results4_male <- vector("list", length(R0_increase_male))

for (z in seq_along(R0_increase_male)) {
  
  y <- R0_increase_male[z]
  
  LHS_params_final_new_male <- LHS_params_final %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )
  
  
  Sen_increase_male <- seq(0, 2, 0.01)
  results_male <- vector("list", length(Sen_increase_male))
  results2_male <- vector("list", length(Sen_increase_male))
  
  for (j in seq_along(Sen_increase_male)) {
    i <- Sen_increase_male[j]
    
    Screening_male <- LHS_params_final_new_male %>% 
      mutate(sensitivity_m_l = pmin(sensitivity_m_l + i, .99))
    
    params_male <- as.list(Screening_male)
    sys_male <- dust_system_create(gono_model_generator_v3(), params_male, n_particles = 10)
    dust_system_set_state_initial(sys_male)
    time_sen_male <- seq(0, 10000, by = 100 )
    y_sen_male <- dust_system_simulate(sys_male, time_sen_male)
    y_sen_mean_male <- apply(y_sen_male, c(1, 3), mean)
    
    results_male[[j]] <- y_sen_mean_male
    results2_male[[j]] <- params_male
  }
  
  results3_male[[z]] <- results_male
  results4_male[[z]] <- results2_male
}

Treatment_sen_male <- lapply(results3_male, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_male <- lapply(Treatment_sen_male, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_male_l <- data.frame(Prevalence_R02 = Treatment_sen_prev_male[[1]], id = 1:201)
Treatment_sen_prev_df3_male_l <- data.frame(Prevalence_R03 = Treatment_sen_prev_male[[2]], id = 1:201)
Treatment_sen_prev_df4_male_l <- data.frame(Prevalence_R04 = Treatment_sen_prev_male[[3]], id = 1:201)

for (j in seq_along(Sen_increase_male)) {
  i <- Sen_increase_male[j]
  
  Screening_male <- LHS_params_final %>% 
    mutate(sensitivity_m_l = pmin(sensitivity_m_l + i, .99)) %>% 
    select(sensitivity_m_l)
  
  results_male[[j]] <- Screening_male
}
results_comb_male_l <- do.call(rbind, results_male)
results_comb_male_l$id <- 1:201
results_comb_male_l <- left_join(results_comb_male_l, Treatment_sen_prev_df1_male_l, by = "id")
results_comb_male_l <- left_join(results_comb_male_l, Treatment_sen_prev_df2_male_l, by = "id")
results_comb_male_l <- left_join(results_comb_male_l, Treatment_sen_prev_df3_male_l, by = "id")
results_comb_male_l <- left_join(results_comb_male_l, Treatment_sen_prev_df4_male_l, by = "id")
results_comb_male_l$sen_increase <- seq(0, 2, 0.01)

results_comb_long_male_l <- results_comb_male_l %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_male_l, aes(x = sen_increase,
                                     y = Prevalence,
                                     color = Scenario)) +
  geom_line() +
  labs(
    title = "Equilibrium Prevalence vs Sensitivity Increase (% increase)",
    x = "Sensitivity Increase (%)",
    y = "Prevalence",
    color = "R0 Scenario"
  ) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) 
########################################### Sen Increase male high
Sen_increase_male <- seq(0, 2, 0.01)
results_male <- vector("list", length(Sen_increase_male))
results2_male <- vector("list", length(Sen_increase_male))

for (j in seq_along(Sen_increase_male)) {
  i <- Sen_increase_male[j]
  
  Screening_male <- LHS_params_final %>% 
    mutate(sensitivity_m_h = pmin(sensitivity_m_h + i, .99))
  
  params_male <- as.list(Screening_male)
  sys_male <- dust_system_create(gono_model_generator_v3(), params_male, n_particles = 10)
  dust_system_set_state_initial(sys_male)
  time_sen_male <- seq(0, 10000, by = 100 )
  y_sen_male <- dust_system_simulate(sys_male, time_sen_male)
  y_sen_mean_male <- apply(y_sen_male, c(1, 3), mean)
  
  results_male[[j]] <- y_sen_mean_male
  results2_male[[j]] <- params_male
}

Treatment_sen_org_male <- lapply(results_male, function(x) x[29,]) 
Treatment_sen_prev_org_male <- sapply(Treatment_sen_org_male, function(mat) mat[101])
Treatment_sen_prev_df1_male_h <- data.frame(Prevalence = Treatment_sen_prev_org_male, id = 1:201)

R0_increase_male <- c(.25,.5,1)
results3_male <- vector("list", length(R0_increase_male))
results4_male <- vector("list", length(R0_increase_male))

for (z in seq_along(R0_increase_male)) {
  
  y <- R0_increase_male[z]
  
  LHS_params_final_new_male <- LHS_params_final %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )
  
  
  Sen_increase_male <- seq(0, 2, 0.01)
  results_male <- vector("list", length(Sen_increase_male))
  results2_male <- vector("list", length(Sen_increase_male))
  
  for (j in seq_along(Sen_increase_male)) {
    i <- Sen_increase_male[j]
    
    Screening_male <- LHS_params_final_new_male %>% 
      mutate(sensitivity_m_h = pmin(sensitivity_m_h + i, .99))
    
    params_male <- as.list(Screening_male)
    sys_male <- dust_system_create(gono_model_generator_v3(), params_male, n_particles = 10)
    dust_system_set_state_initial(sys_male)
    time_sen_male <- seq(0, 10000, by = 100 )
    y_sen_male <- dust_system_simulate(sys_male, time_sen_male)
    y_sen_mean_male <- apply(y_sen_male, c(1, 3), mean)
    
    results_male[[j]] <- y_sen_mean_male
    results2_male[[j]] <- params_male
  }
  
  results3_male[[z]] <- results_male
  results4_male[[z]] <- results2_male
}

Treatment_sen_male <- lapply(results3_male, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_male <- lapply(Treatment_sen_male, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_male_h <- data.frame(Prevalence_R02 = Treatment_sen_prev_male[[1]], id = 1:201)
Treatment_sen_prev_df3_male_h <- data.frame(Prevalence_R03 = Treatment_sen_prev_male[[2]], id = 1:201)
Treatment_sen_prev_df4_male_h <- data.frame(Prevalence_R04 = Treatment_sen_prev_male[[3]], id = 1:201)

for (j in seq_along(Sen_increase_male)) {
  i <- Sen_increase_male[j]
  
  Screening_male <- LHS_params_final %>% 
    mutate(sensitivity_m_h = pmin(sensitivity_m_h + i, .99)) %>% 
    select(sensitivity_m_h)
  
  results_male[[j]] <- Screening_male
}

results_comb_male_h <- do.call(rbind, results_male)
results_comb_male_h$id <- 1:201
results_comb_male_h <- left_join(results_comb_male_h, Treatment_sen_prev_df1_male_h, by = "id")
results_comb_male_h <- left_join(results_comb_male_h, Treatment_sen_prev_df2_male_h, by = "id")
results_comb_male_h <- left_join(results_comb_male_h, Treatment_sen_prev_df3_male_h, by = "id")
results_comb_male_h <- left_join(results_comb_male_h, Treatment_sen_prev_df4_male_h, by = "id")
results_comb_male_h$sen_increase <- seq(0, 2, 0.01)

results_comb_long_male_h <- results_comb_male_h %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_male_h, aes(x = sen_increase,
                                     y = Prevalence,
                                     color = Scenario)) +
  geom_line() +
  labs(
    title = "Equilibrium Prevalence vs Sensitivity Increase (% increase)",
    x = "Sensitivity Increase (%)",
    y = "Prevalence",
    color = "R0 Scenario"
  ) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) 

View(results_comb_long_male_h)
###############################Mixing Shift################################################

LHS_params_final_mixing <- LHS_params_final %>%
  mutate(
    tau_h = tau_h + (.55 * tau_h),
    tau_l = tau_l + (1.5 * tau_l)
    
  )

########################################### Sen Increase male low
Sen_increase_mixing <- seq(0, 2, 0.01)
results_mixing_male <- vector("list", length(Sen_increase_mixing))
results2_mixing_male <- vector("list", length(Sen_increase_mixing))

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing_male <- LHS_params_final_mixing %>% 
    mutate(sensitivity_m_l = pmin(sensitivity_m_l + i, .99))
  
  params_mixing_male <- as.list(Screening_mixing_male)
  sys_mixing_male <- dust_system_create(gono_model_generator_v3(), params_mixing_male, n_particles = 10)
  dust_system_set_state_initial(sys_mixing_male)
  time_sen_mixing <- seq(0, 10000, by = 100 )
  y_sen_mixing_male <- dust_system_simulate(sys_mixing_male, time_sen_mixing)
  y_sen_mean_mixing_male <- apply(y_sen_mixing_male, c(1, 3), mean)
  
  results_mixing_male[[j]] <- y_sen_mean_mixing_male
  results2_mixing_male[[j]] <- params_mixing_male
}

Treatment_sen_org_mixing_male <- lapply(results_mixing_male, function(x) x[29,]) 
Treatment_sen_prev_org_mixing_male <- sapply(Treatment_sen_org_mixing_male, function(mat) mat[101])
Treatment_sen_prev_df1_mixing_male_l <- data.frame(Prevalence = Treatment_sen_prev_org_mixing_male, id = 1:201)

R0_increase_mixing <- c(.25,.5,1)
results3_mixing_male <- vector("list", length(R0_increase_mixing))
results4_mixing_male <- vector("list", length(R0_increase_mixing))

for (z in seq_along(R0_increase_mixing)) {
  
  y <- R0_increase_mixing[z]
  
  LHS_params_final_new_mixing <- LHS_params_final_mixing %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )
  
  Sen_increase_mixing <- seq(0, 2, 0.01)
  results_mixing_male <- vector("list", length(Sen_increase_mixing))
  results2_mixing_male <- vector("list", length(Sen_increase_mixing))
  
  for (j in seq_along(Sen_increase_mixing)) {
    i <- Sen_increase_mixing[j]
    
    Screening_mixing_male <- LHS_params_final_new_mixing %>% 
      mutate(sensitivity_m_l = pmin(sensitivity_m_l + i, .99))
    
    params_mixing_male <- as.list(Screening_mixing_male)
    sys_mixing_male <- dust_system_create(gono_model_generator_v3(), params_mixing_male, n_particles = 10)
    dust_system_set_state_initial(sys_mixing_male)
    time_sen_mixing <- seq(0, 10000, by = 100 )
    y_sen_mixing_male <- dust_system_simulate(sys_mixing_male, time_sen_mixing)
    y_sen_mean_mixing_male <- apply(y_sen_mixing_male, c(1, 3), mean)
    
    results_mixing_male[[j]] <- y_sen_mean_mixing_male
    results2_mixing_male[[j]] <- params_mixing_male 
  }
  
  results3_mixing_male[[z]] <- results_mixing_male
  results4_mixing_male[[z]] <- results2_mixing_male
}

Treatment_sen_mixing_male <- lapply(results3_mixing_male, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_mixing_male <- lapply(Treatment_sen_mixing_male, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_mixing_male_l <- data.frame(Prevalence_R02 = Treatment_sen_prev_mixing_male[[1]], id = 1:201)
Treatment_sen_prev_df3_mixing_male_l <- data.frame(Prevalence_R03 = Treatment_sen_prev_mixing_male[[2]], id = 1:201)
Treatment_sen_prev_df4_mixing_male_l <- data.frame(Prevalence_R04 = Treatment_sen_prev_mixing_male[[3]], id = 1:201)

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing <- LHS_params_final_mixing %>% 
    mutate(
      sensitivity_m_l = pmin(sensitivity_m_l + i, .99)) %>% 
    select(sensitivity_m_l)
  
  results_mixing_male[[j]] <- Screening_mixing
}

results_comb_mixing_male_l <- do.call(rbind, results_mixing_male)
results_comb_mixing_male_l$id <- 1:201
results_comb_mixing_male_l <- left_join(results_comb_mixing_male_l, Treatment_sen_prev_df1_mixing_male_l, by = "id")
results_comb_mixing_male_l <- left_join(results_comb_mixing_male_l, Treatment_sen_prev_df2_mixing_male_l, by = "id")
results_comb_mixing_male_l <- left_join(results_comb_mixing_male_l, Treatment_sen_prev_df3_mixing_male_l, by = "id")
results_comb_mixing_male_l <- left_join(results_comb_mixing_male_l, Treatment_sen_prev_df4_mixing_male_l, by = "id")
results_comb_mixing_male_l$sen_increase <- seq(0, 2, 0.01)

results_comb_long_mixing_male_l <- results_comb_mixing_male_l %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_mixing_male_l$Tau_h <- "40%"
results_comb_long_male_l$Tau_h <- "20%"



results_comb_long_mixing_male_l <- results_comb_long_mixing_male_l %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_male_l <- results_comb_long_male_l %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)



results_comb_both_mixing_male_l <- bind_rows(results_comb_long_mixing_male_l, results_comb_long_male_l)
results_comb_both_mixing_male_l$Tau_h <- factor(results_comb_both_mixing_male_l$Tau_h, levels = c("37% L; 59% H", "91% L; 91% H"))



Eq_Sen_Male_l   <-         ggplot(results_comb_both_mixing_male_l,
                                  aes(x = sensitivity_m_l,
                                      y = percent_change_prev,
                                      color = Scenario,
                                      linetype = Tau_h)) +
  ylim(-1,0) +
  geom_line(linewidth = .6) +
  facet_wrap(~ Tau_h, ncol = 1) +
  labs(
    x = "Male Sensitivity",
    y = "Percent Prevalence Decrease",
  ) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) +
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

Eq_Sen_Male_l <- Eq_Sen_Male_l +
  theme(legend.position = "none")

########################################### Sen Increase male high
Sen_increase_mixing <- seq(0, 2, 0.01)
results_mixing_male <- vector("list", length(Sen_increase_mixing))
results2_mixing_male <- vector("list", length(Sen_increase_mixing))

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing_male <- LHS_params_final_mixing %>% 
    mutate(sensitivity_m_h = pmin(sensitivity_m_h + i, .99))
  
  params_mixing_male <- as.list(Screening_mixing_male)
  sys_mixing_male <- dust_system_create(gono_model_generator_v3(), params_mixing_male, n_particles = 10)
  dust_system_set_state_initial(sys_mixing_male)
  time_sen_mixing <- seq(0, 10000, by = 100 )
  y_sen_mixing_male <- dust_system_simulate(sys_mixing_male, time_sen_mixing)
  y_sen_mean_mixing_male <- apply(y_sen_mixing_male, c(1, 3), mean)
  
  results_mixing_male[[j]] <- y_sen_mean_mixing_male
  results2_mixing_male[[j]] <- params_mixing_male
}

Treatment_sen_org_mixing_male <- lapply(results_mixing_male, function(x) x[29,]) 
Treatment_sen_prev_org_mixing_male <- sapply(Treatment_sen_org_mixing_male, function(mat) mat[101])
Treatment_sen_prev_df1_mixing_male_h <- data.frame(Prevalence = Treatment_sen_prev_org_mixing_male, id = 1:201)

R0_increase_mixing <- c(.25,.5,1)
results3_mixing_male <- vector("list", length(R0_increase_mixing))
results4_mixing_male <- vector("list", length(R0_increase_mixing))

for (z in seq_along(R0_increase_mixing)) {
  
  y <- R0_increase_mixing[z]
  
  LHS_params_final_new_mixing <- LHS_params_final_mixing %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )
  
  Sen_increase_mixing <- seq(0, 2, 0.01)
  results_mixing_male <- vector("list", length(Sen_increase_mixing))
  results2_mixing_male <- vector("list", length(Sen_increase_mixing))
  
  for (j in seq_along(Sen_increase_mixing)) {
    i <- Sen_increase_mixing[j]
    
    Screening_mixing_male <- LHS_params_final_new_mixing %>% 
      mutate(sensitivity_m_h = pmin(sensitivity_m_h + i, .99))
    
    params_mixing_male <- as.list(Screening_mixing_male)
    sys_mixing_male <- dust_system_create(gono_model_generator_v3(), params_mixing_male, n_particles = 10)
    dust_system_set_state_initial(sys_mixing_male)
    time_sen_mixing <- seq(0, 10000, by = 100 )
    y_sen_mixing_male <- dust_system_simulate(sys_mixing_male, time_sen_mixing)
    y_sen_mean_mixing_male <- apply(y_sen_mixing_male, c(1, 3), mean)
    
    results_mixing_male[[j]] <- y_sen_mean_mixing_male
    results2_mixing_male[[j]] <- params_mixing_male 
  }
  
  results3_mixing_male[[z]] <- results_mixing_male
  results4_mixing_male[[z]] <- results2_mixing_male
}

Treatment_sen_mixing_male <- lapply(results3_mixing_male, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_mixing_male <- lapply(Treatment_sen_mixing_male, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_mixing_male_h <- data.frame(Prevalence_R02 = Treatment_sen_prev_mixing_male[[1]], id = 1:201)
Treatment_sen_prev_df3_mixing_male_h <- data.frame(Prevalence_R03 = Treatment_sen_prev_mixing_male[[2]], id = 1:201)
Treatment_sen_prev_df4_mixing_male_h <- data.frame(Prevalence_R04 = Treatment_sen_prev_mixing_male[[3]], id = 1:201)

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing <- LHS_params_final_mixing %>% 
    mutate(
      sensitivity_m_h = pmin(sensitivity_m_h + i, .99)) %>% 
    select(sensitivity_m_h)
  
  results_mixing_male[[j]] <- Screening_mixing
}

results_comb_mixing_male_h <- do.call(rbind, results_mixing_male)
results_comb_mixing_male_h$id <- 1:201
results_comb_mixing_male_h <- left_join(results_comb_mixing_male_h, Treatment_sen_prev_df1_mixing_male_h, by = "id")
results_comb_mixing_male_h <- left_join(results_comb_mixing_male_h, Treatment_sen_prev_df2_mixing_male_h, by = "id")
results_comb_mixing_male_h <- left_join(results_comb_mixing_male_h, Treatment_sen_prev_df3_mixing_male_h, by = "id")
results_comb_mixing_male_h <- left_join(results_comb_mixing_male_h, Treatment_sen_prev_df4_mixing_male_h, by = "id")
results_comb_mixing_male_h$sen_increase <- seq(0, 2, 0.01)

results_comb_long_mixing_male_h <- results_comb_mixing_male_h %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_mixing_male_h$Tau_h <- "40%" #83%
results_comb_long_male_h$Tau_h <- "20%" #98%

results_comb_long_mixing_male_h <- results_comb_long_mixing_male_h %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_male_h <- results_comb_long_male_h %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)


results_comb_both_mixing_male_h <- bind_rows(results_comb_long_mixing_male_h, results_comb_long_male_h)
results_comb_both_mixing_male_h$Tau_h <- factor(results_comb_both_mixing_male_h$Tau_h, levels = c("37% L; 59% H", "91% L; 91% H"))

results_comb_both_mixing_male_h <-results_comb_both_mixing_male_h %>% 
  mutate(Scenario = case_when(
    Scenario == "Prevalence"      ~ "1.17 (1.59 at mixing shift)",
    Scenario == "Prevalence_R02"  ~ "1.46 (1.98 at mixing shift)",
    Scenario == "Prevalence_R03"  ~ "1.76 (2.38 at mixing shift)",
    Scenario == "Prevalence_R04"  ~ "2.34 (3.17 at mixing shift)",
    TRUE ~ Scenario
  ))

#R0 is 1.171152 for standard params (1.586862 at mixing shift)
#R0 is 1.46394 for 25% increase (1.983577 at mixing shift)
#R0 is 1.756728 for 50% increase (2.380292 at mixing shift)
#R0 is 2.342304 for 100% increase (3.173723 at mixing shift)


Eq_Sen_Male_h   <-         ggplot(results_comb_both_mixing_male_h,
                                  aes(x = sensitivity_m_h,
                                      y = percent_change_prev,
                                      color = Scenario,
                                      linetype = Tau_h)) +
  geom_line(linewidth = .6) +
  facet_wrap(~ Tau_h, ncol = 1) +
  labs(
    x = "Male Sensitivity",
    y = "Percent Prevalence Decrease",
    color = "R0 Value",
    linetype = "% of High Risk Individuals Mixing"
    
  ) +
  ylim(-1,0) + 
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) +
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

legend <- get_legend(
  Eq_Sen_Male_h + 
    theme(legend.position = "bottom",
          legend.direction = "vertical", 
          legend.box = "horizontal",           
          legend.key.size = unit(0.4, "cm"), 
          legend.text = element_text(size = 7),  
          legend.title = element_text(size = 11)) 
)

Eq_Sen_Male_h <- Eq_Sen_Male_h +
  theme(legend.position = "none")
Eq_Sen_Male_l <- Eq_Sen_Male_l +
  theme(legend.position = "none")

################ Creating Graph plots ########################

###GGPLOT

gridplot <- plot_grid(Eq_Sen_Male_l, Eq_Sen_Male_h,
                      ncol = 2,
                      labels = c("A", "B"),
                      label_x = 0.02,
                      label_y = 0.98,
                      label_size = 8,
                      align = "v",
                      axis = "lr")


#grid.arrange (grid extra Package)
#plot_grid (cow plot package)
#patchwork 

#R0 is 1.192048 for standard params (1.810967 at 24%)
#R0 is 1.49006 for 25% increase (2.263709 at 24%)
#R0 is 1.788071 for 50% increase (2.716451 at 24%)
#R0 is 2.384095 for 100% increase (3.621934 at 24%)

############################## Graphs Final PT4 ###################################

########################################### Sen Increase female low

Sen_increase_female <- seq(0, 2, 0.01)
results_female <- vector("list", length(Sen_increase_female))
results2_female <- vector("list", length(Sen_increase_female))

for (j in seq_along(Sen_increase_female)) {
  i <- Sen_increase_female[j]
  
  Screening_female <- LHS_params_final %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99))
  
  params_female <- as.list(Screening_female)
  sys_female <- dust_system_create(gono_model_generator_v3(), params_female, n_particles = 10)
  dust_system_set_state_initial(sys_female)
  time_sen_female <- seq(0, 10000, by = 100 )
  y_sen_female <- dust_system_simulate(sys_female, time_sen_female)
  y_sen_mean_female <- apply(y_sen_female, c(1, 3), mean)
  
  results_female[[j]] <- y_sen_mean_female
  results2_female[[j]] <- params_female
}

Treatment_sen_org_female <- lapply(results_female, function(x) x[29,]) 
Treatment_sen_prev_org_female <- sapply(Treatment_sen_org_female, function(mat) mat[101])
Treatment_sen_prev_df1_female_l <- data.frame(Prevalence = Treatment_sen_prev_org_female, id = 1:201)

R0_increase_female <- c(.25,.5,1)
results3_female <- vector("list", length(R0_increase_female))
results4_female <- vector("list", length(R0_increase_female))

for (z in seq_along(R0_increase_female)) {
  
  y <- R0_increase_female[z]
  
  LHS_params_final_new_female <- LHS_params_final %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )  
  Sen_increase_female <- seq(0, 2, 0.01)
  results_female <- vector("list", length(Sen_increase_female))
  results2_female <- vector("list", length(Sen_increase_female))
  
  for (j in seq_along(Sen_increase_female)) {
    i <- Sen_increase_female[j]
    
    Screening_female <- LHS_params_final_new_female %>% 
      mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99))
    
    params_female <- as.list(Screening_female)
    sys_female <- dust_system_create(gono_model_generator_v3(), params_female, n_particles = 10)
    dust_system_set_state_initial(sys_female)
    time_sen_female <- seq(0, 10000, by = 100 )
    y_sen_female <- dust_system_simulate(sys_female, time_sen_female)
    y_sen_mean_female <- apply(y_sen_female, c(1, 3), mean)
    
    results_female[[j]] <- y_sen_mean_female
    results2_female[[j]] <- params_female
  }
  
  results3_female[[z]] <- results_female
  results4_female[[z]] <- results2_female
}

Treatment_sen_female <- lapply(results3_female, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_female <- lapply(Treatment_sen_female, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_female_l <- data.frame(Prevalence_R02 = Treatment_sen_prev_female[[1]], id = 1:201)
Treatment_sen_prev_df3_female_l <- data.frame(Prevalence_R03 = Treatment_sen_prev_female[[2]], id = 1:201)
Treatment_sen_prev_df4_female_l <- data.frame(Prevalence_R04 = Treatment_sen_prev_female[[3]], id = 1:201)

for (j in seq_along(Sen_increase_female)) {
  i <- Sen_increase_female[j]
  
  Screening_female <- LHS_params_final %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99)) %>% 
    select(sensitivity_f_l)
  
  results_female[[j]] <- Screening_female
}
results_comb_female_l <- do.call(rbind, results_female)
results_comb_female_l$id <- 1:201
results_comb_female_l <- left_join(results_comb_female_l, Treatment_sen_prev_df1_female_l, by = "id")
results_comb_female_l <- left_join(results_comb_female_l, Treatment_sen_prev_df2_female_l, by = "id")
results_comb_female_l <- left_join(results_comb_female_l, Treatment_sen_prev_df3_female_l, by = "id")
results_comb_female_l <- left_join(results_comb_female_l, Treatment_sen_prev_df4_female_l, by = "id")
results_comb_female_l$sen_increase <- seq(0, 2, 0.01)

results_comb_long_female_l <- results_comb_female_l %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_female_l, aes(x = sen_increase,
                                       y = Prevalence,
                                       color = Scenario)) +
  geom_line() +
  labs(
    title = "Equilibrium Prevalence vs Sensitivity Increase (% increase)",
    x = "Sensitivity Increase (%)",
    y = "Prevalence",
    color = "R0 Scenario"
  ) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) +
  theme_minimal()

########################################### Sen Increase female high
Sen_increase_female <- seq(0, 2, 0.01)
results_female <- vector("list", length(Sen_increase_female))
results2_female <- vector("list", length(Sen_increase_female))

for (j in seq_along(Sen_increase_female)) {
  i <- Sen_increase_female[j]
  
  Screening_female <- LHS_params_final %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99))
  
  params_female <- as.list(Screening_female)
  sys_female <- dust_system_create(gono_model_generator_v3(), params_female, n_particles = 10)
  dust_system_set_state_initial(sys_female)
  time_sen_female <- seq(0, 10000, by = 100 )
  y_sen_female <- dust_system_simulate(sys_female, time_sen_female)
  y_sen_mean_female <- apply(y_sen_female, c(1, 3), mean)
  
  results_female[[j]] <- y_sen_mean_female
  results2_female[[j]] <- params_female
}

Treatment_sen_org_female <- lapply(results_female, function(x) x[29,]) 
Treatment_sen_prev_org_female <- sapply(Treatment_sen_org_female, function(mat) mat[101])
Treatment_sen_prev_df1_female_h <- data.frame(Prevalence = Treatment_sen_prev_org_female, id = 1:201)

R0_increase_female <- c(.25,.5,1)
results3_female <- vector("list", length(R0_increase_female))
results4_female <- vector("list", length(R0_increase_female))

for (z in seq_along(R0_increase_female)) {
  
  y <- R0_increase_female[z]
  
  LHS_params_final_new_female <- LHS_params_final %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )  
  Sen_increase_female <- seq(0, 2, 0.01)
  results_female <- vector("list", length(Sen_increase_female))
  results2_female <- vector("list", length(Sen_increase_female))
  
  for (j in seq_along(Sen_increase_female)) {
    i <- Sen_increase_female[j]
    
    Screening_female <- LHS_params_final_new_female %>% 
      mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99))
    
    params_female <- as.list(Screening_female)
    sys_female <- dust_system_create(gono_model_generator_v3(), params_female, n_particles = 10)
    dust_system_set_state_initial(sys_female)
    time_sen_female <- seq(0, 10000, by = 100 )
    y_sen_female <- dust_system_simulate(sys_female, time_sen_female)
    y_sen_mean_female <- apply(y_sen_female, c(1, 3), mean)
    
    results_female[[j]] <- y_sen_mean_female
    results2_female[[j]] <- params_female
  }
  
  results3_female[[z]] <- results_female
  results4_female[[z]] <- results2_female
}

Treatment_sen_female <- lapply(results3_female, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_female <- lapply(Treatment_sen_female, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_female_h <- data.frame(Prevalence_R02 = Treatment_sen_prev_female[[1]], id = 1:201)
Treatment_sen_prev_df3_female_h <- data.frame(Prevalence_R03 = Treatment_sen_prev_female[[2]], id = 1:201)
Treatment_sen_prev_df4_female_h <- data.frame(Prevalence_R04 = Treatment_sen_prev_female[[3]], id = 1:201)

for (j in seq_along(Sen_increase_female)) {
  i <- Sen_increase_female[j]
  
  Screening_female <- LHS_params_final %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99)) %>% 
    select(sensitivity_f_h)
  
  results_female[[j]] <- Screening_female
}

results_comb_female_h <- do.call(rbind, results_female)
results_comb_female_h$id <- 1:201
results_comb_female_h <- left_join(results_comb_female_h, Treatment_sen_prev_df1_female_h, by = "id")
results_comb_female_h <- left_join(results_comb_female_h, Treatment_sen_prev_df2_female_h, by = "id")
results_comb_female_h <- left_join(results_comb_female_h, Treatment_sen_prev_df3_female_h, by = "id")
results_comb_female_h <- left_join(results_comb_female_h, Treatment_sen_prev_df4_female_h, by = "id")
results_comb_female_h$sen_increase <- seq(0, 2, 0.01)

results_comb_long_female_h <- results_comb_female_h %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_female_h, aes(x = sen_increase,
                                       y = Prevalence,
                                       color = Scenario)) +
  geom_line() +
  labs(
    title = "Equilibrium Prevalence vs Sensitivity Increase (% increase)",
    x = "Sensitivity Increase (%)",
    y = "Prevalence",
    color = "R0 Scenario"
  ) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) +
  theme_minimal()


###############################Mixing Shift################################################

LHS_params_final_mixing <- LHS_params_final %>%
  mutate(
   tau_h = tau_h + (.55 * tau_h),
   tau_l = tau_l + (1.5 * tau_l)
    
  )

########################################### Sen Increase female low
Sen_increase_mixing <- seq(0, 2, 0.01)
results_mixing_female <- vector("list", length(Sen_increase_mixing))
results2_mixing_female <- vector("list", length(Sen_increase_mixing))

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing_female <- LHS_params_final_mixing %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99))
  
  params_mixing_female <- as.list(Screening_mixing_female)
  sys_mixing_female <- dust_system_create(gono_model_generator_v3(), params_mixing_female, n_particles = 10)
  dust_system_set_state_initial(sys_mixing_female)
  time_sen_mixing <- seq(0, 10000, by = 100 )
  y_sen_mixing_female <- dust_system_simulate(sys_mixing_female, time_sen_mixing)
  y_sen_mean_mixing_female <- apply(y_sen_mixing_female, c(1, 3), mean)
  
  results_mixing_female[[j]] <- y_sen_mean_mixing_female
  results2_mixing_female[[j]] <- params_mixing_female
}

Treatment_sen_org_mixing_female <- lapply(results_mixing_female, function(x) x[29,]) 
Treatment_sen_prev_org_mixing_female <- sapply(Treatment_sen_org_mixing_female, function(mat) mat[101])
Treatment_sen_prev_df1_mixing_female_l <- data.frame(Prevalence = Treatment_sen_prev_org_mixing_female, id = 1:201)

R0_increase_mixing <- c(.25,.5,1)
results3_mixing_female <- vector("list", length(R0_increase_mixing))
results4_mixing_female <- vector("list", length(R0_increase_mixing))

for (z in seq_along(R0_increase_mixing)) {
  
  y <- R0_increase_mixing[z]
  
  LHS_params_final_new_mixing <- LHS_params_final_mixing %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )  
  Sen_increase_mixing <- seq(0, 2, 0.01)
  results_mixing_female <- vector("list", length(Sen_increase_mixing))
  results2_mixing_female <- vector("list", length(Sen_increase_mixing))
  
  for (j in seq_along(Sen_increase_mixing)) {
    i <- Sen_increase_mixing[j]
    
    Screening_mixing_female <- LHS_params_final_new_mixing %>% 
      mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99))
    
    params_mixing_female <- as.list(Screening_mixing_female)
    sys_mixing_female <- dust_system_create(gono_model_generator_v3(), params_mixing_female, n_particles = 10)
    dust_system_set_state_initial(sys_mixing_female)
    time_sen_mixing <- seq(0, 10000, by = 100 )
    y_sen_mixing_female <- dust_system_simulate(sys_mixing_female, time_sen_mixing)
    y_sen_mean_mixing_female <- apply(y_sen_mixing_female, c(1, 3), mean)
    
    results_mixing_female[[j]] <- y_sen_mean_mixing_female
    results2_mixing_female[[j]] <- params_mixing_female 
  }
  
  results3_mixing_female[[z]] <- results_mixing_female
  results4_mixing_female[[z]] <- results2_mixing_female
}

Treatment_sen_mixing_female <- lapply(results3_mixing_female, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_mixing_female <- lapply(Treatment_sen_mixing_female, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_mixing_female_l <- data.frame(Prevalence_R02 = Treatment_sen_prev_mixing_female[[1]], id = 1:201)
Treatment_sen_prev_df3_mixing_female_l <- data.frame(Prevalence_R03 = Treatment_sen_prev_mixing_female[[2]], id = 1:201)
Treatment_sen_prev_df4_mixing_female_l <- data.frame(Prevalence_R04 = Treatment_sen_prev_mixing_female[[3]], id = 1:201)

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing <- LHS_params_final_mixing %>% 
    mutate(
      sensitivity_f_l = pmin(sensitivity_f_l + i, .99)) %>% 
    select(sensitivity_f_l)
  
  results_mixing_female[[j]] <- Screening_mixing
}

results_comb_mixing_female_l <- do.call(rbind, results_mixing_female)
results_comb_mixing_female_l$id <- 1:201
results_comb_mixing_female_l <- left_join(results_comb_mixing_female_l, Treatment_sen_prev_df1_mixing_female_l, by = "id")
results_comb_mixing_female_l <- left_join(results_comb_mixing_female_l, Treatment_sen_prev_df2_mixing_female_l, by = "id")
results_comb_mixing_female_l <- left_join(results_comb_mixing_female_l, Treatment_sen_prev_df3_mixing_female_l, by = "id")
results_comb_mixing_female_l <- left_join(results_comb_mixing_female_l, Treatment_sen_prev_df4_mixing_female_l, by = "id")
results_comb_mixing_female_l$sen_increase <- seq(0, 2, 0.01)

results_comb_long_mixing_female_l <- results_comb_mixing_female_l %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_mixing_female_l$Tau_h <- "91% L; 91% H" 
results_comb_long_female_l$Tau_h <- "37% L; 59% H" 

results_comb_long_mixing_female_l <- results_comb_long_mixing_female_l %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_female_l <- results_comb_long_female_l %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_both_mixing_female_l <- bind_rows(results_comb_long_mixing_female_l, results_comb_long_female_l)
results_comb_both_mixing_female_l$Tau_h <- factor(results_comb_both_mixing_female_l$Tau_h, levels = c("37% L; 59% H", "91% L; 91% H"))


Eq_Sen_Female_l   <-         ggplot(results_comb_both_mixing_female_l,
                                    aes(x = sensitivity_f_l,
                                        y = percent_change_prev,
                                        color = Scenario,
                                        linetype = Tau_h)) +
  facet_wrap(~ Tau_h, ncol = 1) +
  geom_line() +
  ylim(-1,0) +
  labs(
    x = "Female Sensitivity",
    y = "Percent Prevalence Decrease",
  ) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) +
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

Eq_Sen_Female_l <- Eq_Sen_Female_l +
  theme(legend.position = "none")

########################################### Sen Increase female high
Sen_increase_mixing <- seq(0, 2, 0.01)
results_mixing_female <- vector("list", length(Sen_increase_mixing))
results2_mixing_female <- vector("list", length(Sen_increase_mixing))

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing_female <- LHS_params_final_mixing %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99))
  
  params_mixing_female <- as.list(Screening_mixing_female)
  sys_mixing_female <- dust_system_create(gono_model_generator_v3(), params_mixing_female, n_particles = 10)
  dust_system_set_state_initial(sys_mixing_female)
  time_sen_mixing <- seq(0, 10000, by = 100 )
  y_sen_mixing_female <- dust_system_simulate(sys_mixing_female, time_sen_mixing)
  y_sen_mean_mixing_female <- apply(y_sen_mixing_female, c(1, 3), mean)
  
  results_mixing_female[[j]] <- y_sen_mean_mixing_female
  results2_mixing_female[[j]] <- params_mixing_female
}

Treatment_sen_org_mixing_female <- lapply(results_mixing_female, function(x) x[29,]) 
Treatment_sen_prev_org_mixing_female <- sapply(Treatment_sen_org_mixing_female, function(mat) mat[101])
Treatment_sen_prev_df1_mixing_female_h <- data.frame(Prevalence = Treatment_sen_prev_org_mixing_female, id = 1:201)

R0_increase_mixing <- c(.25,.5,1)
results3_mixing_female <- vector("list", length(R0_increase_mixing))
results4_mixing_female <- vector("list", length(R0_increase_mixing))

for (z in seq_along(R0_increase_mixing)) {
  
  y <- R0_increase_mixing[z]
  
  LHS_params_final_new_mixing <- LHS_params_final_mixing %>% 
    mutate(
      Con_m_l = Con_m_l + (y*Con_m_l),
      Con_m_h = Con_m_h + (y*Con_m_h),
      Con_f_l = Con_f_l + (y*Con_f_l),
      Con_f_h = Con_f_h + (y*Con_f_h)
    )
  
  Sen_increase_mixing <- seq(0, 2, 0.01)
  results_mixing_female <- vector("list", length(Sen_increase_mixing))
  results2_mixing_female <- vector("list", length(Sen_increase_mixing))
  
  for (j in seq_along(Sen_increase_mixing)) {
    i <- Sen_increase_mixing[j]
    
    Screening_mixing_female <- LHS_params_final_new_mixing %>% 
      mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99))
    
    params_mixing_female <- as.list(Screening_mixing_female)
    sys_mixing_female <- dust_system_create(gono_model_generator_v3(), params_mixing_female, n_particles = 10)
    dust_system_set_state_initial(sys_mixing_female)
    time_sen_mixing <- seq(0, 10000, by = 100 )
    y_sen_mixing_female <- dust_system_simulate(sys_mixing_female, time_sen_mixing)
    y_sen_mean_mixing_female <- apply(y_sen_mixing_female, c(1, 3), mean)
    
    results_mixing_female[[j]] <- y_sen_mean_mixing_female
    results2_mixing_female[[j]] <- params_mixing_female 
  }
  
  results3_mixing_female[[z]] <- results_mixing_female
  results4_mixing_female[[z]] <- results2_mixing_female
}

Treatment_sen_mixing_female <- lapply(results3_mixing_female, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_mixing_female <- lapply(Treatment_sen_mixing_female, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_mixing_female_h <- data.frame(Prevalence_R02 = Treatment_sen_prev_mixing_female[[1]], id = 1:201)
Treatment_sen_prev_df3_mixing_female_h <- data.frame(Prevalence_R03 = Treatment_sen_prev_mixing_female[[2]], id = 1:201)
Treatment_sen_prev_df4_mixing_female_h <- data.frame(Prevalence_R04 = Treatment_sen_prev_mixing_female[[3]], id = 1:201)

for (j in seq_along(Sen_increase_mixing)) {
  i <- Sen_increase_mixing[j]
  
  Screening_mixing <- LHS_params_final_mixing %>% 
    mutate(
      sensitivity_f_h = pmin(sensitivity_f_h + i, .99)) %>% 
    select(sensitivity_f_h)
  
  results_mixing_female[[j]] <- Screening_mixing
}

results_comb_mixing_female_h <- do.call(rbind, results_mixing_female)
results_comb_mixing_female_h$id <- 1:201
results_comb_mixing_female_h <- left_join(results_comb_mixing_female_h, Treatment_sen_prev_df1_mixing_female_h, by = "id")
results_comb_mixing_female_h <- left_join(results_comb_mixing_female_h, Treatment_sen_prev_df2_mixing_female_h, by = "id")
results_comb_mixing_female_h <- left_join(results_comb_mixing_female_h, Treatment_sen_prev_df3_mixing_female_h, by = "id")
results_comb_mixing_female_h <- left_join(results_comb_mixing_female_h, Treatment_sen_prev_df4_mixing_female_h, by = "id")
results_comb_mixing_female_h$sen_increase <- seq(0, 2, 0.01)

results_comb_long_mixing_female_h <- results_comb_mixing_female_h %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_mixing_female_h$Tau_h <- "91% L; 91% H"
results_comb_long_female_h$Tau_h <- "37% L; 59% H" 

 

results_comb_long_mixing_female_h <- results_comb_long_mixing_female_h %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_female_h <- results_comb_long_female_h %>% 
  group_by(Scenario, Tau_h) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_both_mixing_female_h <- bind_rows(results_comb_long_mixing_female_h, results_comb_long_female_h)
results_comb_both_mixing_female_h$Tau_h <- factor(results_comb_both_mixing_female_h$Tau_h, levels = c("37% L; 59% H", "91% L; 91% H"))

results_comb_both_mixing_female_h <-results_comb_both_mixing_female_h %>% 
  mutate(Scenario = case_when(
    Scenario == "Prevalence"      ~ "1.17 (1.59 at mixing shift)",
    Scenario == "Prevalence_R02"  ~ "1.46 (1.98 at mixing shift)",
    Scenario == "Prevalence_R03"  ~ "1.76 (2.38 at mixing shift)",
    Scenario == "Prevalence_R04"  ~ "2.34 (3.17 at mixing shift)",
    TRUE ~ Scenario
  ))



Eq_Sen_Female_h   <-  ggplot(results_comb_both_mixing_female_h,
                             aes(x = sensitivity_f_h,
                                 y = percent_change_prev,
                                 color = Scenario,
                                 linetype = Tau_h)) +
  geom_line() +
  labs(
    x = "Female Sensitivity",
    y = "Percent Prevalence Decrease",
    color = "R0 Value",
    linetype = "% of Individuals Mixing Within their Own Group") + #% of High Risk Individuals Mixing
  facet_wrap(~ Tau_h, ncol = 1) +
  ylim(-1,0) +
  scale_color_manual(values = c(
    "#1B5E20", 
    "#0D47A1", 
    "#B71C1C", 
    "#E65100"
  )) +
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

legend <- get_legend(
  Eq_Sen_Female_h + 
    theme(legend.position = "bottom",
          legend.direction = "vertical", 
          legend.box = "horizontal",           
          legend.key.size = unit(0.4, "cm"), 
          legend.text = element_text(size = 7),  
          legend.title = element_text(size = 11)) 
)

Eq_Sen_Female_h <- Eq_Sen_Female_h +
  theme(legend.position = "none")
Eq_Sen_Female_l <- Eq_Sen_Female_l +
  theme(legend.position = "none")

################ Creating Graph plots ########################

###GGPLOT

gridplot2 <- plot_grid(Eq_Sen_Female_l, Eq_Sen_Female_h,
                       ncol = 2,
                       labels = c("A", "B"),
                       label_x = 0.02,
                       label_y = 0.98,
                       label_size = 8,
                       align = "v",
                       axis = "lr", 
                       legend
)



#grid.arrange (grid extra Package)
#plot_grid (cow plot package)
#patchwork

#check population at end of simulation


############################## Graphs Final PT5 ###################################
########################################### Sen Increase LOW risk (male + female)
Sen_increase_low <- seq(0, 2, 0.01)
results_low <- vector("list", length(Sen_increase_low))
results2_low <- vector("list", length(Sen_increase_low))

for (j in seq_along(Sen_increase_low)) {
  i <- Sen_increase_low[j]
  
  Screening_low <- LHS_params_final %>% 
    mutate(
      sensitivity_f_l = pmin(sensitivity_f_l + i, .99),
      sensitivity_m_l = pmin(sensitivity_m_l + i, .99)
    )
  
  params_low <- as.list(Screening_low)
  sys_low <- dust_system_create(gono_model_generator_v3(), params_low, n_particles = 10)
  dust_system_set_state_initial(sys_low)
  time_sen_low <- seq(0, 10000, by = 100)
  y_sen_low <- dust_system_simulate(sys_low, time_sen_low)
  y_sen_mean_low <- apply(y_sen_low, c(1, 3), mean)
  
  results_low[[j]] <- y_sen_mean_low
  results2_low[[j]] <- params_low
}

Treatment_sen_org_low <- lapply(results_low, function(x) x[29,])
Treatment_sen_prev_org_low <- sapply(Treatment_sen_org_low, function(mat) mat[101])
Treatment_sen_prev_df1_low <- data.frame(Prevalence = Treatment_sen_prev_org_low, id = 1:201)

R0_increase_low <- c(.25, .5, 1)
results3_low <- vector("list", length(R0_increase_low))
results4_low <- vector("list", length(R0_increase_low))

for (z in seq_along(R0_increase_low)) {
  
  y <- R0_increase_low[z]
  
  LHS_params_final_new_low <- LHS_params_final %>% 
    mutate(
      Con_m_l = Con_m_l + (y * Con_m_l),
      Con_m_h = Con_m_h + (y * Con_m_h),
      Con_f_l = Con_f_l + (y * Con_f_l),
      Con_f_h = Con_f_h + (y * Con_f_h)
    )
  
  Sen_increase_low_inner <- seq(0, 2, 0.01)
  results_low_inner <- vector("list", length(Sen_increase_low_inner))
  results2_low_inner <- vector("list", length(Sen_increase_low_inner))
  
  for (j in seq_along(Sen_increase_low_inner)) {
    i <- Sen_increase_low_inner[j]
    
    Screening_low_inner <- LHS_params_final_new_low %>% 
      mutate(
        sensitivity_f_l = pmin(sensitivity_f_l + i, .99),
        sensitivity_m_l = pmin(sensitivity_m_l + i, .99)
      )
    
    params_low_inner <- as.list(Screening_low_inner)
    sys_low_inner <- dust_system_create(gono_model_generator_v3(), params_low_inner, n_particles = 10)
    dust_system_set_state_initial(sys_low_inner)
    time_sen_low_inner <- seq(0, 10000, by = 100)
    y_sen_low_inner <- dust_system_simulate(sys_low_inner, time_sen_low_inner)
    y_sen_mean_low_inner <- apply(y_sen_low_inner, c(1, 3), mean)
    
    results_low_inner[[j]] <- y_sen_mean_low_inner
    results2_low_inner[[j]] <- params_low_inner
  }
  
  results3_low[[z]] <- results_low_inner
  results4_low[[z]] <- results2_low_inner
}

Treatment_sen_low <- lapply(results3_low, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_low <- lapply(Treatment_sen_low, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_low <- data.frame(Prevalence_R02 = Treatment_sen_prev_low[[1]], id = 1:201)
Treatment_sen_prev_df3_low <- data.frame(Prevalence_R03 = Treatment_sen_prev_low[[2]], id = 1:201)
Treatment_sen_prev_df4_low <- data.frame(Prevalence_R04 = Treatment_sen_prev_low[[3]], id = 1:201)

results_low_rebuild <- vector("list", length(Sen_increase_low))
for (j in seq_along(Sen_increase_low)) {
  i <- Sen_increase_low[j]
  
  Screening_low_rebuild <- LHS_params_final %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99)) %>% 
    select(sensitivity_f_l)
  
  results_low_rebuild[[j]] <- Screening_low_rebuild
}

results_comb_low <- do.call(rbind, results_low_rebuild)
results_comb_low$id <- 1:201
results_comb_low <- left_join(results_comb_low, Treatment_sen_prev_df1_low, by = "id")
results_comb_low <- left_join(results_comb_low, Treatment_sen_prev_df2_low, by = "id")
results_comb_low <- left_join(results_comb_low, Treatment_sen_prev_df3_low, by = "id")
results_comb_low <- left_join(results_comb_low, Treatment_sen_prev_df4_low, by = "id")
results_comb_low$sen_increase <- seq(0, 2, 0.01)

results_comb_long_low <- results_comb_low %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

########################################### Sen Increase HIGH risk (male + female)
Sen_increase_high <- seq(0, 2, 0.01)
results_high <- vector("list", length(Sen_increase_high))
results2_high <- vector("list", length(Sen_increase_high))

for (j in seq_along(Sen_increase_high)) {
  i <- Sen_increase_high[j]
  
  Screening_high <- LHS_params_final %>% 
    mutate(
      sensitivity_f_h = pmin(sensitivity_f_h + i, .99),
      sensitivity_m_h = pmin(sensitivity_m_h + i, .99)
    )
  
  params_high <- as.list(Screening_high)
  sys_high <- dust_system_create(gono_model_generator_v3(), params_high, n_particles = 10)
  dust_system_set_state_initial(sys_high)
  time_sen_high <- seq(0, 10000, by = 100)
  y_sen_high <- dust_system_simulate(sys_high, time_sen_high)
  y_sen_mean_high <- apply(y_sen_high, c(1, 3), mean)
  
  results_high[[j]] <- y_sen_mean_high
  results2_high[[j]] <- params_high
}

Treatment_sen_org_high <- lapply(results_high, function(x) x[29,])
Treatment_sen_prev_org_high <- sapply(Treatment_sen_org_high, function(mat) mat[101])
Treatment_sen_prev_df1_high <- data.frame(Prevalence = Treatment_sen_prev_org_high, id = 1:201)

R0_increase_high <- c(.25, .5, 1)
results3_high <- vector("list", length(R0_increase_high))
results4_high <- vector("list", length(R0_increase_high))

for (z in seq_along(R0_increase_high)) {
  
  y <- R0_increase_high[z]
  
  LHS_params_final_new_high <- LHS_params_final %>% 
    mutate(
      Con_m_l = Con_m_l + (y * Con_m_l),
      Con_m_h = Con_m_h + (y * Con_m_h),
      Con_f_l = Con_f_l + (y * Con_f_l),
      Con_f_h = Con_f_h + (y * Con_f_h)
    )
  
  Sen_increase_high_inner <- seq(0, 2, 0.01)
  results_high_inner <- vector("list", length(Sen_increase_high_inner))
  results2_high_inner <- vector("list", length(Sen_increase_high_inner))
  
  for (j in seq_along(Sen_increase_high_inner)) {
    i <- Sen_increase_high_inner[j]
    
    Screening_high_inner <- LHS_params_final_new_high %>% 
      mutate(
        sensitivity_f_h = pmin(sensitivity_f_h + i, .99),
        sensitivity_m_h = pmin(sensitivity_m_h + i, .99)
      )
    
    params_high_inner <- as.list(Screening_high_inner)
    sys_high_inner <- dust_system_create(gono_model_generator_v3(), params_high_inner, n_particles = 10)
    dust_system_set_state_initial(sys_high_inner)
    time_sen_high_inner <- seq(0, 10000, by = 100)
    y_sen_high_inner <- dust_system_simulate(sys_high_inner, time_sen_high_inner)
    y_sen_mean_high_inner <- apply(y_sen_high_inner, c(1, 3), mean)
    
    results_high_inner[[j]] <- y_sen_mean_high_inner
    results2_high_inner[[j]] <- params_high_inner
  }
  
  results3_high[[z]] <- results_high_inner
  results4_high[[z]] <- results2_high_inner
}

Treatment_sen_high <- lapply(results3_high, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_high <- lapply(Treatment_sen_high, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_high <- data.frame(Prevalence_R02 = Treatment_sen_prev_high[[1]], id = 1:201)
Treatment_sen_prev_df3_high <- data.frame(Prevalence_R03 = Treatment_sen_prev_high[[2]], id = 1:201)
Treatment_sen_prev_df4_high <- data.frame(Prevalence_R04 = Treatment_sen_prev_high[[3]], id = 1:201)

results_high_rebuild <- vector("list", length(Sen_increase_high))
for (j in seq_along(Sen_increase_high)) {
  i <- Sen_increase_high[j]
  
  Screening_high_rebuild <- LHS_params_final %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99)) %>% 
    select(sensitivity_f_h)
  
  results_high_rebuild[[j]] <- Screening_high_rebuild
}

results_comb_high <- do.call(rbind, results_high_rebuild)
results_comb_high$id <- 1:201
results_comb_high <- left_join(results_comb_high, Treatment_sen_prev_df1_high, by = "id")
results_comb_high <- left_join(results_comb_high, Treatment_sen_prev_df2_high, by = "id")
results_comb_high <- left_join(results_comb_high, Treatment_sen_prev_df3_high, by = "id")
results_comb_high <- left_join(results_comb_high, Treatment_sen_prev_df4_high, by = "id")
results_comb_high$sen_increase <- seq(0, 2, 0.01)

results_comb_long_high <- results_comb_high %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

###############################Mixing Shift################################################

LHS_params_final_mixing <- LHS_params_final %>%
  mutate(
    tau_h = tau_h + (.55 * tau_h),
    tau_l = tau_l + (1.5 * tau_l)
  )

########################################### Mixing: Sen Increase LOW risk (male + female)
Sen_increase_mixing_low <- seq(0, 2, 0.01)
results_mixing_low <- vector("list", length(Sen_increase_mixing_low))
results2_mixing_low <- vector("list", length(Sen_increase_mixing_low))

for (j in seq_along(Sen_increase_mixing_low)) {
  i <- Sen_increase_mixing_low[j]
  
  Screening_mixing_low <- LHS_params_final_mixing %>% 
    mutate(
      sensitivity_f_l = pmin(sensitivity_f_l + i, .99),
      sensitivity_m_l = pmin(sensitivity_m_l + i, .99)
    )
  
  params_mixing_low <- as.list(Screening_mixing_low)
  sys_mixing_low <- dust_system_create(gono_model_generator_v3(), params_mixing_low, n_particles = 10)
  dust_system_set_state_initial(sys_mixing_low)
  time_sen_mixing_low <- seq(0, 10000, by = 100)
  y_sen_mixing_low <- dust_system_simulate(sys_mixing_low, time_sen_mixing_low)
  y_sen_mean_mixing_low <- apply(y_sen_mixing_low, c(1, 3), mean)
  
  results_mixing_low[[j]] <- y_sen_mean_mixing_low
  results2_mixing_low[[j]] <- params_mixing_low
}

Treatment_sen_org_mixing_low <- lapply(results_mixing_low, function(x) x[29,])
Treatment_sen_prev_org_mixing_low <- sapply(Treatment_sen_org_mixing_low, function(mat) mat[101])
Treatment_sen_prev_df1_mixing_low <- data.frame(Prevalence = Treatment_sen_prev_org_mixing_low, id = 1:201)

R0_increase_mixing_low <- c(.25, .5, 1)
results3_mixing_low <- vector("list", length(R0_increase_mixing_low))
results4_mixing_low <- vector("list", length(R0_increase_mixing_low))

for (z in seq_along(R0_increase_mixing_low)) {
  
  y <- R0_increase_mixing_low[z]
  
  LHS_params_final_new_mixing_low <- LHS_params_final_mixing %>% 
    mutate(
      Con_m_l = Con_m_l + (y * Con_m_l),
      Con_m_h = Con_m_h + (y * Con_m_h),
      Con_f_l = Con_f_l + (y * Con_f_l),
      Con_f_h = Con_f_h + (y * Con_f_h)
    )
  
  Sen_increase_mixing_low_inner <- seq(0, 2, 0.01)
  results_mixing_low_inner <- vector("list", length(Sen_increase_mixing_low_inner))
  results2_mixing_low_inner <- vector("list", length(Sen_increase_mixing_low_inner))
  
  for (j in seq_along(Sen_increase_mixing_low_inner)) {
    i <- Sen_increase_mixing_low_inner[j]
    
    Screening_mixing_low_inner <- LHS_params_final_new_mixing_low %>% 
      mutate(
        sensitivity_f_l = pmin(sensitivity_f_l + i, .99),
        sensitivity_m_l = pmin(sensitivity_m_l + i, .99)
      )
    
    params_mixing_low_inner <- as.list(Screening_mixing_low_inner)
    sys_mixing_low_inner <- dust_system_create(gono_model_generator_v3(), params_mixing_low_inner, n_particles = 10)
    dust_system_set_state_initial(sys_mixing_low_inner)
    time_sen_mixing_low_inner <- seq(0, 10000, by = 100)
    y_sen_mixing_low_inner <- dust_system_simulate(sys_mixing_low_inner, time_sen_mixing_low_inner)
    y_sen_mean_mixing_low_inner <- apply(y_sen_mixing_low_inner, c(1, 3), mean)
    
    results_mixing_low_inner[[j]] <- y_sen_mean_mixing_low_inner
    results2_mixing_low_inner[[j]] <- params_mixing_low_inner
  }
  
  results3_mixing_low[[z]] <- results_mixing_low_inner
  results4_mixing_low[[z]] <- results2_mixing_low_inner
}

Treatment_sen_mixing_low <- lapply(results3_mixing_low, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_mixing_low <- lapply(Treatment_sen_mixing_low, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_mixing_low <- data.frame(Prevalence_R02 = Treatment_sen_prev_mixing_low[[1]], id = 1:201)
Treatment_sen_prev_df3_mixing_low <- data.frame(Prevalence_R03 = Treatment_sen_prev_mixing_low[[2]], id = 1:201)
Treatment_sen_prev_df4_mixing_low <- data.frame(Prevalence_R04 = Treatment_sen_prev_mixing_low[[3]], id = 1:201)

results_mixing_low_rebuild <- vector("list", length(Sen_increase_mixing_low))
for (j in seq_along(Sen_increase_mixing_low)) {
  i <- Sen_increase_mixing_low[j]
  
  Screening_mixing_low_rebuild <- LHS_params_final_mixing %>% 
    mutate(sensitivity_f_l = pmin(sensitivity_f_l + i, .99)) %>% 
    select(sensitivity_f_l)
  
  results_mixing_low_rebuild[[j]] <- Screening_mixing_low_rebuild
}

results_comb_mixing_low <- do.call(rbind, results_mixing_low_rebuild)
results_comb_mixing_low$id <- 1:201
results_comb_mixing_low <- left_join(results_comb_mixing_low, Treatment_sen_prev_df1_mixing_low, by = "id")
results_comb_mixing_low <- left_join(results_comb_mixing_low, Treatment_sen_prev_df2_mixing_low, by = "id")
results_comb_mixing_low <- left_join(results_comb_mixing_low, Treatment_sen_prev_df3_mixing_low, by = "id")
results_comb_mixing_low <- left_join(results_comb_mixing_low, Treatment_sen_prev_df4_mixing_low, by = "id")
results_comb_mixing_low$sen_increase <- seq(0, 2, 0.01)

results_comb_long_mixing_low <- results_comb_mixing_low %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

########################################### Mixing: Sen Increase HIGH risk (male + female)
Sen_increase_mixing_high <- seq(0, 2, 0.01)
results_mixing_high <- vector("list", length(Sen_increase_mixing_high))
results2_mixing_high <- vector("list", length(Sen_increase_mixing_high))

for (j in seq_along(Sen_increase_mixing_high)) {
  i <- Sen_increase_mixing_high[j]
  
  Screening_mixing_high <- LHS_params_final_mixing %>% 
    mutate(
      sensitivity_f_h = pmin(sensitivity_f_h + i, .99),
      sensitivity_m_h = pmin(sensitivity_m_h + i, .99)
    )
  
  params_mixing_high <- as.list(Screening_mixing_high)
  sys_mixing_high <- dust_system_create(gono_model_generator_v3(), params_mixing_high, n_particles = 10)
  dust_system_set_state_initial(sys_mixing_high)
  time_sen_mixing_high <- seq(0, 10000, by = 100)
  y_sen_mixing_high <- dust_system_simulate(sys_mixing_high, time_sen_mixing_high)
  y_sen_mean_mixing_high <- apply(y_sen_mixing_high, c(1, 3), mean)
  
  results_mixing_high[[j]] <- y_sen_mean_mixing_high
  results2_mixing_high[[j]] <- params_mixing_high
}

Treatment_sen_org_mixing_high <- lapply(results_mixing_high, function(x) x[29,])
Treatment_sen_prev_org_mixing_high <- sapply(Treatment_sen_org_mixing_high, function(mat) mat[101])
Treatment_sen_prev_df1_mixing_high <- data.frame(Prevalence = Treatment_sen_prev_org_mixing_high, id = 1:201)

R0_increase_mixing_high <- c(.25, .5, 1)
results3_mixing_high <- vector("list", length(R0_increase_mixing_high))
results4_mixing_high <- vector("list", length(R0_increase_mixing_high))

for (z in seq_along(R0_increase_mixing_high)) {
  
  y <- R0_increase_mixing_high[z]
  
  LHS_params_final_new_mixing_high <- LHS_params_final_mixing %>% 
    mutate(
      Con_m_l = Con_m_l + (y * Con_m_l),
      Con_m_h = Con_m_h + (y * Con_m_h),
      Con_f_l = Con_f_l + (y * Con_f_l),
      Con_f_h = Con_f_h + (y * Con_f_h)
    )
  
  Sen_increase_mixing_high_inner <- seq(0, 2, 0.01)
  results_mixing_high_inner <- vector("list", length(Sen_increase_mixing_high_inner))
  results2_mixing_high_inner <- vector("list", length(Sen_increase_mixing_high_inner))
  
  for (j in seq_along(Sen_increase_mixing_high_inner)) {
    i <- Sen_increase_mixing_high_inner[j]
    
    Screening_mixing_high_inner <- LHS_params_final_new_mixing_high %>% 
      mutate(
        sensitivity_f_h = pmin(sensitivity_f_h + i, .99),
        sensitivity_m_h = pmin(sensitivity_m_h + i, .99)
      )
    
    params_mixing_high_inner <- as.list(Screening_mixing_high_inner)
    sys_mixing_high_inner <- dust_system_create(gono_model_generator_v3(), params_mixing_high_inner, n_particles = 10)
    dust_system_set_state_initial(sys_mixing_high_inner)
    time_sen_mixing_high_inner <- seq(0, 10000, by = 100)
    y_sen_mixing_high_inner <- dust_system_simulate(sys_mixing_high_inner, time_sen_mixing_high_inner)
    y_sen_mean_mixing_high_inner <- apply(y_sen_mixing_high_inner, c(1, 3), mean)
    
    results_mixing_high_inner[[j]] <- y_sen_mean_mixing_high_inner
    results2_mixing_high_inner[[j]] <- params_mixing_high_inner
  }
  
  results3_mixing_high[[z]] <- results_mixing_high_inner
  results4_mixing_high[[z]] <- results2_mixing_high_inner
}

Treatment_sen_mixing_high <- lapply(results3_mixing_high, function(lst) {
  lapply(lst, function(mat) mat[29, ])
})

Treatment_sen_prev_mixing_high <- lapply(Treatment_sen_mixing_high, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_mixing_high <- data.frame(Prevalence_R02 = Treatment_sen_prev_mixing_high[[1]], id = 1:201)
Treatment_sen_prev_df3_mixing_high <- data.frame(Prevalence_R03 = Treatment_sen_prev_mixing_high[[2]], id = 1:201)
Treatment_sen_prev_df4_mixing_high <- data.frame(Prevalence_R04 = Treatment_sen_prev_mixing_high[[3]], id = 1:201)

results_mixing_high_rebuild <- vector("list", length(Sen_increase_mixing_high))
for (j in seq_along(Sen_increase_mixing_high)) {
  i <- Sen_increase_mixing_high[j]
  
  Screening_mixing_high_rebuild <- LHS_params_final_mixing %>% 
    mutate(sensitivity_f_h = pmin(sensitivity_f_h + i, .99)) %>% 
    select(sensitivity_f_h)
  
  results_mixing_high_rebuild[[j]] <- Screening_mixing_high_rebuild
}

results_comb_mixing_high <- do.call(rbind, results_mixing_high_rebuild)
results_comb_mixing_high$id <- 1:201
results_comb_mixing_high <- left_join(results_comb_mixing_high, Treatment_sen_prev_df1_mixing_high, by = "id")
results_comb_mixing_high <- left_join(results_comb_mixing_high, Treatment_sen_prev_df2_mixing_high, by = "id")
results_comb_mixing_high <- left_join(results_comb_mixing_high, Treatment_sen_prev_df3_mixing_high, by = "id")
results_comb_mixing_high <- left_join(results_comb_mixing_high, Treatment_sen_prev_df4_mixing_high, by = "id")
results_comb_mixing_high$sen_increase <- seq(0, 2, 0.01)

results_comb_long_mixing_high <- results_comb_mixing_high %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

################ Combine baseline and mixing shift, compute % change ################

# LOW risk
results_comb_long_mixing_low$Tau_h   <- "91% L; 91% H"
results_comb_long_low$Tau_h          <- "37% L; 59% H"

results_comb_long_mixing_low <- results_comb_long_mixing_low %>%
  group_by(Scenario, Tau_h) %>%
  mutate(baseline_prev      = Prevalence[sen_increase == 0][1],
         percent_change_prev = -(baseline_prev - Prevalence) / baseline_prev)

results_comb_long_low <- results_comb_long_low %>%
  group_by(Scenario, Tau_h) %>%
  mutate(baseline_prev      = Prevalence[sen_increase == 0][1],
         percent_change_prev = -(baseline_prev - Prevalence) / baseline_prev)

results_comb_both_low <- bind_rows(results_comb_long_mixing_low, results_comb_long_low)
results_comb_both_low$Tau_h <- factor(results_comb_both_low$Tau_h,
                                      levels = c("37% L; 59% H", "91% L; 91% H"))

# HIGH risk
results_comb_long_mixing_high$Tau_h  <- "91% L; 91% H"
results_comb_long_high$Tau_h         <- "37% L; 59% H"

results_comb_long_mixing_high <- results_comb_long_mixing_high %>%
  group_by(Scenario, Tau_h) %>%
  mutate(baseline_prev      = Prevalence[sen_increase == 0][1],
         percent_change_prev = -(baseline_prev - Prevalence) / baseline_prev)

results_comb_long_high <- results_comb_long_high %>%
  group_by(Scenario, Tau_h) %>%
  mutate(baseline_prev      = Prevalence[sen_increase == 0][1],
         percent_change_prev = -(baseline_prev - Prevalence) / baseline_prev)

results_comb_both_high <- bind_rows(results_comb_long_mixing_high, results_comb_long_high)
results_comb_both_high$Tau_h <- factor(results_comb_both_high$Tau_h,
                                       levels = c("37% L; 59% H", "91% L; 91% H"))

results_comb_both_high <- results_comb_both_high %>%
  mutate(Scenario = case_when(
    Scenario == "Prevalence"     ~ "1.17 (1.59 at mixing shift)",
    Scenario == "Prevalence_R02" ~ "1.46 (1.98 at mixing shift)",
    Scenario == "Prevalence_R03" ~ "1.76 (2.38 at mixing shift)",
    Scenario == "Prevalence_R04" ~ "2.34 (3.17 at mixing shift)",
    TRUE ~ Scenario
  ))

results_comb_both_low <- results_comb_both_low %>%
  mutate(Scenario = case_when(
    Scenario == "Prevalence"     ~ "1.17 (1.59 at mixing shift)",
    Scenario == "Prevalence_R02" ~ "1.46 (1.98 at mixing shift)",
    Scenario == "Prevalence_R03" ~ "1.76 (2.38 at mixing shift)",
    Scenario == "Prevalence_R04" ~ "2.34 (3.17 at mixing shift)",
    TRUE ~ Scenario
  ))

################ Plot ################

Eq_Sen_Low <- ggplot(results_comb_both_low,
                     aes(x = sensitivity_f_l,
                         y = percent_change_prev,
                         color = Scenario,
                         linetype = Tau_h)) +
  facet_wrap(~ Tau_h, ncol = 1) +
  geom_line() +
  ylim(-1, 0) +
  labs(
    x = "Low-Risk Sensitivity (Male & Female)",
    y = "Percent Prevalence Decrease"
  ) +
  scale_color_manual(values = c(
    "#1B5E20",
    "#0D47A1",
    "#B71C1C",
    "#E65100"
  )) +
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank(),
        legend.position = "none")

Eq_Sen_High <- ggplot(results_comb_both_high,
                      aes(x = sensitivity_f_h,
                          y = percent_change_prev,
                          color = Scenario,
                          linetype = Tau_h)) +
  geom_line() +
  labs(
    x = "High-Risk Sensitivity (Male & Female)",
    y = "Percent Prevalence Decrease",
    color = "R0 Value",
    linetype = "% of Individuals Mixing Within their Own Group"
  ) +
  facet_wrap(~ Tau_h, ncol = 1) +
  ylim(-1, 0) +
  scale_color_manual(values = c(
    "#1B5E20",
    "#0D47A1",
    "#B71C1C",
    "#E65100"
  )) +
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

legend_pt5 <- get_legend(
  Eq_Sen_High +
    theme(legend.position = "bottom",
          legend.direction = "vertical",
          legend.box = "horizontal",
          legend.key.size = unit(0.4, "cm"),
          legend.text = element_text(size = 7),
          legend.title = element_text(size = 11))
)

Eq_Sen_High <- Eq_Sen_High +
  theme(legend.position = "none")

################ Final grid plot ################

gridplot4 <- plot_grid(Eq_Sen_Low, Eq_Sen_High,
                       ncol = 2,
                       labels = c("A", "B"),
                       label_x = 0.02,
                       label_y = 0.98,
                       label_size = 8,
                       align = "v",
                       axis = "lr",
                       legend_pt5
)