library(odin2)
library(odin)
library(dust2)
library(lhs)
library(dplyr)
library(ggplot2)
library(tidyr)
library(cowplot)
library(gt)
rm(list = ls())
gc()
############ Set Column Colors ###################
cols_sen_T <- c(T1="#FFD1A3",T2="#FFB366",T3="#FF9A33",T4="#FF8000",T5="#E67300",T6="#CC6600",T7="#B35900",T8="#994C00",T9="#804000",T10="#663300")
cols_sen_W <- c(W1="#CCE6FF",W2="#99CCFF",W3="#66B2FF",W4="#3399FF",W5="#007FFF",W6="#0066CC",W7="#0059B3",W8="#004C99",W9="#003F80",W10="#003366")
#cols_sen_P <- c(P1 = "#66CC66", P2 = "#33B233", P3 = "#009900", P4 = "#007700", P5 = "#005500", P6 = "#003300")

cols_inf <- c(U = "#1b9e77", I = "#e6ab02")
cols_symp <- c( A = "#7570b3", S = "#e7298a")
cols_treat <- c(T = "#66a61e", W = "#8B0000")
cols_prev <- c( Women = "#8ee000", Men = "#922935",  Total = "#233939")

############################ Model Creation ############################
gono_model_generator <- odin2::odin({
  
  beta_mf  <- Trs_f * Con_f #transmission rate men to women
  beta_fm  <- Trs_m * Con_m #transmission rate women to men
  
  ## Core equations for transitions between compartments:
  #add a parameter for small flow of infection from population or justify your reasoning for not having an influx 
  ## Female
  deriv(U_f) <- entrants - nf_UI - exr * U_f +
    nf_AU + nf_SU + nf_TU + nf_WU
  
  deriv(I_f) <- nf_UI - (sigma_f + exr) * I_f
  
  deriv(A_f) <- (1 - psi_f) * sigma_f * I_f - 
    nf_AU - exr * A_f 
  
  deriv(S_f) <- psi_f * sigma_f * I_f - nf_SH - #SH - Symptomatic to healthseeking
    exr * S_f - nf_SU
  #set rates to 0 and solve
  deriv(T_f) <- nf_ST - exr * T_f - nf_TU
  
  deriv(W_f) <-  nf_SW - exr * W_f - nf_WU 
  
  ## male
  deriv(U_m) <- entrants - nm_UI - exr * U_m +
    nm_AU + nm_SU + nm_TU + nm_WU
  
  deriv(I_m) <- nm_UI - (sigma_m + exr) * I_m
  
  deriv(A_m) <- (1 - psi_m) * sigma_m * I_m - 
    nm_AU - exr * A_m 
  
  deriv(S_m) <- psi_m * sigma_m * I_m - nm_SH - #SH - Symptomatic to healthseeking
    exr * S_m - nm_SU
  
  deriv(T_m) <- nm_ST - exr * T_m - nm_TU
  
  deriv(W_m) <-  nm_SW - exr * W_m - nm_WU 
  
  ## Update population size
  N_f <- U_f + I_f + A_f + S_f + T_f +  W_f 
  N_m <- U_m + I_m + A_m + S_m + T_m + W_m
  N <- N_f + N_m
  entrants <- enr 
  
  # calculate force of infection
  
  # female
  C_f <- (I_f + T_f + A_f + S_f + W_f)
  prop_Cf <- C_f/N_f
  
  # male
  C_m <- (I_m + T_m + A_m + S_m + W_m)
  prop_Cm <- C_m/N_m
  
  # total
  C <- C_f + C_m
  prop_tot <- C/N
  # FOI for females
  lambda_mf <-beta_mf * prop_Cm
  
  # FOI for males
  lambda_fm <-beta_fm * prop_Cf
  
  #female
  nf_UI    <- lambda_mf * U_f 
  nf_AU    <-  nu_f * A_f  
  nf_SH    <- mu_f * S_f
  nf_SW    <- (1 - epsilon_f) * nf_SH
  nf_ST    <- epsilon_f * nf_SH
  nf_TU    <- rho_f * T_f
  nf_WU    <- K_f * W_f
  nf_SU    <- S_f * eta_f
  
  #male
  nm_UI    <- lambda_fm * U_m
  nm_AU    <-  nu_m * A_m  
  nm_SH    <- mu_m * S_m
  nm_SW    <- (1 - epsilon_m) * nm_SH
  nm_ST    <- epsilon_m * nm_SH
  nm_TU    <- rho_m * T_m
  nm_WU    <- K_m * W_m
  nm_SU    <- S_m * eta_m  
  
  #add background rate of treatment for asymptomatic cases. sensitivity analysis to assess misuse
  #potentially quantify overtreatment 
  #is there evidence in the liturature of likelihood of completing course of medication?
  #is it worse to have suboptimal use in small populations? or overtreatment of a population?
  #data is limited on Asymptomatic to PID estimates (why gates grant is relevant)
  
  
  ## Set up compartments
  ## Initial states are all 0 as we will provide a state vector
  
  #female
  initial(U_f) <- U0_f
  initial(I_f) <- I0_f
  initial(A_f) <- A0_f
  initial(S_f) <- S0_f
  initial(T_f) <- T0_f
  initial(W_f) <- W0_f
  
  U0_f <- parameter()
  I0_f <- parameter()
  A0_f <- parameter()
  S0_f <- parameter()
  T0_f <- parameter()
  W0_f <- parameter()
  
  #male
  initial(U_m) <- U0_m
  initial(I_m) <- I0_m
  initial(A_m) <- A0_m
  initial(S_m) <- S0_m
  initial(T_m) <- T0_m
  initial(W_m) <- W0_m
  
  
  U0_m <- parameter()
  I0_m <- parameter()
  A0_m <- parameter()
  S0_m <- parameter()
  T0_m <- parameter()
  W0_m <- parameter()
  
  ## Parameters
  ## General
  enr       <- parameter() # Rate of entry into population
  exr       <- parameter() # Rate of exit from population
  
  # female
  epsilon_f   <- sensitivity_f # Proportion of correct treatment Symptomatic (Sensitivity)
  sensitivity_f <- parameter()
  sigma_f     <- parameter() # Rate of developing symptoms
  psi_f       <- parameter() # Proportion of infections that develop symptoms
  nu_f        <- parameter() # Rate of natural recovery from asymptomatic infection
  eta_f       <- parameter() # Rate of natural recovery from symptomatic infection
  mu_f        <- parameter() # Rate of treatment seeking symptomatic
  rho_f       <- parameter() # Rate of recovery after treatment
  K_f         <- parameter() # Rate of recovery after failed treatment
  Trs_f       <- parameter() #transmission rate likelihood to women
  Con_f         <- parameter() #contact rate frequency for women
  # male
  epsilon_m   <- sensitivity_m # Proportion of correct treatment Symptomatic (sensitivity)
  sensitivity_m <- parameter()
  sigma_m     <- parameter() # Rate of developing symptoms
  psi_m       <- parameter() # Proportion of infections that develop symptoms
  nu_m        <- parameter() # Rate of natural recovery from asymptomatic infection
  eta_m       <- parameter() # Rate of natural recovery from symptomatic infection
  mu_m        <- parameter() # Rate of treatment seeking symptomatic
  rho_m       <- parameter() # Rate of recovery after treatment
  K_m         <- parameter() # Rate of recovery after failed treatment
  Trs_m       <- parameter() #transmission rate likelihood to men
  Con_m         <- parameter() #contact rate frequency for men
  #outputs
  output(prop_Cf) <- TRUE
  output(prop_Cm) <- TRUE
  output(prop_tot) <- TRUE
  
})

########################## Latin Hypercube Sampling ##########################
#Return to contact rates in discussion 

# Setting number of LHS iterations for the parameters I am analyzing
n_samples <- 60000
uk_parameters <- data.frame(
  
  # FEMALE parameters
  Trs_f = c(0.5, 0.7),         # women transmission likelihood 
  Con_f = c(0,1),                # women contact rate
  sigma_f   = c(1/9, 1/8),     # Rate of leaving incubation period
  psi_f     = c(0.14, 0.5),    # Proportion symptomatic 
  nu_f = c(1/214, 1/54),  # Natural clearance rate (asymptomatic) 
  eta_f = c(1/113, -log(1 - 0.205) / 10), # Natural clearance rate (symptomatic)
  
  # MALE parameters
  Trs_m = c(0.2, 0.4),         # men transmission likelihood 
  Con_m = c(0,1),                # men contact rate
  sigma_m   = c(1/5, 1/2),     # Rate of leaving incubation period
  psi_m     = c(0.45, 0.99),    # Proportion symptomatic 
  nu_m = c(1/236, 1/59), # Natural clearance rate (asymptomatic) 
  eta_m     = c(1/98, -log(1 - 0.205) / 10) # Natural clearance rate (symptomatic)
)

# Running LHS
set.seed(77)
LHS <- randomLHS(n_samples, ncol(uk_parameters))

# Setting parameters on dataframe
LHS_params <-  data.frame(
  #FEMALE parameters
  Trs_f = LHS[,1] * diff(uk_parameters$Trs_f) + uk_parameters$Trs_f[1], # women transmission likelihood
  Con_f = LHS[,2] * diff(uk_parameters$Con_f) + uk_parameters$Con_f[1], # women contact freq
  sigma_f = LHS[,3] * diff(uk_parameters$sigma_f) + uk_parameters$sigma_f[1], # Rate of leaving incubation period
  psi_f   = LHS[,4] * diff(uk_parameters$psi_f) + uk_parameters$psi_f[1],     # Proportion symptomatic
  nu_f      = LHS[,5] * diff(uk_parameters$nu_f) + uk_parameters$nu_f[1],  # Natural clearance rate (asymptomatic) 
  eta_f     = LHS[,6] * diff(uk_parameters$eta_f) + uk_parameters$eta_f[1],  # Natural clearance rate (symptomatic)
  mu_f      = - log(1 - 0.57) / 11,    # Treatment-seeking rate (symptomatic)
  sensitivity_f = .5,
  rho_f     = 1/7,     # Recovery after treatment
  K_f       = LHS[,6] * diff(uk_parameters$eta_f) + uk_parameters$eta_f[1],  # Recovery from failed treatment
  
  
  #MALE parameters
  Trs_m = LHS[,7] * diff(uk_parameters$Trs_m) + uk_parameters$Trs_m[1], # men transmission likelihood
  Con_m = LHS[,8] * diff(uk_parameters$Con_m) + uk_parameters$Con_m[1], # men contact freq  
  sigma_m = LHS[,9] * diff(uk_parameters$sigma_m) + uk_parameters$sigma_m[1], # Rate of leaving incubation period
  psi_m   = LHS[,10] * diff(uk_parameters$psi_m) + uk_parameters$psi_m[1],     # Proportion symptomatic
  nu_m      = LHS[,11] * diff(uk_parameters$nu_m) + uk_parameters$nu_m[1],  # Natural clearance rate (asymptomatic) 
  eta_m     = LHS[,12] * diff(uk_parameters$eta_m) + uk_parameters$eta_m[1],  # Natural clearance rate (symptomatic)
  mu_m      = - log(1 - 0.55) / 11,     # Treatment-seeking rate (symptomatic)
  sensitivity_m = .391,
  rho_m     = 1/7,     # Recovery after treatment
  K_m       = LHS[,12] * diff(uk_parameters$eta_m) + uk_parameters$eta_m[1],    # Recovery from failed treatment
  
  
  # Entry/exit
  enr = 30,
  exr = 0.0000989,
  
  # Initial female compartments
  U0_f = 150000,
  I0_f = 150000,
  A0_f = 0,
  S0_f = 0,
  T0_f = 0,
  W0_f = 0,
  
  # Initial male compartments
  U0_m = 150000,
  I0_m = 150000,
  A0_m = 0,
  S0_m = 0,
  T0_m = 0,
  W0_m = 0
  
) 


#Plot and run LHS simulation
simulation <- nrow(LHS_params)
outputs <- vector("list", simulation)

for (i in seq_len(simulation)) {
  params <- as.list(LHS_params[i, ])
  sys <- dust_system_create(gono_model_generator(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time <- seq(0, 10000, by = 100 )
  y <- dust_system_simulate(sys, time)
  outputs[[i]] <- y
}

# Extracting the prevalence and averaging the particle runs 
prev_LHS <- sapply(outputs, function(x) x[15, , length(time)])

Avg_prev_est <- as.vector(colMeans(prev_LHS))

# Finding all runs that have a prevalence of approximately 6.7%
Avg_prev_est[Avg_prev_est > 0.065 & Avg_prev_est < 0.068]

# Plotting LHS Prev estimates
par(mfrow = c(1,1), mar = c(5,4,4,2) + 0.1, oma = c(0,0,0,0))
plot(as.vector(Avg_prev_est),
     ylim = c(0, 1),   
     pch = 16,           
     cex = 0.5,
     main = "Latin Hypercube Samples - Homogeneous Community Model",  
     xlab = "Simulation Number",            
     ylab = "Prevalence at Equilibrium",       
)

# Adding values to table 
LHS_params_final <- LHS_params %>% 
  mutate(Prevelance = Avg_prev_est) %>% 
  filter(Prevelance > 0.06708718 & Prevelance < 0.0670872) 
################################################################################
# LHS_params_final <- LHS_params_final %>% 
#   mutate(U0_m = 299900, I0_m = 100, U0_f = 299900, I0_f = 100) 

#LHS_params_final <- LHS_params_final %>%  mutate(enr = 30)

################### Running LHS Parameters ################### 

params <- as.list(LHS_params_final)

sys <- dust_system_create(gono_model_generator(), params, n_particles = 10)
dust_system_set_state_initial(sys)
time <- seq(0, 10000, by = 100 ) #(or 1000 by 1)
y <- dust_system_simulate(sys, time)
y_mean <- apply(y, c(1, 3), mean)

par(mfrow = c(1,1), mar = c(5,4,4,2) + 0.1, oma = c(0,0,0,0))

par(
  mfrow = c(1,2),  
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)
# male compartment
matplot(time, y_mean[7,], col = cols_inf[["U"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 300000),
        xlab = "Time", ylab = "Compartments (Men)")
matlines(time, y_mean[8,], col = cols_inf[["I"]], lty = 1)
legend(x = 800, y = 150000, lwd = 1, col = cols_inf, legend = names(cols_inf), bty = "n")
mtext("A", side = 3, adj = 1, font = 2, cex = 1.2, line = 0.5)

# female compartment
matplot(time, y_mean[1,], col = cols_inf[["U"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 300000),
        xlab = "Time", ylab = "Number of infecteds (Women)")
matlines(time, y_mean[2,], col = cols_inf[["I"]], lty = 1)
legend(x = 800, y = 150000, lwd = 1, col = cols_inf, legend = names(cols_inf), bty = "n")
mtext("B", side = 3, adj = 1, font = 2, cex = 1.2, line = 0.5)

par(
  mfrow = c(1,2),  
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)

# male compartment
matplot(time, y_mean[9,], col = cols_symp[["A"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 150000),
        xlab = "Time", ylab = "Compartments (Men)")
 matlines(time, y_mean[10,], col = cols_symp[["S"]], lty = 1)
legend("topright", lwd = 1, col = cols_symp, legend = names(cols_symp), bty = "n")
mtext("A", side = 3, adj = 1, font = 2, cex = 1.2, line = 0.5)

# female compartment
matplot(time, y_mean[3,], col = cols_symp[["A"]], lty = 1, type = "l", 
        xlim = c(0, 1000), ylim = c(0, 150000),
        xlab = "Time", ylab = "Number of infecteds (Women)")
matlines(time, y_mean[4,], col = cols_symp[["S"]], lty = 1)
legend("topright", lwd = 1, col = cols_symp, legend = names(cols_symp), bty = "n")
mtext("B", side = 3, adj = 1, font = 2, cex = 1.2, line = 0.5)

par(
  mfrow = c(1,2),  
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)
# male compartment zoomed on Treatment
matplot(time, y_mean[11,], col = cols_treat[["T"]], lty = 1, type = "l",
   #     main = "Male Screening Outcomes in Baseline LHS Model",
        xlim = c(0, 1000), ylim = c(0, 60000),
        xlab = "Time", ylab = "Screening Population (Men)")
matlines(time, y_mean[12,], col = cols_treat[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols_treat, legend = names(cols_treat), bty = "n")
mtext("A", side = 3, adj = 1, font = 2, cex = 1.2, line = 0.5)


# female treatment zoom
matplot(time, y_mean[5,], col = cols_treat[["T"]], lty = 1, type = "l",
        xlim = c(0, 1000), ylim = c(0, 60000),
  #      main = "Female Screening Outcomes in Baseline LHS Model",
        xlab = "Time", ylab = "Screening Population (Women)")
matlines(time, y_mean[6,], col = cols_treat[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols_treat, legend = names(cols_treat), bty = "n")
mtext("B", side = 3, adj = 1, font = 2, cex = 1.2, line = 0.5)


par(mfrow = c(1,1), mar = c(5,4,4,2) + 0.1, oma = c(0,0,0,0))


# prevalence
matplot(time, y_mean[13,], col = cols_prev[["Women"]], lty = 1, type = "l",
        xlim = c(0, 10000), ylim = c(0, 1),
        xlab = "Time (Days)", ylab = "Prevalence of Infectives",
        main = "Prevalence of Infectives in Baseline Latin Hypercube Sampled Model")
matlines(time, y_mean[14,], col = cols_prev[["Men"]], lty = 1)
matlines(time, y_mean[15,], col = cols_prev[["Total"]], lty = 1)
legend("topright", lwd = 1, col = cols_prev, legend = names(cols_prev), bty = "n")

##################### Next Gen Matrix #########################
#### Adapted from Models and Data Using R (2023) - Ottar N. Bjørnstad

#Gained new infections
F1 = quote(Trs_f * Con_f * (I_m+A_m+S_m+W_m+T_m)/N_m * U_f) #I_f
F2 = 0                                                      #A_f
F3 = 0                                                      #S_f
F4 = 0                                                      #W_f
F5 = 0                                                      #T_f

F6  = quote(Trs_m * Con_m * (I_f+A_f+S_f+W_f+T_f)/N_f * U_m) #I_m
F7  = 0                                                      #A_m
F8  = 0                                                      #S_m
F9  = 0                                                      #W_m
F10 = 0                                                      #T_m

#Losses
Vm1 = quote((sigma_f + exr) * I_f)                       
Vm2 = quote((nu_f + exr) * A_f)                          
Vm3 = quote((mu_f + exr + eta_f) * S_f )                  
Vm4 = quote((K_f + exr) * W_f )                          
Vm5 = quote((rho_f + exr) * T_f )                        

Vm6  = quote((sigma_m + exr) * I_m)
Vm7  = quote((nu_m + exr) * A_m)
Vm8  = quote((mu_m + exr + eta_m) * S_m)
Vm9  = quote((K_m + exr) * W_m)
Vm10 = quote((rho_m + exr) * T_m)

#All gained transfers
Vp1 = 0                                                  
Vp2 = quote((1 - psi_f) * sigma_f * I_f)                 
Vp3 = quote(psi_f * sigma_f * I_f)                       
Vp4 = quote((1 - epsilon_f) * mu_f * S_f)                
Vp5 = quote(epsilon_f * mu_f * S_f)                      

Vp6  = 0
Vp7  = quote((1 - psi_m) * sigma_m * I_m)
Vp8  = quote(psi_m * sigma_m * I_m)
Vp9  = quote((1 - epsilon_m) * mu_m * S_m)
Vp10 = quote(epsilon_m * mu_m * S_m)

#Subtract Vp from Vm
V1 = substitute(a - b, list(a = Vm1, b = Vp1))
V2 = substitute(a - b, list(a = Vm2, b = Vp2))
V3 = substitute(a - b, list(a = Vm3, b = Vp3))
V4 = substitute(a - b, list(a = Vm4, b = Vp4))
V5 = substitute(a - b, list(a = Vm5, b = Vp5))

V6  = substitute(a - b, list(a = Vm6,  b = Vp6))
V7  = substitute(a - b, list(a = Vm7,  b = Vp7))
V8  = substitute(a - b, list(a = Vm8,  b = Vp8))
V9  = substitute(a - b, list(a = Vm9,  b = Vp9))
V10 = substitute(a - b, list(a = Vm10, b = Vp10))

#Jacobian
#f matrix
#F1
f11 = D(F1, "I_f"); f12 = D(F1, "A_f"); f13 = D(F1, "S_f"); f14 = D(F1, "W_f"); f15 = D(F1, "T_f")
f16 = D(F1, "I_m"); f17 = D(F1, "A_m"); f18 = D(F1, "S_m"); f19 = D(F1, "W_m"); f110 = D(F1, "T_m")

#F2
f21 = D(F2, "I_f"); f22 = D(F2, "A_f"); f23 = D(F2, "S_f"); f24 = D(F2, "W_f"); f25 = D(F2, "T_f")
f26 = D(F2, "I_m"); f27 = D(F2, "A_m"); f28 = D(F2, "S_m"); f29 = D(F2, "W_m"); f210 = D(F2, "T_m")

#F3
f31 = D(F3, "I_f"); f32 = D(F3, "A_f"); f33 = D(F3, "S_f"); f34 = D(F3, "W_f"); f35 = D(F3, "T_f")
f36 = D(F3, "I_m"); f37 = D(F3, "A_m"); f38 = D(F3, "S_m"); f39 = D(F3, "W_m"); f310 = D(F3, "T_m")

#F4
f41 = D(F4, "I_f"); f42 = D(F4, "A_f"); f43 = D(F4, "S_f"); f44 = D(F4, "W_f"); f45 = D(F4, "T_f")
f46 = D(F4, "I_m"); f47 = D(F4, "A_m"); f48 = D(F4, "S_m"); f49 = D(F4, "W_m"); f410 = D(F4, "T_m")

#F5
f51 = D(F5, "I_f"); f52 = D(F5, "A_f"); f53 = D(F5, "S_f"); f54 = D(F5, "W_f"); f55 = D(F5, "T_f")
f56 = D(F5, "I_m"); f57 = D(F5, "A_m"); f58 = D(F5, "S_m"); f59 = D(F5, "W_m"); f510 = D(F5, "T_m")

#F6
f61 = D(F6, "I_f"); f62 = D(F6, "A_f"); f63 = D(F6, "S_f"); f64 = D(F6, "W_f"); f65 = D(F6, "T_f")
f66 = D(F6, "I_m"); f67 = D(F6, "A_m"); f68 = D(F6, "S_m"); f69 = D(F6, "W_m"); f610 = D(F6, "T_m")

#F7
f71 = D(F7, "I_f"); f72 = D(F7, "A_f"); f73 = D(F7, "S_f"); f74 = D(F7, "W_f"); f75 = D(F7, "T_f")
f76 = D(F7, "I_m"); f77 = D(F7, "A_m"); f78 = D(F7, "S_m"); f79 = D(F7, "W_m"); f710 = D(F7, "T_m")

#F8
f81 = D(F8, "I_f"); f82 = D(F8, "A_f"); f83 = D(F8, "S_f"); f84 = D(F8, "W_f"); f85 = D(F8, "T_f")
f86 = D(F8, "I_m"); f87 = D(F8, "A_m"); f88 = D(F8, "S_m"); f89 = D(F8, "W_m"); f810 = D(F8, "T_m")

#F9
f91 = D(F9, "I_f"); f92 = D(F9, "A_f"); f93 = D(F9, "S_f"); f94 = D(F9, "W_f"); f95 = D(F9, "T_f")
f96 = D(F9, "I_m"); f97 = D(F9, "A_m"); f98 = D(F9, "S_m"); f99 = D(F9, "W_m"); f910 = D(F9, "T_m")

#F10
f101 = D(F10, "I_f"); f102 = D(F10, "A_f"); f103 = D(F10, "S_f"); f104 = D(F10, "W_f"); f105 = D(F10, "T_f")
f106 = D(F10, "I_m"); f107 = D(F10, "A_m"); f108 = D(F10, "S_m"); f109 = D(F10, "W_m"); f1010 = D(F10, "T_m")

#v matrix
#V1
v11 = D(V1, "I_f");  v12 = D(V1, "A_f");  v13 = D(V1, "S_f");  v14 = D(V1, "W_f");  v15 = D(V1, "T_f")
v16 = D(V1, "I_m");  v17 = D(V1, "A_m");  v18 = D(V1, "S_m");  v19 = D(V1, "W_m");  v110 = D(V1, "T_m")

#V2
v21 = D(V2, "I_f");  v22 = D(V2, "A_f");  v23 = D(V2, "S_f");  v24 = D(V2, "W_f");  v25 = D(V2, "T_f")
v26 = D(V2, "I_m");  v27 = D(V2, "A_m");  v28 = D(V2, "S_m");  v29 = D(V2, "W_m");  v210 = D(V2, "T_m")

#V3
v31 = D(V3, "I_f");  v32 = D(V3, "A_f");  v33 = D(V3, "S_f");  v34 = D(V3, "W_f");  v35 = D(V3, "T_f")
v36 = D(V3, "I_m");  v37 = D(V3, "A_m");  v38 = D(V3, "S_m");  v39 = D(V3, "W_m");  v310 = D(V3, "T_m")

#V4
v41 = D(V4, "I_f");  v42 = D(V4, "A_f");  v43 = D(V4, "S_f");  v44 = D(V4, "W_f");  v45 = D(V4, "T_f")
v46 = D(V4, "I_m");  v47 = D(V4, "A_m");  v48 = D(V4, "S_m");  v49 = D(V4, "W_m");  v410 = D(V4, "T_m")

#V5
v51 = D(V5, "I_f");  v52 = D(V5, "A_f");  v53 = D(V5, "S_f");  v54 = D(V5, "W_f");  v55 = D(V5, "T_f")
v56 = D(V5, "I_m");  v57 = D(V5, "A_m");  v58 = D(V5, "S_m");  v59 = D(V5, "W_m");  v510 = D(V5, "T_m")

#V6
v61 = D(V6, "I_f");  v62 = D(V6, "A_f");  v63 = D(V6, "S_f");  v64 = D(V6, "W_f");  v65 = D(V6, "T_f")
v66 = D(V6, "I_m");  v67 = D(V6, "A_m");  v68 = D(V6, "S_m");  v69 = D(V6, "W_m");  v610 = D(V6, "T_m")

#V7
v71 = D(V7, "I_f");  v72 = D(V7, "A_f");  v73 = D(V7, "S_f");  v74 = D(V7, "W_f");  v75 = D(V7, "T_f")
v76 = D(V7, "I_m");  v77 = D(V7, "A_m");  v78 = D(V7, "S_m");  v79 = D(V7, "W_m");  v710 = D(V7, "T_m")

#V8
v81 = D(V8, "I_f");  v82 = D(V8, "A_f");  v83 = D(V8, "S_f");  v84 = D(V8, "W_f");  v85 = D(V8, "T_f")
v86 = D(V8, "I_m");  v87 = D(V8, "A_m");  v88 = D(V8, "S_m");  v89 = D(V8, "W_m");  v810 = D(V8, "T_m")

#V9
v91 = D(V9, "I_f");  v92 = D(V9, "A_f");  v93 = D(V9, "S_f");  v94 = D(V9, "W_f");  v95 = D(V9, "T_f")
v96 = D(V9, "I_m");  v97 = D(V9, "A_m");  v98 = D(V9, "S_m");  v99 = D(V9, "W_m");  v910 = D(V9, "T_m")

#V10
v101 = D(V10, "I_f");  v102 = D(V10, "A_f");  v103 = D(V10, "S_f");  v104 = D(V10, "W_f");  v105 = D(V10, "T_f")
v106 = D(V10, "I_m");  v107 = D(V10, "A_m");  v108 = D(V10, "S_m");  v109 = D(V10, "W_m");  v1010 = D(V10, "T_m")

LHS_params_NGM <- LHS_params_final
#Parameters 
NGMParams <- LHS_params_NGM %>% 
             select(-U0_f,-I0_f,-A0_f,-S0_f,-T0_f,-W0_f,-U0_m,-I0_m,-A0_m,-S0_m,-T0_m,-W0_m) %>% 
             mutate(
              Con_f = Con_f + (1*Con_f),
              Con_m = Con_m + (1*Con_m))  %>% #used this to manually discover the R0s used below 
                mutate(
                         psi_f = psi_f + (1 * psi_f) #used this to manually discover the R0s used below
                   )
#0.4658258
#0.1164564
NGMParams$U_m <- 300000
NGMParams$U_f <- 300000
NGMParams$I_m <- 0
NGMParams$I_f <- 0
NGMParams$A_m <- 0
NGMParams$A_f <- 0
NGMParams$S_m <- 0
NGMParams$S_f <- 0
NGMParams$T_m <- 0
NGMParams$T_f <- 0
NGMParams$W_m <- 0
NGMParams$W_f <- 0
NGMParams$N_m <-300000
NGMParams$N_f <-300000
colnames(NGMParams)[colnames(NGMParams)== "sensitivity_f"] <- "epsilon_f"
colnames(NGMParams)[colnames(NGMParams)== "sensitivity_m"] <- "epsilon_m"

NGMParams <- as.list(NGMParams)

#DFE
f = with(NGMParams, matrix(c(
  eval(f11), eval(f12), eval(f13), eval(f14), eval(f15),
  eval(f16), eval(f17), eval(f18), eval(f19), eval(f110),
  
  eval(f21), eval(f22), eval(f23), eval(f24), eval(f25),
  eval(f26), eval(f27), eval(f28), eval(f29), eval(f210),
  
  eval(f31), eval(f32), eval(f33), eval(f34), eval(f35),
  eval(f36), eval(f37), eval(f38), eval(f39), eval(f310),
  
  eval(f41), eval(f42), eval(f43), eval(f44), eval(f45),
  eval(f46), eval(f47), eval(f48), eval(f49), eval(f410),
  
  eval(f51), eval(f52), eval(f53), eval(f54), eval(f55),
  eval(f56), eval(f57), eval(f58), eval(f59), eval(f510),
  
  eval(f61), eval(f62), eval(f63), eval(f64), eval(f65),
  eval(f66), eval(f67), eval(f68), eval(f69), eval(f610),
  
  eval(f71), eval(f72), eval(f73), eval(f74), eval(f75),
  eval(f76), eval(f77), eval(f78), eval(f79), eval(f710),
  
  eval(f81), eval(f82), eval(f83), eval(f84), eval(f85),
  eval(f86), eval(f87), eval(f88), eval(f89), eval(f810),
  
  eval(f91), eval(f92), eval(f93), eval(f94), eval(f95),
  eval(f96), eval(f97), eval(f98), eval(f99), eval(f910),
  
  eval(f101), eval(f102), eval(f103), eval(f104), eval(f105),
  eval(f106), eval(f107), eval(f108), eval(f109), eval(f1010)
), nrow = 10, byrow = TRUE))

v = with(NGMParams, matrix(c(
  eval(v11), eval(v12), eval(v13), eval(v14), eval(v15),
  eval(v16), eval(v17), eval(v18), eval(v19), eval(v110),
  
  eval(v21), eval(v22), eval(v23), eval(v24), eval(v25),
  eval(v26), eval(v27), eval(v28), eval(v29), eval(v210),
  
  eval(v31), eval(v32), eval(v33), eval(v34), eval(v35),
  eval(v36), eval(v37), eval(v38), eval(v39), eval(v310),
  
  eval(v41), eval(v42), eval(v43), eval(v44), eval(v45),
  eval(v46), eval(v47), eval(v48), eval(v49), eval(v410),
  
  eval(v51), eval(v52), eval(v53), eval(v54), eval(v55),
  eval(v56), eval(v57), eval(v58), eval(v59), eval(v510),
  
  eval(v61), eval(v62), eval(v63), eval(v64), eval(v65),
  eval(v66), eval(v67), eval(v68), eval(v69), eval(v610),
  
  eval(v71), eval(v72), eval(v73), eval(v74), eval(v75),
  eval(v76), eval(v77), eval(v78), eval(v79), eval(v710),
  
  eval(v81), eval(v82), eval(v83), eval(v84), eval(v85),
  eval(v86), eval(v87), eval(v88), eval(v89), eval(v810),
  
  eval(v91), eval(v92), eval(v93), eval(v94), eval(v95),
  eval(v96), eval(v97), eval(v98), eval(v99), eval(v910),
  
  eval(v101), eval(v102), eval(v103), eval(v104), eval(v105),
  eval(v106), eval(v107), eval(v108), eval(v109), eval(v1010)
), nrow = 10, byrow = TRUE))


max(eigen(f %*% solve(v))$values)

#R0 of 1.072384 for standard params (1.038569 ASY)
#R0 of 1.34048 for 25% increase (1.298211 ASY)
#R0 of 1.608576 for 50% increase (1.557853 ASY)
#R0 of 2.144767 for 100% increase (2.077138 ASY)


############### Sensitivity Analysis ################
#Increase in Sensitivity (women)
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}

# Extracting the Treatment
Treatment_sen_W <- lapply(results, function(x) x[c(5,6,11,12,15),]) #T_f,W_f,T_m,W_m,prev
# 
# #female compartment zoomed in on Treatment 
# matplot(time_sen, Treatment_sen_W[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 3500),
#         xlab = "Time", ylab = "Screening Population (Women)")
# matlines(time_sen, Treatment_sen_W[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")
# 
# #female compartment zoomed in on Mistreatment 
# matplot(time_sen, Treatment_sen_W[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 40000),
#         xlab = "Time", ylab = "Screening Population (Women)")
# matlines(time_sen, Treatment_sen_W[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")
# 
# # matplot(time_sen, Treatment_sen[[1]][5,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
# #         xlim = c(0, 10000), ylim = c(0, 1),
# #         xlab = "Time", ylab = "Prevalence")
# # matlines(time_sen, Treatment_sen[[2]][5,], col = cols_sen_P[["P2"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[3]][5,], col = cols_sen_P[["P3"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[4]][5,], col = cols_sen_P[["P4"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[5]][5,], col = cols_sen_P[["P5"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[6]][5,], col = cols_sen_P[["P6"]], lty = 1)
# # legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")
# 
# #male compartment zoomed in on Treatment 
# matplot(time_sen, Treatment_sen_W[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 3500),
#         xlab = "Time", ylab = "Screening Population (Men)")
# matlines(time_sen, Treatment_sen_W[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")
# 
# #male compartment zoomed in on Mistreatment 
# matplot(time_sen, Treatment_sen_W[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 40000),
#         xlab = "Time", ylab = "Screening Population (Men)")
# matlines(time_sen, Treatment_sen_W[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
# matlines(time_sen, Treatment_sen_W[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")

#Increase in Sensitivity (men)
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}

# Extracting the Treatment
Treatment_sen_M <- lapply(results, function(x) x[c(5,6,11,12,15),]) #T_f,W_f,T_m,W_m,prev

# #female compartment zoomed in on Treatment 
# matplot(time_sen, Treatment_sen_M[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 2500),
#         xlab = "Time", ylab = "Screening Population (Women)")
# matlines(time_sen, Treatment_sen_M[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")
# 
# #female compartment zoomed in on Mistreatment 
# matplot(time_sen, Treatment_sen_M[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 40000),
#         xlab = "Time", ylab = "Screening Population (Women)")
# matlines(time_sen, Treatment_sen_M[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")
# 
# # matplot(time_sen, Treatment_sen[[1]][5,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
# #         xlim = c(0, 10000), ylim = c(0, 1),
# #         xlab = "Time", ylab = "Prevalence")
# # matlines(time_sen, Treatment_sen[[2]][5,], col = cols_sen_P[["P2"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[3]][5,], col = cols_sen_P[["P3"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[4]][5,], col = cols_sen_P[["P4"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[5]][5,], col = cols_sen_P[["P5"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[6]][5,], col = cols_sen_P[["P6"]], lty = 1)
# # legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")
# 
# #male compartment zoomed in on Treatment 
# matplot(time_sen, Treatment_sen_M[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 2500),
#         xlab = "Time", ylab = "Screening Population (Men)")
# matlines(time_sen, Treatment_sen_M[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")
# 
# #male compartment zoomed in on Mistreatment 
# matplot(time_sen, Treatment_sen[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 40000),
#         xlab = "Time", ylab = "Screening Population (Men)")
# matlines(time_sen, Treatment_sen_M[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
# matlines(time_sen, Treatment_sen_M[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")

#Increase in Sensitivity (both)
Sen_increase <- seq(0, 1, 0.1)
results <- vector("list", length(Sen_increase))
results2 <- vector("list", length(Sen_increase))

for (j in seq_along(Sen_increase)) {
  i <- Sen_increase[j]
  
  Screening <- LHS_params_final %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params <- as.list(Screening)
  sys <- dust_system_create(gono_model_generator(), params, n_particles = 10)
  dust_system_set_state_initial(sys)
  time_sen <- seq(0, 10000, by = 100 )
  y_sen <- dust_system_simulate(sys, time_sen)
  y_sen_mean <- apply(y_sen, c(1, 3), mean)
  
  results[[j]] <- y_sen_mean
  results2[[j]] <- params
  
}

# Extracting the Treatment
Treatment_sen_B <- lapply(results, function(x) x[c(5,6,11,12,15,3),]) 
# 
# #female compartment zoomed in on Treatment 
# matplot(time_sen, Treatment_sen_B[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 2500),
#         xlab = "Time", ylab = "Screening Population (Women)")
# matlines(time_sen, Treatment_sen_B[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")
# 
# #female compartment zoomed in on Mistreatment 
# matplot(time_sen, Treatment_sen_B[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 40000),
#         xlab = "Time", ylab = "Screening Population (Women)")
# matlines(time_sen, Treatment_sen_B[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")
# 
# # matplot(time_sen, Treatment_sen[[1]][5,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
# #         xlim = c(0, 10000), ylim = c(0, 1),
# #         xlab = "Time", ylab = "Prevalence")
# # matlines(time_sen, Treatment_sen[[2]][5,], col = cols_sen_P[["P2"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[3]][5,], col = cols_sen_P[["P3"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[4]][5,], col = cols_sen_P[["P4"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[5]][5,], col = cols_sen_P[["P5"]], lty = 1)
# # matlines(time_sen, Treatment_sen[[6]][5,], col = cols_sen_P[["P6"]], lty = 1)
# # legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")
# 
# #male compartment zoomed in on Treatment 
# matplot(time_sen, Treatment_sen_B[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 2500),
#         xlab = "Time", ylab = "Screening Population (Men)")
# matlines(time_sen, Treatment_sen_B[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_T, legend = names(cols_sen_T), bty = "n")
# 
# #male compartment zoomed in on Mistreatment 
# matplot(time_sen, Treatment_sen_B[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, 40000),
#         xlab = "Time", ylab = "Screening Population (Men)")
# matlines(time_sen, Treatment_sen_B[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
# matlines(time_sen, Treatment_sen_B[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)
# 
# legend("topright", lwd = 1, col = cols_sen_W, legend = names(cols_sen_W), bty = "n")


# matplot(time_sen, Treatment_sen[[1]][5,], col = cols_sen_P[["P1"]], lty = 1, type = "l", 
#         xlim = c(0, 10000), ylim = c(0, .2),
#         xlab = "Time (Days)", ylab = "Prevalence (%)",
#         main = "Prevalence estimate as Screening Sensitivity Increases in Men and Women")
# matlines(time_sen, Treatment_sen[[2]][5,], col = cols_sen_P[["P2"]], lty = 1)
# matlines(time_sen, Treatment_sen[[3]][5,], col = cols_sen_P[["P3"]], lty = 1)
# matlines(time_sen, Treatment_sen[[4]][5,], col = cols_sen_P[["P4"]], lty = 1)
# matlines(time_sen, Treatment_sen[[5]][5,], col = cols_sen_P[["P5"]], lty = 1)
# matlines(time_sen, Treatment_sen[[6]][5,], col = cols_sen_P[["P6"]], lty = 1)
# legend("topright", lwd = 1, col = cols_sen_P, legend = names(cols_sen_P), bty = "n")

############################## Graphs Final ###################################
######## MATPLOT #######

##TREATMENT ONLY
par(
  mfrow = c(3,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)
## Both sensitivities increase
#male compartment zoomed in on Treatment 

matplot(time_sen, Treatment_sen_B[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 5000),
        xlab = "Time (Days)", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_B[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)

#female compartment zoomed in on Treatment 
matplot(time_sen, Treatment_sen_B[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 5000),
        xlab = "Time (Days)", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_B[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)

#### Sensitivity increase male only

#male compartment zoomed in on Treatment 
matplot(time_sen, Treatment_sen_M[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 5000),
        xlab = "Time (Days)", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_M[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)

#female compartment zoomed in on Treatment 
matplot(time_sen, Treatment_sen_M[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 5000),
        xlab = "Time (Days)", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_M[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)

#### Sensitivity increase in women only

#male compartment zoomed in on Treatment 
matplot(time_sen, Treatment_sen_W[[1]][3,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 5000),
        xlab = "Time (Days)", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_W[[2]][3,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[3]][3,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[4]][3,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[5]][3,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[6]][3,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[7]][3,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[8]][3,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[9]][3,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[10]][3,], col = cols_sen_T[["T10"]], lty = 1)

#female compartment zoomed in on Treatment 
matplot(time_sen, Treatment_sen_W[[1]][1,], col = cols_sen_T[["T1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 5000),
        xlab = "Time (Days)", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_W[[2]][1,], col = cols_sen_T[["T2"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[3]][1,], col = cols_sen_T[["T3"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[4]][1,], col = cols_sen_T[["T4"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[5]][1,], col = cols_sen_T[["T5"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[6]][1,], col = cols_sen_T[["T6"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[7]][1,], col = cols_sen_T[["T7"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[8]][1,], col = cols_sen_T[["T8"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[9]][1,], col = cols_sen_T[["T9"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[10]][1,], col = cols_sen_T[["T10"]], lty = 1)

mtext("A", side = 2, outer = TRUE, at = 5/6, line = 1.5, cex = 1.5, font = 2)
mtext("B", side = 2, outer = TRUE, at = 3/6, line = 1.5, cex = 1.5, font = 2)
mtext("C", side = 2, outer = TRUE, at = 1/6, line = 1.5, cex = 1.5, font = 2)
legend(x = grconvertX(-.2, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_T), col = cols_sen_T, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5)


######### MISTREATMENT ONLY

par(
  mfrow = c(3,2),
  mar = c(4,4,2,1),
  oma = c(6, 4, 0, 2),
  xpd = NA
)

#male compartment zoomed in on Mistreatment 
matplot(time_sen, Treatment_sen_B[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 26000),
        xlab = "Time (Days)", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_B[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)

#female compartment zoomed in on Mistreatment 
matplot(time_sen, Treatment_sen_B[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 26000),
        xlab = "Time (Days)", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_B[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_B[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)

##### Sensitivity increase male only 

#male compartment zoomed in on Mistreatment 
matplot(time_sen, Treatment_sen_M[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 26000),
        xlab = "Time (Days)", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_M[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)

#female compartment zoomed in on Mistreatment 
matplot(time_sen, Treatment_sen_M[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 26000),
        xlab = "Time (Days)", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_M[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_M[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)

#### Sensitivity increase women only

#male compartment zoomed in on Mistreatment 
matplot(time_sen, Treatment_sen_W[[1]][4,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 26000),
        xlab = "Time (Days)", ylab = "Screening Population (Men)")
matlines(time_sen, Treatment_sen_W[[2]][4,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[3]][4,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[4]][4,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[5]][4,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[6]][4,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[7]][4,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[8]][4,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[9]][4,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[10]][4,], col = cols_sen_W[["W10"]], lty = 1)

#female compartment zoomed in on Mistreatment 
matplot(time_sen, Treatment_sen_W[[1]][2,], col = cols_sen_W[["W1"]], lty = 1, type = "l", 
        xlim = c(0, 10000), ylim = c(0, 26000),
        xlab = "Time (Days)", ylab = "Screening Population (Women)")
matlines(time_sen, Treatment_sen_W[[2]][2,], col = cols_sen_W[["W2"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[3]][2,], col = cols_sen_W[["W3"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[4]][2,], col = cols_sen_W[["W4"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[5]][2,], col = cols_sen_W[["W5"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[6]][2,], col = cols_sen_W[["W6"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[7]][2,], col = cols_sen_W[["W7"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[8]][2,], col = cols_sen_W[["W8"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[9]][2,], col = cols_sen_W[["W9"]], lty = 1)
matlines(time_sen, Treatment_sen_W[[10]][2,], col = cols_sen_W[["W10"]], lty = 1)


mtext("A", side = 2, outer = TRUE, at = 5/6, line = 1.5, cex = 1.5, font = 2)
mtext("B", side = 2, outer = TRUE, at = 3/6, line = 1.5, cex = 1.5, font = 2)
mtext("C", side = 2, outer = TRUE, at = 1/6, line = 1.5, cex = 1.5, font = 2)
legend(x = grconvertX(-.2, from="npc", to="user"),  
       y = grconvertY(-.5, from="npc", to="user"), 
       legend = names(cols_sen_W), col = cols_sen_W, 
       lwd = 1, horiz = TRUE, bty = "n", xjust = 0.5)



####### GGPLOT #########
########################################### Sen Increase both

Sen_increase_both <- seq(0, 2, 0.01)
results_both <- vector("list", length(Sen_increase_both))
results2_both <- vector("list", length(Sen_increase_both))

for (j in seq_along(Sen_increase_both)) {
  i <- Sen_increase_both[j]
  
  Screening_both <- LHS_params_final %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params_both <- as.list(Screening_both)
  sys_both <- dust_system_create(gono_model_generator(), params_both, n_particles = 10)
  dust_system_set_state_initial(sys_both)
  time_sen_both <- seq(0, 10000, by = 100 )
  y_sen_both <- dust_system_simulate(sys_both, time_sen_both)
  y_sen_mean_both <- apply(y_sen_both, c(1, 3), mean)
  
  results_both[[j]] <- y_sen_mean_both
  results2_both[[j]] <- params_both
}

Treatment_sen_org_both <- lapply(results_both, function(x) x[15,]) 
Treatment_sen_prev_both <- sapply(Treatment_sen_org_both, function(mat) mat[101])
Treatment_sen_prev_df1_both <- data.frame(Prevalence = Treatment_sen_prev_both, id = 1:201)

R0_increase_both <- c(.25,.5,1)
results3_both <- vector("list", length(R0_increase_both))
results4_both <- vector("list", length(R0_increase_both))

for (z in seq_along(R0_increase_both)) {
  
  y <- R0_increase_both[z]
  
  LHS_params_final_new_both <- LHS_params_final %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_both <- seq(0, 2, 0.01)
  results_both <- vector("list", length(Sen_increase_both))
  results2_both <- vector("list", length(Sen_increase_both))
  
  for (j in seq_along(Sen_increase_both)) {
    i <- Sen_increase_both[j]
    
    Screening_both <- LHS_params_final_new_both %>% 
      mutate(
        sensitivity_f = pmin(sensitivity_f + i, .99),
        sensitivity_m = pmin(sensitivity_m + i, .99))
    
    params_both <- as.list(Screening_both)
    sys_both <- dust_system_create(gono_model_generator(), params_both, n_particles = 10)
    dust_system_set_state_initial(sys_both)
    time_sen_both <- seq(0, 10000, by = 100 )
    y_sen_both <- dust_system_simulate(sys_both, time_sen_both)
    y_sen_mean_both <- apply(y_sen_both, c(1, 3), mean)
    
    results_both[[j]] <- y_sen_mean_both
    results2_both[[j]] <- params_both
  }
  
  results3_both[[z]] <- results_both
  results4_both[[z]] <- results2_both
}

Treatment_sen_both <- lapply(results3_both, function(lst) {
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_both <- lapply(Treatment_sen_both, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_both <- data.frame(Prevalence_R02 = Treatment_sen_prev_both[[1]], id = 1:201)
Treatment_sen_prev_df3_both <- data.frame(Prevalence_R03 = Treatment_sen_prev_both[[2]], id = 1:201)
Treatment_sen_prev_df4_both <- data.frame(Prevalence_R04 = Treatment_sen_prev_both[[3]], id = 1:201)

for (j in seq_along(Sen_increase_both)) {
  i <- Sen_increase_both[j]
  
  Screening_both <- LHS_params_final %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_both[[j]] <- Screening_both
}

results_comb_both <- do.call(rbind, results_both)
results_comb_both$id <- 1:201
results_comb_both <- left_join(results_comb_both, Treatment_sen_prev_df1_both, by = "id")
results_comb_both <- left_join(results_comb_both, Treatment_sen_prev_df2_both, by = "id")
results_comb_both <- left_join(results_comb_both, Treatment_sen_prev_df3_both, by = "id")
results_comb_both <- left_join(results_comb_both, Treatment_sen_prev_df4_both, by = "id")
results_comb_both$sen_increase <- seq(0, 2, 0.01)

results_comb_long_both <- results_comb_both %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_both, aes(x = sen_increase,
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
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

########################################### Sen Increase male

Sen_increase_male <- seq(0, 2, 0.01)
results_male <- vector("list", length(Sen_increase_male))
results2_male <- vector("list", length(Sen_increase_male))

for (j in seq_along(Sen_increase_male)) {
  i <- Sen_increase_male[j]
  
  Screening_male <- LHS_params_final %>% 
    mutate(sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params_male <- as.list(Screening_male)
  sys_male <- dust_system_create(gono_model_generator(), params_male, n_particles = 10)
  dust_system_set_state_initial(sys_male)
  time_sen_male <- seq(0, 10000, by = 100 )
  y_sen_male <- dust_system_simulate(sys_male, time_sen_male)
  y_sen_mean_male <- apply(y_sen_male, c(1, 3), mean)
  
  results_male[[j]] <- y_sen_mean_male
  results2_male[[j]] <- params_male
}

Treatment_sen_org_male <- lapply(results_male, function(x) x[15,]) 
Treatment_sen_prev_org_male <- sapply(Treatment_sen_org_male, function(mat) mat[101])
Treatment_sen_prev_df1_male <- data.frame(Prevalence = Treatment_sen_prev_org_male, id = 1:201)

R0_increase_male <- c(.25,.5,1)
results3_male <- vector("list", length(R0_increase_male))
results4_male <- vector("list", length(R0_increase_male))

for (z in seq_along(R0_increase_male)) {
  
  y <- R0_increase_male[z]
  
  LHS_params_final_new_male <- LHS_params_final %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_male <- seq(0, 2, 0.01)
  results_male <- vector("list", length(Sen_increase_male))
  results2_male <- vector("list", length(Sen_increase_male))
  
  for (j in seq_along(Sen_increase_male)) {
    i <- Sen_increase_male[j]
    
    Screening_male <- LHS_params_final_new_male %>% 
      mutate(sensitivity_m = pmin(sensitivity_m + i, .99))
    
    params_male <- as.list(Screening_male)
    sys_male <- dust_system_create(gono_model_generator(), params_male, n_particles = 10)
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
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_male <- lapply(Treatment_sen_male, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_male <- data.frame(Prevalence_R02 = Treatment_sen_prev_male[[1]], id = 1:201)
Treatment_sen_prev_df3_male <- data.frame(Prevalence_R03 = Treatment_sen_prev_male[[2]], id = 1:201)
Treatment_sen_prev_df4_male <- data.frame(Prevalence_R04 = Treatment_sen_prev_male[[3]], id = 1:201)

for (j in seq_along(Sen_increase_male)) {
  i <- Sen_increase_male[j]
  
  Screening_male <- LHS_params_final %>% 
    mutate(sensitivity_m = pmin(sensitivity_m + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_male[[j]] <- Screening_male
}

results_comb_male <- do.call(rbind, results_male)
results_comb_male$id <- 1:201
results_comb_male <- left_join(results_comb_male, Treatment_sen_prev_df1_male, by = "id")
results_comb_male <- left_join(results_comb_male, Treatment_sen_prev_df2_male, by = "id")
results_comb_male <- left_join(results_comb_male, Treatment_sen_prev_df3_male, by = "id")
results_comb_male <- left_join(results_comb_male, Treatment_sen_prev_df4_male, by = "id")
results_comb_male$sen_increase <- seq(0, 2, 0.01)

results_comb_long_male <- results_comb_male %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_male, aes(x = sen_increase,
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
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

########################################### Sen Increase female

Sen_increase_female <- seq(0, 2, 0.01)
results_female <- vector("list", length(Sen_increase_female))
results2_female <- vector("list", length(Sen_increase_female))

for (j in seq_along(Sen_increase_female)) {
  i <- Sen_increase_female[j]
  
  Screening_female <- LHS_params_final %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99))
  
  params_female <- as.list(Screening_female)
  sys_female <- dust_system_create(gono_model_generator(), params_female, n_particles = 10)
  dust_system_set_state_initial(sys_female)
  time_sen_female <- seq(0, 10000, by = 100 )
  y_sen_female <- dust_system_simulate(sys_female, time_sen_female)
  y_sen_mean_female <- apply(y_sen_female, c(1, 3), mean)
  
  results_female[[j]] <- y_sen_mean_female
  results2_female[[j]] <- params_female
}

Treatment_sen_org_female <- lapply(results_female, function(x) x[15,]) 
Treatment_sen_prev_org_female <- sapply(Treatment_sen_org_female, function(mat) mat[101])
Treatment_sen_prev_df1_female <- data.frame(Prevalence = Treatment_sen_prev_org_female, id = 1:201)

R0_increase_female <- c(.25,.5,1)
results3_female <- vector("list", length(R0_increase_female))
results4_female <- vector("list", length(R0_increase_female))

for (z in seq_along(R0_increase_female)) {
  
  y <- R0_increase_female[z]
  
  LHS_params_final_new_female <- LHS_params_final %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_female <- seq(0, 2, 0.01)
  results_female <- vector("list", length(Sen_increase_female))
  results2_female <- vector("list", length(Sen_increase_female))
  
  for (j in seq_along(Sen_increase_female)) {
    i <- Sen_increase_female[j]
    
    Screening_female <- LHS_params_final_new_female %>% 
      mutate(
        sensitivity_f = pmin(sensitivity_f + i, .99))
    
    params_female <- as.list(Screening_female)
    sys_female <- dust_system_create(gono_model_generator(), params_female, n_particles = 10)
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
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_female <- lapply(Treatment_sen_female, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_female <- data.frame(Prevalence_R02 = Treatment_sen_prev_female[[1]], id = 1:201)
Treatment_sen_prev_df3_female <- data.frame(Prevalence_R03 = Treatment_sen_prev_female[[2]], id = 1:201)
Treatment_sen_prev_df4_female <- data.frame(Prevalence_R04 = Treatment_sen_prev_female[[3]], id = 1:201)

for (j in seq_along(Sen_increase_female)) {
  i <- Sen_increase_female[j]
  
  Screening_female <- LHS_params_final %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_female[[j]] <- Screening_female
}

results_comb_female <- do.call(rbind, results_female)
results_comb_female$id <- 1:201
results_comb_female <- left_join(results_comb_female, Treatment_sen_prev_df1_female, by = "id")
results_comb_female <- left_join(results_comb_female, Treatment_sen_prev_df2_female, by = "id")
results_comb_female <- left_join(results_comb_female, Treatment_sen_prev_df3_female, by = "id")
results_comb_female <- left_join(results_comb_female, Treatment_sen_prev_df4_female, by = "id")
results_comb_female$sen_increase <- seq(0, 2, 0.01)

results_comb_long_female <- results_comb_female %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

ggplot(results_comb_long_female, aes(x = sen_increase,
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
  theme_linedraw() +
  theme(strip.text = element_blank(),
        strip.background = element_blank())

###############################Asymptomatic Shift################################################

LHS_params_final_Asy <- LHS_params_final %>%
  mutate(
    psi_f = psi_f + (1 * psi_f)
  )

########################################### Sen Increase both

Sen_increase_Asy <- seq(0, 2, 0.01)
results_Asy <- vector("list", length(Sen_increase_Asy))
results2_Asy <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params_Asy <- as.list(Screening_Asy)
  sys_Asy <- dust_system_create(gono_model_generator(), params_Asy, n_particles = 10)
  dust_system_set_state_initial(sys_Asy)
  time_sen_Asy <- seq(0, 10000, by = 100 )
  y_sen_Asy <- dust_system_simulate(sys_Asy, time_sen_Asy)
  y_sen_mean_Asy <- apply(y_sen_Asy, c(1, 3), mean)
  
  results_Asy[[j]] <- y_sen_mean_Asy
  results2_Asy[[j]] <- params_Asy
}

Treatment_sen_org_Asy <- lapply(results_Asy, function(x) x[15,]) 
Treatment_sen_prev_org_Asy <- sapply(Treatment_sen_org_Asy, function(mat) mat[101])
Treatment_sen_prev_df1_Asy <- data.frame(Prevalence = Treatment_sen_prev_org_Asy, id = 1:201)

R0_increase_Asy <- c(.25,.5,1)
results3_Asy <- vector("list", length(R0_increase_Asy))
results4_Asy <- vector("list", length(R0_increase_Asy))

for (z in seq_along(R0_increase_Asy)) {
  
  y <- R0_increase_Asy[z]
  
  LHS_params_final_new_Asy <- LHS_params_final_Asy %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_Asy <- seq(0, 2, 0.01)
  results_Asy <- vector("list", length(Sen_increase_Asy))
  results2_Asy <- vector("list", length(Sen_increase_Asy))
  
  for (j in seq_along(Sen_increase_Asy)) {
    i <- Sen_increase_Asy[j]
    
    Screening_Asy <- LHS_params_final_new_Asy %>% 
      mutate(
        sensitivity_f = pmin(sensitivity_f + i, .99),
        sensitivity_m = pmin(sensitivity_m + i, .99))
    
    params_Asy <- as.list(Screening_Asy)
    sys_Asy <- dust_system_create(gono_model_generator(), params_Asy, n_particles = 10)
    dust_system_set_state_initial(sys_Asy)
    time_sen_Asy <- seq(0, 10000, by = 100 )
    y_sen_Asy <- dust_system_simulate(sys_Asy, time_sen_Asy)
    y_sen_mean_Asy <- apply(y_sen_Asy, c(1, 3), mean)
    
    results_Asy[[j]] <- y_sen_mean_Asy
    results2_Asy[[j]] <- params_Asy
  }
  
  results3_Asy[[z]] <- results_Asy
  results4_Asy[[z]] <- results2_Asy
}

Treatment_sen_Asy <- lapply(results3_Asy, function(lst) {
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_Asy <- lapply(Treatment_sen_Asy, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_Asy <- data.frame(Prevalence_R02 = Treatment_sen_prev_Asy[[1]], id = 1:201)
Treatment_sen_prev_df3_Asy <- data.frame(Prevalence_R03 = Treatment_sen_prev_Asy[[2]], id = 1:201)
Treatment_sen_prev_df4_Asy <- data.frame(Prevalence_R04 = Treatment_sen_prev_Asy[[3]], id = 1:201)

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_Asy[[j]] <- Screening_Asy
}

results_comb_Asy <- do.call(rbind, results_Asy)
results_comb_Asy$id <- 1:201
results_comb_Asy <- left_join(results_comb_Asy, Treatment_sen_prev_df1_Asy, by = "id")
results_comb_Asy <- left_join(results_comb_Asy, Treatment_sen_prev_df2_Asy, by = "id")
results_comb_Asy <- left_join(results_comb_Asy, Treatment_sen_prev_df3_Asy, by = "id")
results_comb_Asy <- left_join(results_comb_Asy, Treatment_sen_prev_df4_Asy, by = "id")
results_comb_Asy$sen_increase <- seq(0, 2, 0.01)

results_comb_long_Asy <- results_comb_Asy %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_Asy$PSI_F <- "Reduced"
results_comb_long_both$PSI_F <- "Baseline"

results_comb_long_Asy <- results_comb_long_Asy %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_both <- results_comb_long_both %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_both_Asy <- bind_rows(results_comb_long_Asy, results_comb_long_both)
results_comb_both_Asy$PSI_F <- as.factor(results_comb_both_Asy$PSI_F)

Eq_Sen_Both <- ggplot(results_comb_both_Asy,
                      aes(x = sen_increase,
                          y = percent_change_prev,
                          color = Scenario,
                          linetype = PSI_F)) +
  geom_line() +
  ylim(-1,0) +
  facet_wrap(~ PSI_F, ncol = 1) +
  labs(
    x = "Sensitivity Increase (%)",
    y = "Prevalence",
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
Eq_Sen_Both <- Eq_Sen_Both +
  theme(legend.position = "none")

########################################### Sen Increase male
Sen_increase_Asy <- seq(0, 2, 0.01)
results_Asy_male <- vector("list", length(Sen_increase_Asy))
results2_Asy_male <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy_male <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params_Asy_male <- as.list(Screening_Asy_male)
  sys_Asy_male <- dust_system_create(gono_model_generator(), params_Asy_male, n_particles = 10)
  dust_system_set_state_initial(sys_Asy_male)
  time_sen_Asy <- seq(0, 10000, by = 100 )
  y_sen_Asy_male <- dust_system_simulate(sys_Asy_male, time_sen_Asy)
  y_sen_mean_Asy_male <- apply(y_sen_Asy_male, c(1, 3), mean)
  
  results_Asy_male[[j]] <- y_sen_mean_Asy_male
  results2_Asy_male[[j]] <- params_Asy_male
}

Treatment_sen_org_Asy_male <- lapply(results_Asy_male, function(x) x[15,]) 
Treatment_sen_prev_org_Asy_male <- sapply(Treatment_sen_org_Asy_male, function(mat) mat[101])
Treatment_sen_prev_df1_Asy_male <- data.frame(Prevalence = Treatment_sen_prev_org_Asy_male, id = 1:201)

R0_increase_Asy <- c(.25,.5,1)
results3_Asy_male <- vector("list", length(R0_increase_Asy))
results4_Asy_male <- vector("list", length(R0_increase_Asy))

for (z in seq_along(R0_increase_Asy)) {
  
  y <- R0_increase_Asy[z]
  
  LHS_params_final_new_Asy <- LHS_params_final_Asy %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_Asy <- seq(0, 2, 0.01)
  results_Asy_male <- vector("list", length(Sen_increase_Asy))
  results2_Asy_male <- vector("list", length(Sen_increase_Asy))
  
  for (j in seq_along(Sen_increase_Asy)) {
    i <- Sen_increase_Asy[j]
    
    Screening_Asy_male <- LHS_params_final_new_Asy %>% 
      mutate(
        sensitivity_m = pmin(sensitivity_m + i, .99))
    
    params_Asy_male <- as.list(Screening_Asy_male)
    sys_Asy_male <- dust_system_create(gono_model_generator(), params_Asy_male, n_particles = 10)
    dust_system_set_state_initial(sys_Asy_male)
    time_sen_Asy <- seq(0, 10000, by = 100 )
    y_sen_Asy_male <- dust_system_simulate(sys_Asy_male, time_sen_Asy)
    y_sen_mean_Asy_male <- apply(y_sen_Asy_male, c(1, 3), mean)
    
    results_Asy_male[[j]] <- y_sen_mean_Asy_male
    results2_Asy_male[[j]] <- params_Asy_male 
  }
  
  results3_Asy_male[[z]] <- results_Asy_male
  results4_Asy_male[[z]] <- results2_Asy_male
}

Treatment_sen_Asy_male <- lapply(results3_Asy_male, function(lst) {
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_Asy_male <- lapply(Treatment_sen_Asy_male, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_Asy_male <- data.frame(Prevalence_R02 = Treatment_sen_prev_Asy_male[[1]], id = 1:201)
Treatment_sen_prev_df3_Asy_male <- data.frame(Prevalence_R03 = Treatment_sen_prev_Asy_male[[2]], id = 1:201)
Treatment_sen_prev_df4_Asy_male <- data.frame(Prevalence_R04 = Treatment_sen_prev_Asy_male[[3]], id = 1:201)

results_Asy_screening_m <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_m = pmin(sensitivity_m + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_Asy_screening_m[[j]] <- Screening_Asy
}

results_comb_Asy_male <- do.call(rbind, results_Asy_screening_m)
results_comb_Asy_male$id <- 1:201
results_comb_Asy_male <- left_join(results_comb_Asy_male, Treatment_sen_prev_df1_Asy_male, by = "id")
results_comb_Asy_male <- left_join(results_comb_Asy_male, Treatment_sen_prev_df2_Asy_male, by = "id")
results_comb_Asy_male <- left_join(results_comb_Asy_male, Treatment_sen_prev_df3_Asy_male, by = "id")
results_comb_Asy_male <- left_join(results_comb_Asy_male, Treatment_sen_prev_df4_Asy_male, by = "id")
results_comb_Asy_male$sen_increase <- seq(0, 2, 0.01)

results_comb_long_Asy_male <- results_comb_Asy_male %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_Asy_male$PSI_F <- "Reduced"
results_comb_long_male$PSI_F <- "Baseline"

results_comb_long_Asy_male <- results_comb_long_Asy_male %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_male <- results_comb_long_male %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_both_Asy_male <- bind_rows(results_comb_long_Asy_male, results_comb_long_male)
results_comb_both_Asy_male$PSI_F <- as.factor(results_comb_both_Asy_male$PSI_F)

Eq_Sen_Male <- ggplot(results_comb_both_Asy_male,
                      aes(x = sensitivity_m,
                          y = percent_change_prev,
                          color = Scenario,
                          linetype = PSI_F)) +
  geom_line() +
  ylim(-1,0) +
  facet_wrap(~ PSI_F, ncol = 1) +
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
Eq_Sen_Male <- Eq_Sen_Male +
  theme(legend.position = "none")

########################################### Sen Increase female
Sen_increase_Asy <- seq(0, 2, 0.01)
results_Asy_female <- vector("list", length(Sen_increase_Asy))
results2_Asy_female <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy_female <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99))
  
  params_Asy_female <- as.list(Screening_Asy_female)
  sys_Asy_female <- dust_system_create(gono_model_generator(), params_Asy_female, n_particles = 10)
  dust_system_set_state_initial(sys_Asy_female)
  time_sen_Asy <- seq(0, 10000, by = 100 )
  y_sen_Asy_female <- dust_system_simulate(sys_Asy_female, time_sen_Asy)
  y_sen_mean_Asy_female <- apply(y_sen_Asy_female, c(1, 3), mean)
  
  results_Asy_female[[j]] <- y_sen_mean_Asy_female
  results2_Asy_female[[j]] <- params_Asy_female
}

Treatment_sen_org_Asy_female <- lapply(results_Asy_female, function(x) x[15,]) 
Treatment_sen_prev_org_Asy_female <- sapply(Treatment_sen_org_Asy_female, function(mat) mat[101])
Treatment_sen_prev_df1_Asy_female <- data.frame(Prevalence = Treatment_sen_prev_org_Asy_female, id = 1:201)

R0_increase_Asy <- c(.25,.5,1)
results3_Asy_female <- vector("list", length(R0_increase_Asy))
results4_Asy_female <- vector("list", length(R0_increase_Asy))

for (z in seq_along(R0_increase_Asy)) {
  
  y <- R0_increase_Asy[z]
  
  LHS_params_final_new_Asy <- LHS_params_final_Asy %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_Asy <- seq(0, 2, 0.01)
  results_Asy_female <- vector("list", length(Sen_increase_Asy))
  results2_Asy_female <- vector("list", length(Sen_increase_Asy))
  
  for (j in seq_along(Sen_increase_Asy)) {
    i <- Sen_increase_Asy[j]
    
    Screening_Asy_female <- LHS_params_final_new_Asy %>% 
      mutate(
        sensitivity_f = pmin(sensitivity_f + i, .99))
    
    params_Asy_female <- as.list(Screening_Asy_female)
    sys_Asy_female <- dust_system_create(gono_model_generator(), params_Asy_female, n_particles = 10)
    dust_system_set_state_initial(sys_Asy_female)
    time_sen_Asy <- seq(0, 10000, by = 100 )
    y_sen_Asy_female <- dust_system_simulate(sys_Asy_female, time_sen_Asy)
    y_sen_mean_Asy_female <- apply(y_sen_Asy_female, c(1, 3), mean)
    
    results_Asy_female[[j]] <- y_sen_mean_Asy_female
    results2_Asy_female[[j]] <- params_Asy_female 
  }
  
  results3_Asy_female[[z]] <- results_Asy_female
  results4_Asy_female[[z]] <- results2_Asy_female
}

Treatment_sen_Asy_female <- lapply(results3_Asy_female, function(lst) {
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_Asy_female <- lapply(Treatment_sen_Asy_female, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_Asy_female <- data.frame(Prevalence_R02 = Treatment_sen_prev_Asy_female[[1]], id = 1:201)
Treatment_sen_prev_df3_Asy_female <- data.frame(Prevalence_R03 = Treatment_sen_prev_Asy_female[[2]], id = 1:201)
Treatment_sen_prev_df4_Asy_female <- data.frame(Prevalence_R04 = Treatment_sen_prev_Asy_female[[3]], id = 1:201)

results_Asy_screening_f <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_Asy_screening_f[[j]] <- Screening_Asy
}

results_comb_Asy_female <- do.call(rbind, results_Asy_screening_f)
results_comb_Asy_female$id <- 1:201
results_comb_Asy_female <- left_join(results_comb_Asy_female, Treatment_sen_prev_df1_Asy_female, by = "id")
results_comb_Asy_female <- left_join(results_comb_Asy_female, Treatment_sen_prev_df2_Asy_female, by = "id")
results_comb_Asy_female <- left_join(results_comb_Asy_female, Treatment_sen_prev_df3_Asy_female, by = "id")
results_comb_Asy_female <- left_join(results_comb_Asy_female, Treatment_sen_prev_df4_Asy_female, by = "id")
results_comb_Asy_female$sen_increase <- seq(0, 2, 0.01)

results_comb_long_Asy_female <- results_comb_Asy_female %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_Asy_female$PSI_F <- "32%"
results_comb_long_female$PSI_F <- "16%"

results_comb_long_Asy_female <- results_comb_long_Asy_female %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_female <- results_comb_long_female %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_both_Asy_female <- bind_rows(results_comb_long_Asy_female, results_comb_long_female)
results_comb_both_Asy_female$PSI_F <- factor(
  results_comb_both_Asy_female$PSI_F, 
  levels = c("16%", "32%")
)

results_comb_both_Asy_female <- results_comb_both_Asy_female %>%
  mutate(
    Scenario = case_when(
      Scenario == "Prevalence"      ~ "1.07 (1.04 at 32%)",
      Scenario == "Prevalence_R02"  ~ "1.34 (1.30 at 32%)",
      Scenario == "Prevalence_R03"  ~ "1.61 (1.56 at 32%)",
      Scenario == "Prevalence_R04"  ~ "2.14 (2.08 at 32%)",
      TRUE ~ Scenario
    )
  )
#R0 of 1.072384 for standard params (1.038569 ASY)
#R0 of 1.34048 for 25% increase (1.298211 ASY)
#R0 of 1.608576 for 50% increase (1.557853 ASY)
#R0 of 2.144767 for 100% increase (2.077138 ASY)
Eq_Sen_Female <- ggplot(results_comb_both_Asy_female,
                        aes(x = sensitivity_f,
                            y = percent_change_prev,
                            color = Scenario,
                            linetype = PSI_F)) +
  geom_line() +
  ylim(-1,0) +
  facet_wrap(~ PSI_F, ncol = 1) +
  labs(
    x = "Female Sensitivity",
    y = "Percent Prevalence Decrease",
    color = "R0 Value",
    linetype = "Female Symptomatic Prevalence"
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

legend <- get_legend(
  Eq_Sen_Female + 
    theme(legend.position = "bottom",
          legend.direction = "vertical", 
          legend.box = "horizontal",           
          legend.key.size = unit(0.4, "cm"), 
          legend.text = element_text(size = 7),  
          legend.title = element_text(size = 11)) 
)

Eq_Sen_Female <- Eq_Sen_Female +
  theme(legend.position = "none")
Eq_Sen_Male <- Eq_Sen_Male +
  theme(legend.position = "none")
Eq_Sen_Both <- Eq_Sen_Both +
  theme(legend.position = "none")

########################################### Sen Increase both
Sen_increase_Asy <- seq(0, 2, 0.01)
results_Asy_both <- vector("list", length(Sen_increase_Asy))
results2_Asy_both <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy_both <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99))
  
  params_Asy_both <- as.list(Screening_Asy_both)
  sys_Asy_both <- dust_system_create(gono_model_generator(), params_Asy_both, n_particles = 10)
  dust_system_set_state_initial(sys_Asy_both)
  time_sen_Asy <- seq(0, 10000, by = 100 )
  y_sen_Asy_both <- dust_system_simulate(sys_Asy_both, time_sen_Asy)
  y_sen_mean_Asy_both <- apply(y_sen_Asy_both, c(1, 3), mean)
  
  results_Asy_both[[j]] <- y_sen_mean_Asy_both
  results2_Asy_both[[j]] <- params_Asy_both
}

Treatment_sen_org_Asy_both <- lapply(results_Asy_both, function(x) x[15,]) 
Treatment_sen_prev_org_Asy_both <- sapply(Treatment_sen_org_Asy_both, function(mat) mat[101])
Treatment_sen_prev_df1_Asy_both <- data.frame(Prevalence = Treatment_sen_prev_org_Asy_both, id = 1:201)

R0_increase_Asy <- c(.25,.5,1)
results3_Asy_both <- vector("list", length(R0_increase_Asy))
results4_Asy_both <- vector("list", length(R0_increase_Asy))

for (z in seq_along(R0_increase_Asy)) {
  
  y <- R0_increase_Asy[z]
  
  LHS_params_final_new_Asy <- LHS_params_final_Asy %>% 
    mutate(
      Con_f = Con_f + (y*Con_f),
      Con_m = Con_m + (y*Con_m))
  
  Sen_increase_Asy <- seq(0, 2, 0.01)
  results_Asy_both <- vector("list", length(Sen_increase_Asy))
  results2_Asy_both <- vector("list", length(Sen_increase_Asy))
  
  for (j in seq_along(Sen_increase_Asy)) {
    i <- Sen_increase_Asy[j]
    
    Screening_Asy_both <- LHS_params_final_new_Asy %>% 
      mutate(
        sensitivity_f = pmin(sensitivity_f + i, .99),
        sensitivity_m = pmin(sensitivity_m + i, .99))
    
    params_Asy_both <- as.list(Screening_Asy_both)
    sys_Asy_both <- dust_system_create(gono_model_generator(), params_Asy_both, n_particles = 10)
    dust_system_set_state_initial(sys_Asy_both)
    time_sen_Asy <- seq(0, 10000, by = 100 )
    y_sen_Asy_both <- dust_system_simulate(sys_Asy_both, time_sen_Asy)
    y_sen_mean_Asy_both <- apply(y_sen_Asy_both, c(1, 3), mean)
    
    results_Asy_both[[j]] <- y_sen_mean_Asy_both
    results2_Asy_both[[j]] <- params_Asy_both 
  }
  
  results3_Asy_both[[z]] <- results_Asy_both
  results4_Asy_both[[z]] <- results2_Asy_both
}

Treatment_sen_Asy_both <- lapply(results3_Asy_both, function(lst) {
  lapply(lst, function(mat) mat[15, ])
})

Treatment_sen_prev_Asy_both <- lapply(Treatment_sen_Asy_both, function(lst) {
  sapply(lst, function(col_vec) col_vec[101])
})

Treatment_sen_prev_df2_Asy_both <- data.frame(Prevalence_R02 = Treatment_sen_prev_Asy_both[[1]], id = 1:201)
Treatment_sen_prev_df3_Asy_both <- data.frame(Prevalence_R03 = Treatment_sen_prev_Asy_both[[2]], id = 1:201)
Treatment_sen_prev_df4_Asy_both <- data.frame(Prevalence_R04 = Treatment_sen_prev_Asy_both[[3]], id = 1:201)

results_Asy_screening_both <- vector("list", length(Sen_increase_Asy))

for (j in seq_along(Sen_increase_Asy)) {
  i <- Sen_increase_Asy[j]
  
  Screening_Asy <- LHS_params_final_Asy %>% 
    mutate(
      sensitivity_f = pmin(sensitivity_f + i, .99),
      sensitivity_m = pmin(sensitivity_m + i, .99)) %>% 
    select(sensitivity_f, sensitivity_m)
  
  results_Asy_screening_both[[j]] <- Screening_Asy
}

results_comb_Asy_both <- do.call(rbind, results_Asy_screening_both)
results_comb_Asy_both$id <- 1:201
results_comb_Asy_both <- left_join(results_comb_Asy_both, Treatment_sen_prev_df1_Asy_both, by = "id")
results_comb_Asy_both <- left_join(results_comb_Asy_both, Treatment_sen_prev_df2_Asy_both, by = "id")
results_comb_Asy_both <- left_join(results_comb_Asy_both, Treatment_sen_prev_df3_Asy_both, by = "id")
results_comb_Asy_both <- left_join(results_comb_Asy_both, Treatment_sen_prev_df4_Asy_both, by = "id")
results_comb_Asy_both$sen_increase <- seq(0, 2, 0.01)

results_comb_long_Asy_both <- results_comb_Asy_both %>%
  pivot_longer(
    cols = starts_with("Prevalence"),
    names_to = "Scenario",
    values_to = "Prevalence"
  )

results_comb_long_Asy_both$PSI_F <- "32%"
results_comb_long_both$PSI_F <- "16%"

results_comb_long_Asy_both <- results_comb_long_Asy_both %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_long_both <- results_comb_long_both %>% 
  group_by(Scenario, PSI_F) %>% 
  mutate(baseline_prev = Prevalence[sen_increase == 0][1],
         percent_change_prev   = -(baseline_prev - Prevalence)/baseline_prev)

results_comb_both_Asy_both <- bind_rows(results_comb_long_Asy_both, results_comb_long_both)
results_comb_both_Asy_both$PSI_F <- factor(
  results_comb_both_Asy_both$PSI_F, 
  levels = c("16%", "32%")
)

results_comb_both_Asy_both <- results_comb_both_Asy_both %>%
  mutate(
    Scenario = case_when(
      Scenario == "Prevalence"      ~ "1.07 (1.04 at 32%)",
      Scenario == "Prevalence_R02"  ~ "1.34 (1.30 at 32%)",
      Scenario == "Prevalence_R03"  ~ "1.61 (1.56 at 32%)",
      Scenario == "Prevalence_R04"  ~ "2.14 (2.08 at 32%)",
      TRUE ~ Scenario
    )
  )

Eq_Sen_Both <- ggplot(results_comb_both_Asy_both,
                      aes(x = sensitivity_f,
                          y = percent_change_prev,
                          color = Scenario,
                          linetype = PSI_F)) +
  geom_line() +
  ylim(-1,0) +
  facet_wrap(~ PSI_F, ncol = 1) +
  labs(
    x = "Female Sensitivity",
    y = "Percent Prevalence Decrease",
    color = "R0 Value",
    linetype = "Female Symptomatic Prevalence"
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

################ Creating Graph plots ########################

gridplot <- plot_grid(Eq_Sen_Male, Eq_Sen_Female,
                      ncol = 2,
                      labels = c("A", "B"),
                      label_x = 0.02,
                      label_y = 0.98,
                      label_size = 8,
                      align = "v",
                      axis = "lr",
                      legend
)


