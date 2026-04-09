library(odin2)
library(odin)
library(dust2)

gono_model_generator <- odin2::odin({

beta  <- parameter() #transmission rate



## Core equations for transitions between compartments:

deriv(U) <- entrants - n_UI - exr * U +
  n_AU + n_TU + n_WU

deriv(I) <- n_UI - (sigma + exr) * I

deriv(A) <- (1 - psi) * sigma * I - #n_AH - AH is Asymtomatic to healthseeking
  n_AU - exr * A 

deriv(S) <- psi * sigma * I - n_SH - #SH - Symtomatic to healthseeking
  exr * S

deriv(T) <- n_ST - exr * T - n_TU # removed + n_AT

deriv(W) <-  n_SW - exr * W - n_WU # removed n_AW +

## Update population size
N <- U + I + A + S + T + W

entrants <- enr 

# calculate force of infection
C <- (I + A + S)
prop_C <- C/N

lambda <-beta * prop_C


n_UI    <- lambda * U
#n_AH    <- zeta * A
#n_AW    <- theta * (1 - phi) * n_AH
#n_AT    <- theta * phi * n_AH
n_AU    <-  nu * A  # + (1 - theta) * n_AH also removed (1 - zeta) *
n_SH    <- mu * S
n_SW    <- (1 - epsilon) * n_SH
n_ST    <- epsilon * n_SH
n_TU    <- rho * T
n_WU    <- K * W


## Set up compartments
## Initial states are all 0 as we will provide a state vector
initial(U) <- U0
initial(I) <- I0
initial(A) <- A0
initial(S) <- S0
initial(T) <- T0
initial(W) <- W0

U0 <- parameter()
I0 <- parameter()
A0 <- parameter()
S0 <- parameter()
T0 <- parameter()
W0 <- parameter()

## Parameters
enr       <- parameter() # Rate of entry into population
exr       <- parameter() # Rate of exit from population
epsilon   <- parameter() # Proportion of correct treatment Symptomatic
#phi       <- parameter() # Proportion of correct treatment Asymptomatic
sigma     <- parameter() # Rate of developing symptoms
psi       <- parameter() # Proportion of infections that develop symptoms
nu        <- parameter() # Rate of natural recovery from asymptomatic infection
mu        <- parameter() # Rate of treatment seeking symptomatic
#zeta      <- parameter()  Rate of treatment seeking asymptomatic
rho       <- parameter() # Rate of recovery after treatment
K         <- parameter() # Rate of recovery after failed treatment
#theta     <- parameter() # Proportion to actually receive treatment 

})

pars <- list(
  beta = 0.25,
  enr = 10,
  exr = 0.00006,
  sigma = 0.1,
  psi = 0.4,
  nu = 0.0056,
  mu = 0.14,
  # zeta = 0.1,
  epsilon = 0.8,
  # phi = 0.6,
  rho = 1,
  K = 0.0056,
  # theta = 0.7,
  U0 = 80000,   # Susceptible
  I0 = 1000,    # Incubation
  A0 = 7000,    # Asymptomatic infected
  S0 = 7000,    # Symptomatic infected
  T0 = 2000,    # Under treatment
  W0 = 3000     # failed treatment
)


sys <- dust_system_create(gono_model_generator(), pars, n_particles = 10)

dust_system_set_state_initial(sys)

time <- 0:100

y <- dust_system_simulate(sys, time)

cols <- c(U = "#8c8cd9", I = "#cc0044", A = "#999966", S = "orange", T = "grey", W = "darkred" )
          
matplot(time, t(y[1, , ]), col = cols[["U"]], lty = 1, type = "l", 
        xlim = c(0, 100), ylim = c(0, 100000),
        xlab = "Time", ylab = "Number of infecteds")
matlines(time, t(y[2, , ]), col = cols[["I"]], lty = 1)
matlines(time, t(y[3, , ]), col = cols[["A"]], lty = 1)
matlines(time, t(y[4, , ]), col = cols[["S"]], lty = 1)
matlines(time, t(y[5, , ]), col = cols[["T"]], lty = 1)
matlines(time, t(y[6, , ]), col = cols[["W"]], lty = 1)
legend("topright", lwd = 1, col = cols, legend = names(cols), bty = "n")
