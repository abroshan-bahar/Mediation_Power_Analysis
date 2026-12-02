
##################################################
# BAYESIAN POWER ANALYSIS FOR SIMPLE MEDIATION
##################################################

rm(list = ls(all = TRUE))
#install.packages('rstudioapi')
library (rstudioapi)
##################################################
# 1. INSTALL AND LOAD PACKAGES
##################################################

if (!requireNamespace("rstan", quietly = TRUE)) {
  install.packages(
    "rstan",
    repos = "https://cloud.r-project.org",
    dependencies = TRUE
  )
}

library(rstan)

rstan_options(auto_write = TRUE)

options(mc.cores = 1)

set.seed(123456789)


##################################################
# 2. COMPILE STAN MODEL
##################################################

modelFile <- "mediation.stan"

stanModel <- stan_model(modelFile)


##################################################
# 3. DEFINE POPULATION PARAMETERS
##################################################

# Expected electoral participation
p_control <- 0.80
p_intervention <- 0.90

# Expected effect of intervention on mediator
a_true <- 0.30

# Expected effect of mediator on voting
OR_true <- 1.50
b_true <- log(OR_true)

# Mediator population parameters
alpha_M_true <- 0
sigma_true <- 1

# Target statistical power
target_power <- 0.95

# Posterior credible interval
cred_level <- 0.95

# Expected dropout and exclusions
attrition <- 0.20

# Points for numerical integration
K <- 100

z <- qnorm(((1:K) - 0.5) / K)


##################################################
# 4. CALIBRATE LOGISTIC REGRESSION PARAMETERS
##################################################

# Calculate intercept for 80% control turnout

alpha_Y_true <- uniroot(
  
  function(intercept) {
    
    mean(plogis(
      intercept +
        b_true * (alpha_M_true + sigma_true * z)
    )) - p_control
    
  },
  
  interval = c(-20, 20)
  
)$root


# Calculate direct effect for 90% intervention turnout

c_prime_true <- uniroot(
  
  function(c_prime) {
    
    mean(plogis(
      alpha_Y_true +
        c_prime +
        b_true * (
          alpha_M_true +
            a_true +
            sigma_true * z
        )
    )) - p_intervention
    
  },
  
  interval = c(-20, 20)
  
)$root


##################################################
# 5. SIMULATE ONE EXPERIMENT
##################################################

simulate_data <- function(N) {
  
  stopifnot(N %% 2 == 0)
  
  # Equal allocation to the two groups
  X <- rep(c(0, 1), each = N / 2)
  
  # Generate mediator scores
  M <- rnorm(
    
    n = N,
    
    mean = alpha_M_true + a_true * X,
    
    sd = sigma_true
    
  )
  
  # Calculate voting probabilities
  p <- plogis(
    
    alpha_Y_true +
      c_prime_true * X +
      b_true * M
    
  )
  
  # Simulate voting behaviour
  Y <- rbinom(
    
    n = N,
    size = 1,
    prob = p
    
  )
  
  # Prepare data for Stan
  dataList <- list(
    
    N = N,
    X = X,
    M = M,
    Y = Y,
    K = K,
    z = z
    
  )
  
  return(dataList)
  
}


##################################################
# 6. MCMC SETTINGS
##################################################

nChains <- 4

nIter <- 2000

nWarmup <- 1000


##################################################
# 7. FIT STAN MODEL TO ONE SIMULATED DATASET
##################################################


fit_mediation <- function(dataList) {
  
  fit <- sampling(
    object = stanModel,
    data = dataList,
    chains = 4,
    cores = 1,
    iter = 2000,
    warmup = 1000,
    seed = sample.int(100000000, 1),
    
    control = list(
      adapt_delta = 0.95,
      max_treedepth = 12
    ),
    
    refresh = 100
  )
  
  # Check whether sampling was successful
  if (fit@mode != 0) {
    stop("Stan failed to generate posterior samples.")
  }
  
  # Extract sampler information
  sampler <- get_sampler_params(
    fit,
    inc_warmup = FALSE
  )
  
  # Check whether all four chains contain samples
  if (
    length(sampler) != 4 ||
    !all(vapply(sampler, is.matrix, logical(1))) ||
    !all(vapply(sampler, nrow, integer(1)) > 0)
  ) {
    stop("One or more Stan chains failed.")
  }
  
  # Check divergent transitions
  divergences <- sum(vapply(
    sampler,
    function(x) sum(x[, "divergent__"]),
    numeric(1)
  ))
  
  # Check maximum treedepth
  treedepth_hits <- sum(vapply(
    sampler,
    function(x) sum(x[, "treedepth__"] >= 12),
    numeric(1)
  ))
  
  # Check convergence
  diagnostics <- summary(
    fit,
    pars = c(
      "alpha_M",
      "alpha_Y",
      "a",
      "b",
      "c_prime",
      "sigma",
      "indirect_RD"
    )
  )$summary
  
  if (
    any(!is.finite(diagnostics[, "Rhat"])) ||
    any(diagnostics[, "Rhat"] > 1.01) ||
    any(!is.finite(diagnostics[, "n_eff"])) ||
    any(diagnostics[, "n_eff"] < 400) ||
    divergences > 0 ||
    treedepth_hits > 0
  ) {
    stop("MCMC diagnostics failed. Inspect the fit.")
  }
  
  return(fit)
}



##################################################
# 8. MONTE CARLO POWER ANALYSIS
##################################################

run_power <- function(N, nSim = 100) {
  
  detected <- logical(nSim)
  
  tail_prob <- (1 - cred_level) / 2
  
  for (s in seq_len(nSim)) {
    
    # Generate a new simulated experiment
    dataList <- simulate_data(N)
    
    # Estimate posterior distributions
    fit <- fit_mediation(dataList)
    
    # Extract posterior samples
    posterior <- rstan::extract(
      
      fit,
      
      pars = "indirect_RD"
      
    )
    
    indirect <- posterior$indirect_RD
    
    # Calculate posterior credible interval
    CI <- quantile(
      
      indirect,
      
      probs = c(
        tail_prob,
        1 - tail_prob
      )
    )
    
    # Does the credible interval exclude zero?
    detected[s] <- (
      
      CI[1] > 0 | CI[2] < 0
      
    )
    
    cat(
      
      "N =", N,
      
      "| Simulation =", s,
      
      "| Detected =", detected[s],
      
      "\n"
      
    )
    
  }
  
  # Estimated statistical power
  power <- mean(detected)
  
  # Monte Carlo standard error
  MCSE <- sqrt(
    
    power * (1 - power) / nSim
    
  )
  
  # Confidence interval for estimated power
  power_CI <- binom.test(
    
    sum(detected),
    nSim
    
  )$conf.int
  
  return(c(
    
    power = power,
    
    MCSE = MCSE,
    
    lower = power_CI[1],
    
    upper = power_CI[2]
    
  ))
  
}


##################################################
# 9. TEST THE CODE
##################################################

# Start with a small number of simulations

test_results <- run_power(
  
  N = 600,
  
  nSim = 10
  
)

print(test_results)


##################################################
# 10. CANDIDATE SAMPLE SIZES
##################################################

sample_sizes <- seq(
  
  from = 200,
  
  to = 1600,
  
  by = 100
  
)

# Preliminary number of simulated experiments
nSim <- 100


##################################################
# 11. ESTIMATE POWER FOR EACH SAMPLE SIZE
##################################################

results <- data.frame(
  
  N = sample_sizes,
  
  Power = NA_real_,
  
  MCSE = NA_real_,
  
  Lower_CI = NA_real_,
  
  Upper_CI = NA_real_
  
)

for (i in seq_along(sample_sizes)) {
  
  result <- run_power(
    
    N = sample_sizes[i],
    
    nSim = nSim
    
  )
  
  results$Power[i] <- result["power"]
  
  results$MCSE[i] <- result["MCSE"]
  
  results$Lower_CI[i] <- result["lower"]
  
  results$Upper_CI[i] <- result["upper"]
  
  # Save intermediate results
  write.csv(
    
    results,
    
    "mediation_power_results.csv",
    
    row.names = FALSE
    
  )
  
}

print(results)


##################################################
# 12. DETERMINE REQUIRED SAMPLE SIZE
##################################################

eligible <- results$N[
  
  results$Power >= target_power
  
]

if (length(eligible) > 0) {
  
  required_N <- min(eligible)
  
  # Equal group allocation
  N_per_group <- required_N / 2
  
  # Adjust for attrition
  recruit_per_group <- ceiling(
    
    N_per_group / (1 - attrition)
    
  )
  
  recruitment_N <- 2 * recruit_per_group
  
  cat("\n---------------------------------\n")
  
  cat("PRELIMINARY SAMPLE SIZE ESTIMATION\n")
  
  cat("---------------------------------\n")
  
  cat("Target power:", target_power, "\n")
  
  cat("Required total N:", required_N, "\n")
  
  cat("Participants per group:", N_per_group, "\n")
  
  cat("Expected attrition:", attrition, "\n")
  
  cat("Initial recruitment:", recruitment_N, "\n")
  
  cat("Recruitment per group:", recruit_per_group, "\n")
  
} else {
  
  cat(
    "Target power was not reached.",
    "Increase the sample size range.\n"
  )
  
}


##################################################
# 13. PLOT POWER CURVE
##################################################

plot(
  
  results$N,
  
  results$Power,
  
  type = "b",
  
  pch = 19,
  
  lwd = 2,
  
  ylim = c(0, 1),
  
  xlab = "Total sample size",
  
  ylab = "Estimated statistical power",
  
  main = "Bayesian Mediation Power Analysis"
  
)

# Simulation uncertainty
arrows(
  
  x0 = results$N,
  
  y0 = results$Lower_CI,
  
  x1 = results$N,
  
  y1 = results$Upper_CI,
  
  angle = 90,
  
  code = 3,
  
  length = 0.04
  
)

# Desired power
abline(
  
  h = target_power,
  
  col = "red",
  
  lty = 2,
  
  lwd = 2
  
)

grid()

if (length(eligible) > 0) {
  
  abline(
    
    v = required_N,
    
    col = "blue",
    
    lty = 2
    
  )
  
}
