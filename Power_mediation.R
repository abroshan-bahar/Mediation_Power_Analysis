
##################################################
# POWER ANALYSIS FOR SIMPLE MEDIATION
# Monte Carlo simulation without Stan
##################################################

rm(list = ls())

set.seed(123456789)

##################################################
# 1. POPULATION PARAMETERS
##################################################

p_control <- 0.80
p_intervention <- 0.90

# Effect of intervention on mediator
a_true <- 0.30

# Effect of mediator on voting
OR_true <- 1.50
b_true <- log(OR_true)

# Mediator population parameters
alpha_M_true <- 0
sigma_true <- 1

# Power analysis settings
alpha <- 0.05
target_power <- 0.90
attrition <- 0.20

##################################################
# 2. CALIBRATE LOGISTIC REGRESSION
##################################################

K <- 1000
z <- qnorm(((1:K) - 0.5) / K)

alpha_Y_true <- uniroot(
  function(intercept) {
    mean(plogis(
      intercept +
        b_true * (alpha_M_true + sigma_true * z)
    )) - p_control
  },
  interval = c(-20, 20)
)$root

c_prime_true <- uniroot(
  function(c_prime) {
    mean(plogis(
      alpha_Y_true +
        c_prime +
        b_true * (
          alpha_M_true + a_true + sigma_true * z
        )
    )) - p_intervention
  },
  interval = c(-20, 20)
)$root

##################################################
# 3. SIMULATE ONE EXPERIMENT
##################################################

simulate_mediation <- function(N) {
  
  stopifnot(N %% 2 == 0)
  
  # Group assignment
  X <- rep(c(0, 1), each = N / 2)
  
  # Simulate mediator
  M <- rnorm(
    N,
    mean = alpha_M_true + a_true * X,
    sd = sigma_true
  )
  
  # Voting probability
  p <- plogis(
    alpha_Y_true +
      c_prime_true * X +
      b_true * M
  )
  
  # Simulate voting behaviour
  Y <- rbinom(N, size = 1, prob = p)
  
  ################################################
  # PATH A: Intervention -> Mediator
  ################################################
  
  model_a <- lm(M ~ X)
  
  p_a <- summary(model_a)$coefficients["X", 4]
  
  ################################################
  # PATH B: Mediator -> Voting
  ################################################
  
  model_b <- glm(
    Y ~ X + M,
    family = binomial(link = "logit")
  )
  
  p_b <- summary(model_b)$coefficients["M", 4]
  
  if (!model_b$converged ||
      !all(is.finite(c(p_a, p_b)))) {
    stop("Regression failed. Inspect simulated data.")
  }
  
  ################################################
  # JOINT SIGNIFICANCE TEST
  ################################################
  
  detected <- p_a < alpha & p_b < alpha
  
  return(detected)
}

##################################################
# 4. ESTIMATE POWER
##################################################

run_power <- function(N, nSim = 1000) {
  
  detected <- replicate(
    nSim,
    simulate_mediation(N)
  )
  
  power <- mean(detected)
  
  MCSE <- sqrt(power * (1 - power) / nSim)
  
  return(data.frame(
    N = N,
    Power = power,
    MCSE = MCSE
  ))
}

##################################################
# 5. CANDIDATE SAMPLE SIZES
##################################################

sample_sizes <- seq(200, 1600, by = 100)

nSim <- 1000

##################################################
# 6. RUN POWER ANALYSIS
##################################################

runtime <- system.time({
  
  results <- do.call(
    rbind,
    lapply(sample_sizes, function(N) {
      
      result <- run_power(N, nSim)
      
      print(result)
      
      return(result)
    })
  )
  
})

print(results)
print(runtime)

##################################################
# 7. DETERMINE REQUIRED SAMPLE SIZE
##################################################

eligible <- results$N[
  results$Power >= target_power
]

if (length(eligible) > 0) {
  
  required_N <- min(eligible)
  
  N_per_group <- required_N / 2
  
  recruit_per_group <- ceiling(
    N_per_group / (1 - attrition)
  )
  
  recruitment_N <- 2 * recruit_per_group
  
  cat("\nRequired sample size:", required_N)
  cat("\nParticipants per group:", N_per_group)
  cat("\nRecruitment with attrition:", recruitment_N)
  cat("\nRecruitment per group:", recruit_per_group)
  
} else {
  
  cat("Increase the sample size range.")
  
}

##################################################
# 8. PLOT POWER CURVE
##################################################

plot(
  results$N,
  results$Power,
  type = "b",
  pch = 19,
  lwd = 2,
  ylim = c(0, 1),
  xlab = "Total sample size",
  ylab = "Statistical power",
  main = "Power Analysis for Simple Mediation"
)

abline(
  h = target_power,
  col = "red",
  lty = 2
)

if (length(eligible) > 0) {
  
  abline(
    v = required_N,
    col = "blue",
    lty = 2
  )
  
}

grid()

##################################################
# 9. SAVE RESULTS
##################################################

write.csv(
  results,
  "mediation_power_results.csv",
  row.names = FALSE
)
