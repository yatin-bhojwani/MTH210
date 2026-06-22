###############################################################################
# MTH210 Statistical Computing - Course Project
# Student: Yatin Preetam Bhojwani | Roll No: 241211
# Dataset: fort.86
#
# MLE of Generalized Exponential Distribution Parameters via Newton-Raphson,
# with Parametric and Non-Parametric Bootstrap 95% Confidence Intervals.
###############################################################################
setwd("/home/unsaid/Documents/MTH210Project")
# ---- 1. Load Data -----------------------------------------------------------
data <- scan("fort.86", quiet = TRUE)
n    <- length(data)
cat("Dataset: fort.86\n")
cat("Sample size: n =", n, "\n")
cat("Sample mean:", round(mean(data), 6), "\n")
cat("Sample variance:", round(var(data), 6), "\n\n")

# ---- 2. Log-Likelihood, Gradient, and Hessian Functions ---------------------

# Log-likelihood: l(alpha, lambda | x)
loglik <- function(alpha, lambda, x) {
  n <- length(x)
  e_term <- 1 - exp(-lambda * x)
  if (any(e_term <= 0)) return(-Inf)
  n * log(alpha) + n * log(lambda) - lambda * sum(x) +
    (alpha - 1) * sum(log(e_term))
}

# Gradient vector: (dl/dalpha, dl/dlambda)
gradient <- function(alpha, lambda, x) {
  n <- length(x)
  e_neg  <- exp(-lambda * x)
  e_term <- 1 - e_neg
  if (any(e_term <= 0)) return(c(NA, NA))
  
  dl_dalpha  <- n / alpha + sum(log(e_term))
  dl_dlambda <- n / lambda - sum(x) + (alpha - 1) * sum(x * e_neg / e_term)
  
  c(dl_dalpha, dl_dlambda)
}

# Hessian matrix: second partial derivatives
hessian <- function(alpha, lambda, x) {
  n <- length(x)
  e_neg  <- exp(-lambda * x)
  e_term <- 1 - e_neg
  if (any(e_term <= 0)) return(matrix(NA, 2, 2))
  
  d2l_dalpha2      <- -n / alpha^2
  d2l_dalpha_lambda <- sum(x * e_neg / e_term)
  d2l_dlambda2     <- -n / lambda^2 - (alpha - 1) * sum(x^2 * e_neg / e_term^2)
  
  matrix(c(d2l_dalpha2,      d2l_dalpha_lambda,
            d2l_dalpha_lambda, d2l_dlambda2), nrow = 2, byrow = TRUE)
}

# ---- 3. Newton-Raphson Algorithm (2D) ---------------------------------------

newton_raphson <- function(x, alpha0, lambda0, tol = 1e-8, max_iter = 500) {
  alpha_k  <- alpha0
  lambda_k <- lambda0
  
  for (iter in 1:max_iter) {
    g <- gradient(alpha_k, lambda_k, x)
    H <- hessian(alpha_k, lambda_k, x)
    
    if (any(is.na(g)) || any(is.na(H))) return(list(alpha = NA, lambda = NA, iter = NA, converged = FALSE))
    
    H_inv <- tryCatch(solve(H), error = function(e) NULL)
    if (is.null(H_inv)) return(list(alpha = NA, lambda = NA, iter = NA, converged = FALSE))
    
    delta <- -H_inv %*% g
    alpha_new  <- alpha_k  + delta[1]
    lambda_new <- lambda_k + delta[2]
    
    # Step-halving if parameters go non-positive
    step <- 1
    while ((alpha_new <= 0 || lambda_new <= 0) && step < 20) {
      delta <- delta / 2
      alpha_new  <- alpha_k  + delta[1]
      lambda_new <- lambda_k + delta[2]
      step <- step + 1
    }
    
    if (alpha_new <= 0 || lambda_new <= 0) {
      return(list(alpha = NA, lambda = NA, iter = NA, converged = FALSE))
    }
    
    # Check convergence
    if (max(abs(alpha_new - alpha_k), abs(lambda_new - lambda_k)) < tol) {
      return(list(alpha = alpha_new, lambda = lambda_new, iter = iter, converged = TRUE))
    }
    
    alpha_k  <- alpha_new
    lambda_k <- lambda_new
  }
  
  list(alpha = alpha_k, lambda = lambda_k, iter = max_iter, converged = FALSE)
}

# ---- 4. Initial Guesses  ------------------------

# For alpha = 1, GE reduces to Exponential(lambda), so lambda0 = 1/xbar
lambda0 <- 1 / mean(data)

# Given lambda0, the MLE of alpha in closed form is:
# alpha0 = -n / sum(log(1 - exp(-lambda0 * x)))
e_term0 <- 1 - exp(-lambda0 * data)
e_term0[e_term0 <= 0] <- 1e-10
alpha0  <- -n / sum(log(e_term0))

cat("========== INITIAL GUESSES ==========\n")
cat("alpha0 =", round(alpha0, 6), "\n")
cat("lambda0 =", round(lambda0, 6), "\n\n")

# ---- 5. Run Newton-Raphson --------------------------------------------------

result <- newton_raphson(data, alpha0, lambda0)

cat("========== NEWTON-RAPHSON RESULTS ==========\n")
if (result$converged) {
  cat("Convergence achieved!\n")
} else {
  cat("WARNING: Did not converge.\n")
}
cat("Iterations:", result$iter, "\n")
cat("Stopping criterion: max(|delta_alpha|, |delta_lambda|) < 1e-8\n")
cat("alpha_hat =", round(result$alpha, 6), "\n")
cat("lambda_hat =", round(result$lambda, 6), "\n")
cat("Log-likelihood at MLE:", round(loglik(result$alpha, result$lambda, data), 6), "\n\n")

alpha_mle  <- result$alpha
lambda_mle <- result$lambda

# ---- 6. Non-Parametric Bootstrap (B = 5000) ---------------------------------

set.seed(241211)  # seed = roll number for reproducibility
B <- 5000

cat("========== NON-PARAMETRIC BOOTSTRAP ==========\n")
cat("Replications: B =", B, "\n")

boot_np_alpha  <- numeric(B)
boot_np_lambda <- numeric(B)
np_success <- 0

for (b in 1:B) {
  x_star <- sample(data, n, replace = TRUE)
  
  # initial guesses for resample
  lam0 <- 1 / mean(x_star)
  et   <- 1 - exp(-lam0 * x_star)
  et[et <= 0] <- 1e-10
  alp0 <- -n / sum(log(et))
  if (alp0 <= 0) alp0 <- alpha_mle
  
  res <- newton_raphson(x_star, alp0, lam0, tol = 1e-6, max_iter = 300)
  
  if (res$converged && !is.na(res$alpha) && res$alpha > 0 && res$lambda > 0) {
    np_success <- np_success + 1
    boot_np_alpha[np_success]  <- res$alpha
    boot_np_lambda[np_success] <- res$lambda
  }
}

boot_np_alpha  <- boot_np_alpha[1:np_success]
boot_np_lambda <- boot_np_lambda[1:np_success]

cat("Successful replications:", np_success, "out of", B, "\n")

ci_np_alpha  <- quantile(boot_np_alpha,  probs = c(0.025, 0.975))
ci_np_lambda <- quantile(boot_np_lambda, probs = c(0.025, 0.975))

cat("95% CI for alpha (non-parametric):", round(ci_np_alpha[1], 6), ",", round(ci_np_alpha[2], 6), "\n")
cat("95% CI for lambda (non-parametric):", round(ci_np_lambda[1], 6), ",", round(ci_np_lambda[2], 6), "\n\n")

# ---- 7. Parametric Bootstrap (B = 5000) -------------------------------------

cat("========== PARAMETRIC BOOTSTRAP ==========\n")
cat("Replications: B =", B, "\n")

boot_p_alpha  <- numeric(B)
boot_p_lambda <- numeric(B)
p_success <- 0

for (b in 1:B) {
  # Generate from GE(alpha_mle, lambda_mle) via inverse CDF:
  # F(x) = (1 - exp(-lambda*x))^alpha
  # x = -log(1 - U^(1/alpha)) / lambda  where U ~ Uniform(0,1)
  u      <- runif(n)
  x_star <- -log(1 - u^(1 / alpha_mle)) / lambda_mle
  
  # initial guesses for simulated sample
  lam0 <- 1 / mean(x_star)
  et   <- 1 - exp(-lam0 * x_star)
  et[et <= 0] <- 1e-10
  alp0 <- -n / sum(log(et))
  if (alp0 <= 0) alp0 <- alpha_mle
  
  res <- newton_raphson(x_star, alp0, lam0, tol = 1e-6, max_iter = 300)
  
  if (res$converged && !is.na(res$alpha) && res$alpha > 0 && res$lambda > 0) {
    p_success <- p_success + 1
    boot_p_alpha[p_success]  <- res$alpha
    boot_p_lambda[p_success] <- res$lambda
  }
}

boot_p_alpha  <- boot_p_alpha[1:p_success]
boot_p_lambda <- boot_p_lambda[1:p_success]

cat("Successful replications:", p_success, "out of", B, "\n")

ci_p_alpha  <- quantile(boot_p_alpha,  probs = c(0.025, 0.975))
ci_p_lambda <- quantile(boot_p_lambda, probs = c(0.025, 0.975))

cat("95% CI for alpha (parametric):", round(ci_p_alpha[1], 6), ",", round(ci_p_alpha[2], 6), "\n")
cat("95% CI for lambda (parametric):", round(ci_p_lambda[1], 6), ",", round(ci_p_lambda[2], 6), "\n\n")

# ---- 8. Summary Table -------------------------------------------------------

cat("========== SUMMARY ==========\n")
cat(sprintf("%-12s %-14s %-30s %-30s\n", "Parameter", "MLE", "95% CI (Non-Parametric)", "95% CI (Parametric)"))
cat(strrep("-", 90), "\n")
cat(sprintf("%-12s %-14.6f (%-12.6f, %-12.6f)   (%-12.6f, %-12.6f)\n",
            "alpha", alpha_mle, ci_np_alpha[1], ci_np_alpha[2], ci_p_alpha[1], ci_p_alpha[2]))
cat(sprintf("%-12s %-14.6f (%-12.6f, %-12.6f)   (%-12.6f, %-12.6f)\n",
            "lambda", lambda_mle, ci_np_lambda[1], ci_np_lambda[2], ci_p_lambda[1], ci_p_lambda[2]))
cat("\n")
cat("File number: fort.86\n")
cat("Initial guesses: alpha0 =", round(alpha0, 6), ", lambda0 =", round(lambda0, 6), "\n")
cat("Stopping criterion: max(|delta_alpha|, |delta_lambda|) < 1e-8\n")
cat("NR iterations to converge:", result$iter, "\n")
cat("Bootstrap replications: B =", B, "\n")
cat("Random seed: 241211\n")

