
library(coda)
mcmc_step6 <- function(y, t, n_iter, init, sigma_proposals,
                       g_init=TRUE, h0_init= TRUE, sig2er_init = TRUE,
                       alpha_init = TRUE, psi_init = TRUE, k_init = TRUE, Sigma_theta, n_burnin=1000, seuil = FALSE, s = 0.3, continue_chain = FALSE,
                       last_delta = NULL) {
  
  # Total iterations = burn-in + desired samples
  total_iter <- n_burnin + n_iter
  n <- length(y)
  #theta <- init
  #delta <- rep(0, length(y))
  theta <- init
  names(theta) <- c("g", "h0", "sigma_sq_err", "alpha", "psi_delta", "k")
  
  if (continue_chain) {
    if (is.null(last_delta)) {
      stop("continue_chain = TRUE but last_delta is NULL.")
    }
    if (length(last_delta) != n) {
      stop("last_delta has wrong length.")
    }
    delta <- as.numeric(last_delta)
  } else {
    delta <- rep(0, n)
  }
  
  chain_theta <- matrix(NA, nrow = total_iter, ncol = length(init))
  colnames(chain_theta) <- c("g", "h0", "sigma_sq_err", "alpha", "psi_delta", "k")
  chain_delta <- matrix(NA, nrow = total_iter, ncol = length(y))
  chain_zeta <- matrix(NA, nrow = total_iter, ncol = length(y))
  
  loglik_chain <- numeric(total_iter)
  accept_psi <- 0
  
  # Diagnostics for the new thresholded delta update (NA without thresholding).
  accept_delta <- rep(NA, total_iter)
  reject_delta_threshold <- rep(NA, total_iter)
  
#  if (seuil) {
#    if (length(s) != 1 || !is.finite(s) || s < 0) {
#      stop("The threshold s must be finite and non-negative.")
#    }
#    if (any(!is.finite(delta))) stop("Initial delta must be finite.")
#  }
  
  safe_solve <- function(M, jitter = 1e-8) {
    M <- 0.5 * (M + t(M))
    solve(M + jitter * diag(nrow(M)))
  }
  
  d_free <- as.integer(!g_init) + as.integer(!h0_init)
  
  for (iter in 1:total_iter) {
    g <- theta[1]; h0 <- theta[2]; sigma_sq_err <- theta[3]
    alpha_param <- theta[4]; psi_delta <- theta[5]; k <- theta[6]
    
    if (seuil && (!is.finite(alpha_param) || alpha_param <= 0 || alpha_param >= 1)) {
      stop("The thresholded sampler requires 0 < alpha < 1.")
    }
    sigma_sq_delta <- sigma_sq_err / k
    
    Sigma_delta <- GP_covariance(t, sigma_sq_delta, psi_delta)
    
    f_theta <- balldropg(t, c(g, h0))
    mean1 <- f_theta
    mean2 <- f_theta + delta
    #-------------------------------- probability of the zeta --------------------------------# 
    
    # Method1 for calculate the probability of the zeta:
    # prob_zeta <- 1 / (1 + (alpha_param * dnorm(y, mean1, sqrt(sigma_sq_err))) /
    #                     ((1 - alpha_param) * dnorm(y, mean2, sqrt(sigma_sq_err)))) #P(M2) = ((1-alpha)*M2)/((alpha*M1)+(1-alpha)*M2)
    # zeta <- 1 + (runif(length(y)) < prob_zeta)
    # chain_zeta[iter, ] = zeta
    
    #I don't use Method1 for computing prob_zeta,because this direct probability 
    #computation is numerically unstable, when the parameter sigma_sq_err is small 
    #(sigma_sq_err = 0.01), it leads to overflow and produces NaN/NA probabilities, 
    #and these NA values then propagate into zeta and later cause singular matrices 
    #and when computing solve(A), leading to errors.
    
    # Method2 for calculate the probability of the zeta:(log_sum_exp: https://rpubs.com/FJRubio/LSE and https://en.wikipedia.org/wiki/LogSumExp)
    
    log_w1 <- log(alpha_param) + dnorm(y, mean1, sqrt(sigma_sq_err), log = TRUE) # comp 1
    log_w2 <- log(1 - alpha_param) + dnorm(y, mean2, sqrt(sigma_sq_err), log = TRUE) # comp 2
    log_max <- pmax(log_w1, log_w2)
    log_den <- log_max + log(exp(log_w1 - log_max) + exp(log_w2 - log_max))
    
    if (seuil) {
      prob_zeta_base <- exp(log_w2 - log_den)
      prob_zeta <- prob_zeta_base * (abs(delta) > s)
      zeta <- ifelse(runif(length(y)) < prob_zeta, 2, 1)
      #zeta <- 1 + (runif(length(y)) < prob_zeta)
    } else {
      prob_zeta <- exp(log_w2 - log_den)
      #zeta <- 1 + (runif(length(y)) < prob_zeta)
      zeta <- ifelse(runif(length(y)) < prob_zeta, 2, 1)
    }
    
    chain_zeta[iter, ] <- zeta
    
    #-------------------------------- log_likelihood --------------------------------#   
    
    if (seuil) {
      # Joint observation-allocation log density, conditional on the old delta.
      log_likelihood <- sum(ifelse(
        zeta == 1,
        dnorm(y, mean1, sqrt(sigma_sq_err), log = TRUE),
        dnorm(y, mean2, sqrt(sigma_sq_err), log = TRUE)
      )) + sum(zeta == 1 & abs(delta) > s) * log(alpha_param) + sum(zeta == 2) * log1p(-alpha_param)
    } else {
      log_likelihood <- sum(ifelse(
        zeta == 1,
        log(alpha_param) + dnorm(y, mean1, sqrt(sigma_sq_err), log = TRUE),
        log(1 - alpha_param) + dnorm(y, mean2, sqrt(sigma_sq_err), log = TRUE)
      ))
    }
    loglik_chain[iter] <- log_likelihood
    
    #-------------------------------- delta(discrepancy) --------------------------------#  
    
    zeta_2_indices <- which(zeta == 2)
    if (length(zeta_2_indices) > 0) {
      y_m <- y[zeta_2_indices]
      Sigma_delta_ymym <- sigma_sq_err * diag(length(zeta_2_indices)) +
        Sigma_delta[zeta_2_indices, zeta_2_indices, drop = FALSE]
      Sigma_delta_ym <- Sigma_delta[, zeta_2_indices, drop = FALSE]
      # independence MH update, the proposal is
      # Gaussian component of the target (Equation 6).
      if (seuil) {
        Sigma_inv <- chol2inv(chol(Sigma_delta_ymym))
      } else {
        Sigma_inv <- safe_solve(Sigma_delta_ymym)
      }
      mu_delta_hat <- Sigma_delta_ym %*% Sigma_inv %*% (y_m - f_theta[zeta_2_indices])
      Sigma_delta_hat <- Sigma_delta - Sigma_delta_ym %*% Sigma_inv %*% t(Sigma_delta_ym)
      # for scenario II
      #Sigma_delta_hat <- Sigma_delta_hat + 1e-8 * diag(n)
      if (seuil) {
        #Sigma_delta_hat <- 0.5 * (Sigma_delta_hat + t(Sigma_delta_hat))
        chol(Sigma_delta_hat)
        delta_prop <- as.vector(rmvnorm(1, mean = as.vector(mu_delta_hat), sigma = Sigma_delta_hat, method = "chol"))
      } else {
        delta <- as.vector(rmvnorm(1, mean = mu_delta_hat, sigma = Sigma_delta_hat))
      }
    } else {
      if (seuil) {
        # m = 0: the Gaussian component is the GP prior, not the target.
        chol(Sigma_delta)
        delta_prop <- as.vector(rmvnorm(1, rep(0, n), sigma = Sigma_delta, method = "chol"))
      } else {
        delta = as.vector(rmvnorm(1, rep(0, n), sigma = Sigma_delta))
      }
    }
    
    if (seuil) {
      if (any(zeta == 2 & abs(delta) <= s)) {
        stop("Current delta is incompatible with the updated zeta.")
      }
      if (any(!is.finite(delta_prop))) stop("Non-finite delta proposal.")
      
      accept_delta[iter] <- FALSE
      reject_delta_threshold[iter] <- any(zeta == 2 & abs(delta_prop) <= s)
      
      # Case 1: a proposal violating the threshold is rejected.
      # Case 2: both current and proposed vectors are admissible.
      if (!reject_delta_threshold[iter]) {
        # Count the M0 allocations above the threshold in both vectors.
        n_tau_0_current <- sum(zeta == 1 & abs(delta) > s)
        n_tau_0_prop <- sum(zeta == 1 & abs(delta_prop) > s)
        
        # Gaussian densities cancel because the proposal is Equation (6).
        log_ratio_delta <- (n_tau_0_prop - n_tau_0_current) * log(alpha_param)
        
        if (log_ratio_delta >= 0 || log(runif(1)) < log_ratio_delta) {
          delta <- delta_prop
          accept_delta[iter] <- TRUE
        }
      }
      # On rejection, keep delta unchanged and continue to the theta update.
      if (any(zeta == 2 & abs(delta) <= s)) {
        stop("Threshold constraint violated after the delta update.")
      }
    }
    
    #-------------------------------- Gibbs step for theta --------------------------------# 
    
    zeta_1_indices <- which(zeta == 1)
    zeta_2_indices <- which(zeta == 2)
    
    X <- cbind(1, -0.5 * (t * t_range + t_min)^2)
    x1 <- X[zeta_1_indices, , drop = FALSE]
    x2 <- X[zeta_2_indices, , drop = FALSE]
    
    y1 <- matrix(y[zeta_1_indices], ncol = 1)
    y2 <- matrix(y[zeta_2_indices], ncol = 1)
    d2 <- matrix(delta[zeta_2_indices], ncol = 1)
    
    if (g_init && !h0_init) {
      # CASE: g fixed at init[1], sample h0 alone from its conditional
      g_fixed <- init[1]
      # adjust y by subtracting the fixed g term
      y1_adj <- y1 - (x1[, 2, drop = FALSE] * g_fixed)
      y2_adj <- y2 - d2 - (x2[, 2, drop = FALSE] * g_fixed)
      
      sigma_post_h0 <- sigma_sq_err / n
      mu_post_h0    <- (sum(y1_adj) + sum(y2_adj)) / n
      sd_post_h0 <- sqrt(sigma_post_h0)
      
      h0 <- rnorm(1, mu_post_h0, sd = sd_post_h0)
      g  <- g_fixed
      
      
    } else if (!g_init && h0_init) {
      # CASE: h0 fixed at init[2], sample g alone from its conditional
      h0_fixed <- init[2]
      y1_adj <- y1 - (x1[, 1, drop = FALSE] * h0_fixed)
      mean_adj1 <- x1[, 2, drop = FALSE] * y1_adj
      y2_adj <- y2 - d2 - (x2[, 1, drop = FALSE] * h0_fixed)
      mean_adj2 <- x2[, 2, drop = FALSE] * y2_adj
      mean_adj <- sum(mean_adj1) + sum(mean_adj2)
      
      mean_x_sqr <- sum((x1[, 2, drop = FALSE])^2) + sum((x2[, 2, drop = FALSE])^2)
      
      sigma_post_g <- sigma_sq_err / mean_x_sqr
      sd_post_g <- sqrt(sigma_post_g)
      mu_post_g    <- mean_adj / mean_x_sqr
      
      g  <- rnorm(1, mu_post_g, sd = sd_post_g)
      h0 <- h0_fixed
      
      
    } else if (!g_init && !h0_init) {
      # CASE: both free — current bivariate Gibbs sampling
      
      A <- (t(x1) %*% x1 + t(x2) %*% x2) #/ sigma_sq_err
      B <- (t(x1) %*% y1 + t(x2) %*% y2 - t(x2) %*% d2) #/ sigma_sq_err
      
      A_inv <- safe_solve(A)
      
      Sigmapost_theta <- sigma_sq_err * A_inv
      Mupost_theta    <- A_inv %*% B
      
      theta_sample <- rmvnorm(1, mean = Mupost_theta, sigma = Sigmapost_theta)
      h0 <- theta_sample[1]; g <- theta_sample[2]
      
    } else {
      # CASE: both fixed
      g  <- init[1]
      h0 <- init[2]
    }
    
    #-------------------------------- Gibbs step for sigma_sq_err(lambda^2) --------------------------------#   
    
    if(sig2er_init){
      sigma_sq_err <- init[3]
    }else{
      R <- outer(t, t, function(ti, tj) exp(-abs(ti - tj) / psi_delta))
      if(n > 0){
        #R_inv <- tryCatch(solve(R), error = function(e) diag(1, n))
        R_inv <- safe_solve(R)
        quad_form_delta <- as.numeric(t(delta) %*% R_inv %*% delta)
      } 
      else {
        quad_form_delta <- 0
      }
      
      f_theta <- balldropg(t, c(g, h0))
      idx1 <- which(zeta == 1)
      idx2 <- which(zeta == 2)
      residual1 <- y[idx1] - f_theta[idx1]
      rss1   <- sum(residual1^2)
      
      residual2 <- y[idx2] - f_theta[idx2] - delta[idx2]
      rss2   <- sum(residual2^2)
      
      # lambda^2 ~ IG(a_lambda, b_lambda)
      #rate_err  <- b_lambda + 0.5 * (rss1 + rss2 + k * quad_form_delta)
      #shape_err <- n + a_lambda
      #sigma_sq_err <- rinvgamma(1, shape = shape_err, rate = rate_err)
      
      #d <- 2
      # When we consider the Jeffreys prior, I use the following code:
      rate_err <- (0.5 * ( rss1 + rss2 + (k * quad_form_delta)))
      #shape_err <- n + (d/2) #n + 1#/2 #4 + n
      shape_err <- n + (d_free / 2)
      # When the prior is the sigma parameter of the "inverse gamma distribution", I use the following code:
      # rate_err <- 1 + (0.5 * ( rss1 + rss2 + (k * quad_form_delta)))
      # shape_err <- 2 + n
      sigma_sq_err <- rinvgamma(1, shape = shape_err, rate = rate_err)}
    
    #theta[3] <- sigma_sq_err
    
    #-------------------------------- Gibbs step for psi_delta --------------------------------#   
    
    if(psi_init){
      psi_delta <- init[5]
    }else{
      psi_prop <- rtruncnorm(1, a = 0.1, b = 0.5, mean = psi_delta, sd = sigma_proposals[5])
      #psi_prop <- rtruncnorm(1, a = 0, b = 1, mean = psi_delta, sd = sigma_proposals[5])
      sigma_sq_delta_prop <- sigma_sq_err / k
      Sigma_delta <- GP_covariance(t, sigma_sq_delta_prop, psi_delta)
      Sigma_delta_prop <- GP_covariance(t, sigma_sq_delta_prop, psi_prop)
      log_prop_current <- log(dtruncnorm(psi_delta, a = 0.1, b = 0.5, mean = psi_prop, sd = sigma_proposals[5]))
      log_prop_prop <- log(dtruncnorm(psi_prop, a = 0.1, b = 0.5, mean = psi_delta, sd = sigma_proposals[5]))
      #log_prior_current <- dunif(psi_delta, min = 0.1, max = 0.5, log = TRUE)
      #log_prior_prop    <- dunif(psi_prop,  min = 0.1, max = 0.5, log = TRUE)
      #log_prop_current <- log(dtruncnorm(psi_delta, a = 0, b = 1, mean = psi_prop, sd = sigma_proposals[5]))
      #log_prop_prop <- log(dtruncnorm(psi_prop, a = 0, b = 1, mean = psi_delta, sd = sigma_proposals[5]))
      log_prior_current <- dbeta(psi_delta, shape1 = 7, shape2 = 13, log = TRUE)
      log_prior_prop    <- dbeta(psi_prop,  shape1 = 7, shape2 = 13, log = TRUE)
      log_like_current <- tryCatch(dmvnorm(delta, rep(0, n), Sigma_delta, log = TRUE), error = function(e) -Inf)
      log_like_prop <- tryCatch(dmvnorm(delta, rep(0, n), Sigma_delta_prop, log = TRUE), error = function(e) -Inf)
      
      log_ratio <- (log_like_prop + log_prior_prop) - (log_like_current + log_prior_current) + (log_prop_current - log_prop_prop)
      
      if (!is.na(log_ratio) && log(runif(1)) < log_ratio) {
        psi_delta <- psi_prop
        #theta[5] <- psi_delta
        accept_psi <- accept_psi + 1
      }}
    
    #-------------------------------- Gibbs step for k --------------------------------#   
    
    R <- outer(t, t, function(ti, tj) exp(-abs(ti - tj) / psi_delta))
    if(n > 0){
      #R_inv <- tryCatch(solve(R), error = function(e) diag(1, n))
      R_inv <- safe_solve(R)
      quad_form_delta <- as.numeric(t(delta) %*% R_inv %*% delta)
    } 
    else {
      quad_form_delta <- 0
    }
    
    
    if (k_init) {
      k <- init[6]
    } else {
      alpha_k <- (n / 2) + 1
      beta_k  <- (1 / (2 * sigma_sq_err)) * quad_form_delta
      
      if (seuil && beta_k == 0) {
        # A rejected delta proposal may retain the initial zero vector.
        # At zero rate the truncated density is proportional to k^(n/2).
        u <- runif(1)
        k <- (0.02^alpha_k + u * (1 - 0.02^alpha_k))^(1 / alpha_k)
      } else {
        F0 <- pgamma(0.02, shape = alpha_k, rate = beta_k)
        F1 <- pgamma(1, shape = alpha_k, rate = beta_k)
        
        if (F1 <= F0 || !is.finite(F1)) {
          warning("Truncated Gamma CDF for k is numerically degenerate; keeping previous k")
        } else {
          u <- runif(1, F0, F1)
          k <- qgamma(u, shape = alpha_k, rate = beta_k)
        }
      }
    }
    
    
    #-------------------------------- Gibbs step for alpha --------------------------------#   
    
    if (alpha_init) {
      alpha_param <- init[4]
    } else {
      if (seuil) {
        # Only count allocations above the threshold, using accepted delta.
        # The invariant check above ensures that no M1 allocation is masked.
        zetabis <- zeta
        zetabis[abs(delta) <= s] <- 0
        #alpha_prime <- rbeta(1, sum(zetabis == 1) + 0.5, sum(zetabis == 2) + 0.5)
        alpha_param <- rbeta(1, sum(zetabis == 1) + 0.5, sum(zetabis == 2) + 0.5)
      } else {
        alpha_param <- rbeta(1, sum(zeta == 1) + 0.5, sum(zeta == 2) + 0.5)
      }
      #theta[4] <- alpha_param
    }
    
    theta <- c(
      g = g,
      h0 = h0,
      sigma_sq_err = sigma_sq_err,
      alpha = alpha_param,
      psi_delta = psi_delta,
      k = k
    )
    #theta <- c(g, h0, sigma_sq_err, alpha_param, psi_delta, k)
    chain_theta[iter, ] <- theta
    chain_delta[iter, ] <- delta
    
  }
  #----------------------------------------------------------------#   
  # Remove burn-in samples if n_burnin > 0
  if (n_burnin > 0) {
    keep_indices <- (n_burnin + 1):total_iter
    chain_theta <- chain_theta[keep_indices, , drop = FALSE]
    chain_delta <- chain_delta[keep_indices, , drop = FALSE]
    chain_zeta <- chain_zeta[keep_indices, , drop = FALSE]
    loglik_chain <- loglik_chain[keep_indices]
    accept_delta <- accept_delta[keep_indices]
    reject_delta_threshold <- reject_delta_threshold[keep_indices]
    
    cat("Acceptance rate for psi_delta:", round(accept_psi / total_iter, 4), "\n")
  } else {
    cat("Acceptance rate for psi_delta:", round(accept_psi / n_iter, 4), "\n")
  }
  accept_rate_psi <- accept_psi / total_iter
  accept_rate_delta <- if (seuil) mean(accept_delta) else NA_real_
  reject_rate_delta_threshold <- if (seuil) mean(reject_delta_threshold) else NA_real_
  if (seuil) {
    cat("Acceptance rate for delta (post-burn-in):", round(accept_rate_delta, 4), "\n")
    cat("Threshold rejection rate for delta (post-burn-in):",
        round(reject_rate_delta_threshold, 4), "\n")
  }
  return(list(theta = chain_theta, delta = chain_delta, zeta = chain_zeta,
              loglik = loglik_chain, accept_rate_psi = accept_rate_psi,
              accept_rate_delta = accept_rate_delta,
              reject_rate_delta_threshold = reject_rate_delta_threshold,
              accept_delta = accept_delta,
              reject_delta_threshold = reject_delta_threshold))
}

##############################

library(coda)
library(mvtnorm)

source("physics_model.R")
source("helper_function_CGP.R")
source("main_function_seuil_CGP.R")
mcmc_step6_original <- mcmc_step6
source("main_function_seuil_CGP_review.R")

# Keep the original time scaling and parameter naming.
t_min <- 0
t_range <- 1
s <- 0.3
init <- c(9.8, 46.45, 0.04, 0.5, 0.2, 0.1)
sigma_props <- c(NA, NA, NA, NA, 0.1, NA)

t <- seq(0, 1, length.out = 8)
y <- balldropg(t, init[1:2]) + c(0.01, -0.05, 0.08, 0.02, 0.35, 0.5, 0.55, 0.6)

run_test <- function(fun, seuil, s, n_iter = 1000, n_burnin = 0,
                     alpha_init = TRUE, continue_chain = FALSE, last_delta = NULL) {
  fun(y = y, t = t, n_iter = n_iter, init = init,
      sigma_proposals = sigma_props,
      g_init = TRUE, h0_init = TRUE, sig2er_init = TRUE,
      alpha_init = alpha_init, psi_init = TRUE, k_init = TRUE,
      Sigma_theta = diag(2), n_burnin = n_burnin,
      seuil = seuil, s = s, continue_chain = continue_chain,
      last_delta = last_delta)
}

# Test 1: the non-thresholded branch must preserve the original outputs.
set.seed(12345)
res_old <- run_test(mcmc_step6_original, FALSE, s)
set.seed(12345)
res_new <- run_test(mcmc_step6, FALSE, s)
stopifnot(identical(res_old, res_new[names(res_old)]))
cat("Test 1: unchanged non-thresholded outputs: PASS\n")

# Test 2: support, retained-state behavior and acceptance diagnostics.
set.seed(12345)
res_old_threshold <- run_test(mcmc_step6_original, TRUE, s, alpha_init = FALSE)
set.seed(12345)
res_new_threshold <- run_test(mcmc_step6, TRUE, s, alpha_init = FALSE)
violations_old <- sum(res_old_threshold$zeta == 2 & abs(res_old_threshold$delta) <= s)
violations_new <- sum(res_new_threshold$zeta == 2 & abs(res_new_threshold$delta) <= s)
stopifnot(violations_new == 0)
previous_delta <- rbind(rep(0, length(y)), head(res_new_threshold$delta, -1))
rejected <- !res_new_threshold$accept_delta
stopifnot(all(res_new_threshold$delta[rejected, , drop = FALSE] ==
                previous_delta[rejected, , drop = FALSE]))
stopifnot(all(!res_new_threshold$accept_delta[res_new_threshold$reject_delta_threshold]))
stopifnot(res_new_threshold$accept_rate_delta == mean(res_new_threshold$accept_delta))
cat("Old threshold violations (coordinate count):", violations_old, "\n")
cat("Corrected threshold violations:", violations_new, "\n")
cat("Test 2: threshold support and rejection handling: PASS\n")

# Test 3: with a zero threshold, continuous nonzero proposals have acceptance 1.
# Initialization at exactly zero is a boundary exception for the allocation step.
# The first delta proposal is tested separately because the old count is then zero.
set.seed(12345)
res_zero <- run_test(mcmc_step6, TRUE, 0, continue_chain = TRUE,
                     last_delta = rep(0.4, length(y)))
stopifnot(all(res_zero$accept_delta), !any(res_zero$reject_delta_threshold))
cat("Test 3: s = 0 with nonzero initial delta: PASS\n")

# Test 4: n=1 exact posterior by numerical integration, fixed parameters.
# Same example as check_delta_math.py; only allocations and delta are sampled.
t <- 0.25
y <- balldropg(t, init[1:2]) + 0.4
f_theta <- balldropg(t, init[1:2])
sd_err <- sqrt(init[3])
sd_delta <- sqrt(init[3] / init[6])
alpha_param <- init[4]
f0 <- function(u) dnorm(u, 0, sd_delta) * dnorm(y, f_theta, sd_err) *
  ifelse(abs(u) > s, alpha_param, 1)
f1 <- function(u) dnorm(u, 0, sd_delta) * dnorm(y, f_theta + u, sd_err) *
  (1 - alpha_param) * (abs(u) > s)
int <- function(fun) {
  integrate(fun, -Inf, -s, rel.tol = 1e-10)$value +
    integrate(fun, -s, s, rel.tol = 1e-10)$value +
    integrate(fun, s, Inf, rel.tol = 1e-10)$value
}
normalizer <- int(function(u) f0(u) + f1(u))
exact <- c(P_M1 = int(f1) / normalizer,
           mean_delta = int(function(u) u * (f0(u) + f1(u))) / normalizer,
           P_above_s = int(function(u) (abs(u) > s) * (f0(u) + f1(u))) / normalizer)
set.seed(12345)
res <- run_test(mcmc_step6, TRUE, s, n_iter = 30000, n_burnin = 2000)
estimate <- c(P_M1 = mean(res$zeta == 2), mean_delta = mean(res$delta),
              P_above_s = mean(abs(res$delta) > s))
print(round(rbind(exact, estimate), 5))
stopifnot(sum(res$zeta == 2 & abs(res$delta) <= s) == 0)
# A loose Monte Carlo tolerance for this smoke test, not a proof of convergence.
stopifnot(max(abs(exact - estimate)) < 0.04)
cat("Test 4: one-dimensional posterior benchmark: PASS\n")
cat("All controlled R tests passed. Full-model diagnostics remain necessary.\n")



