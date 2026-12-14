# Reviewer 1 - Comment 2: pilot comparison, Scenario IV
# Run from the repository root, on review-comment2.
# One shared dataset, old and corrected thresholded samplers, four chains each.
# Original data generator and sampler interfaces are retained.
# No original scripts or result files are overwritten.

library(coda)
library(mvtnorm)
library(truncnorm)
library(invgamma)
library(readxl)

required_files <- c("data/Ball_drops_data.xlsx",
                    "scripts/physics_model.R",
                    "scripts/helper_function_CGP.R",
                    "scripts/main_function_seuil_CGP.R",
                    "scripts/main_function_seuil_CGP_review.R")
stopifnot(all(file.exists(required_files)))
# Compare the shared dependencies with the archived source used for the patch.
# A mismatch is not necessarily a statistical change (e.g. comments/line endings).
archive_md5 <- c(
  "data/Ball_drops_data.xlsx" = "e6a34685485a4804c6807ef03f01b90f",
  "scripts/physics_model.R" = "4191fa97251574bc6dc0c1dca0aa5239",
  "scripts/helper_function_CGP.R" = "9caae5cb92980d2cd372fbf9854f431b",
  "scripts/main_function_seuil_CGP.R" = "5407ef3f03721cddb67722b08c30fd7c"
)
source_check <- data.frame(file = names(archive_md5),
                           matches_archive = unname(tools::md5sum(names(archive_md5))) == unname(archive_md5))
print(source_check, row.names = FALSE)
if (!all(source_check$matches_archive)) {
  warning("A shared source differs from the archived version. Inspect the diff before attributing changes solely to Comment 2.")
}

# Same data preparation as data/prepare_data.R, without rm(list = ls()).
don <- read_xlsx("data/Ball_drops_data.xlsx", sheet = 2)
names(don) <- c("drop", "time", "Height", "Velocity")
don$drop <- as.factor(don$drop)
don <- don[don$drop == 1, ]
t <- don$time
y <- don$Height
t_min <- min(t)
t_range <- max(t) - min(t)
stopifnot(is.finite(t_range), t_range > 0)
t <- (t - t_min) / t_range
n <- length(y)
a <- t_range
stopifnot(all(is.finite(t)), all(is.finite(y)), !anyDuplicated(t),
          all(diff(t) > 0))

source("scripts/physics_model.R")
source("scripts/helper_function_CGP.R")
source("scripts/main_function_seuil_CGP.R")
mcmc_step6_original <- mcmc_step6
source("scripts/main_function_seuil_CGP_review.R")
stopifnot(!identical(mcmc_step6_original, mcmc_step6))
mcmc_step6_review <- mcmc_step6

# ----------------------- Simulation B ------------------------ #
# Settings in the archived R example, not a claim of exact figure reproduction.
k <- 0.1
sigma_sq_err <- 0.01

# Parameters used only to simulate delta_true
sim_k <- 0.01
sim_psi_delta <- 0.2

# discrepancy is ~0 for first ndis points, then active afterwards
ndis <- 20
envelope_type <- "step"

make_envelope <- function(n, ndis, type = c("step","ramp")) {
  type <- match.arg(type)
  if (type == "step") {
    w <- c(rep(0, ndis), rep(1, n - ndis))
  } else {
    u <- seq(0, 1, length.out = n - ndis)
    w <- c(rep(0, ndis), u)
  }
  return(w)
}

w <- make_envelope(n, ndis, envelope_type)

draw_delta_true <- function(t, w, sigma_sq_err, sim_k, sim_psi_delta,
                            keep_same_sign = TRUE,
                            force_positive = FALSE,
                            s = 0.3,
                            require_above_threshold = FALSE,
                            max_try = 5000) {
  
  n <- length(t)
  sigma_sq_delta <- sigma_sq_err / sim_k
  Sigma_delta <- GP_covariance(t, sigma_sq_delta, sim_psi_delta)
  
  active_idx <- which(w > 0)
  
  for (iter in 1:max_try) {
    tilde_delta <- as.vector(rmvnorm(1, rep(0, n), Sigma_delta))
    delta_true  <- w * tilde_delta
    d_act <- delta_true[active_idx]
    
    ok_sign <- TRUE
    if (keep_same_sign) {
      if (force_positive) {
        ok_sign <- all(d_act >= 0)
      } else {
        ok_sign <- all(d_act >= 0) || all(d_act <= 0)
      }
    }
    
    ok_threshold <- TRUE
    if (require_above_threshold) {
      ok_threshold <- all(abs(d_act) > s)
    }
    
    if (ok_sign && ok_threshold) {
      return(delta_true)
    }
  }
  
  stop("No acceptable delta_true found after max_try draws. Try smaller sim_k or larger sim_psi_delta.")
}

# ----------------------- Pilot settings ---------------------- #
# n_iter is the number of retained draws in the existing R function.
# For a first check, use a short run; increase only after checking mixing.
n_samples <- 1L
n_chains <- 4L
n_iter <- 3000L
burn_in <- 1000L
s <- 0.3
sigma_props <- c(NA, NA, NA, NA, 0.5, NA)
init <- c(9.8, 46.45, 0.01, 0.5, 0.5, 0.1)
Sigma_theta <- matrix(c(0.5, 0, 0, 0.5), 2)

# Same starting values in old/new for each chain; vary across chains.
# First row retains the original example's initial values.
init_chains <- rbind(
  init,
  c(9.8, 46.25, 0.02, 0.2, 0.15, 0.25),
  c(9.8, 46.65, 0.04, 0.8, 0.30, 0.50),
  c(9.8, 46.45, 0.015, 0.5, 0.40, 0.05)
)
colnames(init_chains) <- c("g", "h0", "sigma_sq_err", "alpha", "psi_delta", "k")
chain_seeds <- 12346:12349
stopifnot(n_samples == 1L, n_chains == nrow(init_chains), n > ndis,
          n_iter > 10, burn_in >= 0)

# Generate ONCE, before running either sampler (same original generator).
set.seed(12345)
y0 <- balldropg(t, c(9.8, 46.45)) + rnorm(n, 0, sqrt(sigma_sq_err))
delta_true <- draw_delta_true(
  t = t, w = w, sigma_sq_err = sigma_sq_err,
  sim_k = sim_k, sim_psi_delta = sim_psi_delta,
  keep_same_sign = TRUE, force_positive = TRUE,
  s = s, require_above_threshold = FALSE, max_try = 5000
)
y_1 <- y0 + delta_true
y_obs <- matrix(y_1, ncol = 1)
delta_true_mat <- matrix(delta_true, ncol = 1)
stopifnot(all(is.finite(y_1)))

# Separate output directory for each run.
result_dir <- file.path("results", "comment2_pilot")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
result_dir <- tempfile("scenario_IV_", tmpdir = result_dir)
stopifnot(dir.create(result_dir))
cat("Output directory:", result_dir, "\n")
cat("n =", n, " | ndis =", ndis, " | s =", s, "\n")

settings <- list(n = n, ndis = ndis, s = s, sim_k = sim_k,
                 sim_psi_delta = sim_psi_delta, sigma_sq_err = sigma_sq_err,
                 t_min = t_min, t_range = t_range,
                 n_iter = n_iter, burn_in = burn_in,
                 init_chains = init_chains, chain_seeds = chain_seeds,
                 g_init = TRUE, h0_init = FALSE, sig2er_init = FALSE,
                 alpha_init = FALSE, psi_init = FALSE, k_init = FALSE,
                 sigma_props = sigma_props, Sigma_theta = Sigma_theta,
                 source_md5 = tools::md5sum(required_files),
                 source_check = source_check,
                 R_version = R.version.string)
saveRDS(list(t = t, y_1 = y_1, y0 = y0, delta_true = delta_true,
             w = w, y_obs = y_obs, delta_true_mat = delta_true_mat,
             settings = settings), file.path(result_dir, "data_and_settings.rds"))

# Same flags as Scenario IV: g fixed, all other parameters estimated.
run_mcmc <- function(fun, init, seed) {
  set.seed(seed)
  fun(y = y_1, t = t, n_iter = n_iter, init = init,
      sigma_proposals = sigma_props,
      g_init = TRUE, h0_init = FALSE, sig2er_init = FALSE,
      alpha_init = FALSE, psi_init = FALSE, k_init = FALSE,
      Sigma_theta = Sigma_theta, n_burnin = burn_in,
      seuil = TRUE, s = s)
}

res_old <- vector("list", n_chains)
res_new <- vector("list", n_chains)
for (v in seq_len(n_chains)) {
  cat("\nOriginal sampler - chain", v, "\n")
  res_old[[v]] <- run_mcmc(mcmc_step6_original, init_chains[v, ], chain_seeds[v])
  saveRDS(res_old[[v]], file.path(result_dir, paste0("old_chain_", v, ".rds")))
  cat("\nCorrected sampler - chain", v, "\n")
  res_new[[v]] <- run_mcmc(mcmc_step6_review, init_chains[v, ], chain_seeds[v])
  saveRDS(res_new[[v]], file.path(result_dir, paste0("new_chain_", v, ".rds")))
  stopifnot(all(c("accept_delta", "reject_delta_threshold", "accept_rate_delta",
                  "reject_rate_delta_threshold") %in% names(res_new[[v]])),
            length(res_new[[v]]$accept_delta) == n_iter,
            length(res_new[[v]]$reject_delta_threshold) == n_iter,
            !anyNA(res_new[[v]]$accept_delta),
            !anyNA(res_new[[v]]$reject_delta_threshold),
            !any(res_new[[v]]$accept_delta & res_new[[v]]$reject_delta_threshold),
            sum(res_new[[v]]$zeta == 2 & abs(res_new[[v]]$delta) <= s) == 0)
}

# ----------------------- Diagnostics ------------------------ #
# Coordinate violations and iteration violations are different quantities.
# No claims of convergence from acceptance rate alone.
longest_rejection <- function(accepted) {
  rr <- rle(!accepted)
  if (any(rr$values)) max(rr$lengths[rr$values]) else 0L
}
chain_summary <- function(res, method, v) {
  stopifnot(identical(dim(res$delta), c(n_iter, n)),
            identical(dim(res$zeta), c(n_iter, n)),
            all(is.finite(res$theta)), all(is.finite(res$delta)),
            all(res$zeta %in% c(1, 2)))
  violation <- res$zeta == 2 & abs(res$delta) <= s
  # Check whether the clipping in balldropg can affect the linear theta update.
  raw_height <- outer(res$theta[, "h0"], rep(1, n)) -
    0.5 * outer(res$theta[, "g"], (t * t_range + t_min)^2)
  new <- method == "corrected"
  data.frame(method = method, chain = v,
             violations = sum(violation),
             iterations_with_violation = sum(rowSums(violation) > 0),
             accept_rate_delta = if (new) mean(res$accept_delta) else NA_real_,
             reject_threshold = if (new) mean(res$reject_delta_threshold) else NA_real_,
             reject_MH = if (new) mean(!res$accept_delta & !res$reject_delta_threshold) else NA_real_,
             longest_delta_rejection = if (new) longest_rejection(res$accept_delta) else NA_integer_,
             accept_rate_psi = res$accept_rate_psi,
             mean_alpha = mean(res$theta[, "alpha"]),
             mean_m = mean(rowSums(res$zeta == 2)),
             iterations_with_clipping = sum(rowSums(raw_height < 0) > 0))
}
chain_diagnostics <- do.call(rbind, lapply(seq_len(n_chains), function(v) {
  rbind(chain_summary(res_old[[v]], "original", v),
        chain_summary(res_new[[v]], "corrected", v))
}))
print(chain_diagnostics, row.names = FALSE, digits = 4)
write.csv(chain_diagnostics, file.path(result_dir, "chain_diagnostics.csv"), row.names = FALSE)

# Classic coda R-hat (potential scale reduction factor), no extra burn-in.
# Constant/stuck chains are flagged NA for R-hat, 0 for their ESS.
# Include every discrepancy coordinate and allocation indicator, not just alpha.
free_names <- c("h0", "sigma_sq_err", "alpha", "psi_delta", "k")
get_draws <- function(res) {
  d <- res$delta
  colnames(d) <- paste0("delta_", seq_len(n))
  z <- 1 * (res$zeta == 2)
  colnames(z) <- paste0("zeta_", seq_len(n))
  cbind(res$theta[, free_names, drop = FALSE], m = rowSums(z), d, z)
}
get_diagnostics <- function(res_list, method) {
  draws <- lapply(res_list, get_draws)
  do.call(rbind, lapply(colnames(draws[[1]]), function(nm) {
    values <- lapply(draws, function(x) x[, nm])
    variable <- vapply(values, function(x) var(x) > 0, logical(1))
    ess <- vapply(seq_along(values), function(j) {
      if (!variable[j]) return(0)
      tryCatch(as.numeric(effectiveSize(mcmc(values[[j]]))),
               error = function(e) NA_real_)
    }, numeric(1))
    rhat <- if (all(variable)) tryCatch({
      ml <- do.call(mcmc.list, lapply(values, mcmc))
      gelman.diag(ml, autoburnin = FALSE, multivariate = FALSE)$psrf[1, 1]
    }, error = function(e) NA_real_) else NA_real_
    data.frame(method = method, parameter = nm, Rhat = rhat,
               ESS_sum = sum(ess), ESS_min_chain = min(ess),
               constant_chains = sum(!variable))
  }))
}
convergence <- rbind(get_diagnostics(res_old, "original"),
                     get_diagnostics(res_new, "corrected"))
print(subset(convergence, parameter %in% c(free_names, "m")), row.names = FALSE, digits = 4)
write.csv(convergence, file.path(result_dir, "convergence.csv"), row.names = FALSE)

# Pooling is descriptive only until convergence has been assessed.
posterior_summary <- function(res_list) {
  theta <- do.call(rbind, lapply(res_list, function(res) res$theta))
  delta <- do.call(rbind, lapply(res_list, function(res) res$delta))
  zeta <- do.call(rbind, lapply(res_list, function(res) res$zeta))
  list(theta = base::t(apply(theta, 2, function(x) c(mean = mean(x),
                                                     q025 = unname(quantile(x, 0.025)),
                                                     q975 = unname(quantile(x, 0.975))))),
       delta_mean = colMeans(delta),
       delta_q025 = apply(delta, 2, quantile, probs = 0.025),
       delta_q975 = apply(delta, 2, quantile, probs = 0.975),
       p_hat = colMeans(zeta == 2),
       applied_delta_mean = colMeans((zeta == 2) * delta))
}
summary_old <- posterior_summary(res_old)
summary_new <- posterior_summary(res_new)
print(round(summary_old$theta, 4))
print(round(summary_new$theta, 4))
write.csv(cbind(i = seq_len(n), t = t, delta_true = delta_true,
                p_hat_old = summary_old$p_hat, p_hat_new = summary_new$p_hat,
                delta_old = summary_old$delta_mean, delta_new = summary_new$delta_mean,
                delta_old_q025 = summary_old$delta_q025, delta_old_q975 = summary_old$delta_q975,
                delta_new_q025 = summary_new$delta_q025, delta_new_q975 = summary_new$delta_q975,
                applied_old = summary_old$applied_delta_mean,
                applied_new = summary_new$applied_delta_mean),
          file.path(result_dir, "posterior_by_site.csv"), row.names = FALSE)
write.csv(rbind(data.frame(method = "original", parameter = rownames(summary_old$theta), summary_old$theta),
                data.frame(method = "corrected", parameter = rownames(summary_new$theta), summary_new$theta)),
          file.path(result_dir, "parameter_summary.csv"), row.names = FALSE)

# ----------------------- Diagnostic figures ----------------- #
# Compare traces of the corrected sampler, including m.
png(file.path(result_dir, "trace_corrected.png"), width = 1500, height = 1200, res = 150)
par(mfrow = c(3, 2), mar = c(3, 4, 2, 1))
for (nm in c(free_names, "m")) {
  x <- sapply(res_new, function(res) {
    if (nm == "m") rowSums(res$zeta == 2) else res$theta[, nm]
  })
  matplot(x, type = "l", lty = 1, col = 1:n_chains,
          xlab = "Retained iteration", ylab = nm, main = nm)
}
dev.off()

# Same data and scales for both samplers; provisional pooled summaries.
png(file.path(result_dir, "comparison.png"), width = 1600, height = 1400, res = 160)
par(mfrow = c(3, 2), mar = c(4, 4, 3, 1))
alpha_old <- unlist(lapply(res_old, function(res) res$theta[, "alpha"]))
alpha_new <- unlist(lapply(res_new, function(res) res$theta[, "alpha"]))
alpha_breaks <- seq(0, 1, length.out = 31)
ylim_alpha <- c(0, max(hist(alpha_old, breaks = alpha_breaks, plot = FALSE)$density,
                       hist(alpha_new, breaks = alpha_breaks, plot = FALSE)$density))
hist(alpha_old, breaks = alpha_breaks, freq = FALSE, xlim = c(0, 1), ylim = ylim_alpha,
     main = "Original: alpha", xlab = "alpha", col = "grey85")
hist(alpha_new, breaks = alpha_breaks, freq = FALSE, xlim = c(0, 1), ylim = ylim_alpha,
     main = "Corrected: alpha", xlab = "alpha", col = "grey85")
idx <- seq_len(n)
ylim_delta <- range(delta_true, summary_old$delta_q025, summary_old$delta_q975,
                    summary_new$delta_q025, summary_new$delta_q975, -s, s)
for (method in c("Original", "Corrected")) {
  ss <- if (method == "Original") summary_old else summary_new
  plot(idx, ss$delta_mean, type = "n", ylim = ylim_delta,
       xlab = "Observation index", ylab = "delta", main = method)
  polygon(c(idx, rev(idx)), c(ss$delta_q025, rev(ss$delta_q975)),
          col = "grey85", border = NA)
  lines(idx, ss$delta_mean, lwd = 2)
  lines(idx, delta_true, lty = 2, lwd = 2)
  abline(v = ndis + 0.5, lty = 3)
  abline(h = c(-s, s), lty = 3)
  legend("topleft", c("Posterior mean", "True delta"), lty = c(1, 2), bty = "n", cex = 0.75)
}
for (method in c("Original", "Corrected")) {
  ss <- if (method == "Original") summary_old else summary_new
  plot(idx, ss$p_hat, type = "b", ylim = c(0, 1),
       xlab = "Observation index", ylab = "p_hat", main = method)
  abline(v = ndis + 0.5, lty = 3)
}
dev.off()

saveRDS(list(summary_old = summary_old, summary_new = summary_new,
             chain_diagnostics = chain_diagnostics, convergence = convergence),
        file.path(result_dir, "summary.rds"))
writeLines(capture.output(sessionInfo()), file.path(result_dir, "sessionInfo.txt"))
cat("\nPilot completed. Inspect acceptance, R-hat, ESS and traces before interpreting pooled summaries.\n")
cat("Results saved in:", result_dir, "\n")
