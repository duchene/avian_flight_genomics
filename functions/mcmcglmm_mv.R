# mcmcglmm_mv.R
#
# Multi-response Gaussian regression with an unstructured residual covariance, fitted by
# MCMCglmm (Hadfield 2010). Used by scripts 16, 16c and 16d in place of brms, so that every
# Bayesian model in the study is fitted with the same software as the MR-PMM of script 23.
#
# fit_mv_glmm() runs CHAINS chains in parallel from different seeds and returns an object
# of class "mvglmm" holding the pooled posterior draws, named as brms names them
# (b_<resp>_Intercept, b_<resp>_<term>, sigma_<resp>, rescor__<resp1>__<resp2>), so that
# the summaries written for brms read them unchanged, and convergence diagnostics from the
# posterior package (rank-normalised Rhat, bulk and tail ESS).
#
# Priors, on standardised responses: vague normal priors (mean 0, variance 1e10, the
# MCMCglmm default) on every intercept and coefficient, and an inverse-Wishart on the
# residual covariance with V = I and nu = k + 1, under which the marginal prior of each
# residual correlation is uniform. The earlier brms fits were meant to use normal(0, 1)
# on coefficients, but brms applies a prior written without resp = to no response of a
# multivariate model, so they ran with flat priors. A normal(0, 1) prior shrinks the
# interactions of script 16c, whose predictors vary little, by about half.

suppressPackageStartupMessages({ library(MCMCglmm); library(posterior) })

fit_mv_glmm <- function(d, resp, tm, chains = 4, nitt = 105000, burnin = 5000, thin = 50,
                        seed = 2026) {
  k <- length(resp)
  rhs <- if (length(tm)) paste0(" + ", paste0("trait:", tm, collapse = " + ")) else ""
  fixed <- as.formula(paste0("cbind(", paste(resp, collapse = ", "), ") ~ trait - 1", rhs))
  nfix <- k * (1 + length(tm))
  pr <- list(B = list(mu = rep(0, nfix), V = diag(nfix) * 1e10),
             R = list(V = diag(k), nu = k + 1))
  ch <- parallel::mclapply(seq_len(chains), function(i) {
    set.seed(seed + i)
    MCMCglmm(fixed, rcov = ~ us(trait):units, family = rep("gaussian", k), prior = pr,
             data = d, nitt = nitt, burnin = burnin, thin = thin, verbose = FALSE)
  }, mc.cores = chains)

  rename <- function(f) {
    S <- as.matrix(f$Sol); V <- as.matrix(f$VCV)
    out <- list()
    for (r in resp) {
      out[[paste0("b_", r, "_Intercept")]] <- S[, paste0("trait", r)]
      for (v in tm) out[[paste0("b_", r, "_", v)]] <- S[, paste0("trait", r, ":", v)]
    }
    vc <- function(a, b) V[, paste0("trait", a, ":trait", b, ".units")]
    for (r in resp) out[[paste0("sigma_", r)]] <- sqrt(vc(r, r))
    for (i in seq_along(resp)) for (j in seq_along(resp)) if (i < j)
      out[[paste0("rescor__", resp[i], "__", resp[j])]] <-
        vc(resp[i], resp[j]) / sqrt(vc(resp[i], resp[i]) * vc(resp[j], resp[j]))
    as.data.frame(out)
  }
  per_chain <- lapply(ch, rename)
  arr <- array(unlist(per_chain), dim = c(nrow(per_chain[[1]]), ncol(per_chain[[1]]), chains))
  arr <- aperm(arr, c(1, 3, 2))
  dimnames(arr) <- list(NULL, NULL, names(per_chain[[1]]))
  s <- summarise_draws(as_draws_array(arr), "rhat", "ess_bulk", "ess_tail")
  structure(list(draws = do.call(rbind, per_chain), resp = resp, tm = tm,
                 diag = data.frame(max_rhat = max(s$rhat, na.rm = TRUE),
                                   min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
                                   min_ess_tail = min(s$ess_tail, na.rm = TRUE),
                                   divergent = NA)),
            class = "mvglmm")
}

# Posterior draws as a data frame, for an mvglmm or a brms fit.
draws_of <- function(fit) {
  if (inherits(fit, "mvglmm")) fit$draws else posterior::as_draws_df(fit)
}

# Response minus its posterior mean fitted value, per pair, as brms residuals() gives.
resid_means <- function(fit, d) {
  b <- colMeans(fit$draws)
  sapply(fit$resp, function(r) {
    mu <- b[[paste0("b_", r, "_Intercept")]]
    for (v in fit$tm) mu <- mu + b[[paste0("b_", r, "_", v)]] * d[[v]]
    d[[r]] - mu
  })
}
