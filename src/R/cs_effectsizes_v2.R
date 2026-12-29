# =============================================================================
# cs_effectsizes_v2.R
# Revised curve-level estimators. Sources cs_effectsizes.R for the
# signal-detection mapping and the exact plurality benchmark, and adds:
#   * parity-aware effective group sizes: with random tie-breaking the accuracy of 2 members equals that of
#     1 member for any number of options, and for two options A(2j) = A(2j - 1) for any exchangeable members;
#     the covariate is therefore ln(Ne/Ne0) with Ne = 1 for N = 2 and Ne = N - 1 for even N when m = 2;
#   * stable binary tails (error probabilities on the log scale);
#   * fractional counts (k = reported proportion x n) instead of rounded counts;
#   * several starting values and a Nelder-Mead polish, with explicit convergence diagnostics;
#   * an anchored estimator in which member accuracy is fixed at an independent measurement;
#   * an alternative "effective-correlation" form, I/I_ind = (1 + (Ne0 - 1) rho) / (1 + (Ne - 1) rho),
#     which is exact for averaged estimates with exchangeable correlated errors and saturates rather than
#     following a power law;
#   * goodness of fit (deviance against separate proportions per size);
#   * exact log-chi-square moments for continuous curves (variance trigamma(n/2), bias digamma(n/2) - ln(n/2)).
# =============================================================================
if (!exists("bench_cat_exact")) stop("source cs_effectsizes.R before cs_effectsizes_v2.R")

eff_size <- function(N, m) ifelse(N == 2, 1, ifelse(m == 2 & N %% 2 == 0, N - 1, N))

# benchmark error probability and its sensitivity, computed stably for m = 2
bench_err2 <- function(N, a) {
  if (N %% 2 == 1) return(pbinom((N - 1) / 2, N, a))
  pbinom(N / 2 - 1, N, a) + 0.5 * dbinom(N / 2, N, a)
}
dprime_bench <- function(N, a, m) {
  if (m == 2) return(-sqrt(2) * qnorm(max(bench_err2(N, a), 1e-300)))
  dprime_from_pc(min(max(bench_cat(N, a, m), 1 / m + 1e-9), 1 - 1e-12), m)
}
# log P(correct) and log P(error) for a d' value
logp_pair <- function(d, m) {
  if (m == 2) return(cbind(pnorm(d / sqrt(2), log.p = TRUE), pnorm(-d / sqrt(2), log.p = TRUE)))
  p <- pmin(pmax(pc_from_dprime(d, m), 1e-12), 1 - 1e-12); cbind(log(p), log1p(-p))
}

# ---- categorical curve: power-law (delta) or effective-correlation (rho) form -------------------------
# a_fixed: member accuracy measured independently (anchored estimator); NULL = estimated jointly
fit_curve_cat2 <- function(curve, a_fixed = NULL, form = c("power", "kish"), penalty = TRUE) {
  form <- match.arg(form)
  curve <- curve[order(curve$N), ]
  m <- curve$m[1]; N <- curve$N; Ne <- eff_size(N, m); Ne0 <- Ne[1]
  n <- curve$n
  k <- if (!is.null(curve$k_frac) && all(is.finite(curve$k_frac))) curve$k_frac else curve$k
  x <- log(Ne / Ne0)
  dB_of <- function(a) vapply(N, function(Nj) dprime_bench(Nj, a, m), numeric(1))
  if (max(Ne) <= 1) stop("at least one effective group size beyond Ne0 is required")
  rho_lo <- -1 / (max(Ne) - 1) + 1e-6
  ratio <- function(s) if (form == "power") exp(s * x) else {
    rho <- rho_lo + (1 - rho_lo) * plogis(s); (1 + (Ne0 - 1) * rho) / (1 + (Ne - 1) * rho) }
  a_of <- function(t) 1 / m + (1 - 1 / m) * plogis(t)
  anchored <- !is.null(a_fixed)
  dBfix <- if (anchored) dB_of(a_fixed) else NULL
  dpred <- function(th) {
    dB <- if (anchored) dBfix else dB_of(a_of(th[1]))
    s <- if (anchored) th[1] else th[2]
    dB * sqrt(ratio(s))
  }
  loglik <- function(th) { lp <- logp_pair(dpred(th), m); sum(k * lp[, 1] + (n - k) * lp[, 2]) }
  fisher <- function(th, eps = 1e-5) {
    p <- pmin(pmax(exp(logp_pair(dpred(th), m)[, 1]), 1e-12), 1 - 1e-12)
    G <- sapply(seq_along(th), function(i) { d <- numeric(length(th)); d[i] <- eps
      (exp(logp_pair(dpred(th + d), m)[, 1]) - exp(logp_pair(dpred(th - d), m)[, 1])) / (2 * eps) })
    G <- matrix(G, ncol = length(th)); crossprod(G * sqrt(n / (p * (1 - p))))
  }
  obj <- function(th) {
    pen <- if (penalty) 0.5 * as.numeric(suppressWarnings(determinant(fisher(th), logarithm = TRUE)$modulus)) else 0
    v <- -(loglik(th) + pen); if (is.finite(v)) v else 1e10
  }
  s0 <- if (form == "power") c(0, -0.5, -1, 0.5) else c(-3, -1, 1)          # starts for delta (or logit rho)
  a0 <- min(max(k[1] / n[1], 1 / m + 0.02), 0.99); t0 <- qlogis((a0 - 1 / m) / (1 - 1 / m))
  lower <- if (form == "power") -4 else -15; upper <- if (form == "power") 3 else 15
  best <- NULL
  for (s in s0) {
    st <- if (anchored) s else c(t0, s)
    lo <- if (anchored) lower else c(-9, lower); up <- if (anchored) upper else c(9, upper)
    o <- tryCatch(optim(st, obj, method = "L-BFGS-B", lower = lo, upper = up), error = function(e) NULL)
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (!anchored) {                                   # polish without bounds; keep if better
    o2 <- tryCatch(optim(best$par, obj, method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 4000)),
                   error = function(e) NULL)
    if (!is.null(o2) && o2$value < best$value - 1e-9) { o2$convergence <- 0; best <- o2 }
  }
  th <- best$par; s_hat <- if (anchored) th[1] else th[2]
  gr <- sapply(seq_along(th), function(i) { d <- numeric(length(th)); d[i] <- 1e-5; (obj(th + d) - obj(th - d)) / 2e-5 })
  # null-constrained variance (delta = 0, or rho = 0) with member accuracy re-estimated under the constraint
  s_null <- if (form == "power") 0 else qlogis((0 - rho_lo) / (1 - rho_lo))
  if (anchored) th0 <- s_null else {
    o0 <- optimize(function(t) -loglik(c(t, s_null)), c(-9, 9)); th0 <- c(o0$minimum, s_null) }
  I0 <- tryCatch(solve(fisher(th0)), error = function(e) NULL)
  Ih <- tryCatch(solve(fisher(th)), error = function(e) NULL)
  j <- if (anchored) 1 else 2
  v_null <- if (is.null(I0)) NA_real_ else I0[j, j]; v_hat <- if (is.null(Ih)) NA_real_ else Ih[j, j]
  if (form == "kish") {                               # report rho; delta-method variance from logit scale
    dr <- (1 - rho_lo) * dlogis(s_hat); rho <- rho_lo + (1 - rho_lo) * plogis(s_hat)
    v_hat <- v_hat * dr^2; v_null <- NA_real_; est <- rho
  } else est <- s_hat
  p_hat <- exp(logp_pair(dpred(th), m)[, 1])
  dev <- 2 * sum(ifelse(k > 0, k * log(k / (n * p_hat)), 0) + ifelse(n - k > 0, (n - k) * log((n - k) / (n * (1 - p_hat))), 0))
  flags <- character(0)
  # an optimizer's warning code is reported only when the gradient also shows that it stopped away from an optimum
  if (max(abs(gr)) > 1e-2) flags <- c(flags, if (best$convergence != 0) "no_convergence" else "gradient")
  if (form == "power" && (s_hat < lower + 0.1 || s_hat > upper - 0.1)) flags <- c(flags, "at_bound")
  list(est = est, v_null = v_null, v_hat = v_hat, a = if (anchored) a_fixed else a_of(th[1]),
       loglik = loglik(th), deviance = dev, df_resid = length(unique(Ne)) - length(th),
       flags = paste(flags, collapse = ";"), N0 = N[1], Nmax = max(N), k_sizes = nrow(curve),
       fitted = p_hat)
}

# ---- continuous curve -------------------------------------------------------------------------------
fit_curve_cont2 <- function(curve, form = c("power", "kish")) {
  form <- match.arg(form)
  curve <- curve[order(curve$N), ]
  N <- curve$N; N0 <- N[1]; J <- which(N > N0); x <- log(N[J] / N0); n <- curve$n
  em <- curve$err_metric[1]
  l <- switch(em, mse = log(curve$err), rmse = 2 * log(curve$err), mae = 2 * log(curve$err))
  if (em == "mae") { vln <- 4 * (pi / 2 - 1) / n; l <- l + vln / 4 }
  else { vln <- trigamma(n / 2); l <- l - (digamma(n / 2) - log(n / 2)) }
  e <- (l[1] - l[J]) - x
  V <- diag(vln[J], length(J)) + matrix(vln[1], length(J), length(J)); Vi <- solve(V)
  if (form == "power") {
    w <- as.numeric(t(x) %*% Vi %*% x); est <- as.numeric(t(x) %*% Vi %*% e) / w; v <- 1 / w
    r <- e - est * x
  } else {
    f <- function(rho) log((1 + (N0 - 1) * rho) / (1 + (N[J] - 1) * rho))
    lo <- -1 / (max(N) - 1) + 1e-6
    crit <- function(rho) { r <- e - f(rho); as.numeric(t(r) %*% Vi %*% r) }
    o <- optimize(crit, c(lo, 1 - 1e-6)); est <- o$minimum
    h <- 1e-5; g <- (f(est + h) - f(est - h)) / (2 * h); v <- 1 / as.numeric(t(g) %*% Vi %*% g)
    r <- e - f(est)
  }
  list(est = est, v_null = v, v_hat = v, a = NA_real_, deviance = as.numeric(t(r) %*% Vi %*% r),
       df_resid = length(J) - 1, flags = "", N0 = N0, Nmax = max(N), k_sizes = nrow(curve))
}

