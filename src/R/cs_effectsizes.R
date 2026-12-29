# =============================================================================
# cs_effectsizes.R
# Legacy effect-size functions used for the estimator comparison.
#
# Estimand (per curve i): the scaling deficit delta_i, defined by
#     I_obs(N) / I_ind(N)  =  (N / N0)^delta_i ,
# where I is collective information (d'^2 for categorical choices, 1/MSE for
# continuous estimates), I_ind is the information that N statistically
# independent members would deliver under the benchmark pooling rule
# (majority/plurality vote for choices, mean or median for estimates), and N0 is
# the smallest group size in the curve (N0 = 1 when solitary individuals were
# tested). delta = 0: the group scales like independent members; delta < 0: it
# falls increasingly behind independent pooling; delta > 0: it does better
# (synergy).
#
# Primary estimator for categorical curves: Firth/Jeffreys-penalised maximum
# likelihood on the binomial counts (two parameters per curve: member accuracy a
# and delta). Continuous curves: GLS on bias-corrected log MSE.
# =============================================================================

# ---- signal detection: proportion correct <-> d' for m-alternative choice ----
# m = 2: closed form. m > 2: PC(d') = integral of phi(x - d') Phi(x)^(m-1) dx,
# tabulated once per m on a fine grid and interpolated (monotone splines both ways).
.sdt_cache <- new.env()
.sdt_tables <- function(m) {
  key <- as.character(m)
  if (is.null(.sdt_cache[[key]])) {
    dg <- c(seq(0, 1, by = 0.005), seq(1.01, 9, by = 0.01))
    pg <- vapply(dg, function(dd) integrate(function(x) dnorm(x - dd) * pnorm(x)^(m - 1),
                                            -Inf, Inf, rel.tol = 1e-12)$value, numeric(1))
    pg[1] <- 1 / m
    keep <- c(TRUE, diff(pg) > 1e-13)
    .sdt_cache[[key]] <- list(fwd = splinefun(dg, pg, method = "monoH.FC"),
                              inv = splinefun(pg[keep], dg[keep], method = "monoH.FC"),
                              pmax = max(pg[keep]), dmax = max(dg))
  }
  .sdt_cache[[key]]
}
pc_from_dprime <- function(d, m = 2) {
  if (m == 2) return(pnorm(d / sqrt(2)))
  tb <- .sdt_tables(m)
  out <- tb$fwd(pmin(pmax(d, 0), tb$dmax))
  out[d >= tb$dmax] <- tb$pmax
  out
}
dprime_from_pc <- function(pc, m = 2) {
  if (m == 2) return(sqrt(2) * qnorm(pc))
  tb <- .sdt_tables(m)
  out <- tb$inv(pmin(pc, tb$pmax))
  out[!is.finite(pc) | pc <= 1 / m] <- NA_real_
  out
}

# ---- independence benchmark for categorical tasks -----------------------------
# Accuracy of N independent members, each correct with probability a, pooled by
# simple majority (m = 2) or plurality (m > 2; errors spread uniformly over the
# m - 1 wrong options); ties broken uniformly at random. Exact computation.
bench_cat_exact <- function(N, a, m = 2) {
  N <- as.integer(N)
  pk <- dbinom(0:N, N, a)
  if (m == 2) {
    k <- 0:N
    return(sum(pk[k > N / 2]) + 0.5 * sum(pk[k == N / 2]))
  }
  w <- m - 1
  win <- numeric(N + 1)
  for (k in 0:N) {
    r <- N - k
    if (k == 0) { win[k + 1] <- if (r == 0) 1 else 0; next }   # k = 0: correct wins only if no votes at all
    # P[rem + 1, t + 1]: remaining wrong votes = rem, options at exactly k so far = t, none above k
    P <- matrix(0, r + 1, w + 1); P[r + 1, 1] <- 1
    if (w >= 2) for (i in 1:(w - 1)) {
      q <- 1 / (w - i + 1)
      Pn <- matrix(0, r + 1, w + 1)
      for (rem in 0:r) {
        if (all(P[rem + 1, ] == 0)) next
        cs <- 0:min(k, rem)
        pr <- dbinom(cs, rem, q)
        for (ci in seq_along(cs)) {
          c <- cs[ci]; tshift <- as.integer(c == k)
          dest <- rem - c
          Pn[dest + 1, (1 + tshift):(w + 1)] <- Pn[dest + 1, (1 + tshift):(w + 1)] +
            pr[ci] * P[rem + 1, 1:(w + 1 - tshift)]
        }
      }
      P <- Pn
    }
    tot <- 0
    for (rem in 0:min(k, r)) {                     # last option takes the remainder
      tshift <- as.integer(rem == k)
      for (t in 0:(w - 1)) tot <- tot + P[rem + 1, t + 1] / (t + tshift + 1)
    }
    win[k + 1] <- tot
  }
  sum(pk * win)
}

# Cached interpolation over a for m > 2 (exact values on a fine grid, monotone spline)
.bench_cache <- new.env()
bench_cat <- function(N, a, m = 2) {
  if (m == 2) return(bench_cat_exact(N, a, 2))
  key <- paste(N, m)
  if (is.null(.bench_cache[[key]])) {
    ag <- c(seq(1e-4, 0.98, length.out = 197), seq(0.981, 1 - 1e-6, length.out = 40))
    bg <- vapply(ag, function(x) bench_cat_exact(N, x, m), numeric(1))
    .bench_cache[[key]] <- splinefun(ag, bg, method = "monoH.FC")
  }
  min(max(.bench_cache[[key]](a), 0), 1)
}

# ---- categorical curve: Firth-penalised ML estimate of delta ------------------
fit_curve_cat <- function(curve) {
  curve <- curve[order(curve$N), ]
  m <- curve$m[1]; N0 <- curve$N[1]
  k <- if (!is.null(curve$k)) curve$k else round(curve$pc * curve$n)
  n <- curve$n; x <- log(curve$N / N0)
  pfun <- function(th) {
    a <- 1 / m + (1 - 1 / m) * plogis(th[1])
    B <- vapply(curve$N, function(N) bench_cat(N, a, m), numeric(1))
    B <- pmin(pmax(B, 1 / m + 1e-9), 1 - 1e-12)
    dB <- dprime_from_pc(B, m)
    pmin(pmax(pc_from_dprime(dB * exp(th[2] * x / 2), m), 1e-10), 1 - 1e-10)
  }
  fisher <- function(th, eps = 1e-5) {
    p <- pfun(th)
    G <- sapply(1:2, function(i) { d <- c(0, 0); d[i] <- eps; (pfun(th + d) - pfun(th - d)) / (2 * eps) })
    crossprod(G * sqrt(n / (p * (1 - p))))
  }
  obj <- function(th) {
    p <- pfun(th)
    ld <- suppressWarnings(determinant(fisher(th), logarithm = TRUE)$modulus)
    val <- -(sum(dbinom(k, n, p, log = TRUE)) + 0.5 * as.numeric(ld))
    if (!is.finite(val)) 1e10 else val
  }
  a0 <- min(max((k[1] + 0.5) / (n[1] + 1), 1 / m + 0.02), 0.99)
  o <- optim(c(qlogis((a0 - 1 / m) / (1 - 1 / m)), 0), obj, method = "L-BFGS-B",
             lower = c(-7, -4), upper = c(7, 3))
  # Sampling variance: inverse expected information evaluated under the null (delta = 0), with member
  # accuracy re-estimated under that constraint. A variance evaluated at the curve's own estimate is
  # correlated with that estimate (Spearman about -0.3 under independence), which biases inverse-variance
  # weighted means; the null-constrained variance removes most of this correlation (Supplementary S3).
  o0 <- optimize(function(t) -sum(dbinom(k, n, pfun(c(t, 0)), log = TRUE)), c(-7, 7))
  v <- tryCatch(solve(fisher(c(o0$minimum, 0)))[2, 2], error = function(e) NA_real_)
  v_hat <- tryCatch(solve(fisher(o$par))[2, 2], error = function(e) NA_real_)
  flags <- character(0)
  if (o$convergence != 0) flags <- c(flags, "no_convergence")
  if (o$par[2] < -3.9 || o$par[2] > 2.9) flags <- c(flags, "delta_at_bound")   # within 0.1 of a bound (-4, 3)
  list(delta = o$par[2], v_delta = v, v_delta_at_estimate = v_hat, a_hat = 1 / m + (1 - 1 / m) * plogis(o$par[1]),
       flags = flags, N0 = N0, Nmax = max(curve$N), k_sizes = nrow(curve))
}

# ---- continuous curve: GLS on bias-corrected log MSE -----------------------------
# err_metric: "mse", "rmse" or "mae"; rule: benchmark pooling ("mean" or "median")
bench_cont_ratio <- function(N, N0, rule = c("mean", "median"), nmc = 2e5, seed = 2L) {
  rule <- match.arg(rule)
  if (rule == "mean") return(N / N0)
  set.seed(seed)
  v <- function(n) var(apply(matrix(rnorm(nmc * n), nmc, n), 1, median))
  v(N0) / v(N)
}
fit_curve_cont <- function(curve) {
  curve <- curve[order(curve$N), ]
  N0 <- curve$N[1]; J <- which(curve$N > N0); x <- log(curve$N[J] / N0)
  em <- curve$err_metric[1]
  lnMSE <- switch(em, mse = log(curve$err), rmse = 2 * log(curve$err), mae = 2 * log(curve$err))
  vln <- switch(em, mse = 2 / curve$n, rmse = 2 / curve$n, mae = 4 * (pi / 2 - 1) / curve$n)
  lnMSE <- lnMSE + if (em == "mae") vln / 4 else vln / 2  # second-order bias correction of the log
  rule <- if (!is.null(curve$rule)) curve$rule[1] else "mean"
  Bratio <- vapply(curve$N[J], function(N) bench_cont_ratio(N, N0, rule), numeric(1))
  e <- (lnMSE[1] - lnMSE[J]) - log(Bratio)
  V <- diag(vln[J], length(J)) + matrix(vln[1], length(J), length(J))
  Vi <- solve(V); w <- as.numeric(t(x) %*% Vi %*% x)
  list(delta = as.numeric(t(x) %*% Vi %*% e) / w, v_delta = 1 / w, flags = character(0),
       N0 = N0, Nmax = max(curve$N), k_sizes = nrow(curve))
}

curve_effects <- function(curve) {
  if (length(unique(curve$N)) < 2) stop("a curve needs at least two distinct group sizes")
  if (curve$type[1] == "categorical") fit_curve_cat(curve) else fit_curve_cont(curve)
}

# ---- descriptive per-size efficiency (for plots and secondary shape analysis) ----
# e_j = ln I_obs(N_j) - ln I_ind(N_j), using the fitted member accuracy as anchor
efficiency_points <- function(curve, a_hat) {
  curve <- curve[order(curve$N), ]; m <- curve$m[1]
  pc <- (round(curve$pc * curve$n) + 0.5) / (curve$n + 1)
  B <- vapply(curve$N, function(N) bench_cat(N, a_hat, m), numeric(1))
  data.frame(N = curve$N, e = 2 * log(dprime_from_pc(pmax(pc, 1 / m + 1e-6), m)) - 2 * log(dprime_from_pc(B, m)))
}

# ---------------------------------------------------------------- meta-analytic fitting rule
# REML fits of the multilevel models use metafor::rma.mv with Nelder-Mead optimization of the variance
# components, which converges reliably when a component is estimated at zero (the boundary case expected
# under independence). If Nelder-Mead fails, metafor's default optimizer (nlminb) is tried, then BFGS.
# The fixed effects are the GLS estimates given the variance components, so the optimizer affects only
# whether and how fast the fit converges, not the estimator. Sparse matrix algebra is used when there are more than 250 effect sizes.
fit_rma_mv <- function(...) {
  cl <- match.call(); pf <- parent.frame(); cl[[1]] <- quote(metafor::rma.mv); cl$method <- "REML"
  if (is.null(cl$sparse)) cl$sparse <- tryCatch(nrow(eval(cl$data, pf)) > 250, error = function(e) FALSE)  # sparse V for large K: same estimates, faster
  ctrls <- list(list(optimizer = "optim", optmethod = "Nelder-Mead"), list(),
                list(optimizer = "optim", optmethod = "BFGS"))
  msg <- NULL
  for (ctl in ctrls) {
    cl$control <- ctl
    f <- tryCatch(suppressWarnings(eval(cl, pf)), error = function(e) { msg <<- conditionMessage(e); NULL })
    if (!is.null(f)) return(f)
  }
  stop("rma.mv did not converge with any of the configured optimizers: ", msg)
}

# ---------------------------------------------------------------- H3: leave-one-substrate-out calibration test
# For each held-out substrate s that meets the fold minima (>= 10 curves and >= 5 studies), models are fitted
# to the curves of the other substrates: A with C (centred), outcome type and design range; B without C.
# For each held-out curve, x = (slope on C from A) * (C - 2) is the C-attributable prediction learned from the
# other substrates, and y = delta - (prediction of B) is the held-out curve's deviation from the C-free model.
# The stacked held-out curves are then fitted by y = fold intercepts + gamma * x with random effects for study
# and curve; gamma > 0 means that held-out curves follow the C relation learned elsewhere (gamma = 1: perfect
# transfer). Confirmatory test: one-sided CR2 t-test of gamma > 0 with Satterthwaite d.f.
# The mean weighted gain in squared prediction error (A versus B) is returned as a secondary summary.
h3_calibration <- function(d, min_curves = 10, min_studies = 5) {
  d$type <- factor(d$type, levels = c("categorical", "continuous"))
  d$x <- NA_real_; d$y <- NA_real_; d$fold <- NA_character_; d$gain <- NA_real_
  folds <- character(0)
  for (s in unique(d$substrate)) {
    te <- which(d$substrate == s)
    if (length(te) < min_curves || length(unique(d$study[te])) < min_studies) next
    tr <- d[-te, ]
    if (length(unique(tr$type)) < 2) { fA <- ~ S_c + lnR_c; fB <- ~ lnR_c } else { fA <- ~ S_c + type + lnR_c; fB <- ~ type + lnR_c }
    mA <- fit_rma_mv(delta, v, mods = fA, random = ~ 1 | curve, data = tr)
    mB <- fit_rma_mv(delta, v, mods = fB, random = ~ 1 | curve, data = tr)
    nd <- d[te, ]
    XA <- model.matrix(fA, nd); XB <- model.matrix(fB, nd)
    XA <- XA[, colnames(XA) %in% rownames(mA$beta), drop = FALSE]; XB <- XB[, colnames(XB) %in% rownames(mB$beta), drop = FALSE]
    pA <- as.numeric(XA %*% mA$beta[colnames(XA), ]); pB <- as.numeric(XB %*% mB$beta[colnames(XB), ])
    bC <- as.numeric(mA$beta[rownames(mA$beta) == "S_c", 1])
    d$x[te] <- bC * nd$S_c; d$y[te] <- nd$delta - pB; d$fold[te] <- s
    d$gain[te] <- ((nd$delta - pB)^2 - (nd$delta - pA)^2) / (nd$v + mB$sigma2)
    folds <- c(folds, s)
  }
  if (length(folds) < 2) return(list(est = NA, se = NA, df = NA, p = NA, folds = folds, mean_gain = NA,
                                     note = "H3 not testable: fewer than two folds met the minima"))
  h <- d[!is.na(d$x), ]
  f <- fit_rma_mv(y, v, mods = ~ 0 + factor(fold) + x, random = ~ 1 | study / curve, data = h)
  ct <- clubSandwich::coef_test(f, vcov = "CR2", cluster = h$study, test = "Satterthwaite")
  i <- which(rownames(f$beta) == "x")
  list(est = ct$beta[i], se = ct$SE[i], df = ct$df_Satt[i],
       p = pt(ct$tstat[i], ct$df_Satt[i], lower.tail = FALSE), folds = folds,
       mean_gain = mean(tapply(h$gain, h$study, mean)))
}
