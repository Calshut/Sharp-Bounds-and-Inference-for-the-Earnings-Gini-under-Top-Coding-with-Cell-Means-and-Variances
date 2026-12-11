# Single-year Gini bounds and influence functions for the Monte Carlo simulations.

#' Compute exact Gini mean difference D = E|X - X'| in O(n log n) time.
#'
#' @param x Numeric vector of observations.
#' @param w Optional non-negative numeric weight vector (normalized internally).
#' @param v_stat Logical (default TRUE). When w is NULL:
#'   - TRUE  (default, aligned with Appendix A.3): empirical-distribution V-statistic
#'           (denominator n^2), matching uniform weights 1/n so finite-sample
#'           decomposition L <= G(F_hat) <= U_MV holds identically.
#'   - FALSE: unbiased U-statistic (denominator n*(n-1)).
weighted_gini_mean_diff <- function(x, w = NULL, v_stat = TRUE) {
  x <- as.numeric(x)
  n <- length(x)
  if (n <= 1L) return(0.0)

  ord <- order(x, method = "radix")
  xs <- x[ord]

  if (is.null(w)) {
    idx <- seq.int(0L, n - 1L)
    coef <- 2.0 * idx - (n - 1.0)
    denom <- if (v_stat) as.numeric(n) * as.numeric(n) else as.numeric(n) * as.numeric(n - 1L)
    return(2.0 * sum(coef * xs) / denom)
  }

  ws <- as.numeric(w)[ord]
  total_w <- sum(ws)
  if (total_w <= 0.0) return(0.0)
  ws <- ws / total_w

  cum_w <- cumsum(ws)
  f_mid <- cum_w - 0.5 * ws
  return(2.0 * sum(ws * xs * (2.0 * f_mid - 1.0)))
}

#' Theorem 1 (Eq. 4): Sharp upper bound D_max(m, v) for E|Z - Z'| over Z >= 0
#' with E[Z] = m >= 0 and Var(Z) = v >= 0.
d_max_halfline <- function(m, v) {
  if (m <= 0.0 || v <= 0.0) return(0.0)
  if (v <= (m * m) / 3.0) {
    return(2.0 * sqrt(v / 3.0))
  }
  return(2.0 * m - (16.0 * m^3) / (9.0 * (m * m + v)))
}

#' Unconstrained real-line upper bound D_max^R(v) = 2 * sqrt(v / 3).
d_max_realline <- function(v) {
  2.0 * sqrt(max(v, 0.0) / 3.0)
}

#' Appendix A.3: Globally continuous first partial derivatives
#' c(dm, dv) of D_max(m, v) on {m > 0, v > 0}, continuous across v = m^2 / 3.
d_max_partials <- function(m, v) {
  m <- unname(as.numeric(m)); v <- unname(as.numeric(v))
  if (m <= 0.0 || v <= 0.0) return(c(dm = 0.0, dv = 0.0))
  if (v <= (m * m) / 3.0) {
    return(c(dm = 0.0, dv = 1.0 / sqrt(3.0 * v)))
  }
  q <- m * m + v
  dm <- (2.0 * (3.0 * v - m * m)^2) / (9.0 * q * q)
  dv <- (16.0 * m^3) / (9.0 * q * q)
  return(c(dm = dm, dv = dv))
}

#' Check feasibility of (m, v) on [0, B] (Theorem 2).
check_bounded_feasibility <- function(m, v, B, tol = 1e-9) {
  m <- as.numeric(m); v <- as.numeric(v); B <- as.numeric(B)
  if (!is.finite(B) || B <= 0.0) return(list(ok = FALSE, msg = "Non-positive cap B"))
  if (!is.finite(m) || m < -tol || m > B + tol) return(list(ok = FALSE, msg = "m outside [0, B]"))
  m_c <- min(max(m, 0.0), B)
  v_max <- m_c * (B - m_c)
  if (!is.finite(v) || v < -tol || v > v_max + tol * max(1.0, v_max)) {
    return(list(ok = FALSE, msg = "v outside [0, m*(B-m)]"))
  }
  list(ok = TRUE, msg = "OK", v_max = v_max, feas_ratio = if (v_max > 0.0) v / v_max else 0.0)
}

#' Classify the active region of Theorem 2 Eq. (9) on [0, B].
bounded_region_name <- function(m, v, B, tol = 1e-9) {
  m <- as.numeric(m); v <- as.numeric(v); B <- as.numeric(B)
  fe <- check_bounded_feasibility(m, v, B, tol = tol)
  if (!fe$ok) return("INFEASIBLE")
  if (m <= tol || m >= B - tol || v <= tol) return("Boundary_Degenerate")
  v_max <- m * (B - m)
  if (v >= v_max - tol * max(1.0, v_max)) return("Boundary_Bernoulli")
  if (3.0 * v <= min(m * m, (B - m)^2)) return("Region_I_Uniform")
  if (m < 0.5 * B && 3.0 * v <= 2.0 * B * m - 3.0 * m * m) return("Region_II_LeftAtom")
  mp <- B - m
  if (m > 0.5 * B && 3.0 * v <= 2.0 * B * mp - 3.0 * mp * mp) return("Region_III_RightAtom")
  "Region_IV_BothAtoms"
}

#' Theorem 2 (Eq. 8): Sharp bounded-support lower bound D_min(m, v; B).
d_min_bounded <- function(m, v, B) {
  m <- as.numeric(m); v <- as.numeric(v); B <- as.numeric(B)
  if (B <= 0.0 || m <= 0.0 || m >= B || v <= 0.0) return(0.0)
  v_max <- m * (B - m)
  if (v >= v_max) return(2.0 * m * (1.0 - m / B))
  M <- max(m, B - m)
  (2.0 * M * v) / (M * M + v)
}

#' Theorem 2 (Eq. 9): Sharp bounded-support four-region upper bound D_max(m, v; B).
d_max_bounded <- function(m, v, B) {
  m <- as.numeric(m); v <- as.numeric(v); B <- as.numeric(B)
  if (B <= 0.0 || m <= 0.0 || m >= B || v <= 0.0) return(0.0)
  v_max <- m * (B - m)
  if (v >= v_max) return(2.0 * m * (1.0 - m / B))
  if (3.0 * v <= min(m * m, (B - m)^2)) {
    return(2.0 * sqrt(v / 3.0))
  }
  if (m < 0.5 * B && 3.0 * v <= 2.0 * B * m - 3.0 * m * m) {
    return(2.0 * m - (16.0 * m^3) / (9.0 * (m * m + v)))
  }
  mp <- B - m
  if (m > 0.5 * B && 3.0 * v <= 2.0 * B * mp - 3.0 * mp * mp) {
    return(2.0 * mp - (16.0 * mp^3) / (9.0 * (mp * mp + v)))
  }
  2.0 * m * (1.0 - m / B) - 6.0 * ((v_max - v)^2) / (B^3)
}

#' Appendix A.3: Globally continuous first partials of D_max(m, v; B) on M_B.
d_max_bounded_partials <- function(m, v, B) {
  m <- unname(as.numeric(m)); v <- unname(as.numeric(v)); B <- unname(as.numeric(B))
  if (B <= 0.0 || m <= 0.0 || m >= B || v <= 0.0) return(c(dm = 0.0, dv = 0.0))
  v_max <- m * (B - m)
  if (v >= v_max) return(c(dm = 2.0 * (1.0 - 2.0 * m / B), dv = 0.0))
  if (3.0 * v <= min(m * m, (B - m)^2)) {
    return(c(dm = 0.0, dv = 1.0 / sqrt(3.0 * v)))
  }
  if (m < 0.5 * B && 3.0 * v <= 2.0 * B * m - 3.0 * m * m) {
    q <- m * m + v
    return(c(dm = (2.0 * (3.0 * v - m * m)^2) / (9.0 * q * q), dv = (16.0 * m^3) / (9.0 * q * q)))
  }
  mp <- B - m
  if (m > 0.5 * B && 3.0 * v <= 2.0 * B * mp - 3.0 * mp * mp) {
    qp <- mp * mp + v
    return(c(dm = -(2.0 * (3.0 * v - mp * mp)^2) / (9.0 * qp * qp), dv = (16.0 * mp^3) / (9.0 * qp * qp)))
  }
  dv_gap <- v_max - v
  c(
    dm = (2.0 * (B - 2.0 * m) * (B * B - 6.0 * dv_gap)) / (B^3),
    dv = (12.0 * dv_gap) / (B^3)
  )
}

#' Appendix A.3: First partials of D_min(m, v; B) on M_B \ {m = B/2}.
d_min_bounded_partials <- function(m, v, B) {
  m <- unname(as.numeric(m)); v <- unname(as.numeric(v)); B <- unname(as.numeric(B))
  if (B <= 0.0 || m <= 0.0 || m >= B || v <= 0.0) return(c(dm = 0.0, dv = 0.0))
  if (m < 0.5 * B) {
    mp <- B - m
    den <- (mp * mp + v)^2
    return(c(dm = (2.0 * v * (mp * mp - v)) / den, dv = (2.0 * mp^3) / den))
  }
  den <- (m * m + v)^2
  c(dm = (2.0 * v * (v - m * m)) / den, dv = (2.0 * m^3) / den)
}

#' Compute single-year sharp Gini bounds under L0 (threshold only), L1 (mean),
#' and L2 (mean + variance), plus the unconstrained real-line comparator.
single_year_bounds <- function(p, b, A, c, mu1 = NULL, v = NULL) {
  mu_L0 <- (1.0 - p) * b + p * c
  L_L0 <- if (mu_L0 > 0.0) {
    ((1.0 - p)^2 * A + 2.0 * p * (1.0 - p) * (c - b)) / (2.0 * mu_L0)
  } else {
    1.0 - p
  }
  res <- list(L0_L = L_L0, L0_U = 1.0)
  if (is.null(mu1)) return(res)

  mu <- (1.0 - p) * b + p * mu1
  m <- max(mu1 - c, 0.0)
  L <- ((1.0 - p)^2 * A + 2.0 * p * (1.0 - p) * (mu1 - b)) / (2.0 * mu)
  W_M <- (p * p * m) / mu
  U_M <- L + W_M

  res$mu <- mu
  res$m <- m
  res$s_top <- p * mu1 / mu
  res$L <- L
  res$U_M <- U_M
  res$W_M <- W_M

  if (!is.null(v)) {
    v_pos <- max(as.numeric(v), 0.0)
    D_mv <- d_max_halfline(m, v_pos)
    D_rl <- d_max_realline(v_pos)
    W_MV <- (p * p * D_mv) / (2.0 * mu)
    U_MV <- L + W_MV
    U_RL <- L + (p * p * D_rl) / (2.0 * mu)
    r <- if (m > 0.0) v_pos / (m * m) else 0.0

    res$v <- v_pos
    res$r <- r
    res$D_M <- 2.0 * m
    res$D_MV <- D_mv
    res$D_RL <- D_rl
    res$U_MV <- U_MV
    res$U_RL <- U_RL
    res$W_MV <- W_MV
    res$shrink_pct <- if (W_M > 0.0) 100.0 * (1.0 - W_MV / W_M) else 0.0
    res$rl_fails_vs_L1 <- (D_rl > 2.0 * m)
  }
  res
}

#' Single-year sharp Gini bounds under a known internal cap c_int > c_pub (Theorem 2).
single_year_bounds_bounded <- function(p, b, A, c_pub, c_int, mu1 = NULL, v = NULL) {
  c_pub <- as.numeric(c_pub); c_int <- as.numeric(c_int)
  B <- c_int - c_pub
  hl <- single_year_bounds(p, b, A, c_pub, mu1 = mu1, v = v)
  if (is.null(mu1)) return(c(hl, list(B = B)))

  m_raw <- as.numeric(mu1) - c_pub
  m_ok <- is.finite(B) && (B > 0.0) && (m_raw >= -1e-9) && (m_raw <= B + 1e-9)
  m_c <- if (m_ok) min(max(m_raw, 0.0), B) else NA_real_
  D_M_B <- if (m_ok) 2.0 * m_c * (1.0 - m_c / B) else NA_real_
  U_M_B <- if (m_ok) hl$L + (p * p * D_M_B) / (2.0 * hl$mu) else NA_real_

  out <- c(hl, list(
    B = B,
    m_raw = m_raw,
    feasible_M_B = m_ok,
    L_M_B = hl$L,
    U_M_B = U_M_B,
    W_M_B = if (m_ok) U_M_B - hl$L else NA_real_,
    D_M_B = D_M_B
  ))

  if (!is.null(v)) {
    v_raw <- as.numeric(v)
    fe <- check_bounded_feasibility(m_raw, v_raw, B)
    out$feasible_MV_B <- fe$ok
    out$feas_msg <- fe$msg
    out$feas_ratio <- if (fe$ok) fe$feas_ratio else NA_real_
    if (fe$ok) {
      v_c <- min(max(v_raw, 0.0), fe$v_max)
      D_min_B <- d_min_bounded(m_c, v_c, B)
      D_max_B <- d_max_bounded(m_c, v_c, B)
      L_MV_B <- hl$L + (p * p * D_min_B) / (2.0 * hl$mu)
      U_MV_B <- hl$L + (p * p * D_max_B) / (2.0 * hl$mu)
      out$D_min_B <- D_min_B
      out$D_max_B <- D_max_B
      out$L_MV_B <- L_MV_B
      out$U_MV_B <- U_MV_B
      out$W_MV_B <- U_MV_B - L_MV_B
      out$ell_lift <- L_MV_B - hl$L
      out$u_drop_B <- U_M_B - U_MV_B
      out$u_drop_HL <- hl$U_M - hl$U_MV
      out$shrink_B_pct <- if (out$W_M_B > 0.0) 100.0 * (1.0 - out$W_MV_B / out$W_M_B) else 0.0
      out$region_B <- bounded_region_name(m_c, v_c, B)
    } else {
      out$D_min_B <- NA_real_; out$D_max_B <- NA_real_
      out$L_MV_B <- NA_real_; out$U_MV_B <- NA_real_; out$W_MV_B <- NA_real_
      out$ell_lift <- NA_real_; out$u_drop_B <- NA_real_; out$shrink_B_pct <- NA_real_
      out$region_B <- "INFEASIBLE"
    }
  }
  out
}

#' Compute 5D primitives theta = (p, b, A, mu1, v) and exact O(n log n)
#' zero-mean influence function matrix psi (n x 5) (Appendix C, Eq. C.1).
compute_primitives_and_if <- function(Y, R, c, w = NULL) {
  Y <- as.numeric(Y)
  R <- as.numeric(R)
  n <- length(Y)

  if (is.null(w)) {
    wn <- rep(1.0 / n, n)
  } else {
    w <- as.numeric(w)
    wn <- w / sum(w)
  }

  I1 <- R
  I0 <- 1.0 - R
  p <- sum(wn * I1)
  q0 <- 1.0 - p

  # Untopcoded subset (empirical-distribution V-statistic for A)
  mask0 <- I0 > 0.5
  Y0 <- Y[mask0]
  w0 <- wn[mask0]
  w0_norm <- w0 / sum(w0)
  b <- sum(w0_norm * Y0)
  A <- weighted_gini_mean_diff(Y0, w = if (is.null(w)) NULL else w0_norm, v_stat = TRUE)

  # Topcoded subset
  mask1 <- I1 > 0.5
  if (any(mask1)) {
    Y1 <- Y[mask1]
    w1 <- wn[mask1]
    w1_norm <- w1 / sum(w1)
    mu1 <- sum(w1_norm * Y1)
    v <- sum(w1_norm * (Y1 - mu1)^2)
  } else {
    Y1 <- numeric(0)
    mu1 <- c
    v <- 0.0
  }

  # Tie-safe O(n log n) conditional absolute difference h(y) = E|y - X_0|
  ord0 <- order(Y0, method = "radix")
  Y0s <- Y0[ord0]
  w0s <- w0_norm[ord0]
  n0 <- length(Y0s)
  cum_w0 <- cumsum(w0s)
  wy0s <- w0s * Y0s
  cum_wy0 <- cumsum(wy0s)

  if (n0 <= 1L || !any(diff(Y0s) == 0.0)) {
    # Fast exact path when untopcoded values are strictly distinct
    F0_mid_s <- cum_w0 - 0.5 * w0s
    L0_mid_s <- cum_wy0 - 0.5 * wy0s
  } else {
    # Exact tie-safe left & right indices via rle on sorted Y0s
    rl <- rle(Y0s)
    right_ends <- cumsum(rl$lengths)
    left_starts <- right_ends - rl$lengths + 1L
    left_idx <- rep.int(left_starts, rl$lengths)
    right_idx <- rep.int(right_ends, rl$lengths)

    cum_w_left <- ifelse(left_idx > 1L, cum_w0[pmax(left_idx - 1L, 1L)], 0.0)
    cum_wy_left <- ifelse(left_idx > 1L, cum_wy0[pmax(left_idx - 1L, 1L)], 0.0)
    F0_mid_s <- 0.5 * (cum_w_left + cum_w0[right_idx])
    L0_mid_s <- 0.5 * (cum_wy_left + cum_wy0[right_idx])
  }

  e_abs_s <- Y0s * (2.0 * F0_mid_s - 1.0) + b - 2.0 * L0_mid_s
  e_abs_0 <- numeric(n0)
  e_abs_0[ord0] <- e_abs_s

  A_vstat <- sum(w0_norm * e_abs_0)
  psi <- matrix(0.0, nrow = n, ncol = 5L)
  psi[, 1L] <- I1 - p
  psi[mask0, 2L] <- (Y0 - b) / q0
  psi[mask0, 3L] <- 2.0 * (e_abs_0 - A_vstat) / q0
  if (any(mask1) && p > 0.0) {
    psi[mask1, 4L] <- (Y1 - mu1) / p
    psi[mask1, 5L] <- ((Y1 - mu1)^2 - v) / p
  }

  if (!is.null(w)) {
    psi <- psi * (n * wn)
  }

  theta <- c(p = p, b = b, A = A, mu1 = mu1, v = v)
  bnds <- single_year_bounds(p, b, A, c, mu1 = mu1, v = v)
  list(theta = theta, psi = psi, bounds = bnds)
}

#' Appendix A.3: Exact analytical 5D gradients (gL, gU_MV, gU_M).
endpoint_gradients <- function(theta, c) {
  th <- unname(as.numeric(theta))
  p <- th[1L]; b <- th[2L]; A <- th[3L]; mu1 <- th[4L]; v <- th[5L]
  mu <- (1.0 - p) * b + p * mu1
  m <- max(mu1 - c, 0.0)
  L <- ((1.0 - p)^2 * A + 2.0 * p * (1.0 - p) * (mu1 - b)) / (2.0 * mu)

  D_mv <- d_max_halfline(m, v)
  dp <- d_max_partials(m, v)
  Dm <- dp[["dm"]]; Dv <- dp[["dv"]]
  U_MV <- L + (p * p * D_mv) / (2.0 * mu)
  U_M <- L + (p * p * m) / mu

  gL <- c(
    ((mu1 - b) * (1.0 - 2.0 * p - L) - (1.0 - p) * A) / mu,
    -(1.0 - p) * (p + L) / mu,
    ((1.0 - p)^2) / (2.0 * mu),
    p * (1.0 - p - L) / mu,
    0.0
  )

  gU_MV <- c(
    (p * D_mv + (mu1 - b) * (1.0 - 2.0 * p - U_MV) - (1.0 - p) * A) / mu,
    -(1.0 - p) * (p + U_MV) / mu,
    ((1.0 - p)^2) / (2.0 * mu),
    p * (1.0 - p - U_MV + 0.5 * p * Dm) / mu,
    (p * p * Dv) / (2.0 * mu)
  )

  gU_M <- c(
    (2.0 * p * m + (mu1 - b) * (1.0 - 2.0 * p - U_M) - (1.0 - p) * A) / mu,
    -(1.0 - p) * (p + U_M) / mu,
    ((1.0 - p)^2) / (2.0 * mu),
    p * (1.0 - U_M) / mu,
    0.0
  )

  # Unconstrained real-line mean-variance upper bound:
  # D_RL(v) = 2*sqrt(v/3), dD_RL/dm = 0, dD_RL/dv = 1/sqrt(3*v)
  D_rl <- d_max_realline(v)
  U_RL <- L + (p * p * D_rl) / (2.0 * mu)
  Dv_rl <- if (v > 0.0) 1.0 / sqrt(3.0 * v) else 0.0
  gU_RL <- c(
    (p * D_rl + (mu1 - b) * (1.0 - 2.0 * p - U_RL) - (1.0 - p) * A) / mu,
    -(1.0 - p) * (p + U_RL) / mu,
    ((1.0 - p)^2) / (2.0 * mu),
    p * (1.0 - p - U_RL) / mu,
    (p * p * Dv_rl) / (2.0 * mu)
  )

  list(gL = unname(gL), gU_MV = unname(gU_MV), gU_M = unname(gU_M), gU_RL = unname(gU_RL))
}

#' Helper: full-sample Gini and exact 5D gradient given (D_val, dD_dmu1, dD_dv)
.gini_and_grad_from_D <- function(theta, D_val, dD_dmu1, dD_dv) {
  th <- unname(as.numeric(theta))
  p <- th[1L]; b <- th[2L]; A <- th[3L]; mu1 <- th[4L]; v <- th[5L]
  mu <- (1.0 - p) * b + p * mu1
  G <- ((1.0 - p)^2 * A + 2.0 * p * (1.0 - p) * (mu1 - b) + p * p * D_val) / (2.0 * mu)
  grad <- c(
    (p * D_val + (mu1 - b) * (1.0 - 2.0 * p - G) - (1.0 - p) * A) / mu,
    -(1.0 - p) * (p + G) / mu,
    ((1.0 - p)^2) / (2.0 * mu),
    p * (1.0 - p - G + 0.5 * p * dD_dmu1) / mu,
    (p * p * dD_dv) / (2.0 * mu)
  )
  list(G = G, grad = grad)
}

#' Appendix A.3: Exact analytical 5D gradients for bounded-support [0, B] bounds.
endpoint_gradients_bounded <- function(theta, c_pub, c_int) {
  th <- unname(as.numeric(theta))
  p <- th[1L]; b <- th[2L]; A <- th[3L]; mu1 <- th[4L]; v <- th[5L]
  B <- as.numeric(c_int) - as.numeric(c_pub)
  m <- min(max(mu1 - c_pub, 0.0), B)
  v_c <- min(max(v, 0.0), m * (B - m))

  D_M_B <- 2.0 * m * (1.0 - m / B)
  dm_M_B <- 2.0 * (1.0 - 2.0 * m / B)
  D_min_B <- d_min_bounded(m, v_c, B)
  D_max_B <- d_max_bounded(m, v_c, B)
  p_min <- d_min_bounded_partials(m, v_c, B)
  p_max <- d_max_bounded_partials(m, v_c, B)

  list(
    gL_M_B  = .gini_and_grad_from_D(th, 0.0,     0.0,           0.0)$grad,
    gU_M_B  = .gini_and_grad_from_D(th, D_M_B,   dm_M_B,        0.0)$grad,
    gL_MV_B = .gini_and_grad_from_D(th, D_min_B, p_min[["dm"]], p_min[["dv"]])$grad,
    gU_MV_B = .gini_and_grad_from_D(th, D_max_B, p_max[["dm"]], p_max[["dv"]])$grad
  )
}

#' Check Theorem 3 interior regularity for bounded-support Delta-method inference.
check_bounded_regularity <- function(theta, c_pub, c_int, kink_tol = 1e-4, bound_tol = 1e-8) {
  th <- unname(as.numeric(theta))
  p <- th[1L]; mu1 <- th[4L]; v <- th[5L]
  B <- as.numeric(c_int) - as.numeric(c_pub)
  m <- mu1 - as.numeric(c_pub)
  if (!is.finite(p) || p <= bound_tol || p >= 1.0 - bound_tol) {
    return(list(status = "BOUNDARY_P", regular = FALSE, msg = "Topcoding share p on boundary"))
  }
  fe <- check_bounded_feasibility(m, v, B, tol = bound_tol)
  if (!fe$ok) {
    return(list(status = "INFEASIBLE", regular = FALSE, msg = fe$msg))
  }
  v_max <- m * (B - m)
  if (m <= bound_tol * B || m >= (1.0 - bound_tol) * B || v <= bound_tol * max(1.0, v_max) || v >= (1.0 - bound_tol) * v_max) {
    return(list(status = "BOUNDARY_VAR", regular = FALSE, msg = "Moment on boundary v=0 or v=m(B-m)"))
  }
  if (abs(m - 0.5 * B) <= kink_tol * B) {
    return(list(status = "KINK_M_EQ_B2", regular = FALSE, msg = "At D_min directional kink m = B/2"))
  }
  list(status = "REGULAR", regular = TRUE, msg = "OK")
}
