# Population distributions and design grids shared by the single-year experiments.

build_hl_dgp <- function(dist_name, p, c_val = 100.0, m = 100.0, r_target = 1.50,
                         beta_a = 2.0, beta_b = 3.0, mix_pars = NULL) {
  b_true <- c_val * beta_a / (beta_a + beta_b)
  A_true <- 2.0 * c_val * integrate(
    function(u) { Fu <- pbeta(u, beta_a, beta_b); Fu * (1.0 - Fu) },
    lower = 0.0, upper = 1.0, rel.tol = 1e-11, abs.tol = 1e-11
  )$value
  tail_window <- if (p >= 0.05) 0.25 else 0.15
  q0_u <- (1.0 - tail_window) / (1.0 - p)
  u_fixed <- c_val * qbeta(q0_u, beta_a, beta_b)

  if (dist_name == "Gamma") {
    v_true <- r_target * (m * m)
    k_sh <- 1.0 / r_target; sc <- m / k_sh
    D_true <- 2.0 * integrate(
      function(z) pgamma(z, shape = k_sh, scale = sc) * pgamma(z, shape = k_sh, scale = sc, lower.tail = FALSE),
      lower = 0.0, upper = Inf, subdivisions = 300L, rel.tol = 1e-9, abs.tol = 1e-9
    )$value
    sample_z <- function(sz) rgamma(sz, shape = k_sh, scale = sc)
  } else if (dist_name == "Lognormal") {
    v_true <- r_target * (m * m)
    sig <- sqrt(log(1.0 + r_target)); mu_ln <- log(m) - 0.5 * sig * sig
    D_true <- 2.0 * m * (2.0 * pnorm((sig / 2.0) * sqrt(2.0)) - 1.0)
    sample_z <- function(sz) rlnorm(sz, meanlog = mu_ln, sdlog = sig)
  } else if (dist_name == "GammaMix") {
    # Two-component Gamma mixture: (1-w)*Gamma(k1, scale=sc1) + w*Gamma(k2, scale=sc2)
    w <- mix_pars$w; k1 <- mix_pars$k1; sc1 <- mix_pars$sc1
    k2 <- mix_pars$k2; sc2 <- mix_pars$sc2
    m1 <- k1 * sc1; m2 <- k2 * sc2
    m <- (1.0 - w) * m1 + w * m2
    e2 <- (1.0 - w) * (m1^2 * (1.0 + 1.0 / k1)) + w * (m2^2 * (1.0 + 1.0 / k2))
    v_true <- e2 - m * m
    r_target <- v_true / (m * m)
    surv_z <- function(z) {
      (1.0 - w) * pgamma(z, shape = k1, scale = sc1, lower.tail = FALSE) +
        w * pgamma(z, shape = k2, scale = sc2, lower.tail = FALSE)
    }
    D_true <- 2.0 * integrate(
      function(z) { s <- surv_z(z); s * (1.0 - s) },
      lower = 0.0, upper = Inf, subdivisions = 1000L, rel.tol = 1e-10, abs.tol = 1e-10
    )$value
    sample_z <- function(sz) {
      hi <- runif(sz) < w
      out <- numeric(sz)
      if (any(!hi)) out[!hi] <- rgamma(sum(!hi), shape = k1, scale = sc1)
      if (any(hi))  out[hi]  <- rgamma(sum(hi),  shape = k2, scale = sc2)
      out
    }
  } else {
    stop("Unknown dist_name: ", dist_name)
  }
  mu1_true <- c_val + m

  bnds <- single_year_bounds(p, b_true, A_true, c_val, mu1 = mu1_true, v = v_true)
  G_true <- ((1.0 - p)^2 * A_true + 2.0 * p * (1.0 - p) * (mu1_true - b_true) + p^2 * D_true) / (2.0 * bnds$mu)
  truth <- list(
    p = p, c = c_val, u_fixed = u_fixed, b = b_true, A = A_true, mu1 = mu1_true, m = m, v = v_true,
    r = r_target, G_true = G_true, L = bnds$L, U_M = bnds$U_M, U_MV = bnds$U_MV,
    U_RLmin = min(bnds$U_M, bnds$U_RL),
    W_M = bnds$W_M, W_RLmin = min(bnds$U_M, bnds$U_RL) - bnds$L, W_MV = bnds$W_MV
  )
  sampler <- function(n) {
    R <- as.numeric(runif(n) < p)
    n1 <- as.integer(sum(R)); n0 <- n - n1
    Y <- numeric(n)
    if (n0 > 0L) Y[R < 0.5] <- c_val * rbeta(n0, beta_a, beta_b)
    if (n1 > 0L) Y[R > 0.5] <- c_val + sample_z(n1)
    list(Y = Y, R = R)
  }
  list(truth = truth, sampler = sampler)
}

build_pareto_dgp <- function(alpha_p = 5.0, x0 = 50.0, p_top = 0.10) {
  u_prob_tail <- if (p_top >= 0.05) 0.25 else 0.15
  c_val <- x0 * (p_top^(-1.0 / alpha_p))
  u_fixed <- x0 * (u_prob_tail^(-1.0 / alpha_p))
  mu_all <- x0 * alpha_p / (alpha_p - 1.0)
  G_true <- 1.0 / (2.0 * alpha_p - 1.0)
  mu1_true <- c_val * alpha_p / (alpha_p - 1.0)
  v_true <- (c_val^2) * alpha_p / (((alpha_p - 1.0)^2) * (alpha_p - 2.0))
  b_true <- (mu_all - p_top * mu1_true) / (1.0 - p_top)
  A_true <- 2.0 * integrate(function(y) {
    Fy <- (1.0 - (y / x0)^(-alpha_p)) / (1.0 - p_top); Fy * (1.0 - Fy)
  }, lower = x0, upper = c_val, rel.tol = 1e-10)$value
  bnds <- single_year_bounds(p_top, b_true, A_true, c_val, mu1 = mu1_true, v = v_true)
  truth <- list(
    p = p_top, c = c_val, u_fixed = u_fixed, b = b_true, A = A_true, mu1 = mu1_true,
    m = mu1_true - c_val, v = v_true, r = v_true / ((mu1_true - c_val)^2),
    G_true = G_true, L = bnds$L, U_M = bnds$U_M, U_MV = bnds$U_MV,
    U_RLmin = min(bnds$U_M, bnds$U_RL),
    W_M = bnds$W_M, W_RLmin = min(bnds$U_M, bnds$U_RL) - bnds$L, W_MV = bnds$W_MV
  )
  sampler <- function(n) {
    Y <- x0 * (runif(n)^(-1.0 / alpha_p))
    list(Y = Y, R = as.numeric(Y >= c_val))
  }
  list(truth = truth, sampler = sampler)
}

build_bd_dgp <- function(dist_type, p, c_pub, B, p1 = 2.0, p2 = 5.0,
                         ba_low = 2.0, bb_low = 3.0, mix_pars = NULL) {
  c_int <- c_pub + B
  b0 <- c_pub * ba_low / (ba_low + bb_low)
  A0 <- 2.0 * c_pub * integrate(
    function(u) { Fu <- pbeta(u, ba_low, bb_low); Fu * (1.0 - Fu) },
    lower = 0.0, upper = 1.0, rel.tol = 1e-10
  )$value

  if (dist_type == "Beta") {
    m_z <- B * p1 / (p1 + p2)
    v_z <- (B^2) * p1 * p2 / (((p1 + p2)^2) * (p1 + p2 + 1.0))
    D_z <- 2.0 * B * integrate(
      function(u) { Fu <- pbeta(u, p1, p2); Fu * (1.0 - Fu) },
      lower = 0.0, upper = 1.0, rel.tol = 1e-10
    )$value
    sample_u <- function(sz) rbeta(sz, shape1 = p1, shape2 = p2)
  } else if (dist_type == "TruncLogNorm") {
    # Z / B ~ Lognormal(mu = p1, sd = p2) right-truncated at 1
    F1 <- plnorm(1.0, meanlog = p1, sdlog = p2)
    m_u <- integrate(function(u) u * dlnorm(u, p1, p2) / F1, 0.0, 1.0, rel.tol = 1e-10)$value
    e2_u <- integrate(function(u) u^2 * dlnorm(u, p1, p2) / F1, 0.0, 1.0, rel.tol = 1e-10)$value
    v_u <- e2_u - m_u^2
    D_u <- 2.0 * integrate(function(u) { Fu <- plnorm(u, p1, p2) / F1; Fu * (1.0 - Fu) }, 0.0, 1.0, rel.tol = 1e-10)$value
    m_z <- B * m_u; v_z <- (B^2) * v_u; D_z <- B * D_u
    sample_u <- function(sz) qlnorm(runif(sz, 0.0, F1), meanlog = p1, sdlog = p2)
  } else if (dist_type == "BetaMix") {
    # Two-component Beta mixture on [0, 1]: (1-w)*Beta(a1, b1) + w*Beta(a2, b2)
    w <- mix_pars$w; a1 <- mix_pars$a1; b1 <- mix_pars$b1
    a2 <- mix_pars$a2; b2 <- mix_pars$b2
    m_u <- (1.0 - w) * a1 / (a1 + b1) + w * a2 / (a2 + b2)
    e2_u <- (1.0 - w) * a1 * (a1 + 1.0) / ((a1 + b1) * (a1 + b1 + 1.0)) +
      w * a2 * (a2 + 1.0) / ((a2 + b2) * (a2 + b2 + 1.0))
    v_u <- e2_u - m_u^2
    surv_u <- function(u) {
      (1.0 - w) * pbeta(u, a1, b1, lower.tail = FALSE) +
        w * pbeta(u, a2, b2, lower.tail = FALSE)
    }
    D_u <- 2.0 * integrate(
      function(u) { s <- surv_u(u); s * (1.0 - s) },
      lower = 0.0, upper = 1.0, subdivisions = 1000L, rel.tol = 1e-10, abs.tol = 1e-10
    )$value
    m_z <- B * m_u; v_z <- (B^2) * v_u; D_z <- B * D_u
    sample_u <- function(sz) {
      hi <- runif(sz) < w
      out <- numeric(sz)
      if (any(!hi)) out[!hi] <- rbeta(sum(!hi), shape1 = a1, shape2 = b1)
      if (any(hi))  out[hi]  <- rbeta(sum(hi),  shape1 = a2, shape2 = b2)
      out
    }
  } else {
    stop("Unknown bounded dist_type: ", dist_type)
  }

  tr <- single_year_bounds_bounded(p, b0, A0, c_pub, c_int, mu1 = c_pub + m_z, v = v_z)
  G_tr <- tr$L + (p * p * D_z) / (2.0 * tr$mu)
  sampler <- function(n) {
    R_v <- as.numeric(runif(n) < p)
    n1 <- as.integer(sum(R_v)); n0 <- n - n1
    Y_v <- numeric(n)
    if (n0 > 0L) Y_v[R_v < 0.5] <- c_pub * rbeta(n0, ba_low, bb_low)
    if (n1 > 0L) Y_v[R_v > 0.5] <- c_pub + B * sample_u(n1)
    list(Y = Y_v, R = R_v)
  }
  list(tr = tr, G_true = G_tr, r = v_z / (m_z^2), m_over_B = m_z / B,
       c_pub = c_pub, c_int = c_int, B = B, sampler = sampler)
}

single_year_hl_groups <- function() {
  gmix <- list(w = 0.30, k1 = 2.0, sc1 = 5.0, k2 = 10.0, sc2 = 100.0)
  list(
    list(gid = "Gamma_p10",  label = "Gamma (r = 1/3)",    regime = "High (10%)", p = 0.10, ns = c(1000L, 5000L, 10000L), dgp = build_hl_dgp("Gamma",    0.10, 100.0, 100.0, 1.0/3.0)),
    list(gid = "Gamma_p2",   label = "Gamma (r = 1/3)",    regime = "Low (2%)",   p = 0.02, ns = c(5000L, 10000L, 20000L), dgp = build_hl_dgp("Gamma",    0.02, 100.0, 100.0, 1.0/3.0)),
    list(gid = "Pareto_p10", label = "Pareto (alpha = 5)", regime = "High (10%)", p = 0.10, ns = c(1000L, 5000L, 10000L), dgp = build_pareto_dgp(5.0, 50.0, 0.10)),
    list(gid = "Pareto_p2",  label = "Pareto (alpha = 5)", regime = "Low (2%)",   p = 0.02, ns = c(5000L, 10000L, 20000L), dgp = build_pareto_dgp(5.0, 50.0, 0.02)),
    list(gid = "GamMix_p10", label = "Gamma mixture",      regime = "High (10%)", p = 0.10, ns = c(1000L, 5000L, 10000L), dgp = build_hl_dgp("GammaMix", 0.10, 100.0, mix_pars = gmix)),
    list(gid = "GamMix_p2",  label = "Gamma mixture",      regime = "Low (2%)",   p = 0.02, ns = c(5000L, 10000L, 20000L), dgp = build_hl_dgp("GammaMix", 0.02, 100.0, mix_pars = gmix))
  )
}

single_year_bd_groups <- function() {
  bmix <- list(w = 0.10, a1 = 12.0, b1 = 88.0, a2 = 50.0, b2 = 2.0)
  list(
    list(gid = "Beta25_p10",  label = "Beta(2, 5)",             regime = "High (10%, B=450)", p = 0.10, B = 450, ns = c(1000L, 5000L, 10000L), dgp = build_bd_dgp("Beta",         0.10, 100.0, 450.0,  2.0,  5.0)),
    list(gid = "Beta25_p2",   label = "Beta(2, 5)",             regime = "Low (2%, B=900)",   p = 0.02, B = 900, ns = c(5000L, 10000L, 20000L), dgp = build_bd_dgp("Beta",         0.02, 200.0, 900.0,  2.0,  5.0)),
    list(gid = "TLogN_p10",   label = "Trunc-LogNorm(-2, 1.4)", regime = "High (10%, B=450)", p = 0.10, B = 450, ns = c(1000L, 5000L, 10000L), dgp = build_bd_dgp("TruncLogNorm", 0.10, 100.0, 450.0, -2.0,  1.4)),
    list(gid = "TLogN_p2",    label = "Trunc-LogNorm(-2, 1.4)", regime = "Low (2%, B=900)",   p = 0.02, B = 900, ns = c(5000L, 10000L, 20000L), dgp = build_bd_dgp("TruncLogNorm", 0.02, 200.0, 900.0, -2.0,  1.4)),
    list(gid = "BetaMix_p10", label = "Beta mixture",           regime = "High (10%, B=450)", p = 0.10, B = 450, ns = c(1000L, 5000L, 10000L), dgp = build_bd_dgp("BetaMix",      0.10, 100.0, 450.0, mix_pars = bmix)),
    list(gid = "BetaMix_p2",  label = "Beta mixture",           regime = "Low (2%, B=900)",   p = 0.02, B = 900, ns = c(5000L, 10000L, 20000L), dgp = build_bd_dgp("BetaMix",      0.02, 200.0, 900.0, mix_pars = bmix))
  )
}

