## Monte Carlo simulation for Appendix A.1 of Gorgi and Koopman (2023).
## This file currently implements the generating layer and distribution helpers.


## ---------------------------------------------------------------------------
## Distribution helpers from the README appendix
## ---------------------------------------------------------------------------

clamp_probability <- function(p, eps = .Machine$double.eps) {
  pmin(pmax(p, eps), 1 - eps)
}

normal_pdf <- function(x, mean = 0, sd = 1, log = FALSE) {
  dnorm(x, mean = mean, sd = sd, log = log)
}

normal_cdf <- function(x, mean = 0, sd = 1, lower.tail = TRUE, log.p = FALSE) {
  pnorm(x, mean = mean, sd = sd, lower.tail = lower.tail, log.p = log.p)
}

normal_quantile <- function(p, mean = 0, sd = 1, lower.tail = TRUE,
                            log.p = FALSE) {
  qnorm(p, mean = mean, sd = sd, lower.tail = lower.tail, log.p = log.p)
}

beta_shapes <- function(mu, phi) {
  if (any(!is.finite(mu)) || any(mu <= 0 | mu >= 1)) {
    stop("mu must be finite and strictly between 0 and 1.")
  }
  if (!is.finite(phi) || phi <= 0) {
    stop("phi must be finite and strictly positive.")
  }

  list(
    shape1 = phi * mu,
    shape2 = phi * (1 - mu)
  )
}

beta_pdf <- function(y, mu, phi, log = FALSE) {
  shapes <- beta_shapes(mu, phi)
  dbeta(y, shape1 = shapes$shape1, shape2 = shapes$shape2, log = log)
}

beta_cdf <- function(y, mu, phi, lower.tail = TRUE, log.p = FALSE) {
  shapes <- beta_shapes(mu, phi)
  pbeta(y,
        shape1 = shapes$shape1,
        shape2 = shapes$shape2,
        lower.tail = lower.tail,
        log.p = log.p)
}

beta_quantile <- function(p, mu, phi, lower.tail = TRUE, log.p = FALSE) {
  shapes <- beta_shapes(mu, phi)
  p_safe <- if (log.p) p else clamp_probability(p)

  qbeta(p_safe,
        shape1 = shapes$shape1,
        shape2 = shapes$shape2,
        lower.tail = lower.tail,
        log.p = log.p)
}


## ---------------------------------------------------------------------------
## Generating layer
## ---------------------------------------------------------------------------

true_parameters <- function() {
  list(
    delta = 0.01,
    beta = 0.75,
    gamma = 0.15,
    gamma1 = 0.03,
    gamma2 = -0.01,
    phi = 45.0,
    b = 0.8,
    a = 0.2,
    rho = 0.75
  )
}

parameter_vector <- function(params = true_parameters()) {
  c(
    delta = params$delta,
    beta = params$beta,
    gamma = params$gamma,
    gamma1 = params$gamma1,
    gamma2 = params$gamma2,
    phi = params$phi
  )
}

gaussian_copula_correlation <- function(rho) {
  if (!is.finite(rho) || rho <= -0.5 || rho >= 1) {
    stop("rho must be finite and in (-0.5, 1) for a 3 by 3 equicorrelation matrix.")
  }

  matrix(c(
    1, rho, rho,
    rho, 1, rho,
    rho, rho, 1
  ), nrow = 3, byrow = TRUE)
}

draw_gaussian_copula <- function(n, rho) {
  if (length(n) != 1 || !is.finite(n) || n <= 0) {
    stop("n must be a positive integer.")
  }

  n <- as.integer(n)
  correlation <- gaussian_copula_correlation(rho)
  z_independent <- matrix(rnorm(n * 3), nrow = n, ncol = 3)
  z <- z_independent %*% chol(correlation)

  normal_cdf(z)
}

draw_copula_errors <- function(n, rho) {
  v <- draw_gaussian_copula(n, rho)

  list(
    u = clamp_probability(v[, 1]),
    epsilon = cbind(
      epsilon1 = normal_quantile(clamp_probability(v[, 2])),
      epsilon2 = normal_quantile(clamp_probability(v[, 3]))
    ),
    v = v
  )
}

threshold_indicators <- function(x) {
  x <- as.matrix(x)
  if (ncol(x) != 2) {
    stop("x must have exactly two columns.")
  }

  cbind(
    i_a1 = as.integer(x[, 1] < 0 & x[, 2] < 0),
    i_a2 = as.integer(x[, 1] > 0 & x[, 2] > 0)
  )
}

update_mu <- function(mu, y, x, params = true_parameters()) {
  indicators <- threshold_indicators(matrix(x, nrow = 1))
  mu_next <- params$delta +
    params$beta * mu +
    (params$gamma +
       params$gamma1 * indicators[, "i_a1"] +
       params$gamma2 * indicators[, "i_a2"]) * y

  as.numeric(mu_next)
}

generate_data <- function(T,
                          params = true_parameters(),
                          burn_in = 500,
                          mu_initial = 0.5,
                          y_initial = 0.5,
                          x_initial = c(0, 0),
                          epsilon_initial = c(0, 0),
                          seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }
  if (length(T) != 1 || !is.finite(T) || T <= 0) {
    stop("T must be a positive integer.")
  }
  if (length(burn_in) != 1 || !is.finite(burn_in) || burn_in < 0) {
    stop("burn_in must be a non-negative integer.")
  }
  if (length(x_initial) != 2 || length(epsilon_initial) != 2) {
    stop("x_initial and epsilon_initial must have length 2.")
  }
  if (!is.finite(mu_initial) || mu_initial <= 0 || mu_initial >= 1 ||
      !is.finite(y_initial) || y_initial <= 0 || y_initial >= 1) {
    stop("mu_initial and y_initial must be finite and strictly between 0 and 1.")
  }

  T <- as.integer(T)
  burn_in <- as.integer(burn_in)
  n_total <- T + burn_in

  errors <- draw_copula_errors(n_total, params$rho)
  u <- errors$u
  epsilon <- errors$epsilon

  y <- numeric(n_total)
  mu <- numeric(n_total)
  x <- matrix(NA_real_, nrow = n_total, ncol = 2,
              dimnames = list(NULL, c("x1", "x2")))

  mu_lag <- mu_initial
  y_lag <- y_initial
  x_lag <- as.numeric(x_initial)
  epsilon_lag <- as.numeric(epsilon_initial)

  for (t in seq_len(n_total)) {
    epsilon_t <- epsilon[t, ]
    x_t <- params$b * x_lag + epsilon_t + params$a * epsilon_lag

    mu_t <- update_mu(mu_lag, y_lag, x_lag, params)
    if (!is.finite(mu_t) || mu_t <= 0 || mu_t >= 1) {
      stop(sprintf("Generated mu left (0, 1) at simulation index %d.", t))
    }
    y_t <- beta_quantile(u[t], mu = mu_t, phi = params$phi)

    y[t] <- y_t
    mu[t] <- mu_t
    x[t, ] <- x_t

    mu_lag <- mu_t
    y_lag <- y_t
    x_lag <- x_t
    epsilon_lag <- epsilon_t
  }

  burn_keep <- if (burn_in > 0) seq_len(burn_in) else integer(0)
  keep <- seq.int(from = burn_in + 1L, to = n_total)
  burn_indicators <- threshold_indicators(x[burn_keep, , drop = FALSE])
  indicators <- threshold_indicators(x[keep, , drop = FALSE])

  burn_in_data <- data.frame(
    t = burn_keep,
    y = y[burn_keep],
    x1 = x[burn_keep, "x1"],
    x2 = x[burn_keep, "x2"],
    i_a1 = burn_indicators[, "i_a1"],
    i_a2 = burn_indicators[, "i_a2"],
    mu = mu[burn_keep],
    check.names = FALSE
  )

  data <- data.frame(
    t = seq_len(T),
    y = y[keep],
    x1 = x[keep, "x1"],
    x2 = x[keep, "x2"],
    i_a1 = indicators[, "i_a1"],
    i_a2 = indicators[, "i_a2"],
    mu = mu[keep],
    check.names = FALSE
  )

  list(
    burn_in_data = burn_in_data,
    burn_in_observed = burn_in_data[, c("y", "x1", "x2")],
    data = data,
    observed = data[, c("y", "x1", "x2")],
    params = params,
    kappa = parameter_vector(params),
    burn_in = burn_in,
    initial_values = list(
      mu = mu_initial,
      y = y_initial,
      x = x_initial,
      epsilon = epsilon_initial
    )
  )
}


## ---------------------------------------------------------------------------
## Estimation layer
## ---------------------------------------------------------------------------

sigmoid <- function(x) {
  plogis(x)
}

logit <- function(p) {
  p_safe <- clamp_probability(p)
  qlogis(p_safe)
}

as_kappa <- function(delta, beta, gamma, gamma1, gamma2, phi) {
  c(
    delta = delta,
    beta = beta,
    gamma = gamma,
    gamma1 = gamma1,
    gamma2 = gamma2,
    phi = phi
  )
}

normalize_kappa <- function(kappa) {
  required_names <- c("delta", "beta", "gamma", "gamma1", "gamma2", "phi")
  if (length(kappa) != length(required_names)) {
    stop("kappa must have length 6.")
  }

  if (is.null(names(kappa)) || any(names(kappa) == "")) {
    names(kappa) <- required_names
  } else if (all(required_names %in% names(kappa))) {
    kappa <- kappa[required_names]
  } else {
    stop("kappa names must be delta, beta, gamma, gamma1, gamma2, and phi.")
  }

  as.numeric(kappa) |>
    stats::setNames(required_names)
}

is_valid_kappa <- function(kappa,
                           phi_lower = 1e-6,
                           phi_upper = 1e3,
                           strict = TRUE) {
  kappa <- tryCatch(normalize_kappa(kappa), error = function(e) NULL)
  if (is.null(kappa)) {
    return(FALSE)
  }

  delta <- kappa[["delta"]]
  beta <- kappa[["beta"]]
  gamma <- kappa[["gamma"]]
  gamma1 <- kappa[["gamma1"]]
  gamma2 <- kappa[["gamma2"]]
  phi <- kappa[["phi"]]

  if (any(!is.finite(kappa))) {
    return(FALSE)
  }

  if (strict) {
    valid_lower <- delta > 0 &&
      beta >= 0 &&
      gamma > 0 &&
      gamma1 >= -gamma &&
      gamma2 >= -gamma
    valid_phi <- phi >= phi_lower && phi <= phi_upper
    valid_bound <- delta + beta + gamma + max(0, gamma1, gamma2) < 1
  } else {
    valid_lower <- delta >= 0 &&
      beta >= 0 &&
      gamma >= 0 &&
      gamma1 >= -gamma &&
      gamma2 >= -gamma
    valid_phi <- phi >= phi_lower && phi <= phi_upper
    valid_bound <- delta + beta + gamma + max(0, gamma1, gamma2) <= 1
  }

  valid_lower && valid_phi && valid_bound
}

load_coefficients <- function(kappa) {
  kappa <- normalize_kappa(kappa)

  c(
    default = kappa[["gamma"]],
    a1 = kappa[["gamma"]] + kappa[["gamma1"]],
    a2 = kappa[["gamma"]] + kappa[["gamma2"]]
  )
}

kappa_from_loads <- function(delta, beta, loads, phi) {
  gamma <- loads[["default"]]
  as_kappa(
    delta = delta,
    beta = beta,
    gamma = gamma,
    gamma1 = loads[["a1"]] - gamma,
    gamma2 = loads[["a2"]] - gamma,
    phi = phi
  )
}

unconstrained_to_kappa <- function(z,
                                   max_regime = 1L,
                                   phi_lower = 1e-6,
                                   phi_upper = 1e3) {
  if (length(z) != 6) {
    stop("z must have length 6.")
  }
  if (!max_regime %in% 1:3) {
    stop("max_regime must be 1, 2, or 3.")
  }

  z_bounded <- pmin(pmax(z[1:3], -700), 700)
  positive <- exp(z_bounded)
  denominator <- 1 + sum(positive)

  delta <- positive[1] / denominator
  beta <- positive[2] / denominator
  max_load <- positive[3] / denominator

  ratios <- sigmoid(z[4:5])
  loads <- numeric(3)
  loads[max_regime] <- max_load
  loads[-max_regime] <- max_load * ratios
  names(loads) <- c("default", "a1", "a2")

  phi <- phi_lower + (phi_upper - phi_lower) * sigmoid(z[6])

  kappa_from_loads(delta, beta, loads, phi)
}

unconstrained_kappa_jacobian <- function(z,
                                         max_regime = 1L,
                                         phi_lower = 1e-6,
                                         phi_upper = 1e3) {
  if (length(z) != 6) {
    stop("z must have length 6.")
  }
  if (!max_regime %in% 1:3) {
    stop("max_regime must be 1, 2, or 3.")
  }

  kappa_names <- c("delta", "beta", "gamma", "gamma1", "gamma2", "phi")
  jacobian <- matrix(0, nrow = length(kappa_names), ncol = length(z),
                     dimnames = list(kappa_names, paste0("z", seq_along(z))))

  z_bounded <- pmin(pmax(z[1:3], -700), 700)
  active_share_z <- as.numeric(z[1:3] > -700 & z[1:3] < 700)
  positive <- exp(z_bounded)
  denominator <- 1 + sum(positive)
  shares <- positive / denominator
  max_load <- shares[3]

  ratios <- sigmoid(z[4:5])
  loads <- numeric(3)
  non_max_regimes <- setdiff(1:3, max_regime)
  loads[max_regime] <- max_load
  loads[non_max_regimes] <- max_load * ratios

  add_load_derivative <- function(load_derivative, z_index) {
    jacobian["gamma", z_index] <<- load_derivative[1]
    jacobian["gamma1", z_index] <<- load_derivative[2] - load_derivative[1]
    jacobian["gamma2", z_index] <<- load_derivative[3] - load_derivative[1]
  }

  for (j in 1:3) {
    share_derivative <- active_share_z[j] * shares * ((seq_along(shares) == j) - shares[j])
    jacobian["delta", j] <- share_derivative[1]
    jacobian["beta", j] <- share_derivative[2]

    max_load_derivative <- share_derivative[3]
    load_derivative <- numeric(3)
    load_derivative[max_regime] <- max_load_derivative
    load_derivative[non_max_regimes] <- ratios * max_load_derivative
    add_load_derivative(load_derivative, j)
  }

  for (j in seq_along(non_max_regimes)) {
    ratio_derivative <- ratios[j] * (1 - ratios[j])
    load_derivative <- numeric(3)
    load_derivative[non_max_regimes[j]] <- max_load * ratio_derivative
    add_load_derivative(load_derivative, j + 3L)
  }

  phi_ratio <- sigmoid(z[6])
  jacobian["phi", 6] <- (phi_upper - phi_lower) * phi_ratio * (1 - phi_ratio)

  jacobian
}

kappa_to_unconstrained <- function(kappa,
                                   max_regime = NULL,
                                   phi_lower = 1e-6,
                                   phi_upper = 1e3) {
  kappa <- normalize_kappa(kappa)
  if (!is_valid_kappa(kappa, phi_lower = phi_lower, phi_upper = phi_upper)) {
    stop("kappa must satisfy the parameter restrictions.")
  }

  loads <- load_coefficients(kappa)
  if (is.null(max_regime)) {
    max_regime <- which.max(loads)
  }
  if (!max_regime %in% 1:3) {
    stop("max_regime must be 1, 2, or 3.")
  }

  max_load <- max(loads)
  slack <- 1 - kappa[["delta"]] - kappa[["beta"]] - max_load
  if (!is.finite(slack) || slack <= 0) {
    stop("kappa has no positive slack under the stationarity bound.")
  }

  share_z <- log(c(kappa[["delta"]], kappa[["beta"]], max_load) / slack)

  # Put the largest loading in this branch by swapping, not duplicating it.
  # Exact ties/zeros have saturated logit gradients; move those starts inward.
  projected_loads <- loads
  old_max <- which.max(loads)
  if (max_regime != old_max) {
    projected_loads[c(max_regime, old_max)] <-
      loads[c(old_max, max_regime)]
  }
  ratios <- projected_loads[-max_regime] / max_load
  ratios[ratios >= 1] <- 0.95
  ratios[ratios <= 0] <- 0.05
  ratio_z <- logit(ratios)

  phi_ratio <- (kappa[["phi"]] - phi_lower) / (phi_upper - phi_lower)
  phi_z <- logit(phi_ratio)

  c(share_z, ratio_z, phi_z)
}

default_start_kappas <- function() {
  true_kappa <- parameter_vector(true_parameters())

  list(
    true_kappa,
    as_kappa(0.02, 0.65, 0.18, 0.02, -0.02, 35),
    as_kappa(0.03, 0.55, 0.20, 0.04, 0.00, 60)
  )
}

validate_observed_data <- function(data, label = "data") {
  if (is_prepared_filter_data(data)) {
    return(invisible(TRUE))
  }

  required_columns <- c("y", "x1", "x2")
  if (!all(required_columns %in% names(data))) {
    stop(sprintf("%s must contain columns y, x1, and x2.", label))
  }
}

is_prepared_filter_data <- function(data) {
  is.list(data) && isTRUE(data$prepared_filter_data)
}

prepare_filter_data <- function(data, label = "data") {
  if (is.null(data) || is_prepared_filter_data(data)) {
    return(data)
  }

  validate_observed_data(data, label = label)
  y <- as.numeric(data[["y"]])
  x <- as.matrix(data[, c("x1", "x2")])
  indicators <- threshold_indicators(x)
  i_a1 <- indicators[, "i_a1"]
  i_a2 <- indicators[, "i_a2"]
  y_safe <- clamp_probability(y)
  log_y <- log(y_safe)
  log1m_y <- log1p(-y_safe)

  list(
    prepared_filter_data = TRUE,
    label = label,
    n = length(y),
    y = y,
    i_a1 = i_a1,
    i_a2 = i_a2,
    y_i_a1 = y * i_a1,
    y_i_a2 = y * i_a2,
    log_y = log_y,
    log1m_y = log1m_y,
    log_odds_y = log_y - log1m_y
  )
}

prepared_data_n <- function(data) {
  if (is_prepared_filter_data(data)) {
    return(data$n)
  }

  nrow(data)
}

candidate_mu_next <- function(kappa, mu, y, x) {
  indicators <- threshold_indicators(matrix(x, nrow = 1))

  as.numeric(kappa[["delta"]] +
               kappa[["beta"]] * mu +
               (kappa[["gamma"]] +
                  kappa[["gamma1"]] * indicators[, "i_a1"] +
                  kappa[["gamma2"]] * indicators[, "i_a2"]) * y)
}

warm_up_filter <- function(kappa,
                           warmup_data = NULL,
                           mu_initial = 0.5,
                           y_initial = 0.5,
                           x_initial = c(0, 0)) {
  kappa <- normalize_kappa(kappa)
  if (!is_valid_kappa(kappa)) {
    stop("kappa must satisfy the parameter restrictions.")
  }
  if (!is.finite(mu_initial) || mu_initial <= 0 || mu_initial >= 1 ||
      !is.finite(y_initial) || y_initial <= 0 || y_initial >= 1) {
    stop("mu_initial and y_initial must be finite and strictly between 0 and 1.")
  }
  if (length(x_initial) != 2) {
    stop("x_initial must have length 2.")
  }

  mu_current <- candidate_mu_next(kappa, mu_initial, y_initial, x_initial)
  if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
    return(list(mu = mu_current, valid = FALSE))
  }

  if (!is.null(warmup_data)) {
    warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")
    y_b <- warmup_data$y
    i_a1_b <- warmup_data$i_a1
    i_a2_b <- warmup_data$i_a2

    for (t in seq_along(y_b)) {
      load <- kappa[["gamma"]] +
        kappa[["gamma1"]] * i_a1_b[t] +
        kappa[["gamma2"]] * i_a2_b[t]
      mu_current <- kappa[["delta"]] +
        kappa[["beta"]] * mu_current +
        load * y_b[t]
      if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
        return(list(mu = mu_current, valid = FALSE))
      }
    }
  }

  list(mu = mu_current, valid = TRUE)
}

filter_mu <- function(kappa,
                      data,
                      warmup_data = NULL,
                      mu_initial = 0.5,
                      y_initial = 0.5,
                      x_initial = c(0, 0)) {
  kappa <- normalize_kappa(kappa)
  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")
  if (!is_valid_kappa(kappa)) {
    stop("kappa must satisfy the parameter restrictions.")
  }

  y <- data$y
  i_a1 <- data$i_a1
  i_a2 <- data$i_a2
  T <- length(y)

  mu <- numeric(T)
  mu_next <- numeric(T)
  initial <- warm_up_filter(
    kappa = kappa,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial
  )
  if (!initial$valid) {
    return(list(mu = mu, mu_next = mu_next, valid = FALSE))
  }
  mu_current <- initial$mu

  for (t in seq_len(T)) {
    mu[t] <- mu_current

    mu_current <- kappa[["delta"]] +
      kappa[["beta"]] * mu_current +
      (kappa[["gamma"]] +
         kappa[["gamma1"]] * i_a1[t] +
         kappa[["gamma2"]] * i_a2[t]) * y[t]

    mu_next[t] <- mu_current

    if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
      return(list(mu = mu, mu_next = mu_next, valid = FALSE))
    }
  }

  list(mu = mu, mu_next = mu_next, valid = TRUE)
}

log_likelihood <- function(kappa,
                           data,
                           warmup_data = NULL,
                           mu_initial = 0.5,
                           y_initial = 0.5,
                           x_initial = c(0, 0),
                           average = TRUE) {
  kappa <- normalize_kappa(kappa)
  if (!is_valid_kappa(kappa)) {
    return(-Inf)
  }

  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")
  initial <- warm_up_filter(
    kappa = kappa,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial
  )
  if (!initial$valid) {
    return(-Inf)
  }

  y <- data$y
  i_a1 <- data$i_a1
  i_a2 <- data$i_a2
  phi <- kappa[["phi"]]
  total <- 0
  mu_current <- initial$mu

  for (t in seq_along(y)) {
    if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
      return(-Inf)
    }

    log_density_t <- beta_pdf(
      y = y[t],
      mu = mu_current,
      phi = phi,
      log = TRUE
    )
    if (!is.finite(log_density_t)) {
      return(-Inf)
    }
    total <- total + log_density_t

    load <- kappa[["gamma"]] +
      kappa[["gamma1"]] * i_a1[t] +
      kappa[["gamma2"]] * i_a2[t]
    mu_current <- kappa[["delta"]] +
      kappa[["beta"]] * mu_current +
      load * y[t]
  }

  if (average) total / data$n else total
}

log_likelihood_and_score <- function(kappa,
                                     data,
                                     warmup_data = NULL,
                                     mu_initial = 0.5,
                                     y_initial = 0.5,
                                     x_initial = c(0, 0),
                                     average = TRUE) {
  kappa <- normalize_kappa(kappa)
  score_names <- c("delta", "beta", "gamma", "gamma1", "gamma2", "phi")
  invalid_result <- function() {
    list(
      log_lik = -Inf,
      score = stats::setNames(rep(NA_real_, length(score_names)), score_names)
    )
  }

  if (!is_valid_kappa(kappa)) {
    return(invalid_result())
  }
  if (!is.finite(mu_initial) || mu_initial <= 0 || mu_initial >= 1 ||
      !is.finite(y_initial) || y_initial <= 0 || y_initial >= 1 ||
      length(x_initial) != 2) {
    return(invalid_result())
  }

  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")

  delta <- kappa[["delta"]]
  beta <- kappa[["beta"]]
  gamma <- kappa[["gamma"]]
  gamma1 <- kappa[["gamma1"]]
  gamma2 <- kappa[["gamma2"]]
  phi <- kappa[["phi"]]

  pseudo_indicators <- threshold_indicators(matrix(x_initial, nrow = 1))
  pseudo_i_a1 <- pseudo_indicators[, "i_a1"]
  pseudo_i_a2 <- pseudo_indicators[, "i_a2"]
  pseudo_load <- gamma + gamma1 * pseudo_i_a1 + gamma2 * pseudo_i_a2
  mu_current <- delta + beta * mu_initial + pseudo_load * y_initial
  s <- c(1, mu_initial, y_initial,
         y_initial * pseudo_i_a1,
         y_initial * pseudo_i_a2)

  if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
    return(invalid_result())
  }

  if (!is.null(warmup_data)) {
    y_b <- warmup_data$y
    i_a1_b <- warmup_data$i_a1
    i_a2_b <- warmup_data$i_a2

    for (t in seq_along(y_b)) {
      mu_t <- mu_current
      load <- gamma +
        gamma1 * i_a1_b[t] +
        gamma2 * i_a2_b[t]
      mu_next <- delta +
        beta * mu_t +
        load * y_b[t]
      s_next <- c(1, mu_t, y_b[t],
                  warmup_data$y_i_a1[t],
                  warmup_data$y_i_a2[t]) + beta * s

      if (!is.finite(mu_next) || mu_next <= 0 || mu_next >= 1) {
        return(invalid_result())
      }

      mu_current <- mu_next
      s <- s_next
    }
  }

  y <- data$y
  i_a1 <- data$i_a1
  i_a2 <- data$i_a2
  total <- 0
  score_theta <- numeric(5)
  score_phi <- 0

  for (t in seq_along(y)) {
    if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
      return(invalid_result())
    }

    m <- phi * mu_current
    n <- phi * (1 - mu_current)
    log_density_t <- beta_pdf(
      y = y[t],
      mu = mu_current,
      phi = phi,
      log = TRUE
    )
    if (!is.finite(log_density_t)) {
      return(invalid_result())
    }

    digamma_m <- digamma(m)
    digamma_n <- digamma(n)
    l_mu <- phi * (data$log_odds_y[t] - digamma_m + digamma_n)
    l_phi <- digamma(phi) -
      mu_current * digamma_m -
      (1 - mu_current) * digamma_n +
      mu_current * data$log_y[t] +
      (1 - mu_current) * data$log1m_y[t]

    total <- total + log_density_t
    score_theta <- score_theta + l_mu * s
    score_phi <- score_phi + l_phi

    load <- gamma +
      gamma1 * i_a1[t] +
      gamma2 * i_a2[t]
    mu_next <- delta +
      beta * mu_current +
      load * y[t]
    s_next <- c(1, mu_current, y[t], data$y_i_a1[t], data$y_i_a2[t]) +
      beta * s

    mu_current <- mu_next
    s <- s_next
  }

  score <- stats::setNames(c(score_theta, score_phi), score_names)
  if (average) {
    list(log_lik = total / data$n, score = score / data$n)
  } else {
    list(log_lik = total, score = score)
  }
}

negative_log_likelihood <- function(kappa,
                                    data,
                                    warmup_data = NULL,
                                    mu_initial = 0.5,
                                    y_initial = 0.5,
                                    x_initial = c(0, 0),
                                    average = TRUE) {
  value <- log_likelihood(
    kappa = kappa,
    data = data,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial,
    average = average
  )

  if (!is.finite(value)) {
    return(.Machine$double.xmax / 1e100)
  }

  -value
}

make_unconstrained_objective <- function(data,
                                         max_regime,
                                         warmup_data = NULL,
                                         mu_initial = 0.5,
                                         y_initial = 0.5,
                                         x_initial = c(0, 0),
                                         phi_lower = 1e-6,
                                         phi_upper = 1e3) {
  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")

  force(data)
  force(max_regime)
  force(warmup_data)
  force(mu_initial)
  force(y_initial)
  force(x_initial)
  force(phi_lower)
  force(phi_upper)

  function(z) {
    kappa <- unconstrained_to_kappa(
      z = z,
      max_regime = max_regime,
      phi_lower = phi_lower,
      phi_upper = phi_upper
    )

    negative_log_likelihood(
      kappa = kappa,
      data = data,
      warmup_data = warmup_data,
      mu_initial = mu_initial,
      y_initial = y_initial,
      x_initial = x_initial,
      average = TRUE
    )
  }
}

make_unconstrained_objective_and_gradient <- function(data,
                                                      max_regime,
                                                      warmup_data = NULL,
                                                      mu_initial = 0.5,
                                                      y_initial = 0.5,
                                                      x_initial = c(0, 0),
                                                      phi_lower = 1e-6,
                                                      phi_upper = 1e3) {
  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")

  force(data)
  force(max_regime)
  force(warmup_data)
  force(mu_initial)
  force(y_initial)
  force(x_initial)
  force(phi_lower)
  force(phi_upper)

  cache <- new.env(parent = emptyenv())
  cache$z <- NULL
  cache$value <- NULL
  cache$gradient <- NULL

  evaluate <- function(z) {
    if (!is.null(cache$z) && identical(as.numeric(z), cache$z)) {
      return(list(value = cache$value, gradient = cache$gradient))
    }

    kappa <- unconstrained_to_kappa(
      z = z,
      max_regime = max_regime,
      phi_lower = phi_lower,
      phi_upper = phi_upper
    )
    likelihood_score <- log_likelihood_and_score(
      kappa = kappa,
      data = data,
      warmup_data = warmup_data,
      mu_initial = mu_initial,
      y_initial = y_initial,
      x_initial = x_initial,
      average = TRUE
    )

    if (is.finite(likelihood_score$log_lik) &&
        all(is.finite(likelihood_score$score))) {
      jacobian <- unconstrained_kappa_jacobian(
        z = z,
        max_regime = max_regime,
        phi_lower = phi_lower,
        phi_upper = phi_upper
      )
      score_z <- as.numeric(crossprod(jacobian, likelihood_score$score))
      value <- -likelihood_score$log_lik
      gradient <- -score_z
    } else {
      value <- .Machine$double.xmax / 1e100
      gradient <- rep(0, length(z))
    }

    cache$z <- as.numeric(z)
    cache$value <- value
    cache$gradient <- gradient
    list(value = value, gradient = gradient)
  }

  list(
    fn = function(z) evaluate(z)$value,
    gr = function(z) evaluate(z)$gradient
  )
}

estimate_ml <- function(data,
                        start_kappas = default_start_kappas(),
                        warmup_data = NULL,
                        mu_initial = 0.5,
                        y_initial = 0.5,
                        x_initial = c(0, 0),
                        max_regimes = 1:3,
                        phi_lower = 1e-6,
                        phi_upper = 1e3,
                        method = "BFGS",
                        control = list(maxit = 1000, reltol = 1e-10),
                        trace = FALSE) {
  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")

  results <- list()
  result_index <- 0L

  for (start_kappa in start_kappas) {
    if (!is_valid_kappa(start_kappa,
                        phi_lower = phi_lower,
                        phi_upper = phi_upper)) {
      next
    }

    for (max_regime in max_regimes) {
      start_z <- kappa_to_unconstrained(
        kappa = start_kappa,
        max_regime = max_regime,
        phi_lower = phi_lower,
        phi_upper = phi_upper
      )
      objective <- make_unconstrained_objective_and_gradient(
        data = data,
        max_regime = max_regime,
        warmup_data = warmup_data,
        mu_initial = mu_initial,
        y_initial = y_initial,
        x_initial = x_initial,
        phi_lower = phi_lower,
        phi_upper = phi_upper
      )

      fit <- tryCatch(
        optim(
          par = start_z,
          fn = objective$fn,
          gr = objective$gr,
          method = method,
          control = control
        ),
        error = function(e) e
      )

      if (inherits(fit, "error")) {
        if (trace) {
          message("Optimization failed in regime ", max_regime, ": ", fit$message)
        }
        next
      }

      kappa_hat <- unconstrained_to_kappa(
        z = fit$par,
        max_regime = max_regime,
        phi_lower = phi_lower,
        phi_upper = phi_upper
      )
      average_log_lik <- -fit$value
      log_lik <- log_likelihood(
        kappa = kappa_hat,
        data = data,
        warmup_data = warmup_data,
        mu_initial = mu_initial,
        y_initial = y_initial,
        x_initial = x_initial,
        average = FALSE
      )

      result_index <- result_index + 1L
      results[[result_index]] <- list(
        kappa = kappa_hat,
        theta = kappa_hat[c("delta", "beta", "gamma", "gamma1", "gamma2")],
        phi = kappa_hat[["phi"]],
        max_regime = max_regime,
        average_log_lik = average_log_lik,
        log_lik = log_lik,
        convergence = fit$convergence,
        message = fit$message,
        optim = fit
      )
    }
  }

  if (length(results) == 0) {
    stop("All optimization attempts failed.")
  }

  values <- vapply(results, function(result) result$average_log_lik, numeric(1))
  best <- results[[which.max(values)]]
  best$all_results <- results
  best$filtered <- filter_mu(
    kappa = best$kappa,
    data = data,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial
  )

  best
}


## ---------------------------------------------------------------------------
## Statistic layer
## ---------------------------------------------------------------------------

log_likelihood_hessian_recursion <- function(kappa,
                                             data,
                                             warmup_data = NULL,
                                             mu_initial = 0.5,
                                             y_initial = 0.5,
                                             x_initial = c(0, 0)) {
  kappa <- normalize_kappa(kappa)
  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")
  if (!is_valid_kappa(kappa)) {
    stop("kappa must satisfy the parameter restrictions.")
  }
  if (!is.finite(mu_initial) || mu_initial <= 0 || mu_initial >= 1 ||
      !is.finite(y_initial) || y_initial <= 0 || y_initial >= 1) {
    stop("mu_initial and y_initial must be finite and strictly between 0 and 1.")
  }
  if (length(x_initial) != 2) {
    stop("x_initial must have length 2.")
  }

  theta_names <- c("delta", "beta", "gamma", "gamma1", "gamma2")
  kappa_names <- c(theta_names, "phi")
  theta_index <- seq_along(theta_names)
  y <- data$y
  i_a1 <- data$i_a1
  i_a2 <- data$i_a2
  y_i_a1 <- data$y_i_a1
  y_i_a2 <- data$y_i_a2
  log_odds_y <- data$log_odds_y
  T <- length(y)

  delta <- kappa[["delta"]]
  beta <- kappa[["beta"]]
  gamma <- kappa[["gamma"]]
  gamma1 <- kappa[["gamma1"]]
  gamma2 <- kappa[["gamma2"]]
  phi <- kappa[["phi"]]
  phi2 <- phi^2
  trigamma_phi <- trigamma(phi)

  hessian_theta_theta <- matrix(0, nrow = length(theta_names),
                                ncol = length(theta_names))
  hessian_theta_phi <- numeric(length(theta_names))
  hessian_phi_phi <- 0
  pseudo_indicators <- threshold_indicators(matrix(x_initial, nrow = 1))
  pseudo_i_a1 <- pseudo_indicators[, "i_a1"]
  pseudo_i_a2 <- pseudo_indicators[, "i_a2"]
  pseudo_load <- gamma + gamma1 * pseudo_i_a1 + gamma2 * pseudo_i_a2
  mu_current <- delta + beta * mu_initial + pseudo_load * y_initial
  s <- c(1, mu_initial, y_initial,
         y_initial * pseudo_i_a1,
         y_initial * pseudo_i_a2)
  H <- matrix(0, nrow = length(theta_names), ncol = length(theta_names))

  if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
    stop("Warm-up pseudo-state produced mu outside (0, 1).")
  }

  if (!is.null(warmup_data)) {
    y_b <- warmup_data$y
    i_a1_b <- warmup_data$i_a1
    i_a2_b <- warmup_data$i_a2
    y_i_a1_b <- warmup_data$y_i_a1
    y_i_a2_b <- warmup_data$y_i_a2

    for (t in seq_along(y_b)) {
      load <- gamma +
        gamma1 * i_a1_b[t] +
        gamma2 * i_a2_b[t]
      mu_next <- delta +
        beta * mu_current +
        load * y_b[t]
      s_next <- c(1, mu_current, y_b[t], y_i_a1_b[t], y_i_a2_b[t]) +
        beta * s
      H_next <- beta * H
      H_next[2, ] <- H_next[2, ] + s
      H_next[, 2] <- H_next[, 2] + s

      if (!is.finite(mu_next) || mu_next <= 0 || mu_next >= 1) {
        stop(sprintf("Warm-up filtered mu left (0, 1) at observation %d.", t))
      }

      mu_current <- mu_next
      s <- s_next
      H <- H_next
    }
  }

  for (t in seq_len(T)) {
    if (!is.finite(mu_current) || mu_current <= 0 || mu_current >= 1) {
      stop(sprintf("Filtered mu left (0, 1) at observation %d.", t))
    }

    y_t <- y[t]
    m <- phi * mu_current
    n <- phi * (1 - mu_current)
    digamma_m <- digamma(m)
    digamma_n <- digamma(n)
    trigamma_m <- trigamma(m)
    trigamma_n <- trigamma(n)
    common <- log_odds_y[t] - digamma_m + digamma_n

    l_mu <- phi * common
    l_mumu <- -phi2 * (trigamma_m + trigamma_n)
    l_muphi <- common +
      phi * (-mu_current * trigamma_m +
               (1 - mu_current) * trigamma_n)
    l_phiphi <- trigamma_phi -
      mu_current^2 * trigamma_m -
      (1 - mu_current)^2 * trigamma_n

    for (i in theta_index) {
      hessian_theta_phi[i] <- hessian_theta_phi[i] + l_muphi * s[i]
      for (j in theta_index) {
        hessian_theta_theta[i, j] <- hessian_theta_theta[i, j] +
          l_mumu * s[i] * s[j] + l_mu * H[i, j]
      }
    }
    hessian_phi_phi <- hessian_phi_phi + l_phiphi

    load <- gamma +
      gamma1 * i_a1[t] +
      gamma2 * i_a2[t]
    mu_next <- delta +
      beta * mu_current +
      load * y_t
    s_next <- c(1, mu_current, y_t, y_i_a1[t], y_i_a2[t]) + beta * s
    H_next <- beta * H
    H_next[2, ] <- H_next[2, ] + s
    H_next[, 2] <- H_next[, 2] + s

    mu_current <- mu_next
    s <- s_next
    H <- H_next
  }

  hessian <- matrix(0, nrow = length(kappa_names), ncol = length(kappa_names),
                    dimnames = list(kappa_names, kappa_names))
  hessian[theta_names, theta_names] <- hessian_theta_theta / T
  hessian[theta_names, "phi"] <- hessian_theta_phi / T
  hessian["phi", theta_names] <- hessian_theta_phi / T
  hessian["phi", "phi"] <- hessian_phi_phi / T
  hessian
}

asymptotic_covariance <- function(kappa,
                                  data,
                                  warmup_data = NULL,
                                  mu_initial = 0.5,
                                  y_initial = 0.5,
                                  x_initial = c(0, 0)) {
  kappa <- normalize_kappa(kappa)

  average_log_hessian <- log_likelihood_hessian_recursion(
    kappa = kappa,
    data = data,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial
  )
  observed_information <- -average_log_hessian
  covariance <- matrix(NA_real_, nrow = length(kappa), ncol = length(kappa),
                       dimnames = list(names(kappa), names(kappa)))

  if (all(is.finite(observed_information))) {
    covariance <- tryCatch(
      chol2inv(chol(observed_information)),
      error = function(e) {
        tryCatch(solve(observed_information), error = function(e2) covariance)
      }
    )
  }

  list(
    omega = covariance,
    hessian = observed_information,
    log_likelihood_hessian = average_log_hessian
  )
}

estimate_ml_with_ase <- function(data,
                                 start_kappas = default_start_kappas(),
                                 warmup_data = NULL,
                                 mu_initial = 0.5,
                                 y_initial = 0.5,
                                 x_initial = c(0, 0),
                                 max_regimes = 1:3,
                                 phi_lower = 1e-6,
                                 phi_upper = 1e3,
                                 method = "BFGS",
                                 control = list(maxit = 1000, reltol = 1e-10),
                                 trace = FALSE) {
  data <- prepare_filter_data(data)
  warmup_data <- prepare_filter_data(warmup_data, label = "warmup_data")

  fit <- estimate_ml(
    data = data,
    start_kappas = start_kappas,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial,
    max_regimes = max_regimes,
    phi_lower = phi_lower,
    phi_upper = phi_upper,
    method = method,
    control = control,
    trace = trace
  )

  covariance <- asymptotic_covariance(
    kappa = fit$kappa,
    data = data,
    warmup_data = warmup_data,
    mu_initial = mu_initial,
    y_initial = y_initial,
    x_initial = x_initial
  )

  T <- prepared_data_n(data)
  diagonal <- diag(covariance$omega)
  ase <- sqrt(ifelse(is.finite(diagonal) & diagonal >= 0, diagonal / T, NA_real_))
  names(ase) <- names(fit$kappa)

  fit$omega <- covariance$omega
  fit$hessian <- covariance$hessian
  fit$ase <- ase
  fit
}

use_future_apply <- function(workers = 6) {
  if (!requireNamespace("future", quietly = TRUE)) {
    stop("Package 'future' is required for parallel M-loop execution.")
  }
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("Package 'future.apply' is required for parallel M-loop execution.")
  }
  if (length(workers) != 1 || !is.finite(workers) || workers < 1) {
    stop("workers must be a positive integer.")
  }

  future::plan(future::multisession, workers = as.integer(workers))
}

run_monte_carlo_replication <- function(m,
                                        T,
                                        M,
                                        params,
                                        burn_in,
                                        seed,
                                        start_kappas,
                                        max_regimes,
                                        optimizer_control,
                                        true_kappa,
                                        trace = TRUE) {
  if (trace) {
    message(sprintf("T = %d, replication %d/%d", T, m, M))
  }

  replication_seed <- seed + as.integer(T) * 100000L + m
  sim <- generate_data(
    T = T,
    params = params,
    burn_in = burn_in,
    seed = replication_seed
  )
  observed <- prepare_filter_data(sim$observed)
  burn_in_observed <- prepare_filter_data(
    sim$burn_in_observed,
    label = "warmup_data"
  )

  fit <- tryCatch(
    estimate_ml_with_ase(
      data = observed,
      warmup_data = burn_in_observed,
      start_kappas = start_kappas,
      max_regimes = max_regimes,
      control = optimizer_control,
      trace = FALSE
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    if (trace) {
      message("  estimation failed: ", fit$message)
    }

    return(list(
      kappa = rep(NA_real_, length(true_kappa)) |>
        stats::setNames(names(true_kappa)),
      ase = rep(NA_real_, length(true_kappa)) |>
        stats::setNames(names(true_kappa)),
      convergence = NA_integer_,
      log_lik = NA_real_,
      success = FALSE
    ))
  }

  list(
    kappa = fit$kappa,
    ase = fit$ase,
    convergence = as.integer(fit$convergence),
    log_lik = fit$log_lik,
    success = TRUE
  )
}

run_monte_carlo_for_T <- function(T,
                                  M = 1000,
                                  params = true_parameters(),
                                  burn_in = 500,
                                  seed = 12345,
                                  start_kappas = list(parameter_vector(params)),
                                  max_regimes = 1:3,
                                  optimizer_control = list(maxit = 1000,
                                                           reltol = 1e-10),
                                  workers = 6,
                                  trace = TRUE) {
  true_kappa <- parameter_vector(params)
  use_future_apply(workers = workers)

  replications <- future.apply::future_lapply(
    X = seq_len(M),
    FUN = run_monte_carlo_replication,
    T = T,
    M = M,
    params = params,
    burn_in = burn_in,
    seed = seed,
    start_kappas = start_kappas,
    max_regimes = max_regimes,
    optimizer_control = optimizer_control,
    true_kappa = true_kappa,
    trace = trace,
    future.seed = TRUE,
    future.scheduling = Inf
  )

  estimates <- do.call(rbind, lapply(replications, `[[`, "kappa"))
  dimnames(estimates) <- list(NULL, names(true_kappa))
  ases <- do.call(rbind, lapply(replications, `[[`, "ase"))
  dimnames(ases) <- list(NULL, names(true_kappa))
  convergence <- vapply(replications, `[[`, integer(1), "convergence")
  log_lik <- vapply(replications, `[[`, numeric(1), "log_lik")

  list(
    T = T,
    M = M,
    estimates = estimates,
    ases = ases,
    convergence = convergence,
    log_lik = log_lik,
    true_kappa = true_kappa,
    success = is.finite(rowSums(estimates))
  )
}

summarize_monte_carlo <- function(mc_result) {
  estimates <- mc_result$estimates
  ases <- mc_result$ases
  true_kappa <- mc_result$true_kappa

  mean_estimate <- colMeans(estimates, na.rm = TRUE)
  rmse <- sqrt(colMeans(sweep(estimates, 2, true_kappa, "-")^2, na.rm = TRUE))
  se <- apply(estimates, 2, stats::sd, na.rm = TRUE)
  ase <- colMeans(ases, na.rm = TRUE)

  lower <- estimates + stats::qnorm(0.025) * ases
  upper <- estimates + stats::qnorm(0.975) * ases
  coverage_indicator <- sweep(lower, 2, true_kappa, "<=") &
    sweep(upper, 2, true_kappa, ">=")
  coverage_indicator[!is.finite(estimates) | !is.finite(ases)] <- NA
  coverage <- colMeans(coverage_indicator, na.rm = TRUE)

  summary_matrix <- rbind(
    Mean = mean_estimate,
    RMSE = rmse,
    SE = se,
    ASE = ase,
    Coverage = coverage
  )

  list(
    T = mc_result$T,
    M = mc_result$M,
    summary = summary_matrix,
    success_count = sum(mc_result$success, na.rm = TRUE),
    convergence_table = table(mc_result$convergence, useNA = "ifany")
  )
}

run_monte_carlo <- function(T_values = c(500, 1000, 2500),
                            M = 1000,
                            params = true_parameters(),
                            burn_in = 500,
                            seed = 12345,
                            start_kappas = list(parameter_vector(params)),
                            max_regimes = 1:3,
                            optimizer_control = list(maxit = 1000,
                                                     reltol = 1e-10),
                            workers = 6,
                            trace = TRUE) {
  results <- lapply(T_values, function(T) {
    run_monte_carlo_for_T(
      T = T,
      M = M,
      params = params,
      burn_in = burn_in,
      seed = seed,
      start_kappas = start_kappas,
      max_regimes = max_regimes,
      optimizer_control = optimizer_control,
      workers = workers,
      trace = trace
    )
  })

  names(results) <- paste0("T_", T_values)
  results
}

format_table3 <- function(mc_summaries, digits = 3) {
  if (!is.list(mc_summaries) || length(mc_summaries) == 0) {
    stop("mc_summaries must be a non-empty list.")
  }
  if (!is.null(mc_summaries[[1]]$estimates)) {
    mc_summaries <- lapply(mc_summaries, summarize_monte_carlo)
  }

  rows <- do.call(rbind, lapply(mc_summaries, function(summary_result) {
    summary_matrix <- summary_result$summary
    data.frame(
      T = summary_result$T,
      Statistic = rownames(summary_matrix),
      round(summary_matrix, digits),
      check.names = FALSE,
      row.names = NULL
    )
  }))

  rows
}
