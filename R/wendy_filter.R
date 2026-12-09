# Weak-form estimation of an endpoint state by the fixed point
# 𝒯(v) = −Φ₀⁺(G(z) − E_q(v)), and the EKF/RTS smoother.

block_indices <- function(i, size) ((i - 1L) * size + 1L):(i * size)

# Each function in fns evaluated at one (p, u, t), as vectors.
eval_at_state <- function(fns, p, u, t) {
  input <- matrix(c(p, u, t), ncol = 1L)
  lapply(fns, function(fn) as.vector(fn(input)))
}

# g⁽ⁿ⁾ = Σₘ φ⁽ᵐ⁾ A[m + 1, ] for g = φ f + φ̇ u along the ODE, by Leibniz.
# f_derivs = (f, ḟ, f̈, f⃛) holds total time derivatives; A is (n + 2) × D.
g_derivative_coeffs <- function(f_derivs, u, n) {
  binomial <- choose(n, 0:n)
  A <- matrix(0, n + 2L, length(u))
  A[n + 2L, ] <- u
  for (k in 0:n) {
    A[k + 1L, ] <- A[k + 1L, ] + binomial[k + 1L] * f_derivs[[n - k + 1L]]
  }
  for (k in seq_len(n) - 1L) {
    A[k + 2L, ] <- A[k + 2L, ] + binomial[k + 1L] * f_derivs[[n - k]]
  }
  A
}

# (Δt²/12) g⁽¹⁾ − (Δt⁴/720) g⁽³⁾ as coefficients of φ⁽⁰⁾, …, φ⁽⁴⁾ (5 × D).
em_coeffs <- function(f_derivs, u, dt, em_order) {
  coeffs <- matrix(0, 5L, length(u))
  coeffs[1:3, ] <- dt^2 / 12 * g_derivative_coeffs(f_derivs, u, 1L)
  if (em_order >= 4L) {
    coeffs <- coeffs - dt^4 / 720 * g_derivative_coeffs(f_derivs, u, 3L)
  }
  coeffs
}

# E_q(U, p) ∈ ℝ^{K_bl × D}: trapezoid minus exact integral of g over both
# boundary layers, to order Δt⁴. bl_phi_t1, bl_phi_tM hold φ⁽⁰⁾, …, φ⁽⁴⁾ at t₀, t_M.
build_E_q <- function(bl_phi_t1, bl_phi_tM, f_, dF_dt_, d2F_dt2_, d3F_dt3_, dt) {
  f_time_derivs <- list(f_, dF_dt_, d2F_dt2_, d3F_dt3_)
  function(U, p, tt) {
    endpoint_coeffs <- function(m) {
      u <- as.numeric(U[m, ])
      em_coeffs(eval_at_state(f_time_derivs, p, u, tt[m]), u, dt, 4L)
    }
    bl_phi_tM %*% endpoint_coeffs(nrow(U)) - bl_phi_t1 %*% endpoint_coeffs(1L)
  }
}

# ∇ₚE_q(U, p) ∈ ℝ^{K_bl × D × J}; the φ̇ u part of g does not depend on p.
build_Jp_E_q <- function(bl_phi_t1, bl_phi_tM, J_p, dF_dt_p_, d2F_dt2_p_, d3F_dt3_p_, dt, D, J) {
  p_jacobians <- list(J_p, dF_dt_p_, d2F_dt2_p_, d3F_dt3_p_)
  function(U, p, tt) {
    endpoint_coeffs <- function(m) {
      jacobians <- lapply(eval_at_state(p_jacobians, p, as.numeric(U[m, ]), tt[m]), matrix, D, J)
      coeffs <- matrix(0, 5L, D * J)
      for (j in seq_len(J)) {
        f_derivs_j <- lapply(jacobians, function(jacobian) jacobian[, j])
        coeffs[, block_indices(j, D)] <- em_coeffs(f_derivs_j, numeric(D), dt, 4L)
      }
      coeffs
    }
    array(bl_phi_tM %*% endpoint_coeffs(nrow(U)) - bl_phi_t1 %*% endpoint_coeffs(1L),
          c(nrow(bl_phi_t1), D, J))
  }
}

# ∇²ᵤf(u_m) with H[d, a, b] = ∂²f_d/∂u_a∂u_b, as a function of the sample m.
build_f_hessians <- function(U, tt, p, J_uu) {
  mp1 <- nrow(U)
  D <- ncol(U)
  input <- rbind(matrix(p, length(p), mp1), t(U), tt)
  hessians <- array(J_uu(input), c(mp1, D, D, D))
  function(m) array(hessians[m, , , ], c(D, D, D))
}

# Boundary-layer test functions of radius r_bl at the endpoint t_e, then interior
# ones: ΦQ and Φ̇Q with Q = Δt diag(½, 1, …, 1, ½), and
# phi0_derivs[k, j + 1] = s φₖ⁽ʲ⁾(t_e), s = 1 at t₀ and −1 at t_M,
# so that Φ₀u_e = −(G − E_q) at either endpoint.
build_ic_test_functions <- function(problem, r_bl, n_bl) {
  tt <- problem$tt
  mp1 <- length(tt)
  endpoint_index <- problem$endpoint_index
  side <- if (problem$endpoint == "initial") "left" else "right"
  endpoint_sign <- if (problem$endpoint == "initial") 1 else -1

  boundary_layer <- lapply(0:4, function(order) {
    build_boundary_layer_block(psi, tt, r_bl, order = order, side = side, n_bl = n_bl)
  })
  phi0_derivs <- endpoint_sign * do.call(cbind, lapply(boundary_layer, function(block) block[, endpoint_index]))

  interior <- NULL
  if (problem$include_interior && !is.null(problem$interior_rows)) {
    interior <- list(Phi = problem$interior_rows$V, Phidot = problem$interior_rows$Vp)
  } else if (problem$include_interior && 2L * r_bl + 1L <= mp1 - 2L) {
    Phi <- build_test_function_matrix(psi, tt, r_bl, order = 0)
    Phidot <- build_test_function_matrix(psi, tt, r_bl, order = 1)
    keep <- seq(1L, nrow(Phi), by = max(1L, as.integer(problem$interior_stride)))
    interior <- list(Phi = Phi[keep, , drop = FALSE], Phidot = Phidot[keep, , drop = FALSE])
  }
  K_int <- if (is.null(interior)) 0L else nrow(interior$Phi)

  Phi <- rbind(boundary_layer[[1]], interior$Phi)
  Phidot <- rbind(boundary_layer[[2]], interior$Phidot)
  phi0_derivs <- rbind(phi0_derivs, matrix(0, K_int, 5L))

  trapezoid <- function(A) {
    A[, c(1L, mp1)] <- A[, c(1L, mp1)] * 0.5
    problem$dt * A
  }

  list(PhiQ = trapezoid(Phi), PhidotQ = trapezoid(Phidot),
       phi0 = phi0_derivs[, 1], phi0_derivs = phi0_derivs,
       K = nrow(Phi), K_int = K_int,
       boundary_rows = which(rowSums(abs(phi0_derivs)) > 0),
       support = which(colSums(abs(Phi) + abs(Phidot)) > 0))
}

# L = ∇_z G ∈ ℝ^{KD × nD} over the n samples in the test functions' support;
# block (d, a) = ΦQ diag(∂f_d/∂u_a) + δ_da Φ̇Q.
build_ic_L <- function(ic_system, problem) {
  U <- problem$U
  D <- ncol(U)
  K <- ic_system$K
  support <- ic_system$support
  n <- length(support)
  input <- rbind(matrix(problem$p, length(problem$p), n), t(U[support, , drop = FALSE]), problem$tt[support])
  J_f <- array(problem$J_u(input), c(n, D, D))
  PhiQ <- ic_system$PhiQ[, support, drop = FALSE]
  PhidotQ <- ic_system$PhidotQ[, support, drop = FALSE]

  L <- matrix(0, K * D, n * D)
  for (d in seq_len(D)) {
    for (a in seq_len(D)) {
      block <- PhiQ * rep(J_f[, d, a], each = K)
      if (d == a) {
        block <- block + PhidotQ
      }
      L[block_indices(d, K), block_indices(a, n)] <- block
    }
  }
  L
}

# S₂ = Cov(½ εᵀ∇²_z G ε) for Gaussian ε: block (d₁, d₂) = ΦQ diag(c) (ΦQ)ᵀ with
# cₘ = ½ Σ_{a,b} σ²_a σ²_b (∂²f_{d₁}/∂u_a∂u_b)(∂²f_{d₂}/∂u_a∂u_b) at u_m.
build_ic_S2 <- function(ic_system, problem) {
  sigma2 <- problem$sigma^2
  D <- length(sigma2)
  K <- ic_system$K
  support <- ic_system$support
  PhiQ <- ic_system$PhiQ[, support, drop = FALSE]
  sigma2_products <- outer(sigma2, sigma2)

  hessian_cov <- array(0, c(length(support), D, D))
  for (i in which(colSums(abs(PhiQ)) > 0)) {
    H <- problem$f_hessians(support[i])
    for (d1 in seq_len(D)) {
      for (d2 in d1:D) {
        value <- 0.5 * sum(sigma2_products * (H[d1, , ] * H[d2, , ]))
        hessian_cov[i, d1, d2] <- value
        hessian_cov[i, d2, d1] <- value
      }
    }
  }

  S2 <- matrix(0, K * D, K * D)
  for (d1 in seq_len(D)) {
    for (d2 in d1:D) {
      block <- PhiQ %*% (hessian_cov[, d1, d2] * t(PhiQ))
      S2[block_indices(d1, K), block_indices(d2, K)] <- block
      if (d2 != d1) {
        S2[block_indices(d2, K), block_indices(d1, K)] <- t(block)
      }
    }
  }
  S2
}

# x ↦ S⁻¹x for S = LΣLᵀ + S₂, factored once by Cholesky with a relative ridge.
build_ic_S_solve <- function(L, Sigma_diag, S2, ridge) {
  S <- L %*% (Sigma_diag * t(L))
  if (!is.null(S2)) {
    S <- S + S2
  }
  S_chol <- chol(S + ridge * mean(diag(S)) * diag(nrow(S)))
  function(rhs) backsolve(S_chol, backsolve(S_chol, rhs, transpose = TRUE))
}

# Test functions with Φ₀ = I_D ⊗ φ₀, L, Σ, and the weight W = S⁻¹ (GLS) or I (OLS)
# in Φ₀⁺ = (Φ₀ᵀWΦ₀)⁻¹Φ₀ᵀW.
build_ic_system <- function(problem, r_bl, n_bl) {
  ic_system <- build_ic_test_functions(problem, r_bl, n_bl)
  D <- ncol(problem$U)
  Phi0 <- kronecker(diag(D), matrix(ic_system$phi0, ncol = 1L))
  ic_system$Phi0 <- Phi0

  if (!is.null(problem$sigma)) {
    ic_system$L <- build_ic_L(ic_system, problem)
    ic_system$Sigma_diag <- rep(problem$sigma^2, each = length(ic_system$support))
  }

  if (problem$inverse == "gls") {
    if (problem$quad_cov) {
      ic_system$S2 <- build_ic_S2(ic_system, problem)
    }
    ic_system$S_solve <- build_ic_S_solve(ic_system$L, ic_system$Sigma_diag, ic_system$S2, problem$ridge)
    ic_system$Phi0tW <- t(ic_system$S_solve(Phi0))
  } else {
    ic_system$Phi0tW <- t(Phi0)
  }
  ic_system$Phi0tWPhi0 <- ic_system$Phi0tW %*% Phi0
  ic_system
}

# G(z) = ΦQ F + Φ̇Q U ∈ ℝ^{K × D}, F = f(U, p, t).
ic_G <- function(problem, ic_system, p = problem$p) {
  U <- problem$U
  input <- rbind(matrix(p, length(p), nrow(U)), t(U), problem$tt)
  ic_system$PhiQ %*% problem$f_(input) + ic_system$PhidotQ %*% U
}

# E_q(v) ∈ ℝ^{K × D}, the trapezoid error of G with u_e = v.
ic_E_q <- function(problem, ic_system, v, p = problem$p) {
  t_e <- problem$tt[problem$endpoint_index]
  f_derivs <- eval_at_state(problem$f_time_derivs, p, v, t_e)
  -ic_system$phi0_derivs %*% em_coeffs(f_derivs, v, problem$dt, problem$em_order)
}

# ∇²ᵥE_q : C, the second derivative of E_q(v) contracted with a D × D matrix C.
ic_E_q_curvature <- function(problem, ic_system, v, C) {
  D <- length(v)
  t_e <- problem$tt[problem$endpoint_index]
  hessians <- eval_at_state(problem$em_hessians, problem$p, v, t_e)
  contracted <- lapply(hessians, function(hessian) {
    as.vector(matrix(hessian, D, D * D) %*% as.vector(C))
  })
  -ic_system$phi0_derivs %*% em_coeffs(contracted, numeric(D), problem$dt, problem$em_order)
}

# Y = ∇ᵥE_q(v) ∈ ℝ^{KD × D}. E_q is linear in (f, ḟ, f̈, f⃛, v), so column a
# is E_q with each replaced by its ∂/∂v_a: the Jacobian columns and e_a.
ic_Y <- function(problem, ic_system, v) {
  D <- length(v)
  t_e <- problem$tt[problem$endpoint_index]
  jacobians <- lapply(eval_at_state(problem$em_jacobians, problem$p, v, t_e), matrix, D, D)
  Y <- matrix(0, ic_system$K * D, D)
  for (a in seq_len(D)) {
    f_derivs_a <- lapply(jacobians, function(jacobian) jacobian[, a])
    e_a <- as.numeric(seq_len(D) == a)
    coeffs <- em_coeffs(f_derivs_a, e_a, problem$dt, problem$em_order)
    Y[, a] <- as.vector(-ic_system$phi0_derivs %*% coeffs)
  }
  Y
}

# P = (Φ₀ᵀW(Φ₀ − Y))⁻¹Φ₀ᵀW
ic_P <- function(ic_system, Y) {
  solve(ic_system$Phi0tWPhi0 - ic_system$Phi0tW %*% Y, ic_system$Phi0tW)
}

# Var(û) ≈ PLΣLᵀPᵀ + PS₂Pᵀ, with the design and weights held fixed.
ic_cov_noise <- function(ic_system, P) {
  PL <- P %*% ic_system$L
  quadratic <- matrix(0, nrow(P), nrow(P))
  if (!is.null(ic_system$S2)) {
    quadratic <- P %*% ic_system$S2 %*% t(P)
  }
  list(linear = PL %*% (ic_system$Sigma_diag * t(PL)), quadratic = quadratic)
}

# ∂û/∂p ≈ −P ∂ₚ(G − E_q(v)) ∈ ℝ^{D × J}, by central differences.
ic_du_dp <- function(problem, ic_system, P, v) {
  p <- problem$p
  J <- length(p)
  weak_rhs <- function(params) {
    as.vector(ic_G(problem, ic_system, params) - ic_E_q(problem, ic_system, v, params))
  }
  du_dp <- matrix(0, length(v), J)
  for (j in seq_len(J)) {
    h <- 1e-6 * max(1, abs(p[j]))
    step <- h * (seq_len(J) == j)
    du_dp[, j] <- -P %*% ((weak_rhs(p + step) - weak_rhs(p - step)) / (2 * h))
  }
  du_dp
}

# E[b₂] = −½P(∇_zL : Σ) + P(∇_zS : S⁻¹RLΣ) + ½P(∇ᵥY : PLΣLᵀPᵀ), R = I − (Φ₀ − Y)P.
# ∇_zL is diagonal in time, with ∂L/∂u_m = ΦQ ∇²ᵤf(u_m).
ic_bias_o2 <- function(problem, ic_system, P, Y, v) {
  D <- length(v)
  sigma2 <- problem$sigma^2
  K <- ic_system$K
  support <- ic_system$support
  n <- length(support)
  L <- ic_system$L
  PhiQ <- ic_system$PhiQ[, support, drop = FALSE]
  PL <- P %*% L
  SinvRL <- ic_system$S_solve(L - (ic_system$Phi0 - Y) %*% PL)

  # Same-sample entries of LᵀS⁻¹RL and (ΦQ)ᵀS⁻¹RL
  LtSinvRL <- array(0, c(n, D, D))
  PhiQtSinvRL <- array(0, c(n, D, D))
  for (b in seq_len(D)) {
    SinvRL_b <- SinvRL[, block_indices(b, n), drop = FALSE]
    for (a in seq_len(D)) {
      LtSinvRL[, a, b] <- colSums(L[, block_indices(a, n), drop = FALSE] * SinvRL_b)
    }
    for (d in seq_len(D)) {
      PhiQtSinvRL[, d, b] <- colSums(PhiQ * SinvRL_b[block_indices(d, K), , drop = FALSE])
    }
  }

  # ∇_zS = (∇_zL)ΣLᵀ + LΣ(∇_zL)ᵀ, so ∇_zS : S⁻¹RLΣ = ΦQ(…) + L(…)
  hessian_trace <- matrix(0, n, D)
  feedback_via_PhiQ <- matrix(0, D, n)
  feedback_via_L <- matrix(0, n, D)
  for (i in which(colSums(abs(PhiQ)) > 0)) {
    H <- problem$f_hessians(support[i])
    for (a in seq_len(D)) {
      hessian_trace[i, ] <- hessian_trace[i, ] + sigma2[a] * H[, a, a]
      for (b in seq_len(D)) {
        weight <- sigma2[a] * sigma2[b]
        feedback_via_PhiQ[, i] <- feedback_via_PhiQ[, i] + weight * LtSinvRL[i, a, b] * H[, a, b]
        feedback_via_L[i, a] <- feedback_via_L[i, a] + weight * sum(H[, a, b] * PhiQtSinvRL[i, , b])
      }
    }
  }
  feedback <- as.vector(PhiQ %*% t(feedback_via_PhiQ)) + as.vector(L %*% as.vector(feedback_via_L))

  C_linear <- PL %*% (ic_system$Sigma_diag * t(PL))
  b_nonlinearity <- -0.5 * P %*% as.vector(PhiQ %*% hessian_trace)
  b_feedback <- P %*% feedback
  b_em <- 0.5 * P %*% as.vector(ic_E_q_curvature(problem, ic_system, v, C_linear))
  as.numeric(b_nonlinearity + b_feedback + b_em)
}

# Iterate v ← 𝒯(v) = −Φ₀⁺(G − E_q(v)) from v = −Φ₀⁺G. Returns the finite iterate
# with the smallest ‖Φ₀ᵀW r_q(v)‖, r_q(v) = G − E_q(v) + Φ₀v.
ic_fixed_point <- function(problem, ic_system, G, max_iter, tol) {
  Phi0_plus <- function(rhs) {
    as.numeric(solve(ic_system$Phi0tWPhi0, ic_system$Phi0tW %*% as.vector(rhs)))
  }
  T_map <- function(v) -Phi0_plus(G - ic_E_q(problem, ic_system, v))
  projected_residual_norm <- function(v) {
    r_q <- G - ic_E_q(problem, ic_system, v) + outer(ic_system$phi0, v)
    sqrt(sum((ic_system$Phi0tW %*% as.vector(r_q))^2))
  }

  v <- -Phi0_plus(G)
  history <- list(v)
  best_v <- v
  best_residual <- Inf
  if (all(is.finite(v))) {
    best_residual <- projected_residual_norm(v)
  }
  iters <- 0L
  converged <- FALSE
  diverged <- FALSE

  for (iter in seq_len(max_iter)) {
    iters <- iter
    v_next <- T_map(v)
    history[[iter + 1L]] <- v_next
    if (!all(is.finite(v_next))) {
      diverged <- TRUE
      break
    }

    residual <- projected_residual_norm(v_next)
    if (is.finite(residual) && residual < best_residual) {
      best_residual <- residual
      best_v <- v_next
    }

    step <- sqrt(sum((v_next - v)^2))
    v <- v_next
    if (step < tol * max(1, sqrt(sum(v^2)))) {
      converged <- TRUE
      break
    }
  }

  list(v = best_v, iters = iters, converged = converged, diverged = diverged, history = history)
}

# r_bl from r_bl_grid minimizing Σ_d (Var_d + (δ_d + b_d)²) / σ²_d at the observed
# endpoint, with Var = diag(PLΣLᵀPᵀ + PS₂Pᵀ + (∂û/∂p) C (∂û/∂p)ᵀ),
# δ = P vec(E₂ − E₄) from the Δt⁴ term of E_q, and b = E[b₂].
select_ic_design <- function(problem, r_bl_grid, r_bl_max) {
  radii <- sort(unique(pmin(pmax(as.integer(r_bl_grid), 2L), r_bl_max)))
  D <- ncol(problem$U)
  sigma2 <- problem$sigma^2
  v <- as.numeric(problem$U[problem$endpoint_index, ])
  t_e <- problem$tt[problem$endpoint_index]

  rows <- vector("list", length(radii))
  best_objective <- Inf
  best_system <- NULL
  for (i in seq_along(radii)) {
    r_bl <- radii[i]
    ic_system <- build_ic_system(problem, r_bl, r_bl)
    Y <- ic_Y(problem, ic_system, v)
    P <- ic_P(ic_system, Y)

    cov_noise <- ic_cov_noise(ic_system, P)
    variance_linear <- diag(cov_noise$linear)
    variance_quadratic <- diag(cov_noise$quadratic)
    variance_param <- numeric(D)
    if (!is.null(problem$param_cov)) {
      du_dp <- ic_du_dp(problem, ic_system, P, v)
      variance_param <- diag(du_dp %*% problem$param_cov %*% t(du_dp))
    }
    variance <- variance_linear + variance_quadratic + variance_param

    statistical_bias <- ic_bias_o2(problem, ic_system, P, Y, v)
    truncation_bias <- numeric(D)
    if (problem$em_order == 4L) {
      f_derivs <- eval_at_state(problem$f_time_derivs, problem$p, v, t_e)
      E4_minus_E2 <- problem$dt^4 / 720 * ic_system$phi0_derivs %*% g_derivative_coeffs(f_derivs, v, 3L)
      truncation_bias <- -as.numeric(P %*% as.vector(E4_minus_E2))
    }

    var_obj <- sum(variance / sigma2)
    row <- data.frame(r_bl = r_bl, n_bl = as.integer(r_bl),
                      obj = var_obj + sum((truncation_bias + statistical_bias)^2 / sigma2),
                      var_obj = var_obj,
                      quad_obj = sum(truncation_bias^2 / sigma2),
                      var_linear_obj = sum(variance_linear / sigma2),
                      var_quadratic_obj = sum(variance_quadratic / sigma2),
                      var_param_obj = sum(variance_param / sigma2),
                      stat_bias_obj = sum(statistical_bias^2 / sigma2),
                      bias_cross_obj = 2 * sum(truncation_bias * statistical_bias / sigma2))
    for (d in seq_len(D)) {
      row[[paste0("quad_bias_", d)]] <- truncation_bias[d]
      row[[paste0("stat_bias_", d)]] <- statistical_bias[d]
      row[[paste0("variance_", d)]] <- variance[d]
      row[[paste0("variance_linear_", d)]] <- variance_linear[d]
      row[[paste0("variance_quadratic_", d)]] <- variance_quadratic[d]
      row[[paste0("variance_param_", d)]] <- variance_param[d]
    }
    rows[[i]] <- row

    if (is.finite(row$obj) && row$obj < best_objective) {
      best_objective <- row$obj
      best_system <- ic_system
    }
  }

  design_table <- do.call(rbind, rows)
  best <- which.min(design_table$obj)
  list(table = design_table, r_bl = design_table$r_bl[best], n_bl = design_table$n_bl[best],
       ic_system = best_system)
}

#' Estimate an observed endpoint via boundary-layer fixed-point iteration
#'
#' Estimates the state at the final (default) or initial observed time, with
#' the model parameters held fixed. Uses right or left boundary-layer (BL)
#' test functions, respectively. The observed trajectory in the trapezoidal
#' sum stays fixed throughout the iteration.
#'
#' @details
#' Let \eqn{\varphi_k} be test functions that vanish, with their derivatives,
#' at the opposite end of the time domain, and let
#' \eqn{g_k = \varphi_k f + \dot\varphi_k u}. Integration by parts gives
#' \eqn{\Phi_0 u_e = -\int g\,dt}, with
#' \eqn{\Phi_0 = I_D \otimes s\,\varphi(t_e)}, where \eqn{s = 1} at the initial
#' endpoint and \eqn{s = -1} at the final one. The trapezoidal sum \eqn{G(z)}
#' approximates the integral with error \eqn{E_q(u_e)}, the Euler-Maclaurin
#' terms in \eqn{\Delta t^2 g'(t_e)} and, for \code{em_order = 4},
#' \eqn{\Delta t^4 g'''(t_e)}. The estimate is the fixed point of
#' \deqn{\mathcal{T}(v) = -\Phi_0^+ (G(z) - E_q(v)), \quad
#'   \Phi_0^+ = (\Phi_0^T W \Phi_0)^{-1} \Phi_0^T W,}
#' with \eqn{W = S^{-1}} for \code{inverse = "gls"} and \eqn{W = I} for
#' \code{"ols"}. The weak-residual covariance is approximated by
#' \eqn{S = L \Sigma L^T + S_2}, where \eqn{L = \nabla_z G} is evaluated at the
#' data, \eqn{\Sigma} is the diagonal measurement-noise covariance, and the
#' optional \eqn{O(\sigma^4)} term \eqn{S_2} accounts for quadratic measurement
#' noise under the Gaussian assumption.
#'
#' The reported covariance linearizes the fixed-point equation at the returned
#' iterate, holding the design and weights fixed. With \eqn{Y = \nabla_v E_q}
#' and \eqn{P = (\Phi_0^T W (\Phi_0 - Y))^{-1} \Phi_0^T W}, the noise
#' contribution is \eqn{P L \Sigma L^T P^T + P S_2 P^T}. Parameter uncertainty,
#' when supplied, adds \eqn{(\partial\hat u/\partial p)\,\hat C\,
#' (\partial\hat u/\partial p)^T}; its cross-covariance with the measurement
#' noise is omitted. The covariance does not propagate uncertainty in the noise
#' estimate, the radius selection, or the bias correction.
#'
#' When \code{n_bl} is \code{NULL} on the GLS path, the BL radius is chosen
#' from \code{r_bl_grid} before any endpoint solve, by minimizing
#' \deqn{\sum_d \left(\mathrm{Var}_d + (\delta_d + b_d)^2\right) / \sigma_d^2}
#' at the observed trajectory and endpoint. Here \eqn{\delta = P\,\mathrm{vec}(E_2 - E_4)}
#' is the change from the \eqn{\Delta t^4} term of \eqn{E_q} (zero for
#' \code{em_order = 2}), which measures the correction rather than the remaining
#' quadrature error, and \eqn{b} is the \eqn{O(\sigma^2)} bias below. The score
#' includes \eqn{b} regardless of \code{debias}.
#'
#' With \code{debias = TRUE}, the GLS estimate is corrected by the
#' \eqn{O(\sigma^2)} bias
#' \deqn{b = -\tfrac12 P (\nabla_z L : \Sigma) + P (\nabla_z S : S^{-1} R L \Sigma)
#'   + \tfrac12 P (\nabla_v Y : P L \Sigma L^T P^T), \quad R = I - (\Phi_0 - Y) P,}
#' from the curvature of the vector field, the data-dependent weights, and the
#' curvature of \eqn{E_q}. The colon contracts the data indices. The whole
#' vector is subtracted only when the iteration has not diverged and every
#' component has magnitude at most twice its measurement-noise standard error.
#'
#' The returned iterate minimizes \eqn{\|\Phi_0^T W r_q(v)\|},
#' \eqn{r_q(v) = G - E_q(v) + \Phi_0 v}, among the finite iterates visited,
#' before any bias correction. Convergence is determined by the relative step
#' tolerance. Direct calls return these diagnostics even when the iteration
#' limit is reached. For initial-condition estimation through
#' \code{\link{solveWendy}}, a nonconverged or diverged weak estimate is
#' replaced by the first observation before any optional hybrid fit.
#'
#' @param U Numeric matrix (M x D) of observed states.
#' @param f_,dF_dt_,d2F_dt2_,d3F_dt3_ Callable RHS and total time-derivative
#'   evaluators built from the symbolic engine.
#' @param tt Numeric vector (length M) of equally spaced, increasing times.
#' @param p Numeric parameter vector \eqn{\hat\theta} (held fixed).
#' @param J_u Callable state Jacobian, with entry \eqn{[a, b] = \partial f_a /
#'   \partial u_b}.
#' @param J_uu Callable state Hessian, with entry \eqn{[a, b, c] = \partial^2 f_a /
#'   \partial u_b \partial u_c}.
#' @param sigma Noise standard deviation, scalar or length D. If invalid, the
#'   GLS path and noise-propagated covariance are unavailable.
#' @param em_hessians List of callables for the state Hessians of f and its
#'   first three total time derivatives, in that order, each laid out like
#'   \code{J_uu}. Used for the Euler-Maclaurin curvature term of the bias.
#' @param em_jacobians List of callables for the state Jacobians of f and its
#'   first three total time derivatives, in that order, each laid out like
#'   \code{J_u}. Used for \eqn{Y = \nabla_v E_q}.
#' @param param_cov Optional J x J covariance of \code{p}, where J is the
#'   number of parameters. Adds \eqn{(\partial\hat u/\partial p)\,\hat C\,
#'   (\partial\hat u/\partial p)^T} to \code{cov_u}.
#' @param n_bl Number of BL test functions. If \code{NULL}, the GLS path
#'   selects the radius from \code{r_bl_grid} with \code{n_bl = r_bl}, and the
#'   OLS path uses \code{max(3, ceiling(r_bl / 8))}.
#' @param r_bl BL radius in grid intervals, used when the radius is not
#'   selected. Defaults to \code{min(16, floor((M - 1) / 2))}. Supply
#'   \code{n_bl} as well to fix the design on the GLS path.
#' @param max_iter,tol Fixed-point iteration limit and relative step
#'   tolerance; converged when the step is below
#'   \code{tol * max(1, ||u||)}.
#' @param em_order Euler-Maclaurin correction order, 2 or 4 (default).
#' @param inverse \code{"gls"} (default) or \code{"ols"} combination of the BL
#'   equations. GLS needs a valid \code{sigma}; without one OLS is used.
#' @param include_interior Add interior weak equations to the GLS system.
#'   Their endpoint values are zero, but their noise correlations with the
#'   boundary equations can affect the estimate. Ignored for OLS.
#' @param interior_stride Keep every s-th automatically generated interior
#'   test function.
#' @param interior_rows Optional \code{list(V, Vp)} of interior test functions
#'   (K x M) and their derivatives, replacing the automatically generated
#'   interior equations when \code{include_interior = TRUE}. Rows must vanish
#'   at both endpoints. Supplied rows bypass \code{interior_stride};
#'   boundary-layer test functions are unchanged.
#' @param quad_cov Include the quadratic-noise term \eqn{S_2} in the
#'   weights and \code{cov_u}. This is measurement-noise variance, not
#'   numerical-quadrature error. GLS only.
#' @param ridge Relative diagonal regularization for the GLS weights. Adds
#'   \code{ridge * mean(diag(S))} to each diagonal entry before
#'   factorization. GLS only.
#' @param r_bl_grid Candidate radii for the selection. Defaults to
#'   \code{c(4, 6, 8, 10, 12, 16, 20, 24, 32, 40, 50, 80, 100)}, capped at
#'   \code{floor((M - 1) / 2)}.
#' @param debias Apply the estimated \eqn{O(\sigma^2)} bias correction when
#'   its safeguard passes (see Details). GLS only.
#' @param hess_cache Optional function of the sample index returning
#'   \eqn{\nabla^2_u f}, from \code{build_f_hessians}; built internally if
#'   \code{NULL}.
#' @param endpoint \code{"final"} (default) for \code{U[M, ]}, or
#'   \code{"initial"} for \code{U[1, ]}.
#' @return A list with:
#' \describe{
#'   \item{u_hat, U_hat}{The estimated endpoint state, and \code{U} with only
#'     the selected endpoint row replaced by it.}
#'   \item{endpoint, endpoint_index, endpoint_time}{The selected endpoint,
#'     its row index in \code{U}, and its time in \code{tt}.}
#'   \item{cov_u}{Approximate covariance before the bias correction: noise
#'     propagation, or the LS residual estimate when \code{sigma} is invalid,
#'     plus the parameter contribution when \code{param_cov} is supplied.
#'     \code{NULL} if the iteration diverged. See Details for the uncertainty
#'     sources included.}
#'   \item{cov_u_resid, cov_u_param}{The LS residual covariance and the
#'     parameter-channel covariance on their own.}
#'   \item{cov_method}{\code{"noise_propagation"} or \code{"ls_residual"},
#'     with \code{"+param"} when the parameter channel is included, or
#'     \code{"diverged"}.}
#'   \item{inverse}{The combination actually used; \code{"gls"} becomes
#'     \code{"ols"} when \code{sigma} is invalid.}
#'   \item{design}{The radius-selection table (\code{r_bl}, \code{n_bl},
#'     \code{obj}, \code{var_obj}, \code{quad_obj}, \code{stat_bias_obj},
#'     and \code{bias_cross_obj}), or \code{NULL} if selection was skipped.
#'     The four objective terms sum to \code{obj}; component
#'     diagnostics \code{quad_bias_d}, \code{stat_bias_d}, and \code{variance_d}
#'     are in physical units (squared units for variance).
#'     \code{var_linear_obj}, \code{var_quadratic_obj}, and \code{var_param_obj}
#'     sum to \code{var_obj}, with component values in
#'     \code{variance_linear_d}, \code{variance_quadratic_d}, and
#'     \code{variance_param_d}. These are the plug-in covariance contributions;
#'     the linear term uses the Jacobian at noisy observations and need not
#'     equal the first-order covariance at the true trajectory.}
#'   \item{bias_o2, debias_applied}{The estimated \eqn{O(\sigma^2)} bias and
#'     whether it was subtracted from \code{u_hat}. \code{bias_o2} is
#'     \code{NULL} unless \code{debias = TRUE} on the GLS path and the
#'     iteration did not diverge.}
#'   \item{fallback}{\code{TRUE} when \eqn{\varphi(t_e) = 0} and
#'     \code{u_hat} is the observed endpoint.}
#'   \item{iters, converged, diverged, u_history}{Iteration count, relative-step
#'     convergence flag, nonfinite-update flag, and the iterates before any
#'     bias correction.}
#'   \item{r_bl, n_bl, K_bl, K_int, em_order}{The design used: BL radius, BL
#'     test-function count, total and interior equation counts, and EM order.}
#' }
#' @seealso \code{\link{estimate_IC}} for the initial-condition interface.
#' @export
estimate_endpoint <- function(U, f_, dF_dt_, d2F_dt2_, d3F_dt3_, tt, p, J_u, J_uu, sigma,
                              em_hessians,
                              em_jacobians,
                              param_cov        = NULL,
                              n_bl             = NULL,
                              r_bl             = NULL,
                              max_iter         = 100L,
                              tol              = 1e-9,
                              em_order         = c(4L, 2L),
                              inverse          = c("gls", "ols"),
                              include_interior = TRUE,
                              interior_stride  = 1L,
                              quad_cov         = TRUE,
                              ridge            = 1e-11,
                              r_bl_grid        = NULL,
                              debias           = TRUE,
                              hess_cache       = NULL,
                              endpoint         = c("final", "initial"),
                              interior_rows    = NULL) {
  endpoint <- match.arg(endpoint)
  inverse <- match.arg(inverse)
  em_order <- as.integer(em_order[1])
  if (!em_order %in% c(2L, 4L)) {
    stop("em_order must be 2 or 4", call. = FALSE)
  }

  mp1 <- nrow(U)
  D <- ncol(U)
  tt <- as.vector(tt)
  endpoint_index <- if (endpoint == "initial") 1L else mp1
  r_bl_max <- floor((mp1 - 1L) / 2L)

  has_sigma <- length(sigma) %in% c(1L, D) && all(is.finite(sigma))
  if (has_sigma) {
    sigma <- rep_len(as.numeric(sigma), D)
    if (is.null(hess_cache)) {
      hess_cache <- build_f_hessians(U, tt, p, J_uu)
    }
  } else {
    sigma <- NULL
    inverse <- "ols"
  }

  problem <- list(U = U, tt = tt, dt = mean(diff(tt)), p = p, sigma = sigma,
                  endpoint = endpoint, endpoint_index = endpoint_index, em_order = em_order,
                  f_ = f_, f_time_derivs = list(f_, dF_dt_, d2F_dt2_, d3F_dt3_),
                  J_u = J_u, f_hessians = hess_cache,
                  em_jacobians = em_jacobians, em_hessians = em_hessians,
                  param_cov = param_cov, inverse = inverse,
                  include_interior = isTRUE(include_interior) && inverse == "gls",
                  interior_stride = interior_stride, interior_rows = interior_rows,
                  quad_cov = isTRUE(quad_cov), ridge = ridge)

  design_table <- NULL
  if (inverse == "gls" && is.null(n_bl)) {
    if (is.null(r_bl_grid)) {
      r_bl_grid <- c(4, 6, 8, 10, 12, 16, 20, 24, 32, 40, 50, 80, 100)
    }
    selection <- select_ic_design(problem, r_bl_grid, r_bl_max)
    design_table <- selection$table
    r_bl <- selection$r_bl
    n_bl <- selection$n_bl
    ic_system <- selection$ic_system
  } else {
    if (is.null(r_bl)) {
      r_bl <- 16L
    }
    r_bl <- min(as.integer(r_bl), r_bl_max)
    if (is.null(n_bl)) {
      n_bl <- max(3L, as.integer(ceiling(r_bl / 8)))
    }
    n_bl <- max(1L, as.integer(n_bl))
    ic_system <- build_ic_system(problem, r_bl, n_bl)
  }
  K_bl <- ic_system$K
  K_int <- ic_system$K_int

  phi0_norm2 <- sum(ic_system$phi0^2)
  if (phi0_norm2 < .Machine$double.eps) {
    u_observed <- as.numeric(U[endpoint_index, ])
    return(list(U_hat = U, u_hat = u_observed, cov_u = NULL,
                endpoint = endpoint, endpoint_index = endpoint_index,
                endpoint_time = tt[endpoint_index],
                iters = 0L, converged = FALSE, diverged = FALSE,
                u_history = matrix(u_observed, nrow = 1),
                r_bl = r_bl, n_bl = n_bl, K_bl = K_bl, K_int = K_int,
                em_order = em_order, inverse = inverse, design = design_table,
                bias_o2 = NULL, debias_applied = FALSE, fallback = TRUE))
  }

  G <- ic_G(problem, ic_system)
  fit <- ic_fixed_point(problem, ic_system, G, max_iter, tol)
  u_hat <- fit$v
  Y <- ic_Y(problem, ic_system, u_hat)
  P <- ic_P(ic_system, Y)

  cov_u_noise <- NULL
  if (has_sigma) {
    cov_noise <- ic_cov_noise(ic_system, P)
    cov_u_noise <- cov_noise$linear + cov_noise$quadratic
  }

  cov_u_param <- NULL
  if (!is.null(param_cov)) {
    du_dp <- ic_du_dp(problem, ic_system, P, u_hat)
    cov_u_param <- du_dp %*% param_cov %*% t(du_dp)
  }

  # Interior rows have φ₀ = 0, so only boundary rows enter the unweighted residual.
  boundary_rows <- ic_system$boundary_rows
  r_q <- G - ic_E_q(problem, ic_system, u_hat) + outer(ic_system$phi0, u_hat)
  r_q <- r_q[boundary_rows, , drop = FALSE]
  dof <- max(length(boundary_rows) - 1L, 1L)
  cov_u_resid <- diag(colSums(r_q^2) / dof / phi0_norm2, nrow = D, ncol = D)

  cov_u <- cov_u_noise
  cov_method <- "noise_propagation"
  if (is.null(cov_u)) {
    cov_u <- cov_u_resid
    cov_method <- "ls_residual"
  }
  if (!is.null(cov_u_param)) {
    cov_u <- cov_u + cov_u_param
    cov_method <- paste0(cov_method, "+param")
  }
  if (fit$diverged) {
    cov_u <- NULL
    cov_u_param <- NULL
    cov_method <- "diverged"
  }

  bias_o2 <- NULL
  debias_applied <- FALSE
  if (isTRUE(debias) && inverse == "gls" && !fit$diverged) {
    bias_o2 <- ic_bias_o2(problem, ic_system, P, Y, u_hat)
    # Subtract only when every component is within two noise standard errors.
    se <- sqrt(pmax(diag(cov_u_noise), 0))
    if (all(abs(bias_o2) <= 2 * se)) {
      u_hat <- u_hat - bias_o2
      debias_applied <- TRUE
    }
  }

  U_hat <- U
  U_hat[endpoint_index, ] <- u_hat

  list(
    endpoint       = endpoint,
    endpoint_index = endpoint_index,
    endpoint_time  = tt[endpoint_index],
    U_hat          = U_hat,
    u_hat          = u_hat,
    cov_u          = cov_u,
    cov_u_resid    = cov_u_resid,
    cov_u_param    = cov_u_param,
    cov_method     = cov_method,
    inverse        = inverse,
    design         = design_table,
    bias_o2        = bias_o2,
    debias_applied = debias_applied,
    fallback       = FALSE,
    iters          = fit$iters,
    converged      = fit$converged,
    diverged       = fit$diverged,
    u_history      = do.call(rbind, fit$history),
    r_bl           = r_bl,
    n_bl           = n_bl,
    K_bl           = K_bl,
    K_int          = K_int,
    em_order       = em_order
  )
}

#' Estimate the initial condition via boundary-layer fixed-point iteration
#'
#' Calls \code{\link{estimate_endpoint}} with \code{endpoint = "initial"},
#' using left boundary-layer weak equations to estimate the first state.
#' Parameters and the observed trajectory are held fixed during iteration.
#'
#' The default GLS path selects a radius before solving when \code{n_bl}
#' is \code{NULL}. Supply both \code{r_bl} and \code{n_bl} to fix the design.
#' See \code{\link{estimate_endpoint}} for the radius score, convergence
#' diagnostics, bias-correction safeguard, and covariance approximations.
#'
#' @inheritParams estimate_endpoint
#' @param param_cov Optional J x J covariance of \code{p}, where J is the
#'   number of parameters. Adds \eqn{(\partial\hat u_0/\partial p)\,\hat C\,
#'   (\partial\hat u_0/\partial p)^T} to \code{cov_u0}.
#' @param quad_cov Include the quadratic-noise term \eqn{S_2} in the
#'   weights and \code{cov_u0}. This is measurement-noise variance, not
#'   numerical-quadrature error. GLS only.
#' @param ridge Relative diagonal regularization for the GLS weights. Adds
#'   \code{ridge * mean(diag(S))} to each diagonal entry before
#'   factorization. GLS only.
#' @return The result of \code{estimate_endpoint}, with \code{u_hat},
#'   \code{cov_u}, \code{cov_u_resid}, \code{cov_u_param}, and
#'   \code{u_history} named \code{u0hat}, \code{cov_u0},
#'   \code{cov_u0_resid}, \code{cov_u0_param}, and \code{u0_history},
#'   respectively. The endpoint metadata is omitted. \code{U_hat} replaces
#'   only the first row of \code{U}. The covariance describes the estimate
#'   before the bias correction and does not include uncertainty in that
#'   correction.
#' @seealso \code{\link{estimate_endpoint}} for the formulation and for
#'   estimating the final observed state.
#' @export
estimate_IC <- function(U, f_, dF_dt_, d2F_dt2_, d3F_dt3_, tt, p, J_u, J_uu, sigma,
                        em_hessians,
                        em_jacobians,
                        param_cov        = NULL,
                        n_bl             = NULL,
                        r_bl             = NULL,
                        max_iter         = 100L,
                        tol              = 1e-9,
                        em_order         = c(4L, 2L),
                        inverse          = c("gls", "ols"),
                        include_interior = TRUE,
                        interior_stride  = 1L,
                        quad_cov         = TRUE,
                        ridge            = 1e-11,
                        r_bl_grid        = NULL,
                        debias           = TRUE,
                        hess_cache       = NULL,
                        interior_rows    = NULL) {
  fit <- estimate_endpoint(
    U, f_, dF_dt_, d2F_dt2_, d3F_dt3_, tt, p, J_u, J_uu, sigma,
    em_hessians = em_hessians, em_jacobians = em_jacobians,
    param_cov = param_cov, n_bl = n_bl, r_bl = r_bl,
    max_iter = max_iter, tol = tol, em_order = em_order, inverse = inverse,
    include_interior = include_interior, interior_stride = interior_stride,
    quad_cov = quad_cov, ridge = ridge, r_bl_grid = r_bl_grid,
    debias = debias, hess_cache = hess_cache, endpoint = "initial",
    interior_rows = interior_rows)
  aliases <- c(u_hat = "u0hat", cov_u = "cov_u0", cov_u_resid = "cov_u0_resid",
               cov_u_param = "cov_u0_param", u_history = "u0_history")
  rename <- names(fit) %in% names(aliases)
  names(fit)[rename] <- unname(aliases[names(fit)[rename]])
  fit[c("endpoint", "endpoint_index", "endpoint_time")] <- NULL
  fit
}

#' Estimate the state using the RTS smoother
#'
#' Extended Kalman filter forward pass followed by a Rauch-Tung-Striebel
#' backward smoother on the parameter-conditioned dynamics.
#'
#' The reported posterior covariance follows the law of total variance,
#' \deqn{\mathrm{Cov}(u_k^\star) = \mathrm{Cov}(u_k^\star \mid \hat p)
#'        + S_k \, \hat C \, S_k^T.}
#' The conditional pass uses the RK4 discretization error as predict-step
#' process noise, estimated per step by step doubling: with \eqn{y_1} one full
#' RK4 step and \eqn{y_2} two half steps, \eqn{e_k = (16/15)(y_1 - y_2)} and
#' \eqn{Q_k = \mathrm{diag}(e_k^2)}. It vanishes as \eqn{O(T\,\Delta t^4)}
#' under grid refinement. The parameter term uses the sensitivity
#' \eqn{S_k = \partial u_k^\star / \partial \hat p}, from central differences
#' of the smoothed mean over re-runs at \eqn{\hat p \pm h e_j}, with
#' \eqn{\hat C} the WENDy parameter covariance. It requires \code{param_cov}
#' and \code{J_p}; when either is absent, or
#' \code{fold_param_uncertainty = FALSE}, the conditional posterior is returned
#' alone.
#'
#' @param U Numeric matrix (mp1 x D) of noisy observations.
#' @param f_ Callable f(p, u, t) RHS evaluator built from the symbolic engine.
#' @param J_u Callable Jacobian d f / d u evaluator from the symbolic engine.
#' @param tt Numeric vector of time points (length mp1).
#' @param p Numeric vector of parameter estimates.
#' @param test_function_params Unused; retained for API compatibility.
#' @param sigma Optional scalar or per-state noise SD; if NULL it is estimated
#'   from U via \code{estimate_std}.
#' @param u0_init Optional length-D vector to seed the filter at \code{tt[1]}
#'   (e.g. \code{estimate_IC()$u0hat}). Defaults to \code{U[1, ]}.
#' @param P0_init Optional D x D prior covariance for \code{u0_init}. When
#'   \code{u0_init} is supplied, defaults to \code{sigma^2 I_D}. When neither is
#'   supplied the prior is \emph{diffuse} (\code{1e6 * sigma^2 I_D}), so the
#'   \eqn{k = 1} update returns \code{U[1, ]} with covariance \code{sigma^2 I_D}
#'   rather than counting \code{U[1, ]} as both prior mean and measurement.
#' @param param_cov Optional J x J parameter covariance \eqn{\hat{C}}.
#' @param J_p Optional callable returning the D x J Jacobian
#'   \eqn{\nabla_p f(p, u, t)} (flattened d-fast, like the rest of the package).
#' @param fold_param_uncertainty Logical (default \code{TRUE}). When \code{TRUE}
#'   and \code{param_cov}/\code{J_p} are supplied, the parameter-sensitivity term
#'   \eqn{S_k \hat C S_k^T} is added to \code{P_smooth}; otherwise only the
#'   conditional posterior is returned.
#' @return Named list with \code{U_star} (smoothed state), \code{P_smooth}
#'   (total posterior covariance), \code{P_smooth_cond} (the conditional-on-p̂
#'   posterior), \code{P_smooth_param} (the parameter-uncertainty contribution,
#'   or \code{NULL} when not folded), and the intermediate filter/predictor
#'   states.
#' @export
wendy_erts <- function(U, f_, J_u, tt, p, test_function_params, sigma = NULL, u0_init = NULL,
                       P0_init = NULL, param_cov = NULL, J_p = NULL,
                       fold_param_uncertainty = TRUE) {
  tt <- as.vector(tt)
  mp1 <- nrow(U)
  D <- ncol(U)
  J <- length(p)
  I_D <- diag(D)

  if (is.null(sigma)) {
    sigma <- estimate_std(U, k = 6)
  }
  noise_sd <- mean(as.numeric(sigma))
  R_obs <- noise_sd^2 * I_D
  q_floor <- 1e-12
  diffuse_scale <- 1e6

  rk4_step <- function(p_use, u, t, h) {
    k1 <- as.vector(f_(matrix(c(p_use, u, t), ncol = 1)))
    k2 <- as.vector(f_(matrix(c(p_use, u + 0.5 * h * k1, t + 0.5 * h), ncol = 1)))
    k3 <- as.vector(f_(matrix(c(p_use, u + 0.5 * h * k2, t + 0.5 * h), ncol = 1)))
    k4 <- as.vector(f_(matrix(c(p_use, u + h * k3, t + h), ncol = 1)))
    u + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
  }

  u0 <- as.vector(U[1, ])
  if (!is.null(u0_init)) {
    u0 <- as.vector(u0_init)
  }
  # Without a prior for u0, a diffuse P0 keeps U[1, ] from counting as both
  # the prior mean and the first measurement.
  if (!is.null(P0_init)) {
    P0 <- P0_init
  } else if (!is.null(u0_init)) {
    P0 <- noise_sd^2 * I_D
  } else {
    P0 <- diffuse_scale * noise_sd^2 * I_D
  }

  # One EKF forward pass and RTS backward pass at fixed parameters p_use.
  erts_pass <- function(p_use, want_cov) {
    K0 <- P0 %*% solve(P0 + R_obs)
    u_filt <- matrix(0, mp1, D)
    u_filt[1, ] <- u0 + K0 %*% (U[1, ] - u0)
    P_filt <- array(0, c(mp1, D, D))
    P_filt[1, , ] <- (I_D - K0) %*% P0 %*% t(I_D - K0) + K0 %*% R_obs %*% t(K0)

    u_pred <- matrix(0, mp1, D)
    P_pred <- array(0, c(mp1, D, D))
    F_store <- array(0, c(mp1 - 1L, D, D))

    for (k in seq_len(mp1 - 1L)) {
      dt_k <- tt[k + 1L] - tt[k]
      u_k <- u_filt[k, ]

      # Predict; step doubling estimates the RK4 local truncation error e_k.
      y1 <- rk4_step(p_use, u_k, tt[k], dt_k)
      y_half <- rk4_step(p_use, u_k, tt[k], dt_k / 2)
      y2 <- rk4_step(p_use, y_half, tt[k] + dt_k / 2, dt_k / 2)
      e_k <- (16 / 15) * (y1 - y2)
      u_pred[k + 1L, ] <- y1

      J_k <- matrix(as.vector(J_u(c(p_use, u_k, tt[k]))), D, D)
      F_k <- I_D + dt_k * J_k
      F_store[k, , ] <- F_k
      P_k_pred <- F_k %*% P_filt[k, , ] %*% t(F_k) + diag(e_k^2 + q_floor, D)
      P_pred[k + 1L, , ] <- P_k_pred

      # Update
      innovation <- U[k + 1L, ] - u_pred[k + 1L, ]
      K_k <- P_k_pred %*% solve(P_k_pred + R_obs)
      u_filt[k + 1L, ] <- u_pred[k + 1L, ] + K_k %*% innovation
      P_filt[k + 1L, , ] <- (I_D - K_k) %*% P_k_pred %*% t(I_D - K_k) + K_k %*% R_obs %*% t(K_k)
    }

    u_smooth <- matrix(0, mp1, D)
    u_smooth[mp1, ] <- u_filt[mp1, ]
    P_smooth <- NULL
    if (want_cov) {
      P_smooth <- array(0, c(mp1, D, D))
      P_smooth[mp1, , ] <- P_filt[mp1, , ]
    }

    for (k in seq(mp1 - 1L, 1L)) {
      P_k <- P_filt[k, , ]
      P_k_pred <- P_pred[k + 1L, , ]
      C_k <- P_k %*% t(F_store[k, , ]) %*% solve(P_k_pred + 1e-10 * I_D)
      u_smooth[k, ] <- u_filt[k, ] + C_k %*% (u_smooth[k + 1L, ] - u_pred[k + 1L, ])
      if (want_cov) {
        P_smooth[k, , ] <- P_k + C_k %*% (P_smooth[k + 1L, , ] - P_k_pred) %*% t(C_k)
      }
    }

    list(U_star = u_smooth, P_smooth = P_smooth, u_filt = u_filt, P_filt = P_filt,
         u_pred = u_pred, P_pred = P_pred)
  }

  base <- erts_pass(p, want_cov = TRUE)
  P_cond <- base$P_smooth
  P_param <- NULL
  P_smooth <- P_cond

  if (isTRUE(fold_param_uncertainty) && !is.null(param_cov) && !is.null(J_p)) {
    du_dp <- array(0, c(mp1, D, J))
    for (j in seq_len(J)) {
      h <- 1e-5 * max(1, abs(p[j]))
      p_up <- p
      p_up[j] <- p_up[j] + h
      p_down <- p
      p_down[j] <- p_down[j] - h
      du_dp[, , j] <- (erts_pass(p_up, FALSE)$U_star - erts_pass(p_down, FALSE)$U_star) / (2 * h)
    }
    P_param <- array(0, c(mp1, D, D))
    for (k in seq_len(mp1)) {
      S_k <- matrix(du_dp[k, , ], D, J)
      P_param[k, , ] <- S_k %*% param_cov %*% t(S_k)
      P_smooth[k, , ] <- P_cond[k, , ] + P_param[k, , ]
    }
  }

  list(
    U_star = base$U_star,
    P_smooth = P_smooth,
    P_smooth_cond = P_cond,
    P_smooth_param = P_param,
    u_filt = base$u_filt,
    P_filt = base$P_filt,
    u_pred = base$u_pred,
    P_pred = base$P_pred
  )
}
