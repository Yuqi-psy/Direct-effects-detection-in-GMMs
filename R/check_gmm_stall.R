# Compare adjacent objectives inside a run of caps for the same class.
check_gmm_stall <- function(iter, # outer EM loop
                            lcm_iter_hist, 
                            inner_cap, 
                            objective_hist,
                            Psi,
                            window = 5L, 
                            gain_tol = 2e-5, # outer EM gain
                            eigen_ratio_tol = 1e-5, # check psi 
                            zero_tol = 1e-8 # check psi
                            ) {
  # check 1: any classes reach inner cap in 5 times
  if (window < 2L || iter < window) return(NULL) # check when inner iter reach cap
  rounds <- seq.int(iter - window + 1L, iter)
  capped <- lcm_iter_hist[rounds, , drop = FALSE] >= inner_cap
  candidates <- which(colSums(capped, na.rm = TRUE) == window)
  if (!length(candidates)) return(NULL)

  # check 2: if check 1 yes, compute the outer em gain of unhealthy class
  values <- objective_hist[rounds] # check the overall fit (including healthy classes)
  if (any(!is.finite(values))) return(NULL)
  gain <- diff(values) / pmax(1, abs(values[-length(values)]))
  if (any(gain < 0 | gain > gain_tol)) return(NULL)

  # check 3: if check 2 yes, compute the eigen value of the unhealthy class psi for boundary solution 
  limits <- vapply(candidates, function(k) {
    S <- Psi[[k]]
    if (any(!is.finite(S))) return(c(NA_real_, NA_real_))
    range(eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  }, numeric(2L))
  lo <- limits[1L, ]
  hi <- limits[2L, ]
  roundoff <- 64 * .Machine$double.eps * pmax(1, abs(lo), abs(hi))
  psd <- is.finite(lo) & is.finite(hi) & lo >= -roundoff
  near <- psd & (hi <= zero_tol + roundoff | lo <= eigen_ratio_tol * hi) # if all dims of psi very small or only one dim
  if (!any(near)) return(NULL)

  list(iter = iter, rounds = rounds, relative_gains = gain,
       classes = candidates[near],
       eigenvalues = data.frame(class = candidates[near],
                                min_eigen = lo[near], max_eigen = hi[near]))
}

# One decision per completed M-step. Named stall thresholds pass through to
# check_gmm_stall(); the caller handles logging, rollback and returning the fit.
check_gmm_iteration <- function(iter, lcm_iter_hist, inner_cap, objective_hist,
                                delta_ll, sigma2, Psi, tol, check_stall = TRUE,
                                sigma_flag = 1e-6, ll_jump_flag = 100, ...) {
  iter_k <- lcm_iter_hist[iter, ]
  hard_class <- sigma2 < sigma_flag # check residuals
  warn_class <- !is.na(iter_k) & iter_k >= inner_cap
  jump_flag <- iter >= 100L && delta_ll > ll_jump_flag

  check <- list(action = "continue", hard_class = hard_class, warn_class = warn_class,
                hard_reason = lapply(hard_class, function(hit) if (hit) "sigma2_near_zero"),
                warn_reason = lapply(warn_class, function(hit) if (hit) "LCM_hit_max_iter"),
                jump_flag = jump_flag, objective_decreased = FALSE,
                delta_obj = NA_real_, stall_info = NULL)
  # check 1 sigma^2
  if (any(hard_class) || jump_flag) {
    check$action <- "boundary_stop"
    return(check)
  }
  if (iter < 2L) return(check)

  # check 2 obj function
  current <- objective_hist[iter]
  previous <- objective_hist[iter - 1L]
  delta <- current - previous
  check$delta_obj <- delta
  check$objective_decreased <- delta < -1e-8
  if (delta < 0) return(check)

  rel_change <- if (delta == 0) 0 else 2 * delta / (abs(current) + abs(previous))
  if (rel_change < tol) {
    check$action <- "converged"
    return(check)
  }

  # check stall
  if (check_stall && any(warn_class)) {
    stall <- check_gmm_stall(iter, lcm_iter_hist, inner_cap, objective_hist, Psi, ...)
    if (!is.null(stall)) {
      check$action <- "stalled"
      check$stall_info <- stall
    }
  }
  check
}
