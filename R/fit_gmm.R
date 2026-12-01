# freeze parameters
fit_gmm <- function(
    y, 
    ID, 
    data, 
    K,
    penalty = FALSE,
    Lambda = NULL,
    a = 0.5,
    active = NULL,
    
    class_covariates = NULL,   # specify covs name
    growth_covariates = NULL,
    cov_pred = NULL,
    max_iter = 100, 
    tol = 1e-5,
    nstart = 10, 
    seed = NULL,
    init_params = NULL,
    
    verbose = TRUE,   # 0/1/2 
    Debug = FALSE,
    lcm_design = NULL, active_tol = 1e-04, stall_control = list()
){
  if (!is.null(seed)) set.seed(seed)
  if(Debug) browser( )
  gmm_setup() 
  
  # init_params and all internal/output coefficients are STANDARDIZED.
  if (is.null(cov_pred)) cov_pred <- "none"
  cov_pred <- match.arg(cov_pred, c("none", "intercept", "slope", "both"))
  if (is.null(lcm_design)) 
    lcm_design <- prep_lcm_design(
    y = y, data = data, growth_covariates = growth_covariates,
    cov_pred = cov_pred, penalty = penalty,
    class_covariates = class_covariates)
  data <- lcm_design$data_std
  
  if (penalty) {
    if (length(Lambda) == 1L) Lambda <- rep(Lambda, K)
    if (length(Lambda) != K || any(!is.finite(Lambda) | Lambda < 0))
      stop("Supply one nonnegative Lambda or K class-specific values.")
    if (length(a) != 1L || !is.finite(a) || a < 0 || a > 1)
      stop("a must be between 0 and 1.")
  }
  
  verbose_level <- if (isTRUE(verbose)) 1L else if (isFALSE(verbose)) 0L else as.integer(verbose)
  if (is.na(verbose_level)) verbose_level <- 1L
  logf <- function(level, fmt, ...) {
    if (verbose_level >= level) cat(sprintf(fmt, ...))
  }

  lcm_iter_cap <- 3000L   # keep consistent with LCM_estimation_weight_freeze(max_iter = 3000)
  
  boundary_flag_hist   <- logical(max_iter)
  boundary_class_hist  <- vector("list", max_iter)
  boundary_reason_hist <- vector("list", max_iter)


  # -- basic shapes and design matrices --
  n    <- nrow(data)
  Tobs <- length(y)
  Y    <- as.matrix(data[, y, drop = FALSE])            # n x T
  Xi   <- cbind(1, 0:(Tobs - 1))                        # T x p_x
  Zi   <- Xi                                            # T x p_z
  
  # ----  growth-covariate design for within-class mean ----
  C <- lcm_design$C
  X_class <- lcm_design$X_class
  use_covariates <- !is.null(X_class)
  
  # -- step 0: pooled fit -> whitening K-means init --

  
  # input initial valus
  if (!is.null(init_params)){
    init <- init_params
    params <- init
  } else {
    init <- kmeans_init(y_names = y, ID = ID, data = data, 
                        growth_covariates = growth_covariates,           # covs names
                        cov_pred = cov_pred,
                        K = K, pool_fit = NULL,
                        refine_classes = TRUE, refine_max_iter = 10,
                        refine_tol = 1e-3,
                        use_residuals = TRUE, nstart = nstart,
                        jitter = 0.02, seed = seed, Debug = Debug, 
                        lcm_design = lcm_design)
    params <- init$params
  }
  
  if (penalty) {
    params$Lambda <- Lambda
  } else {
    params$Lambda <- NULL
  }
  
  # initial beta to match LCM design when growth_covariates are used
  if (!is.null(growth_covariates) && length(growth_covariates) > 0L && cov_pred != "none") {
    q <- ncol(C)
    p_target <- 2L + if (cov_pred == "both") 2L*q else q   # 2 + q or 2 + 2q
    
    if(is.null(init_params)){
      params$beta <- lapply(params$beta, function(b){
        b <- as.numeric(b)
        length(b) <- p_target   
        b[is.na(b)] <- 0       
        b
      })
    }
  }
  
  
  if (use_covariates&& (is.null(params$gate))) {
    q <- ncol(X_class)
    
    pi0 <- pmax(as.numeric(params$pi), 1e-8)
    pi0 <- pi0/sum(pi0)
    
    params$gate <- list(
      alpha = log(pi0[2:K] / pi0[1]),                    # logit intercept α_2,...,α_K
      Beta  = matrix(0, nrow = K - 1, ncol = q) # logit slope β_2,...,β_K
    )
  } 
  
  if (is.null(init_params) && !is.null(init$Tau0) && use_covariates) {
    pi_ik0 <- update_pi_ik(X_class, params$gate)
    
    gate0 <- update_gate(
      X_class = X_class,
      pi_ik   = pi_ik0,
      params  = params,
      tau     = init$Tau0,
      verbose = FALSE,
      Debug   = Debug
    )
    
    params$gate <- gate0$params$gate
  }


# final initial conditional mixing proportions
pi_ik0 <- if (use_covariates) {
  update_pi_ik(X_class, params$gate)
} else {
  NULL
} # initialize mixing proportions and gate parameters
  

  
  # -- optional: compute initial loglik --
  ll0 <- loglik_GMM(Y = Y, Xi = Xi, Zi = Zi, 
                    C = C, cov_pred = cov_pred, 
                    params = params, include_const = TRUE,
                    pi_ik = pi_ik0)            # NEW input pi_ik
  logf(1, "[Init] loglik = %.6f\n", ll0)        # [KEEP]
  
  # ---- histories ----
  loglik_hist   <- numeric(max_iter)            # [KEEP] M-step (observed) loglik history
  lcm_iter_hist <- matrix(NA_integer_, nrow = max_iter, ncol = K)  # [KEEP] inner LCM iterations per class
  if (penalty) {
    penalty_total_hist <- numeric(max_iter)
    loglik_pen_hist    <- numeric(max_iter)
  }

  
  # -- EM loop --
  ll_prev  <- ll0                
  status <- "max_iter"
  stall_info <- NULL
  active_list <- NULL
  active_hist <- vector("list", max_iter)
  for (iter in 1:max_iter) {
    
    # ========= E-step =========
    params_old <- params
    
    pi_ik <- if (use_covariates) {
      update_pi_ik(X_class, params_old$gate)  # n x K
    } else {
      NULL
    }
    
    eout <- update_tau(
      Y = Y, Xi = Xi, Zi = Zi,
      params = params_old,
      pi_ik  = pi_ik,
      C = C, cov_pred = cov_pred,   
      include_const = TRUE,
      protection = FALSE
    )
    
    Tau_old <- eout$Tau
    Nk_old  <- eout$Nk
    

    # ---- [KEEP] class-mass monitoring (useful in low separation) ----
    minNk <- min(Nk_old)
    maxNk <- max(Nk_old)
    
    # ========= M-step: mixing proportions =========
    if (use_covariates) {
      
      gout <- update_gate(
        X_class = X_class,
        pi_ik   = pi_ik,
        params  = params_old,
        tau     = Tau_old,
        verbose = FALSE,   # [MOD] suppress inner printing; we log at outer level
        Debug   = Debug
      ) # update gate parameter if covs
      params$gate <- gout$params$gate      
      pi_ik       <- gout$pi_ik           
      params$pi   <- colMeans(pi_ik)       
    } else {
      params$pi <- as.numeric(Nk_old / n)
      pi_ik <- matrix(rep(params$pi, each = n), nrow = n, ncol = K)
    }
    

  iter_k <- integer(K) 
  penalty_total <- 0
  
  # preparation for post selection refit
  active_list <- vector("list", K)

  
    for (k in 1:K) {
      w_k <- as.numeric(Tau_old[, k])
      active_k <- if (!is.null(active)) active[[k]] else NULL

      if (penalty) {
        lambda_k <- as.numeric(Lambda[k])
        lambda_k <- c(
          lambda_k * a, # lasso part
          lambda_k * (1-a) # ridge part
        )
      } else {
        lambda_k <- c(0, 0)
      }
      

     
      fit_k <- fit_lcm(
        y = y,
        ID = ID,
        data = data,
        growth_covariates = growth_covariates,
        cov_pred = cov_pred,
        lcm_design = lcm_design,
        weights = w_k,
        active = active_k,
        active_tol = active_tol,
        max_iter = 3000,
        tol = 1e-7,
        
        penalty = penalty,
        lambda = lambda_k,
        
        Debug = Debug,
        verbose = FALSE,
        
        beta_init   = params$beta[[k]],
        theta_init  = params$Psi[[k]],
        sigma2_init = params$sigma2[k]
      )
      
  
      
      iter_k[k] <- if (!is.null(fit_k$iter)) as.integer(fit_k$iter) else NA_integer_
      
      params$beta[[k]] <- as.numeric(fit_k$beta)
      params$Psi[[k]] <- as.matrix(fit_k$theta)
      params$sigma2[k] <- as.numeric(fit_k$sigma2)
      # compute penalized CD log-likelihood
      if (penalty && !is.null(fit_k$penalty_k)) {
        penalty_total <- penalty_total + fit_k$penalty_k$pen1 + fit_k$penalty_k$pen2
      }
      if (!is.null(fit_k$active)) {
        active_list[[k]] <- as.integer(fit_k$active)

      } else {
        active_list[[k]] <- NULL
      }
    }
    active_hist[[iter]] <- active_list
    lcm_iter_hist[iter, ] <- iter_k
    
    # ========= Evaluate current iteration (fixed τ_t) =========
    ll_new <- loglik_GMM(Y = Y, Xi = Xi, Zi = Zi, C = C, cov_pred = cov_pred, params = params,  pi_ik = pi_ik,
                         include_const = TRUE)
    obj_new <- if (penalty) ll_new - penalty_total else ll_new
    loglik_hist[iter] <- ll_new
    if (penalty) {
      penalty_total_hist[iter] <- penalty_total
      loglik_pen_hist[iter] <- obj_new
    }
    
    
    
    
    
    # Check the completed M-step, including its entry in the objective history.
    delta_ll <- ll_new - ll_prev
    check <- do.call(check_gmm_iteration, c(list(
      iter = iter, lcm_iter_hist = lcm_iter_hist, inner_cap = lcm_iter_cap,
      objective_hist = if (penalty) loglik_pen_hist else loglik_hist,
      delta_ll = delta_ll, sigma2 = params$sigma2, Psi = params$Psi, tol = tol,
      check_stall = !is.null(stall_control)
    ), stall_control))
    boundary_flag_hist[iter] <- check$action == "boundary_stop" || any(check$warn_class)
    boundary_class_hist[[iter]] <- check$hard_class | check$warn_class
    boundary_reason_hist[[iter]] <- Map(c, check$hard_reason, check$warn_reason)
    
    # warning only: keep fitting
    if (any(check$warn_class)) {
      warn_msg <- paste(
        sprintf(
          "class %d: %s",
          which(check$warn_class),
          vapply(check$warn_reason[check$warn_class], paste, character(1), collapse = ", ")
        ),
        collapse = " | "
      )
      logf(1, "[EM %03d] Warning detected, continue fitting.\n", iter)
      logf(1, "         Warning: %s\n", warn_msg)
    }
    
    # warning only: keep fitting
    if (any(check$warn_class)) {
      warn_msg <- paste(
        sprintf(
          "class %d: %s",
          which(check$warn_class),
          vapply(check$warn_reason[check$warn_class], paste, character(1), collapse = ", ")
        ),
        collapse = " | "
      )
      logf(1, "[EM %03d] Warning detected.\n", iter)
      logf(1, "         Warning: %s\n", warn_msg)
    }
    
    # hard stop: return previous valid iterate, but keep current active set
    if (check$action == "boundary_stop") {
      flagged <- which(boundary_class_hist[[iter]])
      msg_parts <- c(
        sprintf("class %d: %s", flagged,
                vapply(boundary_reason_hist[[iter]][flagged], paste, character(1), collapse = ", ")),
        if (check$jump_flag) paste0("abnormal_ll_jump=", format(delta_ll, scientific = TRUE, digits = 3))
      )
      msg_all <- paste(msg_parts, collapse = " | ")
      
      logf(1, "[EM %03d] Hard failure detected. Stop fitting.\n", iter)
      if (nzchar(msg_all)) logf(1, "         Reason: %s\n", msg_all)
      logf(1, "         Current ll=%.6f  Δll=%+.3e  minNk=%.1f maxNk=%.1f\n",
           ll_new, delta_ll, minNk, maxNk)
      logf(2, "         LCM iters: %s\n", paste(iter_k, collapse = ", "))
      
      
      # Diagnostic only: current responsibilities may be unavailable at a boundary.
      Tau_new <- tryCatch(
        update_tau(Y = Y, Xi = Xi, Zi = Zi, params = params,
                   pi_ik = pi_ik, C = C, cov_pred = cov_pred,
                   include_const = TRUE)$Tau,
        error = function(e) NULL
      )
      
      boundary_info <- list(
        stop_iter     = iter,
        ll_current    = ll_new,
        ll_prev       = ll_prev,
        delta_ll      = delta_ll,
        minNk         = minNk,
        maxNk         = maxNk,
        iter_k        = iter_k,
        sigma2        = params$sigma2,
        class_flag    = boundary_class_hist[[iter]],
        class_reason  = boundary_reason_hist[[iter]],
        hard_class    = check$hard_class,
        hard_reason   = check$hard_reason,
        warn_class    = check$warn_class,
        warn_reason   = check$warn_reason,
        jump_flag     = check$jump_flag,
        act_problem   = active_list,
        params_problem = params,
        Tau_problem    = Tau_new
      )
      
      last_valid_iter <- iter - 1L
      valid <- seq_len(last_valid_iter)
      
      return(list(
        covariate_scaling = lcm_design$covariate_scaling,
        parameter_scale = "standardized", active_scale = "standardized",
        active = NULL,
             
        params = params_old,         # previous valid iterate
        Tau    = Tau_old,            # previous valid responsibilities
        act = active_list,
        act_flag = "problem_iter",
        params_flag = "previous_valid_iter",
        
        # diagnostic only
        params_problem = params,
        Tau_problem    = Tau_new,
        
        loglik_hist = loglik_hist[valid],
        lcm_iter_hist = lcm_iter_hist[valid, , drop = FALSE],
        penalty_total_hist = if (penalty && last_valid_iter > 0L) penalty_total_hist[valid] else NULL,
        loglik_pen_hist    = if (penalty && last_valid_iter > 0L) loglik_pen_hist[valid] else NULL,
        
        boundary_flag_hist   = boundary_flag_hist[1:iter],
        boundary_class_hist  = boundary_class_hist[1:iter],
        boundary_reason_hist = boundary_reason_hist[1:iter],
        boundary_info = boundary_info,
        
        status = "boundary_stop",
        converged = FALSE, 
        stop_reason = "boundary_stop",
        init   = init,
        iter   = last_valid_iter
      ))
    }
    #-----------

    
 #   loglik_hist[iter] <- ll_new
    # ----  concise per-iteration report: observed ll + Δll + Nk info ----
    if (penalty) {
      # ll0 is unpenalized. With a positive penalty, print the first gain as NA.
      improv_print <- if (iter == 1L && all(Lambda == 0)) delta_ll else check$delta_obj
      logf(1, "[EM %03d] ll=%.6f  obj=%.6f  Δobj=%+.3e  minNk=%.1f maxNk=%.1f\n",
           iter, ll_new, obj_new, improv_print, minNk, maxNk)
    } else {
      logf(1, "[EM %03d] ll=%.6f  Δll=%+.3e  minNk=%.1f maxNk=%.1f\n",
           iter, ll_new, delta_ll, minNk, maxNk)
    }
    logf(2, "         LCM iters: %s\n", paste(iter_k, collapse = ", "))
    
    
    if (check$objective_decreased) {
      label <- if (penalty) "Penalized objective" else "Observed log-likelihood"
      warning(sprintf("[Iter %d] %s decreased by %.3e.", iter, label, check$delta_obj))
    }
    if (check$action == "converged") {
      status <- "converged"
      logf(1, "Converged at iter %d: %s = %.3e\n", iter,
           if (penalty) "Δobj" else "Δℓ", check$delta_obj)
      break
    }
    if (check$action == "stalled") {
      status <- "stalled"
      stall_info <- check$stall_info
      logf(1, "[EM %03d] Near-boundary stall in class %s. Returning current fit.\n",
           iter, paste(stall_info$classes, collapse = ", "))
      break
    }
    ll_prev  <- ll_new          
  }
  
  if (status == "max_iter") logf(1, "Reached max_iter without meeting tol.\n")
  Tau_final <- update_tau(
    Y = Y,
    Xi = Xi,
    Zi = Zi,
    params = params,
    
    pi_ik = if (use_covariates) {
      update_pi_ik(X_class, params$gate)
    } else {
      NULL
    },
    
    C = C,
    cov_pred = cov_pred,
    include_const = TRUE
  )$Tau
  
  if(use_covariates){pi_hat_tau <- colMeans(Tau_final)} else {pi_hat_tau <- NULL}
  
  # All returned quantities refer to the last completed EM iteration.
  loglik_hist   <- loglik_hist[seq_len(iter)]
  lcm_iter_hist <- lcm_iter_hist[seq_len(iter), , drop = FALSE]
  if (penalty) {
    penalty_total_hist <- penalty_total_hist[seq_len(iter)]
    loglik_pen_hist    <- loglik_pen_hist[seq_len(iter)]
  }
  
  list(
    covariate_scaling = lcm_design$covariate_scaling,
    parameter_scale = "standardized", active_scale = "standardized",
    params = params,
    Tau    = Tau_final,
    pi_hat_tau = pi_hat_tau,
    loglik_hist   = loglik_hist,
    lcm_iter_hist = lcm_iter_hist,
    penalty_total_hist = if (penalty) penalty_total_hist else NULL,   
    loglik_pen_hist    = if (penalty) loglik_pen_hist else NULL, 
    active  = active_list,
    status = status, converged = status == "converged",
    stop_reason = if (status == "stalled") "repeated_inner_limit_near_boundary" else status,
    stall_info = stall_info,
    init   = init,
    iter   = iter
  )
}
