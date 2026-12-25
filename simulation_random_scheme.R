################### Simulation under a randomization scheme ####################
library(dplyr)

################################################################################
# GENERATE POTENTIAL OUTCOMES DATA 
################################################################################

# Generate I strata, each with 4 IV "dose" entries (Z matrix: I x 4)
gen_IV_dose = function(I) {
  
  # 8 possible IV configurations
  configs <- matrix(
    c(
    1, 0, 21, 20, 
    0, 1, 21, 20,
    1, 0, 20, 21,
    0, 1, 20, 21,
    21, 20, 1, 0,
    20, 21, 1, 0,
    21, 20, 0, 1,
    20, 21, 0, 1
    ), 
  ncol = 4, byrow = TRUE
  )
  
  # Sample I vectors with equal probability
  samples <- configs[sample(1:8, I, replace = TRUE), ]
  return(samples)
}

# Map IV dose codes to treatment shorthand 
gen_Za = function(Z) {
  Z_a = case_when(Z == 0 ~ 0, 
                  Z == 1 ~ 1, 
                  Z == 21 ~ 0.5, 
                  Z == 20 ~ 0.5) 
  
  return(Z_a)
}

gen_Zb = function(Z) {
  Z_b = case_when(Z == 0 ~ 0.5, 
                  Z == 1 ~ 0.5, 
                  Z == 21 ~ 1, 
                  Z == 20 ~ 0) 
  
  return(Z_b)
}

# Generate compliance status for all 4I units 
gen_compliance = function(p = 0.3, n = 100) {
  
  # Generate probabilities of compliance status
  probs <- c(p/2, p/2, rep((1-p)/5, 5)) # p: proportion of switchers
  
  # Generate multinomial samples 
  samples <- rmultinom(n = n, size = 1, prob = probs)
  
  # Convert to category labels (1-7)
  categories <- apply(samples, 2, function(x) which(x == 1)) 
  
  # Randomly sample compliance status from the said probabilities
  return(categories - 1) # # categories 1..7 -> convert to 0..6; 0/1 are the two switcher types
}

# Generate compliance status for all units such that each strata contains exactly 2 switchers
gen_compliance_unbiased <- function(I) { 
  result <- vector("numeric", length = I * 4)
  
  for (i in 1:I) {
    group_idx <- ((i - 1) * 4 + 1):(i * 4)
    
    # Randomly shuffle indices within the group
    shuffled_idx <- sample(group_idx)
    
    # Assign c(0,1) randomly to two units
    result[shuffled_idx[1:2]] <- sample(c(0,1))
    
    # Assign values randomly from {2,3,4,5,6} to the other two units
    result[shuffled_idx[3:4]] <- sample(2:6, size = 2, replace = TRUE)
  }
  
  return(result)
}

# Generate potential treatments received for each unit
gen_poten_trt_indi = function(S_ij) {
  # Compliance status: 
  if (S_ij == 0) { # switcher: NT-CO
    d_Ta = 0
    d_Ca = 0
    d_Tb = 1
    d_Cb = 0
  } else if (S_ij == 1) { # switcher: AT-CO
    d_Ta = 1
    d_Ca = 1
    d_Tb = 1
    d_Cb = 0
  } else if (S_ij == 2) { # ACO
    d_Ta = 1
    d_Ca = 0
    d_Tb = 1
    d_Cb = 0
  } else if (S_ij == 3) { # AT-NT
    d_Ta = 1
    d_Ca = 1
    d_Tb = 0
    d_Cb = 0
  } else if (S_ij == 4) { # ATT
    d_Ta = 1
    d_Ca = 1
    d_Tb = 1
    d_Cb = 1
  } else if (S_ij == 5) { # NT-AT
    d_Ta = 0
    d_Ca = 0
    d_Tb = 1
    d_Cb = 1
  } else { # ANT
    d_Ta = 0
    d_Ca = 0
    d_Tb = 0
    d_Cb = 0
  }
  return(c(d_Ta, d_Ca, d_Tb, d_Cb))
}

# Generate potential outcomes under treatment received 
gen_poten_out_agn_indi <- function(S,
                                   dist_type = "normal",
                                   switcher.constant.effect = NULL,
                                   cauchy_loc = 0,
                                   cauchy_scale = 1,
                                   norm_mean = 0,
                                   norm_sd = 1,
                                   unif_min = -1,
                                   unif_max = 1,
                                   exp_rate = 1) {
  
  n <- length(S)
  tau <- numeric(n)
  
  idx_01 <- which(S == 0 | S == 1) # switcher
  idx_2  <- which(S == 2) # ACO
  idx_else <- which(!(S %in% c(0, 1, 2)))
  
  # Set switcher effect
  if (is.numeric(switcher.constant.effect)) {
    tau[idx_01] <- switcher.constant.effect
  } else {
    if (dist_type == "cauchy") {
      tau[idx_01] <- rcauchy(length(idx_01), location = cauchy_loc, scale = cauchy_scale)
    } else if (dist_type == "normal") {
      tau[idx_01] <- rnorm(length(idx_01), mean = norm_mean, sd = norm_sd)
    } else if (dist_type == "uniform") {
      tau[idx_01] <- runif(length(idx_01), min = unif_min, max = unif_max)
    } else if (dist_type == "exp") {
      tau[idx_01] <- rexp(length(idx_01), rate = exp_rate)
    } else {
      stop("Invalid dist_type. Choose from 'exponential', 'normal', or 'uniform'.")
    }
  }
  
  ## conservative setting ##
  # ACO effect
  tau[idx_2] <- rnorm(length(idx_2), mean = 0.01, sd = 0.01)
  # Other strata
  tau[idx_else] <- rnorm(length(idx_else), mean = 0, sd = 0)
  r_d0 = rnorm(n = n, mean = 0, sd = 0.01)
  
  r_d1 = r_d0 + tau
  
  return(data.frame(r_d1 = r_d1, r_d0 = r_d0))
}

# Generate potential outcomes under four IV doses for each unit
gen_poten_out_enc_indi = function(Sij, r_d1, r_d0) {
  r_Ta = case_when(Sij == 0 ~ r_d0, # switcher: NT-CO
                   Sij == 1 ~ r_d1, # switcher: AT-CO
                   Sij == 2 ~ r_d1, # ACO
                   Sij == 3 ~ r_d1, # AT-NT
                   Sij == 4 ~ r_d1, # AAT
                   Sij == 5 ~ r_d0, # NT-AT
                   Sij == 6 ~ r_d0) # ANT
  
  r_Ca = case_when(Sij == 0 ~ r_d0, # switcher: NT-CO
                   Sij == 1 ~ r_d1, # switcher: AT-CO
                   Sij == 2 ~ r_d0, # ACO
                   Sij == 3 ~ r_d1, # AT-NT
                   Sij == 4 ~ r_d1, # AAT
                   Sij == 5 ~ r_d0, # NT-AT
                   Sij == 6 ~ r_d0) # ANT
  
  r_Tb = case_when(Sij == 0 ~ r_d1, # switcher: NT-CO
                   Sij == 1 ~ r_d1, # switcher: AT-CO
                   Sij == 2 ~ r_d1, # ACO
                   Sij == 3 ~ r_d0, # AT-NT
                   Sij == 4 ~ r_d1, # AAT
                   Sij == 5 ~ r_d1, # NT-AT
                   Sij == 6 ~ r_d0) # ANT
  
  r_Cb = case_when(Sij == 0 ~ r_d0, # switcher: NT-CO
                   Sij == 1 ~ r_d0, # switcher: AT-CO
                   Sij == 2 ~ r_d0, # ACO
                   Sij == 3 ~ r_d0, # AT-NT
                   Sij == 4 ~ r_d1, # AAT
                   Sij == 5 ~ r_d1, # NT-AT
                   Sij == 6 ~ r_d0) # ANT
  
  return(c(r_Ta, r_Ca, r_Tb, r_Cb))
}

# Compute compliance rate in each group
calc_compl_rate = function(S) {
  n = length(S)
  a.compliers = sum(S == 2)
  b.compliers = sum(S == 2|S == 1|S == 0)
  iota.a = a.compliers / n
  iota.b = b.compliers / n
  return(data.frame(a.compliance.rate = iota.a, b.compliance.rate = iota.b))
}

################################################################################
# GENERATE OBSERVED OUTCOMES DATA 
################################################################################

# Generate observed treatment vector for all units
gen_obs_trt = function(Z, d_mat) {
  Z_vec <- as.vector(t(Z))  # Vectorize Z row-wise
  D_vec <- ifelse(Z_vec == 1,  d_mat[, "d_Ta"],
                  ifelse(Z_vec == 0,  d_mat[, "d_Ca"],
                         ifelse(Z_vec == 21, d_mat[, "d_Tb"],
                                ifelse(Z_vec == 20, d_mat[, "d_Cb"], NA))))
  return(D_vec)
}

# Generate observed outcome vector for all units
gen_obs_outcome = function(Z, r_Z) {
  Z_vec <- as.vector(t(Z)) # Vectorize Z row-wise
  R_vec <- ifelse(Z_vec == 1,  r_Z[, "r_Ta"],
                  ifelse(Z_vec == 0,  r_Z[, "r_Ca"],
                         ifelse(Z_vec == 21, r_Z[, "r_Tb"],
                                ifelse(Z_vec == 20, r_Z[, "r_Cb"], NA))))
  return(R_vec)
}

################################################################################
# ESTIMAND: SW-SATE
################################################################################

SW_SATE = function(d_mat, r_Z) {
  r_Ta = r_Z[ ,1]
  r_Ca = r_Z[ ,2]
  r_Tb = r_Z[ ,3]
  r_Cb = r_Z[ ,4]
  
  d_Ta = d_mat[ ,1]
  d_Ca = d_mat[ ,2]
  d_Tb = d_mat[ ,3]
  d_Cb = d_mat[ ,4]
  
  lambda = sum((r_Tb - r_Cb)- (r_Ta-r_Ca)) / sum((d_Tb - d_Cb)- (d_Ta-d_Ca))
  return(lambda)
}

################################################################################
# COMPUTE ESTIMATES BASED ON OBSERVED DATA
################################################################################
# Compute the test statistic
compute_test_stat = function(Za_mat, Zb_mat, lambda0, R, D) {
  Za_vec <- as.vector(t(Za_mat)) 
  Zb_vec <- as.vector(t(Zb_mat)) 
  test.stat = sum(Zb_vec*(R - lambda0*D) - (1-Zb_vec)*(R - lambda0*D) - 
                    ( Za_vec*(R - lambda0*D) - (1-Za_vec)*(R - lambda0*D)))/(length(D))
  return(test.stat)
}

# Variance of the test statistic
true_var = function(r_Z, d_mat, lambda0) {
  
  I = nrow(r_Z)/4
  
  var_Vi_a <- sapply(split(1:nrow(r_Z), ceiling((1:nrow(r_Z))/4)), function(idx) { 
    mat = r_Z[idx, ] - lambda0 * d_mat[idx, ]
    
    ((mat[1, 1]-mat[2,2])^2 + (mat[2, 1]-mat[1,2])^2 + (mat[3, 1]-mat[4,2])^2 + 
        (mat[4, 1]-mat[3,2])^2)/4 - (mean(mat[, 1]-mat[,2]))^2
  })
  
  var_Vi_b <- sapply(split(1:nrow(r_Z), ceiling((1:nrow(r_Z))/4)), function(idx) {
    mat = r_Z[idx, ] - lambda0 * d_mat[idx, ]
    ((mat[1, 3]-mat[2,4])^2 + (mat[2, 3]-mat[1,4])^2 + (mat[3, 3]-mat[4,4])^2 + 
        (mat[4, 3]-mat[3,4])^2)/4 - (mean(mat[, 3]-mat[,4]))^2
  })
  
  Cov_Vi_ab <- sapply(split(1:nrow(r_Z), ceiling((1:nrow(r_Z))/4)), function(idx) {
    mat = r_Z[idx, ] - lambda0 * d_mat[idx, ]
    ((mat[1, 1]-mat[2,2])*(mat[3, 3]-mat[4,4]) + (mat[1, 1]-mat[2,2])*(mat[4, 3]-mat[3,4]) + 
        (mat[2, 1]-mat[1,2])*(mat[3, 3]-mat[4,4]) + (mat[2, 1]-mat[1,2])*(mat[4, 3]-mat[3,4]) + 
        (mat[2, 3]-mat[1,4])*(mat[3, 1]-mat[4,2]) + (mat[2, 3]-mat[1,4])*(mat[4, 1]-mat[3,2]) +
        (mat[1, 3]-mat[2,4])*(mat[3, 1]-mat[4,2]) + (mat[1, 3]-mat[2,4])*(mat[4, 1]-mat[3,2])   
    )/8 - mean(mat[, 1]-mat[,2])*mean(mat[, 3]-mat[,4])
  })
  
  var_T = sum(var_Vi_a + var_Vi_b - 2*Cov_Vi_ab)/(16*(I^2))
  return(var_T)
}

# Difference between the sample variance expectation and the true variance 
true_var_diff = function(r_Z, d_mat, lambda0) {
  I = nrow(r_Z)/4
  
  E_Vi <- sapply(split(1:nrow(r_Z), ceiling((1:nrow(r_Z))/4)), function(idx) { 
    mat = r_Z[idx, ] - lambda0 * d_mat[idx, ]
    mean(mat[, 3]-mat[,4]) - mean(mat[, 1]-mat[,2])
  })
  
  diff = sum( (E_Vi -mean(E_Vi))^2 )/(16*I*(I-1))

  return(diff)
}

# Estimate the standard deviation of the test statistic 
sd_est = function(Za_mat, Zb_mat, lambda0, R_vec, D_vec) {
  I = nrow(Za_mat)
  Za_vec <- as.vector(t(Za_mat)) 
  Zb_vec <- as.vector(t(Zb_mat)) 
  mat <- cbind(Za_vec, Zb_vec, R_vec, D_vec)
  
  Vi_a <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    sum((2*mat[idx, "Za_vec"]-1) * (mat[idx, "R_vec"] - lambda0* mat[idx, "D_vec"]))
  })
  
  Vi_b <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    sum((2*mat[idx, "Zb_vec"]-1) * (mat[idx, "R_vec"] - lambda0* mat[idx, "D_vec"]))
  })
  
  Vi = Vi_b - Vi_a
  S_square = sum((Vi - mean(Vi))^2)/(16*I*(I-1))
  sd_est = sqrt(S_square)
  
  return(sd_est)
}

# Check the level of a test
check_test_level = function(Za_mat, Zb_mat, R, D, alpha, lambda) {
  test.stat = compute_test_stat(Za_mat, Zb_mat, lambda, R, D)
  sd_est = sd_est(Za_mat, Zb_mat, lambda, R, D)
  z = qnorm(1 - alpha / 2)
  return(as.numeric(abs(test.stat) >= z * sd_est)) # 1: reject the null hypothesis; 0: accept
}

# Compute the confidence interval of lambda by inverting the test via bisection
invert_test_CI_bisect <- function(
    Za_mat, Zb_mat, R, D,
    alpha = 0.05,
    lambda_lower = -10, 
    lambda_upper = 10, 
    tol = 1e-4, 
    max_iter = 500, step = 0.01) {
  
  test_fn <- function(lambda0) {
    check_test_level(Za_mat, Zb_mat, R, D, alpha, lambda0) 
  }
  
  # Optional: validate monotonicity by checking test behavior on grid
  validate_monotonic <- function() {
    lambda_grid <- seq(lambda_lower, lambda_upper, by = step)
    test_vals <- sapply(lambda_grid, test_fn)
    rle_vals <- rle(test_vals)
    num_accept_regions <- sum(rle_vals$values == 0)
    return(list(num_accept_regions = num_accept_regions,
                has_accept = any(test_vals == 0)))
  }
  
  # Internal bisection search
  find_bound <- function(lo, hi, direction = c("lower", "upper")) {
    direction <- match.arg(direction)
    iter <- 0
   
    while ((hi - lo) > tol ) {
      mid <- (lo + hi) / 2
      reject <- test_fn(mid) == 1
      if (direction == "lower") {
        if (reject) lo <- mid else hi <- mid
      } else {
        if (reject) hi <- mid else lo <- mid
      }
      iter <- iter + 1
    }
    
    if (iter >= max_iter) warning("Bisection did not fully converge within max_iter.")
    return((lo + hi) / 2)
  }
  
  # Run monotonicity check
  check_result <- validate_monotonic()
  
  # CI endpoints
  if (!check_result$has_accept) {
    warning("Test rejects for all lambda in range; CI is empty.")
    lambda_L <- NA
    lambda_U <- NA
  } else if (check_result$num_accept_regions > 1) {
    warning("Test acceptance region is not contiguous — CI may not be valid.")
    lambda_L <- NA
    lambda_U <- NA
  } else {
    lambda_L <- find_bound(lambda_lower, lambda_upper, "lower")
    lambda_U <- find_bound(lambda_lower, lambda_upper, "upper")
  }
  
  return(c(lower = lambda_L, upper = lambda_U))
}

invert_test_CI <- function(
    Za_mat, Zb_mat, R, D,
    alpha = 0.05,
    lambda_lower = -10, 
    lambda_upper = 10, 
    step = 0.01) {
  
  test_fn <- function(lambda0) {
    check_test_level(Za_mat, Zb_mat, R, D, alpha, lambda0) 
  }
  
  lambda_grid <- seq(lambda_lower, lambda_upper, by = step)
  test_vals <- sapply(lambda_grid, test_fn)
  rle_vals <- rle(test_vals)
  num_accept_regions <- sum(rle_vals$values == 0)
  
  # Find accepted region
  accept_indices <- which(test_vals == 0)
  has_accept = any(test_vals == 0)
  
  # Error handling
  if (length(accept_indices) == 0) {
    warning("Test rejects for all lambda values; CI is empty.")
    return(c(lower = NA, upper = NA))
  } else if (num_accept_regions > 1) {
    warning("Test acceptance region is not contiguous — CI may not be valid.")
    return(c(lower = NA, upper = NA))
  }
  
  CI_lower <- lambda_grid[min(accept_indices)]
  CI_upper <- lambda_grid[max(accept_indices)]
  
  return(c(lower = CI_lower, upper = CI_upper))
}


################################################################################
# PERFORM SIMULATION 
################################################################################

# Write a function that performs one iteration of the simulation
one_iter = function(I, p, conservative = TRUE, switcher.constant.effect = FALSE, 
                    dist_type = "cauchy",
                    cauchy_loc = 0,
                    cauchy_scale = 1,
                    norm_mean = 0,
                    norm_sd = 1,
                    unif_min = -1,
                    unif_max = 1,
                    exp_rate = 1,
                    alpha = 0.05,
                    step = 0.001) {
  
  # Generate potential outcomes data
  Z = gen_IV_dose(I) # IV assignment matrix
 
  if(conservative == TRUE){
    S = gen_compliance(p = p, 4*I)
  }else{
    S = gen_compliance_unbiased(I)
  }
  compliance.rate = calc_compl_rate(S)
  
  # Potential treatment received under 4 possible IV doses: N by 4 matrix
  d_list <- lapply(S, function(s) gen_poten_trt_indi(s)) 
  d_mat <- do.call(rbind, d_list) 
  colnames(d_mat) <- c("d_Ta", "d_Ca", "d_Tb", "d_Cb")
  
  # Potential outcomes under 2 possible treatment received: an N × 2 matrix with columns r_d1 and r_d0
  r_d <- gen_poten_out_agn_indi(S,
                                dist_type = dist_type,
                                switcher.constant.effect = ifelse(conservative == TRUE, FALSE, switcher.constant.effect),
                                cauchy_loc = cauchy_loc,
                                cauchy_scale = cauchy_scale,
                                norm_mean = norm_mean,
                                norm_sd = norm_sd,
                                unif_min = unif_min,
                                unif_max = unif_max,
                                exp_rate = exp_rate)
  
  # Potential outcomes under 4 IV doses: an N × 4 matrix with columns r_Ta, r_Ca, r_Tb, r_Cb
  r_Z <- mapply(
    function(s, r_d1, r_d0) gen_poten_out_enc_indi(s, r_d1, r_d0),
    S,
    r_d[, "r_d1"],
    r_d[, "r_d0"]
  )
  
  r_Z <- t(r_Z) # Transpose so each row corresponds to one individual
  colnames(r_Z) <- c("r_Ta", "r_Ca", "r_Tb", "r_Cb")
  
  # Generate observed data
  Za_mat <- t(apply(Z, 1, gen_Za)) # Treatment shorthands matrix 
  Zb_mat <- t(apply(Z, 1, gen_Zb))
  colnames(Za_mat) <- paste0("Za_", c(11,12,21,22))
  colnames(Zb_mat) <- paste0("Zb_", c(11,12,21,22))
  D_vec = gen_obs_trt(Z, d_mat)
  R_vec = gen_obs_outcome(Z, r_Z)
  
  # Compute estimands based on potential outcomes data
  lambda = SW_SATE(d_mat, r_Z)
  
  # Test level
  reject.true.null = check_test_level(Za_mat, Zb_mat, R_vec, D_vec, alpha, lambda) 
  
  # Test power
  reject.zero.null = check_test_level(Za_mat, Zb_mat, R_vec, D_vec, alpha, lambda=0) 
  
  # True variance of test stat
  true_sd_true_lambda0 = sqrt(true_var(r_Z, d_mat, lambda0 = lambda)) 
  true_sd_zero_lambda0 = sqrt(true_var(r_Z, d_mat, lambda0 = 0))
  
  # Estimated variance of test stat
  est_sd_true_lambda0 = sd_est(Za_mat, Zb_mat, lambda, R_vec, D_vec) 
  est_sd_zero_lambda0 = sd_est(Za_mat, Zb_mat, 0, R_vec, D_vec) 
  
  var_diff_true_lambda0 = true_var_diff(r_Z, d_mat, lambda0 = lambda)
  var_diff_zero_lambda0 = true_var_diff(r_Z, d_mat, lambda0 = 0)
  
  CI = invert_test_CI(
    Za_mat = Za_mat, Zb_mat = Zb_mat, R = R_vec, D=D_vec,
    alpha = alpha,
    lambda_lower = lambda - 5, 
    lambda_upper = lambda + 5, 
    step = step
  )
  
  return(data.frame(
    I = I,
    p = p,
    conservative = conservative,
    dist_type = dist_type,
    switcher.tau.mean = cauchy_loc,
    reject.true.null=reject.true.null, 
    reject.zero.null=reject.zero.null, 
    a.compliance.rate=compliance.rate[1],
    b.compliance.rate=compliance.rate[2],
    lambda = lambda,
    CI.lower = CI[1],
    CI.upper = CI[2],
    var_diff_true_lambda0_percent = 100*var_diff_true_lambda0,
    var_diff_zero_lambda0_percent = 100*var_diff_zero_lambda0,
    true_sd_true_lambda0_percent = 100*true_sd_true_lambda0,
    est_sd_true_lambda0_percent = 100*est_sd_true_lambda0,
    true_sd_zero_lambda0_percent = 100*true_sd_zero_lambda0,
    est_sd_zero_lambda0_percent = 100*est_sd_zero_lambda0))
}

# Perform simulation for a combination of different parameter values
I = c(100, 500, 1000)
p = c(0.3, 0.5, 0.7)
conservative = c(TRUE, FALSE) 
dist_type = c("exp","normal", "uniform")
switcher.tau.mean = c(0, 0.25, 0.5, 1)

params = expand.grid(I = I, p = p, conservative = conservative, 
                     dist_type = dist_type, switcher.tau.mean = switcher.tau.mean)

params$switcher.constant.effect = ifelse(params$conservative==TRUE, 
                                         NA, 
                                         params$switcher.tau.mean)


# Perform simulation study for a combination of parameter values
perform_sim = function(params, sim.times, alpha = 0.05, step = 0.001, norm_sd = 1) {
  I = params[[1]]
  p = params[[2]]
  conservative = params[[3]]
  dist_type = params[[4]]
  switcher.tau.mean = params[[5]]
  switcher.constant.effect = params[[6]]
  sim.results = replicate(n = sim.times, one_iter(I, p = p, conservative = conservative, 
                                                  switcher.constant.effect = switcher.constant.effect, 
                                                  dist_type = dist_type,
                                                  cauchy_loc = switcher.tau.mean, 
                                                  cauchy_scale = 2, 
                                                  norm_mean = switcher.tau.mean,
                                                  norm_sd = norm_sd,
                                                  unif_min = switcher.tau.mean-sqrt(12)/2,
                                                  unif_max = switcher.tau.mean+sqrt(12)/2, 
                                                  exp_rate = 1/switcher.tau.mean,
                                                  alpha = alpha,
                                                  step = step), simplify = FALSE)
  
  results = do.call(rbind, sim.results)
  print(paste("I: ", I, "; p: ", p, "; conservative: ", conservative, "; dist_type: ", dist_type, "; switcher.tau.mean: ", switcher.tau.mean))
  return(results)
}


# Cluster task ID. Guarded so that source()ing this file from
# PLCO_study_analysis.R loads the functions without running the simulation.
if (sys.nframe() == 0) {
  touse <- as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID'))
  set.seed(touse)

  param_list = split(params, seq(nrow(params)))
  sim.res = lapply(param_list, perform_sim, sim.times = 1, alpha = 0.05, step = 0.001)
  sim_df <- do.call(rbind, sim.res)

  write.csv(sim_df, file=paste0('sim_', touse, ".csv"),
            row.names = FALSE)
}


