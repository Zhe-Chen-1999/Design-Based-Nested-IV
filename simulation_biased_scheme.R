########### Simulation under the partly biased randomization scheme ############
library(dplyr)

################################################################################
# Generate pairs of treatment pairs for I strata
gen_treatment = function(I) {
  
  # Define 8 specific configurations 
  configs <- matrix(c(
    1, 0, 1, 0, 
    0, 1, 1, 0,
    1, 0, 0, 1,
    0, 1, 0, 1
  ), ncol = 4, byrow = TRUE)
  
  # Sample I vectors with equal probability
  samples <- configs[sample(1:4, I, replace = TRUE), ]
  return(samples)
}

# Generate pairs of IV versions for I strata
gen_IV_version = function(I, treatment, r_Z, d_mat, lambda0 = 0, Gamma = 1.2,
                          submodel = 1) {

  Z = as.vector(t(treatment))
  mat <- cbind(Z, r_Z, d_mat)
  
  dif_dif_i_1b <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    idx_b = idx[1:2]
    diff_b = sum( mat[idx_b, "Z"] * (mat[idx_b, "r_Tb"] - lambda0* mat[idx_b, "d_Tb"]) 
                  - (1-mat[idx_b, "Z"]) * (mat[idx_b, "r_Cb"] - lambda0* mat[idx_b, "d_Cb"]))
    idx_a = idx[3:4]
    diff_a = sum( mat[idx_a, "Z"] * (mat[idx_a, "r_Ta"] - lambda0* mat[idx_a, "d_Ta"]) 
                  - (1-mat[idx_a, "Z"]) * (mat[idx_a, "r_Ca"] - lambda0* mat[idx_a, "d_Ca"]))
    diff_b - diff_a
  })
  
  dif_dif_i_1a <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    idx_b = idx[3:4]
    diff_b = sum( mat[idx_b, "Z"] * (mat[idx_b, "r_Tb"] - lambda0* mat[idx_b, "d_Tb"]) 
                  - (1-mat[idx_b, "Z"]) * (mat[idx_b, "r_Cb"] - lambda0* mat[idx_b, "d_Cb"]))
    idx_a = idx[1:2]
    diff_a = sum( mat[idx_a, "Z"] * (mat[idx_a, "r_Ta"] - lambda0* mat[idx_a, "d_Ta"]) 
                  - (1-mat[idx_a, "Z"]) * (mat[idx_a, "r_Ca"] - lambda0* mat[idx_a, "d_Ca"]))
    diff_b - diff_a
  })
  
  # Submodel I: pi_i ~ Unif[1/2, Gamma/(Gamma+1)];  Submodel II: pi_i = Gamma/(Gamma+1)
  pi = if (submodel == 1) runif(n = I, min = 0.5, max = Gamma / (Gamma + 1)) else
                          rep(Gamma / (Gamma + 1), I)
  
  A = c() 
  
  for(i in 1:I){
    A[i] = ifelse( dif_dif_i_1a[i] > dif_dif_i_1b[i], 
                   rbinom(n = 1, size = 1, prob = pi[i]), 
                   rbinom(n = 1, size = 1, prob = 1-pi[i]))
  }
  
  return(A)
}

# Generate IV doses for I strata
gen_IV_dose = function(A, treatment){
  for (i in 1:length(A)) {
    if (A[i] == 1) {
      # If A[i] = 1, modify columns 3:4 of row i
      treatment[i, 3:4][treatment[i, 3:4] == 1] <- 21
      treatment[i, 3:4][treatment[i, 3:4] == 0] <- 20
    } else if (A[i] == 0) {
      # If A[i] = 0, modify columns 1:2 of row i
      treatment[i, 1:2][treatment[i, 1:2] == 1] <- 21
      treatment[i, 1:2][treatment[i, 1:2] == 0] <- 20
    }
  }
  return(treatment)
}

# Generate treatment shorthand for each individual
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

# Write a function that generates compliance status for all n = 4I units 
gen_compliance = function(p = 0.3, n = 100) {
  
  # Generate probabilities of compliance status
  probs <- c(p/2, p/2, rep((1-p)/5, 5)) # p: proportion of switchers
  
  # Generate multinomial samples 
  samples <- rmultinom(n = n, size = 1, prob = probs)
  
  # Convert to category labels 
  categories <- apply(samples, 2, function(x) which(x == 1)) 
  
  # Randomly sample compliance status from the said probabilities
  return(categories - 1) 
}


# Fixed strata: one pair of switchers and one pair of always-compliers per stratum
gen_compliance_fixed_pairs = function(I) {
  S <- matrix(2L, nrow = I, ncol = 4)
  for (i in 1:I) {
    j <- if (runif(1) < 0.5) 1:2 else 3:4
    S[i, j] <- sample(c(0, 1))
  }
  return(as.vector(t(S)))
}

# Write a function that generates potential treatments received for each unit
gen_poten_trt_indi = function(S_ij) {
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

gen_poten_out_agn_indi <- function(S,
                                   dist_type = "normal",
                                   switcher.constant.effect = NULL,
                                   aco.constant.effect = NULL,
                                   r_d0_sd = 1,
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
  
  # ACO effect
  if (is.numeric(aco.constant.effect)) {
    tau[idx_2] <- aco.constant.effect
  } else {
    tau[idx_2] <- rnorm(length(idx_2), mean = 0.5, sd = 1)
  }
  
  # Other strata
  tau[idx_else] <- rnorm(length(idx_else), mean = 0.1, sd = 1)
  
  r_d0 = rnorm(n = n, mean = 0, sd = r_d0_sd)
  r_d1 = r_d0 + tau
  
  return(data.frame(r_d1 = r_d1, r_d0 = r_d0))
}

# Generate potential outcome under IV dose for each individual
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

# Write a function that computes compliance rate in each group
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

# Write a function that generates observed treatment vector for all units
gen_obs_trt = function(Z, d_mat) {
  Z_vec <- as.vector(t(Z))  # Vectorize Z row-wise
  D_vec <- ifelse(Z_vec == 1,  d_mat[, "d_Ta"],
                  ifelse(Z_vec == 0,  d_mat[, "d_Ca"],
                         ifelse(Z_vec == 21, d_mat[, "d_Tb"],
                                ifelse(Z_vec == 20, d_mat[, "d_Cb"], NA))))
  return(D_vec)
}

# Write a function that generates observed outcome vector for all units
gen_obs_outcome = function(Z, r_Z) {
  Z_vec <- as.vector(t(Z)) # Vectorize Z row-wise
  R_vec <- ifelse(Z_vec == 1,  r_Z[, "r_Ta"],
                  ifelse(Z_vec == 0,  r_Z[, "r_Ca"],
                         ifelse(Z_vec == 21, r_Z[, "r_Tb"],
                                ifelse(Z_vec == 20, r_Z[, "r_Cb"], NA))))
  return(R_vec)
}

################################################################################
# COMPUTE ESTIMANDS BASED ON POTENTIAL OUTCOMES DATA 
################################################################################
# Write a function that computes the SW-SATE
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

# Write a function that computes the test statistic
compute_test_stat = function(Za_mat, Zb_mat, lambda0, R, D) {
  Za_vec <- as.vector(t(Za_mat)) # Vectorize Z row-wise
  Zb_vec <- as.vector(t(Zb_mat)) 
  test.stat = sum(Zb_vec*(R - lambda0*D) - (1-Zb_vec)*(R - lambda0*D) - 
                    ( Za_vec*(R - lambda0*D) - (1-Za_vec)*(R - lambda0*D)))/(length(D))
  return(test.stat)
}

# Write a function that estimates the standard deviation of the test stat  
sd_est = function(Za_mat, Zb_mat, lambda0, R_vec, D_vec) {
  I = nrow(Za_mat)
  Za_vec <- as.vector(t(Za_mat)) # Vectorize Z row-wise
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
  return(as.numeric(abs(test.stat) >= z * sd_est)) # 1: reject null hypothesis; 0: accept
}

# Test under the partly biased randomization scheme
reject_biased_test = function(I, A, treatment, lambda0, R, D, Gamma, alpha = 0.05) {
  
  trt_vec <- as.vector(t(treatment)) 
  Y = R - lambda0*D
  tau_i_hat <- sapply(split(1:length(Y), ceiling((1:length(Y))/4)), function(idx) {
    (2*A[idx[4]/4]-1) * ( (trt_vec[idx][3]-trt_vec[idx][4]) * (Y[idx][3]-Y[idx][4])
                          - (trt_vec[idx][1]-trt_vec[idx][2]) * (Y[idx][1]-Y[idx][2]) )
  })
  
  D_i = tau_i_hat - (Gamma-1)*abs(tau_i_hat)/(Gamma+1)
  D_bar = mean(D_i)
  S_square = sum((D_i - D_bar)^2)/(I*(I-1))
  sd_est = sqrt(S_square)
  z = qnorm(1 - alpha)
  return(as.numeric(D_bar >= z * sd_est)) 
}

################################################################################
# PERFORM SIMULATION 
################################################################################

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
                    Gamma = 1.2,
                    submodel = 1,
                    fixed.strata = FALSE) {
  
  treatment = gen_treatment(I) 
  
  if(fixed.strata == TRUE){
    S = gen_compliance_fixed_pairs(I)
  }else if(conservative == TRUE){
    S = gen_compliance(p = p, 4*I)
  }else{
    S = gen_compliance_unbiased(I)
  }
  
  compliance.rate = calc_compl_rate(S)
  
  # Potential treatment received under 4 possible IV doses: N by 4 matrix
  d_list <- lapply(S, function(s) gen_poten_trt_indi(s)) 
  d_mat <- do.call(rbind, d_list) 
  colnames(d_mat) <- c("d_Ta", "d_Ca", "d_Tb", "d_Cb")
  
  r_d <- gen_poten_out_agn_indi(S,
                                dist_type = dist_type,
                                switcher.constant.effect = if (fixed.strata) 0 else
                                  ifelse(conservative == TRUE, FALSE, switcher.constant.effect),
                                aco.constant.effect = if (fixed.strata) 0.5 else NULL,
                                r_d0_sd = if (fixed.strata) 0.1 else 1,
                                cauchy_loc = cauchy_loc,
                                cauchy_scale = cauchy_scale,
                                norm_mean = norm_mean,
                                norm_sd = norm_sd,
                                unif_min = unif_min,
                                unif_max = unif_max,
                                exp_rate = exp_rate)
  
  r_Z <- mapply(
    function(s, r_d1, r_d0) gen_poten_out_enc_indi(s, r_d1, r_d0),
    S,
    r_d[, "r_d1"],
    r_d[, "r_d0"]
  )
  
  r_Z <- t(r_Z) # Transpose so each row corresponds to one individual
  colnames(r_Z) <- c("r_Ta", "r_Ca", "r_Tb", "r_Cb")
  
  # Compute estimands based on potential outcomes data
  lambda = SW_SATE(d_mat, r_Z)
  
  A = gen_IV_version(I, treatment, r_Z, d_mat, lambda0 = lambda, Gamma = Gamma,
                     submodel = submodel) # Vector of length I; A = 1: The first pair is assigned to group a; A = 0: The first pair is assigned to group b
  Z = gen_IV_dose(A, treatment)  
  
  ## Generate observed data
  Za_mat <- t(apply(Z, 1, gen_Za)) # Treatment shorthands matrix 
  Zb_mat <- t(apply(Z, 1, gen_Zb))
  colnames(Za_mat) <- paste0("Za_", c(11,12,21,22))
  colnames(Zb_mat) <- paste0("Zb_", c(11,12,21,22))
  D_vec = gen_obs_trt(Z, d_mat)
  R_vec = gen_obs_outcome(Z, r_Z)
  
  reject.true.null.ran = check_test_level(Za_mat, Zb_mat, R_vec, D_vec, alpha, lambda) 
  reject.true.null.biased = reject_biased_test(I, A, treatment, lambda0 = lambda, R = R_vec, D = D_vec, Gamma = Gamma, alpha = alpha)
  
  return(data.frame(
    Gamma = Gamma,
    I = I,
    submodel = submodel,
    fixed.strata = fixed.strata,
    p = p,
    dist_type = dist_type,
    switcher.tau.mean = cauchy_loc,
    a.compliance.rate=compliance.rate[1],
    b.compliance.rate=compliance.rate[2],
    lambda = lambda,
    reject.true.null.biased=reject.true.null.biased,
    reject.true.null.ran=reject.true.null.ran
    ))
}

# Perform simulation for a combination of different parameter values
I = c(100, 500, 1000)
Gamma = seq(1.1, 2, 0.1)
conservative = TRUE
p = 0.5
dist_type = "normal"
switcher.tau.mean = 0

# The three panels of Table 3 / Table S9:
#   Panel A, Submodel I  : pi_i ~ Unif[1/2, Gamma/(Gamma+1)], compliance drawn at random
#   Panel A, Submodel II : pi_i = Gamma/(Gamma+1),            compliance drawn at random
#   Panel B              : pi_i = Gamma/(Gamma+1),            fixed strata, constant effects
panels = data.frame(submodel = c(1, 2, 2), fixed.strata = c(FALSE, FALSE, TRUE))

params = merge(
  expand.grid(I = I, p = p, conservative = conservative, dist_type = dist_type,
              switcher.tau.mean = switcher.tau.mean, Gamma = Gamma),
  panels)
params$switcher.constant.effect = ifelse(params$conservative==TRUE, NA, params$switcher.tau.mean)
params = params[, c("I","p","conservative","dist_type","switcher.tau.mean","Gamma",
                    "switcher.constant.effect","submodel","fixed.strata")]

# Write a function that performs simulation study for a combination of parameter values
perform_sim = function(params, sim.times, 
                       alpha = 0.05) {
  I = params[[1]]
  p = params[[2]]
  conservative = params[[3]]
  dist_type = params[[4]]
  switcher.tau.mean = params[[5]]
  Gamma = params[[6]]
  switcher.constant.effect = params[[7]]
  submodel = params[[8]]
  fixed.strata = params[[9]]
  sim.results = replicate(n = sim.times, one_iter(I, p = p, conservative = conservative, switcher.constant.effect = switcher.constant.effect, 
                                                  dist_type = dist_type,
                                                  cauchy_loc = switcher.tau.mean, 
                                                  cauchy_scale = 2, 
                                                  norm_mean = switcher.tau.mean,
                                                  norm_sd = 1,
                                                  unif_min = switcher.tau.mean-sqrt(12)/2,
                                                  unif_max = switcher.tau.mean+sqrt(12)/2, 
                                                  exp_rate = 1/switcher.tau.mean,
                                                  alpha = alpha,
                                                  Gamma = Gamma,
                                                  submodel = submodel,
                                                  fixed.strata = fixed.strata), simplify = FALSE)
  
  results = do.call(rbind, sim.results)
  print(paste("Gamma: ", Gamma, "I: ", I, "; p: ", p, "; dist_type: ", dist_type, "; switcher.tau.mean: ", switcher.tau.mean))
  return(results)
}


# On a cluster, one array task per replicate; otherwise all 1000 replicates here.
touse <- suppressWarnings(as.numeric(Sys.getenv('SLURM_ARRAY_TASK_ID')))
param_list = split(params, seq(nrow(params)))

if (!is.na(touse)) {
  set.seed(touse)
  sim.res = lapply(param_list, perform_sim, sim.times = 1, alpha = 0.05)
  sim_df <- do.call(rbind, sim.res)
  write.csv(sim_df, file=paste0('biased_sim_', touse, ".csv"), row.names = FALSE)
} else {
  set.seed(20261224)
  replicates = 1000
  sim.res = lapply(param_list, perform_sim, sim.times = replicates, alpha = 0.05)
  sim_df <- do.call(rbind, sim.res)
  write.csv(sim_df, file = "biased_sim.csv", row.names = FALSE)
  print(aggregate(cbind(reject.true.null.ran, reject.true.null.biased) ~
                    submodel + fixed.strata + I + Gamma, data = sim_df, FUN = mean))
}
