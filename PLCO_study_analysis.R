######################### Analysis of the PLCO Study ###########################
source("simulation_random_scheme.R")   # dplyr and invert_test_CI()
dat = read.csv("dt_matched_ordered.csv")

######################### Inference for switcher SATE #########################

Z <- matrix(dat$z, ncol = 4, byrow = TRUE)

# Generate treatment shorthand for each individual
gen_Za = function(Z) {
  Z_a = case_when(Z == "a1" ~ 1, 
                  Z =="a0" ~ 0, 
                  Z == "b1" ~ 0.5, 
                  Z == "b0" ~ 0.5) 
  
  return(Z_a)
}

gen_Zb = function(Z) {
  Z_b = case_when(Z == "a0" ~ 0.5, 
                  Z == "a1" ~ 0.5, 
                  Z == "b1" ~ 1, 
                  Z == "b0" ~ 0) 
  
  return(Z_b)
}

Za_mat <- t(apply(Z, 1, gen_Za))
Zb_mat <- t(apply(Z, 1, gen_Zb))
colnames(Za_mat) <- paste0("Za_", c(11,12,21,22))
colnames(Zb_mat) <- paste0("Zb_", c(11,12,21,22))

CI = invert_test_CI(
  Za_mat = Za_mat, Zb_mat = Zb_mat, R = dat$colo_cancer, D=dat$d,
  alpha = 0.05/3,
  lambda_lower =  -0.03, 
  lambda_upper =   0.07, 
  step = 0.0001)

D=dat$d
R = dat$colo_cancer
Za_vec <- as.vector(t(Za_mat)) 
Zb_vec <- as.vector(t(Zb_mat)) 
point.est = sum(Zb_vec*R - (1-Zb_vec)*R - ( Za_vec*R - (1-Za_vec)*R))/
  sum(Zb_vec*D - (1-Zb_vec)*D - ( Za_vec*D - (1-Za_vec)*D)) 

######################### Inference for the proportion of switchers #########################

###### helper functions ######
# Write a function that computes the test statistic
compute_test_stat_sw_prop = function(Za_mat, Zb_mat, c, D) {
  Za_vec <- as.vector(t(Za_mat)) 
  Zb_vec <- as.vector(t(Zb_mat)) 
  test.stat = sum(Zb_vec*(D) - (1-Zb_vec)*(D) - ( Za_vec*(D) - (1-Za_vec)*(D)))/(length(D)/4) - c
  return(test.stat)
}

# Write a function that estimates the standard deviation of the test stat  
sd_est_sw_prop = function(Za_mat, Zb_mat, D_vec) {
  I = nrow(Za_mat)
  Za_vec <- as.vector(t(Za_mat)) 
  Zb_vec <- as.vector(t(Zb_mat)) 
  mat <- cbind(Za_vec, Zb_vec, D_vec)
  
  Vi_a <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    sum((2*mat[idx, "Za_vec"]-1) * (mat[idx, "D_vec"]))
  })
  
  Vi_b <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    sum((2*mat[idx, "Zb_vec"]-1) * (mat[idx, "D_vec"]))
  })
  
  Vi = Vi_b - Vi_a
  S_square = sum((Vi - mean(Vi))^2)/(I*(I-1))
  sd_est = sqrt(S_square)
  
  return(sd_est)
}

# check level of the test
check_test_level_sw_prop = function(Za_mat, Zb_mat, D, alpha, c) {
  test.stat = compute_test_stat_sw_prop(Za_mat, Zb_mat, c, D)
  sd_est = sd_est_sw_prop(Za_mat, Zb_mat, D)
  z = qnorm(1 - alpha / 2)
  return(as.numeric(abs(test.stat) >= z * sd_est)) 
}

CI_sw_prop <- function(
    Za_mat, Zb_mat, D,
    alpha = 0.05,
    c_lower = -10, 
    c_upper = 10, 
    step = 0.001) {
  
  test_fn <- function(c) {
    check_test_level_sw_prop(Za_mat, Zb_mat, D, alpha, c) 
  }
  
  lambda_grid <- seq(c_lower, c_upper, by = step)
  test_vals <- sapply(lambda_grid, test_fn)
  rle_vals <- rle(test_vals)
  num_accept_regions <- sum(rle_vals$values == 0)
  
  # Find accepted values (where test does not reject)
  accept_indices <- which(test_vals == 0)
  
  # Error handling
  if (length(accept_indices) == 0) {
    warning("Test rejects for all c values; CI is empty.")
    return(c(lower = NA, upper = NA))
  } else if (num_accept_regions > 1) {
    warning("Test acceptance region is not contiguous — CI may not be valid.")
    return(c(lower = NA, upper = NA))
  }
  
  CI_lower <- lambda_grid[min(accept_indices)]
  CI_upper <- lambda_grid[max(accept_indices)]
  
  return(c(lower = CI_lower, upper = CI_upper))
}

#####################

ci.sw.prop = CI_sw_prop(
  Za_mat = Za_mat, Zb_mat = Zb_mat, D=dat$d,
  alpha = 0.05,
  c_lower =  0, 
  c_upper = 1, 
  step = 0.001)

point.est.sw.prop = sum(Zb_vec*(D) - (1-Zb_vec)*(D) - ( Za_vec*(D) - (1-Za_vec)*(D)))/(length(D)/4)
point.est.sw.prop 

#################### Inference for effect ratio (complier SATE) in study stage a #########################
data = dat %>%
  filter(z == "a0" | z == "a1")

# Encouraged (dose a1) versus control (dose a0) within the pairs given the weaker IV
data$Z = ifelse(data$z == "a1", 1, 0)
table(data$Z)

R = data$colo_cancer

## Point estimate under ramdomization
lambda.estimate = sum(R[which(data$Z==1)] - R[which(data$Z==0)]) / 
  sum(data$d[which(data$Z==1)] - data$d[which(data$Z==0)]) 

## CI for effect ratio 
effect.ratio.ci = function(lambda, data, R, Gamma, alpha){
  tau_hat = R[which(data$Z==1)] - lambda*data$d[which(data$Z==1)] - 
    (R[which(data$Z==0)] - lambda*data$d[which(data$Z==0)])
  tau_hat_Gamma = (Gamma + 1)*((Gamma + 1)*tau_hat - (Gamma - 1)*abs(tau_hat))/(4*Gamma)
  tau_bar_Gamma = mean(tau_hat_Gamma)
  I = length(tau_hat)
  S_square_Gamma = sum((tau_hat_Gamma - tau_bar_Gamma)^2)/(I*(I-1)) 
  return( tau_bar_Gamma - qnorm(1-alpha)*sqrt(S_square_Gamma) ) 
}

lambda.test.lb = -0.05
lambda.test.ub = 0.02
alpha = 0.05/3

## Upper One-Sided Confidence Interval 
upper.ci.lambda = c()
for (lambda in seq(lambda.test.lb, lambda.test.ub, 0.0001)) {
  if(effect.ratio.ci(lambda, data, R, Gamma = 1, alpha/2)<0){
    upper.ci.lambda = c(upper.ci.lambda, lambda)
  }
}

## Lower One-Sided Confidence Interval
lower.ci.lambda = c()
for (lambda in seq(lambda.test.lb, lambda.test.ub, 0.0001)) {
  if(effect.ratio.ci(lambda, data, -R, Gamma = 1, alpha/2)<0){
    lower.ci.lambda = c(lower.ci.lambda, -lambda)
  }
}

effect.ratio.upper.ci =  upper.ci.lambda
effect.ratio.lower.ci = lower.ci.lambda
effect.ratio.est = lambda.estimate

c(range(effect.ratio.upper.ci)[1], range(effect.ratio.lower.ci)[2]) 
effect.ratio.est 

######################### Inference for the proportion of ACO #########################

###### helper functions #######
# Write a function that computes the test statistic
compute_test_stat_aco_prop = function(Za_mat, Zb_mat, c, D) {
  Za_vec <- as.vector(t(Za_mat)) 
  Zb_vec <- as.vector(t(Zb_mat)) 
  test.stat = sum(Za_vec*(D) - (1-Za_vec)*(D))/(length(D)/4) - c
  return(test.stat)
}

# Write a function that estimates the standard deviation of the test stat  
sd_est_aco_prop = function(Za_mat, Zb_mat, D_vec) {
  I = nrow(Za_mat)
  Za_vec <- as.vector(t(Za_mat)) 
  Zb_vec <- as.vector(t(Zb_mat)) 
  mat <- cbind(Za_vec, Zb_vec, D_vec)
  
  # Compute V(lambda_0) for each matched strata
  Vi_a <- sapply(split(1:nrow(mat), ceiling((1:nrow(mat))/4)), function(idx) {
    sum((2*mat[idx, "Za_vec"]-1) * (mat[idx, "D_vec"]))
  })
  
  Vi =  Vi_a
  S_square = sum((Vi - mean(Vi))^2)/(I*(I-1))
  sd_est = sqrt(S_square)
  
  return(sd_est)
}

# Check level of the test
check_test_level_aco_prop = function(Za_mat, Zb_mat, D, alpha, c) {
  test.stat = compute_test_stat_aco_prop(Za_mat, Zb_mat, c, D)
  sd_est = sd_est_aco_prop(Za_mat, Zb_mat, D)
  z = qnorm(1 - alpha / 2)
  return(as.numeric(abs(test.stat) >= z * sd_est)) 
}

CI_aco_prop <- function(
    Za_mat, Zb_mat, D,
    alpha = 0.05,
    c_lower = -10, 
    c_upper = 10, 
    step = 0.001) {
  
  test_fn <- function(c) {
    check_test_level_aco_prop(Za_mat, Zb_mat, D, alpha, c) 
  }
  
  lambda_grid <- seq(c_lower, c_upper, by = step)
  test_vals <- sapply(lambda_grid, test_fn)
  rle_vals <- rle(test_vals)
  num_accept_regions <- sum(rle_vals$values == 0)
  
  # Find accepted values (where test does not reject)
  accept_indices <- which(test_vals == 0)
  
  # Error handling
  if (length(accept_indices) == 0) {
    warning("Test rejects for all c values; CI is empty.")
    return(c(lower = NA, upper = NA))
  } else if (num_accept_regions > 1) {
    warning("Test acceptance region is not contiguous — CI may not be valid.")
    return(c(lower = NA, upper = NA))
  }
  
  CI_lower <- lambda_grid[min(accept_indices)]
  CI_upper <- lambda_grid[max(accept_indices)]
  
  return(c(lower = CI_lower, upper = CI_upper))
}

#####################

ci.aco.prop = CI_aco_prop(
  Za_mat = Za_mat, Zb_mat = Zb_mat, D=dat$d,
  alpha = 0.05/3,
  c_lower =  0, 
  c_upper = 1, 
  step = 0.001)

point.est.aco.prop = sum((Za_vec*(D) - (1-Za_vec)*(D)))/(length(D)/4)
point.est.aco.prop 

# Inference for the sample average treatment effect in the full cohort
full_cohort_sate_point_est = -0.62*52.2/100 + 1.46*(100-52.2)/100 # point est
full_cohort_sate_ub = 0.501*0.94+(1-0.501)*5.69 # upper bound
full_cohort_sate_lb = 0.501*(-2.19)+(1-0.501)*(-2.73) # lower bound

