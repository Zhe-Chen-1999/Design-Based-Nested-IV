########### Simulation under the partly biased randomization scheme ############
# Table 3 of the main paper and Table S9 of the Supplementary Material.
# Rejection probabilities of one-sided level 0.05 tests of the true switcher effect.
#
# Usage: Rscript simulation_biased_scheme.R [replicates]     (default 5000; base R)
#
# Rows of the matrices are strata (replicates x I of them); the four columns are
# pair 1 unit 1, pair 1 unit 2, pair 2 unit 1, pair 2 unit 2.

# potential treatments (d_Ta, d_Ca, d_Tb, d_Cb) for each principal stratum
D_STRATUM <- rbind(c(0, 0, 1, 0),   # switcher: never-taker under a
                   c(1, 1, 1, 0),   # switcher: always-taker under a
                   c(1, 0, 1, 0),   # always-complier
                   c(1, 1, 0, 0),   # AT-NT
                   c(1, 1, 1, 1),   # always-always-taker
                   c(0, 0, 1, 1),   # NT-AT
                   c(0, 0, 0, 0))   # always-never-taker

# Compliance types, baseline outcomes and treatment effects
gen_potential <- function(n, constant_effects, p = 0.5, mu = 0) {
  if (constant_effects) {
    # one pair of switchers and one pair of always-compliers, in random order;
    # each switcher is a never-taker or always-taker under a with equal chance
    switchers <- matrix(sample(1:2, 2 * n, replace = TRUE), n, 2)
    first <- runif(n) < 0.5            # TRUE: pair 1 holds the switchers
    S <- matrix(3L, n, 4)
    S[first, 1:2]  <- switchers[first, ]
    S[!first, 3:4] <- switchers[!first, ]
    r0  <- matrix(rnorm(4 * n, sd = 0.1), n, 4)
    tau <- ifelse(S == 3L, 0.5, 0)
  } else {
    S <- matrix(sample(1:7, 4 * n, replace = TRUE,
                       prob = c(p / 2, p / 2, rep((1 - p) / 5, 5))), n, 4)
    r0  <- matrix(rnorm(4 * n), n, 4)
    tau <- rnorm(4 * n) + ifelse(S <= 2L, mu, ifelse(S == 3L, 0.5, 0.1))
    tau <- matrix(tau, n, 4)
  }
  list(S = S, r0 = r0, tau = tau)
}

# Studentized mean for each replicate; rows of V are replicates
studentize <- function(V) {
  m <- rowMeans(V)
  m / sqrt(rowSums((V - m)^2) / (ncol(V) - 1) / ncol(V))
}

# Number of rejections by Theorem 1 (randomization) and Theorem 3 (biased)
rejections <- function(reps, I, Gamma, moderate, constant_effects) {
  n <- reps * I
  x <- gen_potential(n, constant_effects)
  d <- lapply(1:4, function(k) matrix(D_STRATUM[x$S, k], n, 4))

  # true switcher effect in each replicate (replicate = row of a reps x I matrix)
  contrast <- (d[[3]] - d[[4]]) - (d[[1]] - d[[2]])
  total <- function(v) rowSums(matrix(rowSums(v), reps, I))
  lambda <- total(contrast * x$tau) / total(contrast)

  # outcomes minus lambda times dose, under T^a, C^a, T^b, C^b
  y <- lapply(d, function(dz) x$r0 + (x$tau - rep(lambda, times = I)) * dz)

  # which unit of each pair is encouraged
  enc <- matrix(runif(2 * n) < 0.5, n, 2)
  # encouraged minus unencouraged if the pair receives instrument a (1) or b (2)
  pair_diff <- function(g, pair) {
    T_ <- y[[2 * g - 1]]; C_ <- y[[2 * g]]
    u1 <- 2 * pair - 1;   u2 <- 2 * pair
    ifelse(enc[, pair], T_[, u1] - C_[, u2], T_[, u2] - C_[, u1])
  }
  v1 <- pair_diff(2, 2) - pair_diff(1, 1)   # A_i = 1: second pair gets b
  v0 <- pair_diff(2, 1) - pair_diff(1, 2)   # A_i = 0: first pair gets b

  top <- Gamma / (1 + Gamma)
  pi_i <- if (moderate) runif(n, 0.5, top) else rep(top, n)
  A <- runif(n) < ifelse(v1 > v0, pi_i, 1 - pi_i)
  v <- ifelse(A, v1, v0)
  shrunk <- v - (Gamma - 1) / (Gamma + 1) * abs(v)       # equation (6)

  crit <- qnorm(0.95)
  c(sum(studentize(matrix(v, reps, I)) >= crit),
    sum(studentize(matrix(shrunk, reps, I)) >= crit))
}

main <- function(replicates = 5000, seed = 2026,
                 out = "biased_scheme_results.csv") {
  set.seed(seed)
  settings <- list(moderate         = c(moderate = TRUE,  constant = FALSE),
                   largest          = c(moderate = FALSE, constant = FALSE),
                   largest_constant = c(moderate = FALSE, constant = TRUE))
  grid <- expand.grid(Gamma = seq(11, 20) / 10, I = c(100, 500, 1000))
  res <- lapply(seq_len(nrow(grid)), function(j) {
    I <- grid$I[j]; Gamma <- grid$Gamma[j]
    batches <- max(1, I * replicates %/% 200000)
    k <- replicates %/% batches
    row <- c(I = I, Gamma = Gamma)
    for (name in names(settings)) {
      s <- settings[[name]]
      count <- rowSums(replicate(batches,
                 rejections(k, I, Gamma, s[["moderate"]], s[["constant"]])))
      row[paste0(name, c("_Thm1", "_Thm3"))] <- count / (k * batches)
    }
    cat(format(row), "\n")
    row
  })
  res <- as.data.frame(do.call(rbind, res))
  write.csv(res, out, row.names = FALSE)
  invisible(res)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  main(if (length(args)) as.integer(args[1]) else 5000)
}
