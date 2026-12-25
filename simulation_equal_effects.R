################ Simulation of the test of equal effects (Theorem 2) ###########
# Table 4 of the main paper.
#
# Usage: Rscript simulation_equal_effects.R [replicates]     (default 1000; base R)
#
# Each unit is an always-complier with probability 0.4, a switcher with probability p
# (half always-takers and half never-takers under the weaker instrument), and has each
# of the four other patterns with probability (0.6 - p) / 4. Effects among
# always-compliers and switchers are centred within each replicate so that their
# averages over the 4I units are exactly 0.5 and 0.5 + delta.

# (d_Ta, d_Ca, d_Tb, d_Cb): always-complier, two switcher types, then
# AT-then-NT, AT under both, NT-then-AT, NT under both
PATTERNS <- rbind(c(1, 0, 1, 0), c(1, 1, 1, 0), c(0, 0, 1, 0), c(1, 1, 0, 0),
                  c(1, 1, 1, 1), c(0, 0, 1, 1), c(0, 0, 0, 0))

one_batch <- function(reps, I, p, delta, p_aco = 0.4) {
  n <- reps * I                       # strata; columns are the four units
  q <- (1 - p_aco - p) / 4
  type <- matrix(sample(1:7, 4 * n, replace = TRUE,
                        prob = c(p_aco, p / 2, p / 2, q, q, q, q)), n, 4)
  d <- lapply(1:4, function(k) matrix(PATTERNS[type, k], n, 4))
  r0 <- matrix(rnorm(4 * n), n, 4)
  tau <- matrix(rnorm(4 * n, mean = 0.1), n, 4)

  total <- function(v) rowSums(matrix(rowSums(v), reps, I))
  centre <- function(tau, mask, target) {
    e <- matrix(rnorm(4 * n), n, 4)
    means <- total(e * mask) / pmax(total(mask), 1)
    ifelse(mask, e - rep(means, times = I) + target, tau)
  }
  tau <- centre(tau, type == 1L, 0.5)
  tau <- centre(tau, type == 2L | type == 3L, 0.5 + delta)
  r1 <- r0 + tau
  r <- lapply(d, function(dz) ifelse(dz == 1, r1, r0))

  # Assumption 1: pairs are units (1, 2) and (3, 4)
  A <- runif(n) < 0.5                  # TRUE: pair 1 receives the weaker instrument
  enc <- matrix(runif(2 * n) < 0.5, n, 2)
  pair_of_a <- ifelse(A, 1L, 2L)

  # encouraged minus unencouraged difference in the pair receiving instrument g
  pair_diff <- function(x, g, pair) {
    first <- enc[cbind(seq_len(n), pair)]
    e <- 2L * pair - ifelse(first, 1L, 0L)
    o <- 2L * pair - ifelse(first, 0L, 1L)
    x[[2 * g - 1]][cbind(seq_len(n), e)] - x[[2 * g]][cbind(seq_len(n), o)]
  }
  W <- list(pair_diff(d, 1, pair_of_a),      pair_diff(r, 1, pair_of_a),
            pair_diff(d, 2, 3L - pair_of_a), pair_diff(r, 2, 3L - pair_of_a))
  W <- lapply(W, matrix, nrow = reps, ncol = I)

  m <- lapply(W, rowMeans)
  h <- m[[4]] / m[[3]] - m[[2]] / m[[1]]
  grad <- list(m[[2]] / m[[1]]^2, -1 / m[[1]], -m[[4]] / m[[3]]^2, 1 / m[[3]])
  # grad' S_W grad, computed as the sample variance of the linearized W_i
  lin <- Reduce(`+`, lapply(1:4, function(k) grad[[k]] * (W[[k]] - m[[k]])))
  se <- sqrt(rowSums(lin^2) / (I - 1))
  cbind(reject = sqrt(I) * abs(h) / se >= qnorm(0.975), h = h, se = se)
}

simulate <- function(reps, I, p, delta) {
  chunk <- max(1, 200000 %/% I)
  sizes <- diff(unique(c(seq(0, reps, by = chunk), reps)))
  out <- do.call(rbind, lapply(sizes, one_batch, I = I, p = p, delta = delta))
  c(reject_pct = 100 * mean(out[, "reject"]),
    ratio = mean(out[, "se"]) / (sqrt(I) * sd(out[, "h"])))
}

main <- function(replicates = 1000, seed = 20261224,
                 out = "equal_effects_results.csv") {
  set.seed(seed)
  grid <- expand.grid(delta = c(0, 0.25, 0.5, 1), p = c(0.2, 0.4),
                      I = c(100, 500, 1000))
  res <- cbind(grid[, c("I", "p", "delta")],
               t(mapply(function(I, p, delta) simulate(replicates, I, p, delta),
                        grid$I, grid$p, grid$delta)))
  write.csv(res, out, row.names = FALSE)
  print(format(res, digits = 3), row.names = FALSE)
  invisible(res)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  main(if (length(args)) as.integer(args[1]) else 1000)
}
