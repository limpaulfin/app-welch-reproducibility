# Independent R verification of APP-Welch formulas + Monte Carlo coverage.
# Should match python/welch_app.py outputs to within Monte Carlo standard error.

n_min <- function(f, c) ceiling((qnorm((1 + c) / 2) / f) ^ 2)

nu_star <- function(s1, s2, n) (n - 1) * (s1 ^ 2 + s2 ^ 2) ^ 2 / (s1 ^ 4 + s2 ^ 4)

ci_half <- function(f, c, s1, s2) {
  n  <- n_min(f, c)
  nu <- nu_star(s1, s2, n)
  tc <- qt((1 + c) / 2, nu)
  se <- sqrt(s1 ^ 2 / n + s2 ^ 2 / n)
  list(n = n, nu = nu, t_crit = tc, se = se, ci_half = tc * se)
}

coverage <- function(f, c, s1, s2, reps = 10000L, seed = 42L) {
  set.seed(seed)
  n <- n_min(f, c)
  target <- f * sqrt(s1 ^ 2 + s2 ^ 2)
  x1 <- matrix(rnorm(reps * n, 0, s1), nrow = reps, ncol = n)
  x2 <- matrix(rnorm(reps * n, 0, s2), nrow = reps, ncol = n)
  diff <- rowMeans(x1) - rowMeans(x2)
  list(n = n, nu = nu_star(s1, s2, n), target = target,
       coverage = mean(abs(diff) < target), nominal = c)
}

if (!interactive()) {
  ref <- ci_half(f = 0.20, c = 0.95, s1 = 1.00, s2 = 1.50)
  cat(sprintf("n=%d nu=%.4f t=%.4f se=%.4f ci=%.4f\n",
              ref$n, ref$nu, ref$t_crit, ref$se, ref$ci_half))
  for (cfg in list(c(1, 1), c(1, 1.5), c(1, 2), c(1, 3), c(2, 1))) {
    r <- coverage(0.20, 0.95, cfg[1], cfg[2])
    cat(sprintf("s1=%.1f s2=%.1f n=%d nu=%.2f cov=%.4f nom=%.2f\n",
                cfg[1], cfg[2], r$n, r$nu, r$coverage, r$nominal))
  }
}
