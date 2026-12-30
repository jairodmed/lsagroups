# Two groups of units, codes that can repeat, transitions counted in 2 x 2 tables. Type I error of four analyses, and
# power and bias of the last two when units have few events.
source("R/functions.R"); suppressMessages(library(lme4)); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
# pA: frequency of the given behavior; r: correlation between that frequency and the association
gen <- function(n, N, m, sd, pA, r) { u <- rnorm(n); x <- m + sd * (r * u + sqrt(1 - r^2) * rnorm(n))
  q0 <- qlogis(.20) + rnorm(n, 0, .4); nA <- rbinom(n, N, plogis(qlogis(pA) + .5 * u))
  a <- rbinom(n, nA, plogis(q0 + x)); c <- rbinom(n, N - nA, plogis(q0)); data.frame(a, b = nA - a, c, d = N - nA - c) }
one <- function(n, N, sd, delta, pA2, r) {
  u <- rbind(gen(n, N, .7 + delta, sd, .25, r), gen(n, N, .7, sd, pA2, r)); g <- rep(1:0, each = n)
  s <- colSums(u[g == 1, ]); t <- colSums(u[g == 0, ])
  pool <- 2 * pnorm(-abs(log(s[1] * s[4] / (s[2] * s[3])) - log(t[1] * t[4] / (t[2] * t[3]))) / sqrt(sum(1 / s) + sum(1 / t)))
  y <- with(u, log_or(a, b, c, d)); low <- with(u, pmin(a + b, c + d, a + c, b + d)) < 5
  tt <- t.test(y[g == 1], y[g == 0]); y5 <- y; y5[low] <- NA
  t5 <- if (min(tapply(!is.na(y5), g, sum)) > 2) t.test(y5[g == 1], y5[g == 0])$p.value else NA
  L <- data.frame(id = rep(seq_along(g), 2), g = rep(g, 2), A = rep(1:0, each = 2 * n), k = c(u$a, u$c), m = c(u$b, u$d)); L <- L[L$k + L$m > 0, ]
  f <- try(suppressMessages(suppressWarnings(glmer(cbind(k, m) ~ A * g + (1 + A | id), L, binomial, control = glmerControl(optimizer = "bobyqa", calc.derivs = FALSE, check.nobs.vs.nRE = "ignore")))), silent = TRUE)
  m <- if (inherits(f, "try-error")) c(NA, NA) else { e <- fixef(f)["A:g"]; c(e, 2 * pnorm(-abs(e / sqrt(vcov(f)["A:g", "A:g"])))) }
  d5 <- mean(y5[g == 1], na.rm = TRUE) - mean(y5[g == 0], na.rm = TRUE)
  c(pool, tt$p.value, t5, m[2], diff(rev(tt$estimate)), m[1], mean(low[g == 1]), mean(low[g == 0]), d5) }
cond <- rbind(expand.grid(n = c(10, 30), N = c(40, 200), sd = c(0, .6), delta = 0), expand.grid(n = 30, N = c(40, 200), sd = .6, delta = .6)); cond$pA2 <- .25; cond$r <- 0
cond <- rbind(cond, expand.grid(n = 30, N = c(50, 250), sd = .6, delta = 0, pA2 = .08, r = c(0, .6)))
R <- 1000
out <- do.call(rbind, lapply(seq_len(nrow(cond)), function(j) { k <- cond[j, ]
  r <- do.call(rbind, mclapply(1:R, function(i) one(k$n, k$N, k$sd, k$delta, k$pA2, k$r), mc.cores = 4)); s <- function(i) mean(r[, i] < .05, na.rm = TRUE)
  data.frame(k, pooled = s(1), t_scores = s(2), t_rule5 = s(3), mixed = s(4), diff_scores = mean(r[, 5]), diff_mixed = mean(r[, 6], na.rm = TRUE), diff_rule5 = mean(r[, 9]), below5_1 = mean(r[, 7]), below5_2 = mean(r[, 8]), mixed_failed = mean(is.na(r[, 4]))) }))
print(out, digits = 3, row.names = FALSE); write.csv(out, "output/05_units.csv", row.names = FALSE)
