# First example: one table per group (Allison & Liker, 1982, Table 1)
source("R/functions.R")
D <- c(76, 100, 79, 200); N <- c(80, 63, 43, 39)          # a, b, c, d
res <- t(sapply(list(distressed = D, nondistressed = N), function(x) {
  m <- matrix(x, 2, byrow = TRUE); chi <- chisq.test(m, correct = FALSE)
  lor <- log(x[1] * x[4] / (x[2] * x[3])); se <- sqrt(sum(1 / x))
  c(n = sum(x), pct_after = 100 * x[1] / (x[1] + x[2]), pct_other = 100 * x[3] / (x[3] + x[4]),
    z = sign(lor) * sqrt(unname(chi$statistic)), lor = lor, se = se, Q = Q(lor), Qlow = Q(lor - 1.96 * se), Qhigh = Q(lor + 1.96 * se)) }))
print(round(res, 3))
d <- res[1, "lor"] - res[2, "lor"]; se <- sqrt(sum(res[, "se"]^2))
cat(sprintf("Difference %.3f, SE %.3f, 95%% CI [%.3f, %.3f], z = %.2f, p = %.3f\n", d, se, d - 1.96 * se, d + 1.96 * se, d / se, 2 * pnorm(-abs(d / se))))
x <- data.frame(n = c(D, N), g = gl(2, 4), h = rep(c(1, 1, 0, 0), 2), w = rep(c(1, 0, 1, 0), 2))
f <- glm(n ~ factor(g) * h + factor(g) * w + h:w, poisson, x)
cat(sprintf("No three-way interaction: G2(%d) = %.2f, p = %.3f\n", df.residual(f), deviance(f), pchisq(deviance(f), 1, lower.tail = FALSE)))
# If the nondistressed couples had the same odds ratio as the distressed ones, how often
# would their residual exceed 1.96 with their own numbers of transitions?
set.seed(2026); p0 <- 43 / 82; p1 <- plogis(qlogis(p0) + res[1, "lor"]); R <- 1e5
a <- rbinom(R, 143, p1); c <- rbinom(R, 82, p0); b <- 143 - a; e <- 82 - c; n <- 225
z <- (a * e - b * c) * sqrt(n / (143 * 82 * (a + c) * (b + e)))
cat("Power with the nondistressed margins and the distressed odds ratio:", round(mean(abs(z) > 1.96), 3), "\n")
