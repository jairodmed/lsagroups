# (a) Mixed logistic model of 05_sim_units.R without a difference between groups: Wald test, likelihood-ratio test, singular fits
source("R/functions.R"); suppressMessages(library(lme4)); library(parallel); RNGkind("L'Ecuyer-CMRG")
gen <- function(n, N) { x <- rnorm(n, .7, .6); q0 <- qlogis(.20) + rnorm(n, 0, .4); nA <- rbinom(n, N, .25)
  a <- rbinom(n, nA, plogis(q0 + x)); c <- rbinom(n, N - nA, plogis(q0)); data.frame(a, b = nA - a, c, d = N - nA - c) }
one <- function(n, N) { u <- rbind(gen(n, N), gen(n, N)); g <- rep(1:0, each = n)
  L <- data.frame(id = rep(seq_along(g), 2), g = rep(g, 2), A = rep(1:0, each = 2 * n), k = c(u$a, u$c), m = c(u$b, u$d)); L <- L[L$k + L$m > 0, ]
  ctl <- glmerControl(optimizer = "bobyqa", calc.derivs = FALSE, check.nobs.vs.nRE = "ignore")
  tryCatch(suppressMessages(suppressWarnings({ f <- glmer(cbind(k, m) ~ A * g + (1 + A | id), L, binomial, control = ctl); f0 <- update(f, . ~ . - A:g)
    c(wald = summary(f)$coef["A:g", 4] < .05, lrt = anova(f0, f)[2, "Pr(>Chisq)"] < .05, singular = isSingular(f)) })), error = function(e) c(wald = NA, lrt = NA, singular = NA)) }
cond <- expand.grid(N = c(40, 200), n = c(10, 30)); R <- as.numeric(Sys.getenv("REPS", 1000))
out <- do.call(rbind, lapply(1:4, function(j) { set.seed(2028 + j); data.frame(cond[j, ], as.list(colMeans(do.call(rbind, mclapply(1:R, function(i) one(cond$n[j], cond$N[j]), mc.cores = 4)), na.rm = TRUE))) }))
print(out, digits = 3, row.names = FALSE); write.csv(out, "output/09_mixed_model_checks.csv", row.names = FALSE)
# (b) Log odds ratio of the pooled table when the mean of the participants is always 0.7
set.seed(2028); q0 <- qlogis(.20) + rnorm(4e6, 0, .4)
for (sd in c(0, .6, 1)) { x <- rnorm(4e6, .7, sd); cat("SD among participants", sd, ": pooled log odds ratio", round(qlogis(mean(plogis(q0 + x))) - qlogis(mean(plogis(q0))), 3), "\n") }
