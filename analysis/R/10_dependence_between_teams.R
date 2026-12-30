# Sensitivity of the football example to the dependence between teams that play each other.
# A. One score per team and match; mixed model with random effects of the team, the opponent, and the match.
# B. Mixed logistic model with all the events and the same three random effects.
# C. Calibration: no difference between tournaments, real calendar of the 128 matches, 1,000 replications.
source("R/functions.R"); suppressMessages(library(lme4)); library(parallel); RNGkind("L'Ecuyer-CMRG")
codes <- c("recovery", "forward", "backward", "lateral", "set_piece", "shot"); targets <- c("lateral", "backward", "forward", "shot")
d <- read.csv("data/football_by_match.csv", fileEncoding = "UTF-8"); d$given <- factor(d$given, codes); d$target <- factor(d$target, codes)
u <- unique(d[c("tournament", "match", "team")]); u$opponent <- mapply(function(m, t) setdiff(u$team[u$match == m], t), u$match, u$team)
u$men <- +(u$tournament == "Men 2022"); u$team <- paste(u$tournament, u$team); u$opponent <- paste(u$tournament, u$opponent); u$match <- factor(u$match)
key <- paste(d$match, paste(d$tournament, d$team)); tabs <- lapply(paste(u$match, u$team), function(k) unclass(xtabs(n ~ given + target, d[key == k, ])))
quiet <- function(x) suppressWarnings(suppressMessages(x))
res <- do.call(rbind, mclapply(targets, function(k) { x <- t(sapply(tabs, collapse, "recovery", k)); u$y <- log_or(x[, 1], x[, 2], x[, 3], x[, 4]); u$y[x[, 1] + x[, 3] == 0] <- NA
  f <- quiet(lmer(y ~ men + (1 | team) + (1 | opponent) + (1 | match), u, control = lmerControl(optimizer = "bobyqa"))); b <- coef(summary(f))["men", 1:2]; s <- as.data.frame(VarCorr(f)); s <- setNames(s$sdcor, s$grp)
  l <- rbind(data.frame(u, hit = x[, 1], other = x[, 2], A = 1), data.frame(u, hit = x[, 3], other = x[, 4], A = 0))
  g <- quiet(glmer(cbind(hit, other) ~ A * men + (A || team) + (A || opponent) + (A || match), l, binomial, control = glmerControl(optimizer = "nloptwrap", calc.derivs = FALSE)))
  e <- coef(summary(g))["A:men", ]
  data.frame(target = k, diff = b[[1]], low = b[[1]] - qt(.975, 62) * b[[2]], high = b[[1]] + qt(.975, 62) * b[[2]], p = 2 * pt(-abs(b[[1]] / b[[2]]), 62),
    p_lrt = anova(quiet(update(f, . ~ . - men, REML = FALSE)), quiet(update(f, REML = FALSE)))[2, "Pr(>Chisq)"], sd_team = s[["team"]], sd_opponent = s[["opponent"]], sd_match = s[["match"]], sd_residual = s[["Residual"]],
    diff_logistic = e[[1]], se_logistic = e[[2]], p_logistic = e[[4]], no_score = sum(is.na(u$y)), low_totals = sum(pmin(x[, 1] + x[, 2], x[, 3] + x[, 4], x[, 1] + x[, 3], x[, 2] + x[, 4]) < 5)) }, mc.cores = 4))
for (v in c("p", "p_lrt", "p_logistic")) res[[paste0(v, "_holm")]] <- p.adjust(res[[v]], "holm")
cat("A and B. low_totals: team-matches, of 256, with a row or column total below 5; no_score: those in which the target never occurred\n"); print(t(data.frame(lapply(res[-1], round, 3), row.names = res$target))); write.csv(res, "output/10_dependence.csv", row.names = FALSE)

i <- as.integer(factor(u$team)); o <- as.integer(factor(u$opponent, levels(factor(u$team)))); m <- as.integer(u$match); men <- grepl("Men 2022", levels(factor(u$team)))
sds <- rbind(as.matrix(res[c("sd_team", "sd_opponent", "sd_match", "sd_residual")]), c(.2, .4, 0, .4), c(.2, 0, .4, .4)); rownames(sds) <- c(targets, "strong effect of the opponent", "strong effect of the match")
cal <- t(sapply(rownames(sds), function(r) { s <- sds[r, ]; set.seed(2026); rowMeans(simplify2array(mclapply(1:1000, function(j) {
  y <- rnorm(64, 0, s[1])[i] + rnorm(64, 0, s[2])[o] + rnorm(128, 0, s[3])[m] + rnorm(256, 0, s[4]); t <- tapply(y, i, mean)
  b <- coef(summary(quiet(lmer(y ~ men + (1 | team) + (1 | opponent) + (1 | match), cbind(u, y = y), control = lmerControl(calc.derivs = FALSE)))))["men", 1:2]
  c(welch = t.test(t[men], t[!men])$p.value < .05, mixed = 2 * pt(-abs(b[[1]] / b[[2]]), 62) < .05) }, mc.cores = 4))) }))
cat("\nC. Proportion of false positives (the first four rows use the standard deviations estimated in A)\n"); print(round(cal, 3)); write.csv(data.frame(condition = rownames(cal), round(sds, 3), cal), "output/10_calibration.csv", row.names = FALSE)
