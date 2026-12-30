# Why the two mixed models of the football example differ (A), and what happens to the score of the
# quasi-independence model when a code is missing (B).
l <- readLines("R/10_dependence_between_teams.R"); eval(parse(text = l[seq_len(grep("^res <- ", l) - 1)]))
ctrl <- glmerControl(optimizer = "nloptwrap", calc.derivs = FALSE); u$tm <- factor(paste(u$match, u$team))
out <- do.call(rbind, mclapply(targets, function(k) { x <- t(sapply(tabs, collapse, "recovery", k)); u$y <- log_or(x[, 1], x[, 2], x[, 3], x[, 4]); u$y[x[, 1] + x[, 3] == 0] <- NA; u$v <- rowSums(1 / (x + .5)); u$w <- mean(u$v[!is.na(u$y)]) / u$v
  l <- rbind(data.frame(u, hit = x[, 1], other = x[, 2], A = 1), data.frame(u, hit = x[, 3], other = x[, 4], A = 0))
  g <- quiet(glmer(cbind(hit, other) ~ A * men + (A || team) + (A || opponent) + (A || match), l, binomial, control = ctrl))
  h <- quiet(glmer(cbind(hit, other) ~ A * men + (A || team) + (A || opponent) + (A || match) + (A || tm), l, binomial, control = ctrl))
  s <- quiet(lmer(y ~ men + (1 | team) + (1 | opponent) + (1 | match), u, control = lmerControl(optimizer = "bobyqa"))); w <- quiet(lmer(y ~ men + (1 | team) + (1 | opponent) + (1 | match), u, weights = w, control = lmerControl(optimizer = "bobyqa")))
  row <- function(name, b, t) data.frame(target = k, model = name, diff = b[[1]], se = b[[2]], p = if (t) 2 * pt(-abs(b[[1]] / b[[2]]), 62) else b[[4]])
  sl <- as.data.frame(VarCorr(h)); sl <- sl$sdcor[grepl("^tm", sl$grp) & sl$var1 == "A"]
  cbind(rbind(row("scores, equal weight", coef(summary(s))["men", ], TRUE), row("scores, weighted by precision", coef(summary(w))["men", ], TRUE), row("logistic", coef(summary(g))["A:men", ], FALSE),
    row("logistic, team-by-match effect added", coef(summary(h))["A:men", ], FALSE)), sd_team_by_match = c(NA, NA, NA, sl), mean_sampling_var = mean(u$v), residual_var_scores = sigma(s)^2) }, mc.cores = 4))
out$p_holm <- ave(out$p, out$model, FUN = function(p) p.adjust(p, "holm"))
cat("A. Differences, men minus women\n"); out[-(1:2)] <- round(out[-(1:2)], 3); print(out, row.names = FALSE); write.csv(out, "output/13_models.csv", row.names = FALSE)

d <- read.csv("data/football_transitions.csv", fileEncoding = "UTF-8"); d$given <- factor(d$given, codes); d$target <- factor(d$target, codes); d$unit <- paste(d$tournament, d$team)
T0 <- lapply(split(d, d$unit), function(x) { m <- unclass(xtabs(n ~ given + target, x)); diag(m) <- 0; m }); men <- grepl("Men 2022", names(T0)); possible <- !diag(TRUE, 6); possible[, 5] <- FALSE
cat("\nB. Changes of action only. Teams that never used some code:", sum(sapply(T0, function(m) any(rowSums(m) == 0 & colSums(m) == 0))), "\nMean score and difference if one code is removed from all the teams\n")
r <- do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(c("none", setdiff(codes, c("recovery", k))), function(z) { y <- sapply(T0, function(m) { if (z != "none") { m[z, ] <- 0; m[, z] <- 0 }; model_score(m, 1, match(k, codes), possible) })
  data.frame(target = k, removed = z, men = mean(y[men]), women = mean(y[!men]), diff = mean(y[men]) - mean(y[!men])) }))))
r[3:5] <- round(r[3:5], 2); print(r, row.names = FALSE); write.csv(r, "output/13_missing_code.csv", row.names = FALSE)
set.seed(2026); K <- 6; w <- c(.3, .2, .15, .15, .1, .1); P <- outer(w, w); P[1, 2] <- P[1, 2] * exp(.7); diag(P) <- 0; big <- P * 1e7
f <- function(m, z) { if (z) { m[z, ] <- 0; m[, z] <- 0 }; model_score(m, 1, 2) }; other <- P; other[1, 3] <- other[1, 3] * 4.5
cat("\nParameter of 0.7, expected frequencies, with every code and without code 3, 4, 5, or 6\nrest of the table under quasi-independence:", round(sapply(c(0, 3:6), function(z) f(big, z)), 3), "\ntransition 1-3 associated as well:        ", round(sapply(c(0, 3:6), function(z) f(other * 1e7, z)), 3), "\n")
