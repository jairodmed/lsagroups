# Second example (Tables 3 and 4): what do teams do right after recovering the ball?
# Men's World Cup 2022 and Women's World Cup 2023, 32 teams each. The unit is the team.
# data/football_transitions.csv: transitions of each team, from the StatsBomb open data (R/football_data.R)
source("R/functions.R")
d <- read.csv("data/football_transitions.csv", fileEncoding = "UTF-8")
codes <- c("recovery", "forward", "backward", "lateral", "set_piece", "shot")
d$given <- factor(d$given, codes); d$target <- factor(d$target, codes)
u <- unique(d[c("tournament", "team")]); u <- u[order(u$tournament, u$team), ]; men <- u$tournament == "Men 2022"
tabs <- lapply(seq_len(nrow(u)), function(i) unclass(xtabs(n ~ given + target, d[d$tournament == u$tournament[i] & d$team == u$team[i], ])))
N <- sapply(tabs, sum); cat("Transitions:", sum(N), "\n"); print(tapply(N, u$tournament, function(x) c(teams = length(x), n = sum(x), range(x)))); targets <- c("lateral", "backward", "forward", "shot")
compare <- function(Y) {                                     # one column of scores per transition
  r <- do.call(rbind, lapply(colnames(Y), function(k) { y <- Y[, k]; t <- t.test(y[men], y[!men])
    data.frame(target = k, m_men = mean(y[men]), sd_men = sd(y[men]), m_women = mean(y[!men]), sd_women = sd(y[!men]), diff = -diff(unname(t$estimate)),
               low = t$conf.int[1], high = t$conf.int[2], t = unname(t$statistic), df = unname(t$parameter), p = t$p.value) }))
  r$p_holm <- p.adjust(r$p, "holm"); r$perm <- { set.seed(2026); sapply(colnames(Y), function(k) permute_welch(Y[, k], men)) }
  r$perm_holm <- p.adjust(r$perm, "holm"); r$Q_men <- Q(r$m_men); r$Q_women <- Q(r$m_women); r }
show <- function(r) { r[-1] <- round(r[-1], 3); print(r, row.names = FALSE) }

cat("\n--- A. All transitions: codes can repeat, score of the 2 x 2 table\n")
cnt <- lapply(targets, function(k) t(sapply(tabs, collapse, "recovery", k))); names(cnt) <- targets
Y <- sapply(cnt, function(x) log_or(x[, 1], x[, 2], x[, 3], x[, 4])); A <- compare(Y); show(A)
cat("Smallest marginal total:\n"); print(sapply(cnt, function(x) min(x[, 1] + x[, 2], x[, 3] + x[, 4], x[, 1] + x[, 3], x[, 2] + x[, 4])))
p0 <- sapply(targets, function(k) c(men = t.test(Y[men, k])$p.value, women = t.test(Y[!men, k])$p.value)); cat("Each group against 0, unadjusted and Holm (8 tests)\n"); print(signif(p0, 3)); p0[] <- p.adjust(p0, "holm"); print(round(p0, 4))
cat("Welch's F, three or more groups would use oneway.test(); all transitions, Hotelling's T2 as overall test:\n")
S <- cov(Y[men, ]) / 32 + cov(Y[!men, ]) / 32; D <- colMeans(Y[men, ]) - colMeans(Y[!men, ]); T2 <- drop(D %*% solve(S) %*% D); set.seed(2026)
pT <- replicate(4999, { g <- sample(men); D <- colMeans(Y[g, ]) - colMeans(Y[!g, ]); drop(D %*% solve(cov(Y[g, ]) / 32 + cov(Y[!g, ]) / 32) %*% D) }); cat("T2 =", round(T2, 2), "permutation p =", (1 + sum(pT >= T2)) / 5000, "\n")

cat("\nScores weighted by their precision: random-effects regression (REML), sampling variance 1/a + 1/b + 1/c + 1/d with .5 added\n")
W <- do.call(rbind, lapply(targets, function(k) { y <- Y[, k]; v <- rowSums(1 / (cnt[[k]] + .5)); X <- cbind(1, men)
  fit <- function(s2) { w <- 1 / (v + s2); A <- crossprod(X, X * w); b <- solve(A, crossprod(X, y * w)); list(b = b, V = solve(A), l = sum(log(v + s2)) + log(det(A)) + sum(w * (y - X %*% b)^2)) }
  s2 <- optimize(function(x) fit(x)$l, c(0, 2))$minimum; f <- fit(s2); se <- sqrt(f$V[2, 2]); data.frame(target = k, diff = f$b[2], low = f$b[2] - 1.96 * se, high = f$b[2] + 1.96 * se, p = 2 * pnorm(-abs(f$b[2] / se)), var_between = s2, mean_sampling_var = mean(v)) }))
W$p_holm <- p.adjust(W$p, "holm"); show(W)

cat("\nDifference with a parameter for one other transition at a time (range over the 29 others; model with all transitions possible except to a set piece)\n")
all30 <- matrix(TRUE, 6, 6); all30[, codes == "set_piece"] <- FALSE; w30 <- which(all30, arr.ind = TRUE)
cat("Model and 2 x 2 scores, largest discrepancy:", signif(max(abs(sapply(targets, function(k) sapply(tabs, model_score, 1, match(k, codes), all30)) - Y)), 2), "\n")
for (k in targets) { o <- w30[!(w30[, 1] == 1 & w30[, 2] == match(k, codes)), ]
  e <- apply(o, 1, function(q) { y <- sapply(tabs, model_score, 1, match(k, codes), all30, rbind(q)); mean(y[men]) - mean(y[!men]) }); cat(k, round(range(e), 3), "\n") }

cat("\n--- B. What the usual comparison of tables would conclude (teams added together)\n")
P <- lapply(split(seq_along(tabs), u$tournament), function(i) Reduce(`+`, tabs[i]))
z <- sapply(P, function(m) sapply(targets, function(k) { x <- as.numeric(collapse(m, "recovery", k)); n <- sum(x); unname((x[1] * x[4] - x[2] * x[3]) * sqrt(n / ((x[1] + x[2]) * (x[3] + x[4]) * (x[1] + x[3]) * (x[2] + x[4])))) }))
print(round(z, 2)); pl <- sapply(P, function(m) sapply(targets, function(k) { x <- as.numeric(collapse(m, "recovery", k)); c(log(x[1] * x[4] / (x[2] * x[3])), sum(1 / x)) }, simplify = FALSE), simplify = FALSE)
zd <- sapply(targets, function(k) (pl[[1]][[k]][1] - pl[[2]][[k]][1]) / sqrt(pl[[1]][[k]][2] + pl[[2]][[k]][2])); cat("Difference between pooled log odds ratios, z:\n"); print(round(zd, 2))

cat("\n--- C. Changes of action only: repetitions excluded, diagonal impossible\n")
tabs0 <- lapply(tabs, function(m) { diag(m) <- 0; m })
possible <- !diag(TRUE, 6); possible[, codes == "set_piece"] <- FALSE     # a set piece always starts a possession
rc <- sapply(targets, function(k) sapply(tabs0, model_score, 1, match(k, codes), possible)); C <- compare(rc); show(C)
cat("Same, with the ordinary 2 x 2 table:\n"); Yo <- sapply(targets, function(k) { x <- t(sapply(tabs0, collapse, "recovery", k)); log_or(x[, 1], x[, 2], x[, 3], x[, 4]) }); O <- compare(Yo); show(O)
cat("Model score again, with parameters for recovery->shot and shot->recovery too:\n")
more <- rbind(c(1, 6), c(6, 1)); rs <- sapply(targets, function(k) { o <- more[!(more[, 1] == 1 & more[, 2] == match(k, codes)), , drop = FALSE]
  sapply(tabs0, model_score, 1, match(k, codes), possible, o) }); show(compare(rs))
cat("Forward pass with one further parameter at a time, for each of the other possible transitions:\n")
cells <- which(possible, arr.ind = TRUE); cells <- cells[!(cells[, 1] == 1 & cells[, 2] == 2), ]
one <- t(apply(cells, 1, function(o) { y <- sapply(tabs0, model_score, 1, 2, possible, rbind(o)); t <- t.test(y[men], y[!men]); c(diff = -diff(unname(t$estimate)), p = t$p.value) }))
print(data.frame(given = codes[cells[, 1]], target = codes[cells[, 2]], signif(one, 3)), row.names = FALSE)
cat("Standardized residuals of the model without further parameters, teams added together:\n")
for (m in lapply(split(seq_along(tabs0), u$tournament), function(i) Reduce(`+`, tabs0[i]))) { e <- matrix(NA, 6, 6, dimnames = list(codes, codes))
  e[possible] <- round(rstandard(glm(n ~ g + t, poisson, data.frame(n = m[possible], g = factor(row(m)[possible]), t = factor(col(m)[possible]))), type = "pearson"), 1); print(e) }
cat("Transitions left:", sum(sapply(tabs0, sum)), "\n")
out <- cbind(u, transitions = N, Y); write.csv(out, "output/03_team_scores.csv", row.names = FALSE, fileEncoding = "UTF-8")
write.csv(A, "output/03_football_groups.csv", row.names = FALSE)
