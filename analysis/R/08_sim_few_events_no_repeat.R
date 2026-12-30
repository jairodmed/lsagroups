# Codes that cannot repeat AND few events per unit: three analyses of the same data.
# scores: Welch's t on the model score; pooled: difference between the scores of the two pooled tables,
# whole units permuted (199); mixed: Poisson log-linear mixed model.
source("R/functions.R"); suppressMessages(library(lme4)); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(2027)
K <- 5; off <- !diag(TRUE, K); g <- row(off)[off]; t <- col(off)[off]; cell <- +(g == 1 & t == 2)
X <- cbind(1, sapply(2:K, function(j) +(g == j)), sapply(2:K, function(j) +(t == j)), cell)
units <- function(n, N, w, m, sd) t(replicate(n, {                          # one row per unit, 20 possible transitions
  P <- matrix(w * exp(rnorm(K, 0, .2)), K, K, byrow = TRUE); P[1, 2] <- P[1, 2] * exp(rnorm(1, m, sd)); diag(P) <- 0; C <- t(apply(P / rowSums(P), 1, cumsum))
  s <- integer(N + 1); s[1] <- sample(K, 1, prob = w); u <- runif(N); for (i in 1:N) s[i + 1] <- min(K, sum(u[i] > C[s[i], ]) + 1)
  matrix(tabulate(s[-(N + 1)] + K * (s[-1] - 1), K * K), K)[off] }))
table_of <- function(x) { m <- matrix(0, K, K); m[off] <- x; m }
fast <- function(y) { y <- y + .1; b <- qr.coef(qr(X), log(y)); for (i in 1:8) { mu <- exp(drop(X %*% b)); s <- drop(solve(crossprod(X, X * mu), crossprod(X, y - mu))); b <- b + s; if (max(abs(s)) < 1e-5) break }; b[["cell"]] }
one <- function(k) { w <- list(equal = rep(.2, 5), marked = c(.40, .30, .15, .10, .05)); n <- k$n
  Z <- rbind(units(n, k$N1, w$equal, k$diff, k$sd), units(n, k$N2, w[[k$g2]], 0, k$sd)); i1 <- 1:n
  y <- apply(Z, 1, function(x) model_score(table_of(x), 1, 2)); tt <- t.test(y[i1], y[-i1])
  S <- colSums(Z); h <- function(i) { a <- colSums(Z[i, ]); tryCatch(fast(a) - fast(S - a), error = function(e) NA) }
  d <- h(i1); r <- replicate(199, h(sample(2 * n, n)))
  L <- data.frame(id = rep(1:(2 * n), each = 20), group = rep(1:0, each = 20 * n), given = factor(g), target = factor(t), cell = cell, n = c(t(Z)))
  f <- tryCatch(suppressMessages(suppressWarnings(glmer(n ~ (given + target + cell) * group + (1 | id:given) + (1 | id:target) + (0 + cell | id), L, poisson, control = glmerControl(optimizer = "nloptwrap", calc.derivs = FALSE)))), error = function(e) NULL)
  e <- if (is.null(f)) c(NA, NA) else summary(f)$coef["cell:group", c(1, 4)]
  c(diff_scores = -diff(unname(tt$estimate)), sig_scores = tt$p.value < .05, diff_pooled = d, sig_pooled = (1 + sum(abs(r) >= abs(d), na.rm = TRUE)) / 200 < .05, diff_mixed = e[[1]], sig_mixed = e[[2]] < .05, no_score = mean(is.na(y))) }
cond <- rbind(expand.grid(n = 20, N1 = 40, N2 = c(40, 150), g2 = c("equal", "marked"), sd = .3, diff = 0, stringsAsFactors = FALSE),
  data.frame(n = c(10, 20, 20), N1 = c(25, 40, 40), N2 = c(25, 40, 40), g2 = c("marked", "marked", "equal"), sd = c(.6, .6, .3), diff = c(0, 0, .6)))
R <- as.numeric(Sys.getenv("REPS", 500)); a <- commandArgs(TRUE); rows <- if (length(a)) as.numeric(a) else seq_len(nrow(cond))
out <- do.call(rbind, lapply(rows, function(j) { set.seed(2027 + j); data.frame(cond[j, ], as.list(colMeans(do.call(rbind, mclapply(1:R, function(i) one(cond[j, ]), mc.cores = 4)), na.rm = TRUE)), row.names = NULL) }))
print(out, digits = 2, row.names = FALSE); write.csv(out, "output/08_few_events_no_repeat.csv", row.names = FALSE)
