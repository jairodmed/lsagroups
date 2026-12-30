# Functions of the tutorial. Base R only.

# Log odds ratio of a 2 x 2 table, .5 added to each count (Gart & Zweifel, 1967)
# a = A->B, b = A->not B, c = not A->B, d = not A->not B
log_or <- function(a, b, c, d) log((a + .5) * (d + .5) / ((b + .5) * (c + .5)))
Q <- function(y) tanh(y / 2)                               # log odds ratio to Yule's Q

# Counts a, b, c, d of the transition given -> target in a table (given in rows)
collapse <- function(tab, given, target) {
  a <- tab[given, target]; b <- sum(tab[given, ]) - a; c <- sum(tab[, target]) - a
  c(a = a, b = b, c = c, d = sum(tab) - a - b - c)
}

# Score of one unit when some transitions are impossible: parameter of the cell in the
# model of quasi-independence, estimated with Firth's (1993) bias reduction. Half the leverage
# of each count is added to it; in a 2 x 2 table every leverage is 1, which gives the .5 of log_or().
# The same estimate: glm(n ~ given + target + cell, poisson, x, method = brglm2::brglmFit)
# possible: logical matrix, FALSE where the transition cannot occur.
# other: further cells with a parameter of their own, one row (given, target) per cell.
# constant: NULL for the bias reduction; a number to add that number to every possible count.
# Returns NA if the unit never used one of the two codes or the parameter cannot be estimated.
model_score <- function(tab, given, target, possible = !diag(TRUE, nrow(tab)), other = NULL, constant = NULL) {
  use <- rowSums(tab) > 0 | colSums(tab) > 0               # codes that the unit used
  if (!use[given] || !use[target]) return(NA)
  g <- row(tab); t <- col(tab); ok <- possible & use[g] & use[t]
  r <- g[ok]; k <- t[ok]; codes <- which(use)[-1]          # one parameter per code as given and as target, except the first
  dummy <- function(x) outer(x, codes, "==") + 0
  more <- if (length(other)) apply(other, 1, function(o) r == o[1] & k == o[2])
  X <- cbind(1, dummy(r), dummy(k), more, r == given & k == target); X <- X[, colSums(X) > 0, drop = FALSE]
  if (qr(X)$rank < ncol(X)) return(NA)
  n <- tab[ok]; b <- qr.coef(qr(X), log(n + .5)); if (!is.null(constant)) y <- n + constant
  for (i in 1:100) {                                       # Fisher scoring
    mu <- exp(drop(X %*% b)); V <- tryCatch(solve(crossprod(X, X * mu)), error = function(e) NULL)
    if (is.null(V)) return(NA)
    if (is.null(constant)) y <- n + mu * rowSums((X %*% V) * X) / 2
    step <- drop(V %*% crossprod(X, y - mu)); m <- max(abs(step)); if (m > 3) step <- step * 3 / m
    b <- b + step; if (m < 1e-7) return(unname(b[ncol(X)]))
  }
  NA
}

# Permutation test of Welch's t for two groups (whole units are permuted)
welch_t <- function(y, g) {
  a <- y[g]; b <- y[!g]; (mean(a) - mean(b)) / sqrt(var(a) / length(a) + var(b) / length(b))
}
permute_welch <- function(y, g, R = 99999) {
  G <- replicate(R, sample(g)); n <- c(sum(g), sum(!g))    # each column, one assignment of units to groups
  s1 <- colSums(y * G); q1 <- colSums(y^2 * G); s2 <- sum(y) - s1; q2 <- sum(y^2) - q1
  v1 <- (q1 - s1^2 / n[1]) / (n[1] - 1); v2 <- (q2 - s2^2 / n[2]) / (n[2] - 1)
  t <- abs((s1 / n[1] - s2 / n[2]) / sqrt(v1 / n[1] + v2 / n[2]))
  (1 + sum(t >= abs(welch_t(y, g)) - 1e-9)) / (R + 1)
}
