# Same association in the two groups: how often is it significant in only one of them?
set.seed(2026); R <- 20000; pA <- .25; p1 <- .30; p0 <- (.20 - pA * p1) / (1 - pA)
sim <- function(N) { nA <- rbinom(R, N, pA); a <- rbinom(R, nA, p1); c <- rbinom(R, N - nA, p0); b <- nA - a; d <- N - nA - c
  list(z = (a * d - b * c) * sqrt(N / (nA * (N - nA) * (a + c) * (b + d))),
       y = log((a + .5) * (d + .5) / ((b + .5) * (c + .5))), v = 1 / (a + .5) + 1 / (b + .5) + 1 / (c + .5) + 1 / (d + .5)) }
cat("Q =", round((p1 * (1 - p0) - p0 * (1 - p1)) / (p1 * (1 - p0) + p0 * (1 - p1)), 2), "\n")
out <- do.call(rbind, lapply(list(c(200, 200), c(400, 400), c(800, 800), c(1600, 1600), c(400, 100), c(800, 200), c(1600, 400)), function(n) {
  x <- sim(n[1]); y <- sim(n[2]); f <- function(k) { s <- abs(x$z) > k; t <- abs(y$z) > k; c(mean(s), mean(t), mean(s != t)) }
  data.frame(n1 = n[1], n2 = n[2], t(setNames(f(1.96), c("sig1", "sig2", "one_only"))), t(setNames(f(qnorm(1 - .025 / 25)), c("sig1_25", "sig2_25", "one_only_25"))),
             direct = mean(abs(x$y - y$y) / sqrt(x$v + y$v) > 1.96)) }))
print(round(out, 3), row.names = FALSE); write.csv(out, "output/02_one_group_only.csv", row.names = FALSE)
