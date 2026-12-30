# Few units: Welch's t, permutation of the mean difference, and permutation of Welch's t. No difference between groups.
source("R/functions.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
cond <- data.frame(n1 = c(5, 8, 10, 6, 6, 6), n2 = c(5, 8, 10, 15, 15, 15), sd1 = c(1, 1, 1, 1, 1.6, 1), sd2 = c(1, 1, 1, 1, 1, 1.6)); R <- 3000; B <- 499
out <- do.call(rbind, lapply(seq_len(nrow(cond)), function(j) { k <- cond[j, ]; g <- rep(c(TRUE, FALSE), c(k$n1, k$n2)); n <- length(g)
  r <- do.call(rbind, mclapply(1:R, function(i) { y <- rnorm(n, 0, ifelse(g, k$sd1, k$sd2))
    P <- cbind(g, replicate(B, sample(g))); s1 <- colSums(P * y); q1 <- colSums(P * y^2); m1 <- s1 / k$n1; m2 <- (sum(y) - s1) / k$n2
    v1 <- (q1 - k$n1 * m1^2) / (k$n1 - 1); v2 <- (sum(y^2) - q1 - k$n2 * m2^2) / (k$n2 - 1); d <- abs(m1 - m2); w <- d / sqrt(v1 / k$n1 + v2 / k$n2)
    c(t.test(y[g], y[!g])$p.value, t.test(y[g], y[!g], var.equal = TRUE)$p.value, mean(d >= d[1] - 1e-9), mean(w >= w[1] - 1e-9)) }, mc.cores = 4))
  data.frame(k, welch = mean(r[, 1] < .05), student = mean(r[, 2] < .05), perm_diff = mean(r[, 3] <= .05), perm_welch = mean(r[, 4] <= .05)) }))
print(out, digits = 3, row.names = FALSE); write.csv(out, "output/06_few_units.csv", row.names = FALSE)
