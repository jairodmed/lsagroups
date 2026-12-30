# If every transition is possible, how different are the score of the 2 x 2 table and that of the model?
source("R/functions.R"); set.seed(1)
for (K in c(2, 3, 5, 8)) for (N in c(20, 40, 100, 300)) { d <- replicate(300, { w <- rgamma(K, 3); m <- matrix(rmultinom(1, N, outer(w, w)), K, K); x <- collapse(m, 1, 2)
  abs(model_score(m, 1, 2, possible = matrix(TRUE, K, K)) - unname(log_or(x[1], x[2], x[3], x[4]))) })
  cat(K, "codes,", N, "transitions: mean difference", signif(mean(d, na.rm = TRUE), 2), ", maximum", signif(max(d, na.rm = TRUE), 2), "\n") }
