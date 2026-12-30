# Codes that cannot repeat. Two groups with the SAME association in the transition compared; Welch's t on one
# score per unit. Part A: scores of the 2 x 2 table and of the model with three corrections. Part B: another
# transition is associated in one of the groups. The association is the parameter of the cell: the weight of
# code 2 after code 1 is multiplied by exp(b), b normal with mean m and SD .3 among units.
source("R/functions.R"); library(parallel); RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
part <- commandArgs(TRUE); if (!length(part)) part <- c("A", "B")
freq <- function(k, K) { x <- if (K == 5) switch(k, equal = rep(1, 5), mild = c(.28, .24, .20, .16, .12), marked = c(.40, .30, .15, .10, .05)) else switch(k, equal = rep(1, K), marked = .75^(0:(K - 1))); x / sum(x) }
# n units, N transitions each; w: relative frequency of the codes, varying among units (SD .2 in the log);
# other: further associations, one row (given, target, log multiplier) per cell. Returns a list of tables.
group <- function(n, N, w, m, other = NULL, repeats = FALSE) { K <- length(w); b <- rnorm(n, m, .3)
  cum <- lapply(1:n, function(u) { P <- matrix(w * exp(rnorm(K, 0, .2)), K, K, byrow = TRUE); P[1, 2] <- P[1, 2] * exp(b[u])
    if (length(other)) P[other[, 1:2, drop = FALSE]] <- P[other[, 1:2, drop = FALSE]] * exp(other[, 3])
    if (!repeats) diag(P) <- 0; t(apply(P / rowSums(P), 1, cumsum)) })
  lapply(cum, function(C) { s <- integer(N + 1); s[1] <- sample(K, 1, prob = w); u <- runif(N)
    for (i in 1:N) s[i + 1] <- min(K, sum(u[i] > C[s[i], ]) + 1)
    matrix(tabulate(s[-(N + 1)] + K * (s[-1] - 1), K * K), K) }) }
two_by_two <- function(tab) { x <- collapse(tab, 1, 2); unname(log_or(x[1], x[2], x[3], x[4])) }
p <- function(a, b) t.test(a, b)$p.value
run <- function(cond, one, R = as.numeric(Sys.getenv("REPS", 1000))) do.call(rbind, lapply(seq_len(nrow(cond)), function(j)
  { set.seed(2026 + j); data.frame(cond[j, ], as.list(colMeans(do.call(rbind, mclapply(1:R, function(i) one(cond[j, ]), mc.cores = 4)), na.rm = TRUE)), row.names = NULL) }))

if ("A" %in% part) {
  cond <- rbind(expand.grid(g2 = c("equal", "mild", "marked"), N1 = c(100, 300), m = 0, K = 5, stringsAsFactors = FALSE)[c(1, 2, 4, 3)],
    data.frame(g2 = "marked", N1 = c(40, 40, 100), K = 5, m = c(0, .7, .7))); cond$N2 <- cond$N1
  cond <- rbind(cond, data.frame(g2 = c("equal", "marked", "equal", "equal", "marked", "equal", "equal"), N1 = 80, K = c(5, 5, 8, 8, 8, 8, 8), m = c(.7, .7, 0, .7, .7, 1.4, -.7), N2 = 300))
  A <- run(cond, function(k) { a <- group(20, k$N1, freq("equal", k$K), k$m); b <- group(20, k$N2, freq(k$g2, k$K), k$m); cells <- k$K * (k$K - 1)
    s <- function(x) rbind(table = sapply(x, two_by_two), half = sapply(x, model_score, 1, 2, constant = .5), two = sapply(x, model_score, 1, 2, constant = 2 / cells), firth = sapply(x, model_score, 1, 2))
    a <- s(a); b <- s(b); r <- unlist(lapply(rownames(a), function(q) c(mean(a[q, ], na.rm = TRUE), mean(b[q, ], na.rm = TRUE), p(a[q, ], b[q, ]) < .05)))
    names(r) <- paste0(rep(c("m1_", "m2_", "sig_"), 4), rep(rownames(a), each = 3)); r })
  print(A, digits = 2, row.names = FALSE); write.csv(A, "output/04_no_repeat_A.csv", row.names = FALSE) }

if ("B" %in% part) {
  cells <- list(none = NULL, same_given = rbind(c(1, 3, 1.5)), same_target = rbind(c(3, 2, 1.5)), reverse = rbind(c(2, 1, 1.5)), unrelated = rbind(c(3, 4, 1.5)), three = rbind(c(1, 3, 1.5), c(3, 2, 1.5), c(4, 5, 1.5)))
  B <- run(expand.grid(other = names(cells), N = c(100, 300), stringsAsFactors = FALSE), function(k) { o <- cells[[k$other]]; w <- freq("equal", 5)
    a <- group(20, k$N, w, 0); b <- group(20, k$N, w, 0, o); s <- function(x, o) sapply(x, model_score, 1, 2, other = o)
    a0 <- s(a, NULL); b0 <- s(b, NULL); a1 <- if (is.null(o)) a0 else s(a, o); b1 <- if (is.null(o)) b0 else s(b, o)
    a2 <- sapply(group(20, k$N, w, 0, repeats = TRUE), two_by_two); b2 <- sapply(group(20, k$N, w, 0, o, repeats = TRUE), two_by_two)
    c(diff_model = mean(b0, na.rm = TRUE) - mean(a0, na.rm = TRUE), sig_model = p(a0, b0) < .05, diff_with_parameters = mean(b1, na.rm = TRUE) - mean(a1, na.rm = TRUE), sig_with_parameters = p(a1, b1) < .05,
      diff_repeats_2x2 = mean(b2) - mean(a2), sig_repeats_2x2 = p(a2, b2) < .05) })
  print(B, digits = 2, row.names = FALSE); write.csv(B, "output/04_no_repeat_B.csv", row.names = FALSE) }
