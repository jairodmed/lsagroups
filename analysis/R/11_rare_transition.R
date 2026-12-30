# The last row of the table on codes that cannot repeat: eight codes, equal frequencies, negative association (-0.7)
# in both groups, 300 transitions per unit in Group 2. How do the false positives change with the length of the
# sequences of Group 1? Would the totals of the 2 x 2 table give a warning? Does the mixed log-linear model help?
# Runs one length if it is given as an argument (80, 120, 160, or 240), and all of them otherwise.
l <- readLines("R/04_sim_no_repeat.R"); eval(parse(text = l[seq_len(grep('^if \\("A"', l) - 1)])); suppressMessages(library(lme4))
K <- 8; off <- !diag(TRUE, K); g <- row(off)[off]; t <- col(off)[off]; w <- rep(1 / K, K)
smallest <- function(x) { v <- collapse(x, 1, 2); min(v[1] + v[2], v[3] + v[4], v[1] + v[3], v[2] + v[4]) }
# nAGQ = 0: faster fit, needed for the simulation; check = TRUE also uses the default fit
mixed <- function(a, b, q = 0) { n <- length(c(a, b)); L <- data.frame(id = rep(1:n, each = length(g)), group = rep(1:0, each = n / 2 * length(g)), given = factor(g), target = factor(t), cell = +(g == 1 & t == 2), n = unlist(lapply(c(a, b), function(x) x[off])))
  coef(summary(suppressWarnings(suppressMessages(glmer(n ~ (given + target + cell) * group + (1 | id:given) + (1 | id:target) + (0 + cell | id), L, poisson, nAGQ = q, control = glmerControl(optimizer = "nloptwrap", calc.derivs = FALSE))))))["cell:group", c(1, 4)] }
one <- function(N, mix) { a <- group(20, N, w, -.7); b <- group(20, 300, w, -.7); y <- sapply(a, model_score, 1, 2); z <- sapply(b, model_score, 1, 2)
  r <- c(sig_scores = p(y, z) < .05, m1 = mean(y, na.rm = TRUE), m2 = mean(z, na.rm = TRUE), count_1 = mean(sapply(a, `[`, 1, 2)), totals_below_5 = mean(sapply(a, smallest) < 5))
  if (mix) { e <- mixed(a, b); c(r, diff_mixed = e[[1]], sig_mixed = e[[2]] < .05) } else c(r, diff_mixed = NA, sig_mixed = NA) }
lengths <- as.numeric(commandArgs(TRUE)); if (!length(lengths)) lengths <- c(80, 120, 160, 240)
for (N in lengths) { set.seed(2026 + N); r <- do.call(rbind, mclapply(1:1000, function(i) one(N, N == 80 && i <= 400), mc.cores = 4))
  out <- data.frame(N1 = N, N2 = 300, t(colMeans(r, na.rm = TRUE)), mixed_fits = sum(!is.na(r[, "sig_mixed"]))); print(round(out, 3), row.names = FALSE); write.csv(out, sprintf("output/11_rare_%d.csv", N), row.names = FALSE) }
if (80 %in% lengths) { set.seed(1); e <- do.call(rbind, mclapply(1:4, function(i) { a <- group(20, 80, w, -.7); b <- group(20, 300, w, -.7); c(fast = mixed(a, b)[[1]], default = mixed(a, b, 1)[[1]]) }, mc.cores = 4)); cat("Difference with the fast and the default fit, four data sets:\n"); print(round(e, 3)) }
