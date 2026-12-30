sim <- function(n, N, codes = 5, repeats = FALSE, w = rep(1, codes), groups = c("g1", "g2")) { set.seed(1); do.call(rbind, lapply(groups, function(g) do.call(rbind, lapply(seq_len(n), function(u) { s <- integer(N + 1); s[1] <- 1
  for (i in 1:N) { p <- w; if (!repeats) p[s[i]] <- 0; s[i + 1] <- sample(codes, 1, prob = p) }; data.frame(group = g, unit = paste0(g, u), code = LETTERS[s]) })))) }
m <- function(d, ...) recommend_method(lsa_data(d, ...), "A", "B")

test_that("the recommendation follows Figure 1 and Table 2", {
  expect_equal(m(sim(12, 200, repeats = TRUE))$method, "welch"); expect_equal(m(sim(12, 200), repeats = FALSE)$method, "welch")
  expect_equal(m(sim(6, 200, repeats = TRUE))$method, "perm"); expect_equal(m(sim(6, 200), repeats = FALSE)$method, "perm")
  expect_equal(m(sim(12, 15, repeats = TRUE))$method, "mixed")
  few <- m(sim(12, 60, w = c(1, 1, 4, 4, 4) / 14 * c(1.2, 1.2, 1, 1, 1)), repeats = FALSE); expect_false("mixed" %in% few$available); expect_true("loglin" %in% few$available)
  rare <- m(sim(12, 60, codes = 8), repeats = FALSE); expect_equal(rare$method, "loglin"); expect_equal(rare$rare, "B"); expect_lt(rare$occurrences, 2)
  expect_equal(m(sim(1, 300, repeats = TRUE))$method, "pooled")
  d <- sim(12, 200, repeats = TRUE); d$unit <- sub("g[12]", "", d$unit); expect_equal(m(d, paired = TRUE)$method, "perm"); expect_error(lsa_data(sim(3, 50), paired = TRUE), "same units")
})
test_that("whole units are permuted", {
  y <- c(rnorm(8), rnorm(8, 3)); g <- rep(1:2, each = 8); e <- combn(16, 8); obs <- abs(t.test(y[1:8], y[9:16])$statistic)
  exact <- mean(apply(e, 2, function(i) abs(t.test(y[i], y[-i])$statistic)) >= obs - 1e-9); set.seed(3)
  expect_lt(abs(lsagroups:::perm_p(y, g, 9999) - exact), .005)
  # the p value depends only on one score per unit: multiplying the rows of the data does not change the number of values permuted
  x <- lsa_data(sim(5, 200, repeats = TRUE)); r <- compare_groups(x, "A", "B", "perm", R = 199); expect_equal(nrow(r$scores), 10)
})
test_that("Holm's correction covers all the comparisons", {
  x <- lsa_data(classroom); r <- compare_groups(x, "question", c("answer", "comment"), "welch"); expect_equal(nrow(r$pairs), 6)
  expect_equal(r$pairs$p_adj, p.adjust(r$pairs$p, "holm")); expect_equal(r$omnibus$p_adj, p.adjust(r$omnibus$p, "holm"))
  s <- r$scores[r$scores$target == "answer", ]; expect_equal(r$pairs$p[1], t.test(s$y[s$group == "Control"], s$y[s$group == "Guided"])$p.value)
})
test_that("scores agree with brglm2, and both scores practically coincide if every transition is possible", {
  x <- lsa_data(dyads); y <- score_units(x, "asks", "explains"); ok <- lsagroups:::possible_cells(x)
  z <- vapply(lsagroups:::clean_tabs(x), lsagroups:::score_model, 0, "asks", "explains", ok); expect_lt(max(abs(z - y$y)), .001)
  skip_if_not_installed("brglm2"); x <- lsa_data(dyads, repeats = FALSE); d <- report_data(x); d <- d[d$ok & d$unit %in% c("W01", "W02", "C01"), ]
  d$cell <- d$given == "asks" & d$target == "explains"; y <- score_units(x, "asks", "explains")
  for (k in split(d, paste(d$group, d$unit), drop = TRUE)) { f <- glm(n ~ given + target + cell, poisson, k, method = brglm2::brglmFit); expect_equal(coef(f)[["cellTRUE"]], y$y[y$group == k$group[1] & y$unit == k$unit[1]], tolerance = 1e-4) }
})
test_that("warnings about missing codes and invalid requests", {
  d <- sim(12, 200); d <- d[!(d$unit == "g11" & d$code == "E"), ]; d <- d[c(TRUE, d$code[-1] != d$code[-nrow(d)] | d$unit[-1] != d$unit[-nrow(d)]), ]
  expect_equal(m(d, repeats = FALSE)$absent, 1L); x <- lsa_data(d, repeats = FALSE); expect_error(compare_groups(x, "A", "A"), "Impossible"); expect_error(compare_groups(x, "A", "B", "mixed"), "cannot be applied")
})
test_that("the random numbers of the session are not changed", { set.seed(5); a <- runif(1); set.seed(5); compare_groups(lsa_data(classroom), "question", "answer", "perm", R = 99); expect_equal(runif(1), a) })
test_that("the code generated runs and gives the same results", {
  skip_on_cran(); skip_if_not_installed("brglm2"); old <- setwd(tempdir()); on.exit(setwd(old))
  one <- function(x, given, targets, method, name) { r <- compare_groups(x, given, targets, method, R = 199); write.csv(report_data(r), "transitions.csv", row.names = FALSE, fileEncoding = "UTF-8")
    e <- new.env(); utils::capture.output(eval(parse(text = report_code(r)), e)); if (!is.null(name)) expect_equal(e$r[[name]], r$pairs$est, tolerance = 1e-3); if (method != "perm" && !is.null(name)) expect_equal(e$r$p_holm, r$pairs$p_adj, tolerance = 1e-3); if (is.null(name)) e }
  s <- lsa_data(dyads); q <- lsa_data(dyads, repeats = FALSE); k <- lsa_data(classroom); two <- c("explains", "plays")
  one(s, "asks", two, "welch", "difference"); one(q, "asks", two, "welch", "difference"); one(k, "question", c("answer", "comment"), "welch", "difference")
  one(s, "asks", two, "pooled", "difference"); one(q, "asks", two, "pooled", "difference"); one(k, "question", "answer", "pooled", "difference")
  expect_length(one(s, "asks", two, "perm", NULL)$r$p_holm, 2); expect_length(one(k, "question", "answer", "perm", NULL)$r$p_holm, 3)
  e <- one(q, "asks", "explains", "loglin", NULL); r <- compare_groups(q, "asks", "explains", "loglin"); expect_equal(-lme4::fixef(e$fit)[["cell:groupWorkshop"]], r$pairs$est, tolerance = 1e-3)
  one(k, "question", "answer", "mixed", NULL)
})
