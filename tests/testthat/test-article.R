# Results printed in the article. Those of the soccer data are checked only if soccer_data() has already downloaded them.
has_soccer <- file.exists(lsagroups:::soccer_file())
need <- function() skip_if_not(has_soccer, "soccer_data() has not been run")
if (has_soccer) { soccer <- soccer_data(); soccer_matches <- soccer_data("match") }
four <- c("lateral", "backward", "forward", "shot"); r2 <- function(x) round(x, 2); r3 <- function(x) round(x, 3)

test_that("soccer, all transitions (Table 4)", {
  need()
  r <- compare_groups(lsa_data(soccer, never = "set_piece"), "recovery", four)
  expect_equal(r$method, "welch"); expect_equal(r2(r$pairs$est), c(-.16, -.22, .12, .18)); expect_equal(r3(r$pairs$p_adj), c(.022, .043, .096, .096))
  expect_equal(r2(r$pairs$lo), c(-.26, -.40, -.01, 0)); expect_equal(r2(r$pairs$hi), c(-.05, -.05, .24, .36))
})
test_that("soccer, permutations", {
  need()
  p <- compare_groups(lsa_data(soccer, never = "set_piece"), "recovery", four, "perm", R = 9999)$pairs$p_adj
  expect_true(all(abs(p - c(.022, .042, .096, .096)) < .012))
})
test_that("soccer, without repetitions (Table 5) and with further parameters", {
  need()
  x <- lsa_data(soccer, repeats = FALSE, never = "set_piece"); r <- compare_groups(x, "recovery", four)
  expect_equal(r2(r$pairs$est), c(-.10, -.21, .22, .21)); expect_equal(r3(r$pairs$p_adj), c(.114, .065, .001, .065))
  o <- compare_groups(x, "recovery", four, other = rbind(c("recovery", "shot"), c("shot", "recovery")))$pairs
  expect_equal(r2(o$est[3]), .23); expect_lt(o$p_adj[3], .001)
})
test_that("couples (first example)", {
  r <- compare_groups(lsa_data(couples), "husband: yes", "wife: yes"); expect_equal(r$method, "pooled")
  expect_equal(r2(unlist(r$pairs[c("est", "lo", "hi")], use.names = FALSE)), c(.51, -.16, 1.19)); expect_equal(r3(r$pairs$p), .135)
})
test_that("dependence between teams", {
  need()
  s <- compare_encounters(soccer_matches, "recovery", four, never = "set_piece")$pairs
  expect_equal(r2(s$est), c(-.13, -.23, .15, .10)); expect_equal(r3(s$p_adj), c(.080, .062, .067, .385))
  w <- compare_encounters(soccer_matches, "recovery", four, weights = "precision", never = "set_piece")$pairs
  expect_equal(r3(w$p_adj[1:3]), c(.027, .044, .027))
  skip_on_cran()
  l <- compare_encounters(soccer_matches, "recovery", four, model = "logistic", never = "set_piece")$pairs
  expect_equal(r2(l$est[1:3]), c(-.16, -.23, .15)); expect_equal(r3(l$p_adj[1:3]), c(.008, .021, .026))
})
test_that("simulated examples", {
  x <- compare_groups(lsa_data(dyads), "asks", c("explains", "plays")); expect_equal(x$method, "welch"); expect_lt(x$pairs$p_adj[1], .001); expect_gt(x$pairs$p_adj[2], .05)
  g <- compare_encounters(games, "win", "pass"); expect_equal(c(g$units, g$encounters), c(24, 48)); expect_error(compare_encounters(games, "win", "pass", model = "logistic", repeats = FALSE))
})
