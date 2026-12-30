# Internal engine, shared by the functions of the package and by the application.
# Base R, except the mixed models (lme4).
# A "study" is a list: codes; units = data frame (id, group, unit); tabs = one table of
# transitions per row of units (given in rows, target in columns); never = codes that can
# never be a target; can_repeat; paired = the same units in every group.

Q_of <- function(y) tanh(y / 2)

# ---- Reading the data -------------------------------------------------------------------
# counts: group, unit (optional), given, target, n
# events: group, unit (optional), session (optional), code; one row per event, in order
read_study <- function(d) {
  names(d) <- tolower(trimws(names(d)))
  alias <- c(grupo = "group", unidad = "unit", participante = "unit", participant = "unit", dada = "given", dado = "given",
             objetivo = "target", frecuencia = "n", freq = "n", count = "n", codigo = "code", sesion = "session", setNames(c("code", "session"), c("c\u00f3digo", "sesi\u00f3n")))
  hit <- names(d) %in% names(alias); names(d)[hit] <- alias[names(d)[hit]]
  if (anyDuplicated(names(d))) stop("columns")
  if (!"group" %in% names(d)) stop("columns")
  no_unit <- !"unit" %in% names(d); if (no_unit) d$unit <- "1"
  chr <- intersect(c("group", "unit", "session", "given", "target", "code"), names(d))
  d[chr] <- lapply(d[chr], function(x) trimws(as.character(x)))
  if (all(c("given", "target") %in% names(d))) {
    if (!"n" %in% names(d)) d$n <- 1
    d$n <- suppressWarnings(as.numeric(d$n))
    if (anyNA(d$n) || any(d$n < 0) || any(d$n != round(d$n))) stop("counts")
    if (any(is.na(d[chr]) | d[chr] == "")) stop("empty")
  } else if ("code" %in% names(d)) {
    if (any(is.na(d[chr]) | d[chr] == "")) stop("empty")
    s <- if ("session" %in% names(d)) d$session else rep("1", nrow(d))
    k <- split(seq_len(nrow(d)), paste(d$group, d$unit, s, sep = "\r"))
    d <- do.call(rbind, lapply(k, function(i) if (length(i) > 1) data.frame(group = d$group[i[1]], unit = d$unit[i[1]], given = d$code[i[-length(i)]], target = d$code[i[-1]], n = 1)))
    if (is.null(d)) stop("columns")
  } else stop("columns")
  if (length(unique(d$group)) < 2) stop("one_group")
  codes <- sort(unique(c(d$given, d$target))); if (length(codes) < 2) stop("codes")
  u <- unique(d[c("group", "unit")]); u <- u[order(u$group, u$unit), ]; u$id <- seq_len(nrow(u)); rownames(u) <- NULL
  id <- u$id[match(paste(d$group, d$unit, sep = "\r"), paste(u$group, u$unit, sep = "\r"))]
  tabs <- lapply(u$id, function(i) { x <- d[id == i, ]
    m <- matrix(0, length(codes), length(codes), dimnames = list(codes, codes))
    a <- tapply(x$n, list(factor(x$given, codes), factor(x$target, codes)), sum); a[is.na(a)] <- 0; m[] <- a; m })
  g <- unique(u$group); sets <- split(u$unit, u$group)
  list(codes = codes, units = u, tabs = tabs, groups = g, no_unit = no_unit, never = character(), can_repeat = TRUE, paired = FALSE,
       same_ids = !no_unit && all(vapply(sets, function(s) setequal(s, sets[[1]]), TRUE)) && length(sets[[1]]) > 1,
       repetitions = sum(vapply(tabs, function(m) sum(diag(m)), 0)), total = sum(vapply(tabs, sum, 0)))
}

possible_cells <- function(st) {
  ok <- matrix(TRUE, length(st$codes), length(st$codes), dimnames = list(st$codes, st$codes))
  if (!st$can_repeat) diag(ok) <- FALSE
  ok[, st$codes %in% st$never] <- FALSE; ok
}
clean_tabs <- function(st) { ok <- possible_cells(st); lapply(st$tabs, function(m) { m[!ok] <- 0; m }) }
lost_transitions <- function(st) { ok <- possible_cells(st); sum(vapply(st$tabs, function(m) sum(m[!ok]), 0)) }

# ---- Scores ------------------------------------------------------------------------------
four <- function(m, given, target) { a <- m[given, target]; b <- sum(m[given, ]) - a; c <- sum(m[, target]) - a
  c(a = a, b = b, c = c, d = sum(m) - a - b - c) }
smallest <- function(x) min(x["a"] + x["b"], x["c"] + x["d"], x["a"] + x["c"], x["b"] + x["d"])
score_2x2 <- function(x) unname(log((x["a"] + .5) * (x["d"] + .5) / ((x["b"] + .5) * (x["c"] + .5))))

# Score of one unit when some transitions are impossible: parameter of the cell in the model of
# quasi-independence, with Firth's (1993) bias reduction (half its leverage added to each count).
# In a 2 x 2 table every leverage is 1, which gives score_2x2(); in larger tables without zeros the two practically coincide. Same as glm(..., method = brglm2::brglmFit)
# other: further cells with a parameter of their own, one row (given, target) per cell
score_model <- function(m, given, target, ok, other = NULL) {
  codes <- rownames(m); given <- match(given, codes); target <- match(target, codes)
  use <- rowSums(m) > 0 | colSums(m) > 0; if (!use[given] || !use[target]) return(NA)
  g <- row(m); t <- col(m); k <- ok & use[g] & use[t]; if (!k[given, target]) return(NA)
  r <- g[k]; s <- t[k]; u <- which(use)[-1]; X <- cbind(1, outer(r, u, "==") + 0, outer(s, u, "==") + 0,
    if (NROW(other)) vapply(seq_len(nrow(other)), function(j) (r == match(other[j, 1], codes) & s == match(other[j, 2], codes)) + 0, numeric(length(r))), r == given & s == target)
  X <- X[, colSums(X) > 0, drop = FALSE]; if (qr(X)$rank < ncol(X)) return(NA)
  n <- m[k]; b <- qr.coef(qr(X), log(n + .5))
  for (i in 1:100) { mu <- exp(drop(X %*% b)); V <- tryCatch(solve(crossprod(X, X * mu)), error = function(e) NULL); if (is.null(V)) return(NA)
    d <- drop(V %*% crossprod(X, n + mu * rowSums((X %*% V) * X) / 2 - mu)); w <- max(abs(d)); b <- b + if (w > 3) d * 3 / w else d
    if (w < 1e-7) return(unname(b[ncol(X)])) }
  NA
}
# The same parameter without bias reduction and with its standard error, for one table per group
fit_cell <- function(m, given, target, ok, add = .5) {
  use <- rowSums(m) > 0 | colSums(m) > 0; g <- row(m); t <- col(m)
  k <- ok & use[g] & use[t]; codes <- rownames(m)
  d <- data.frame(n = m[k] + add, r = factor(codes[g[k]]), s = factor(codes[t[k]]), cell = as.numeric(g[k] == match(given, codes) & t[k] == match(target, codes)))
  if (!any(d$cell == 1) || nlevels(d$r) < 2 || nlevels(d$s) < 2) return(c(est = NA, se = NA))
  f <- suppressWarnings(glm(n ~ r + s + cell, poisson, d)); e <- coef(summary(f))
  if (!"cell" %in% rownames(e)) return(c(est = NA, se = NA))
  c(est = e["cell", 1], se = e["cell", 2])
}
unit_scores <- function(st, given, targets, other = NULL) {
  tabs <- clean_tabs(st); ok <- possible_cells(st)
  do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(seq_along(tabs), function(i) {
    x <- four(tabs[[i]], given, k); s <- smallest(x)
    y <- if (x["a"] + x["b"] == 0 || x["a"] + x["c"] == 0) NA else if (st$can_repeat && !NROW(other)) score_2x2(x) else score_model(tabs[[i]], given, k, ok, other[!(other[, 1] == given & other[, 2] == k), , drop = FALSE])
    data.frame(target = k, group = st$units$group[i], unit = st$units$unit[i], t(x), low = s < 5, y = y) }))))
}

# ---- Comparisons -------------------------------------------------------------------------
pairs_of <- function(g) combn(g, 2, simplify = FALSE)
row_of <- function(target, contrast, est, lo, hi, stat, p) data.frame(target, contrast, est, lo, hi, stat, p)
f3 <- function(x, d = 2) formatC(x, digits = d, format = "f")

welch_F <- function(S, SS, n) {                               # columns: assignments; rows: groups
  m <- S / n; v <- pmax((SS - S^2 / n) / (n - 1), 1e-12); w <- n / v; W <- colSums(w); k <- length(n)
  M <- colSums(w * m) / W; A <- colSums(w * sweep(m, 2, M)^2) / (k - 1)
  L <- colSums((1 - sweep(w, 2, W, "/"))^2 / (n - 1)); A / (1 + 2 * (k - 2) / (k^2 - 1) * L)
}
perm_p <- function(y, g, R) {
  g <- factor(g); n <- as.vector(table(g)); G <- cbind(as.integer(g), replicate(R, sample(as.integer(g))))
  S <- t(vapply(seq_along(n), function(j) colSums(y * (G == j)), numeric(R + 1))); SS <- t(vapply(seq_along(n), function(j) colSums(y^2 * (G == j)), numeric(R + 1)))
  f <- welch_F(S, SS, n); mean(f >= f[1] - 1e-9)
}
perm_paired <- function(d, R) { n <- length(d); e <- n < 14
  s <- if (e) t(as.matrix(expand.grid(rep(list(c(1, -1)), n)))) else cbind(1, matrix(sample(c(1, -1), n * R, TRUE), n))
  x <- s * d; t <- abs(colMeans(x)) / sqrt(pmax(apply(x, 2, var), 1e-12) / n); mean(t >= t[1] - 1e-9) }

two <- function(a, b, target, name, method, paired, R) {
  if (paired) { k <- !is.na(a) & !is.na(b); a <- a[k]; b <- b[k] } else { a <- a[!is.na(a)]; b <- b[!is.na(b)] }
  if (length(a) < 2 || length(b) < 2 || (paired && sd(a - b) < 1e-10) || (!paired && sd(a) + sd(b) < 1e-10)) return(row_of(target, name, NA, NA, NA, "", NA))
  t <- t.test(a, b, paired = paired); est <- if (paired) mean(a - b) else mean(a) - mean(b)
  p <- if (method == "perm") { if (paired) perm_paired(a - b, R) else perm_p(c(a, b), rep(1:2, c(length(a), length(b))), R) } else t$p.value
  row_of(target, name, est, t$conf.int[1], t$conf.int[2], sprintf("t(%s) = %s", f3(t$parameter, if (paired) 0 else 1), f3(t$statistic)), p)
}
# method: "welch", "perm", "mixed", "loglin", "pooled". Returns omnibus (three or more groups) and pairs
compare <- function(st, sc, method, R = 9999, seed = 2026, rule5 = FALSE, nAGQ = 1) {
  set.seed(seed); g <- st$groups; targets <- unique(sc$target); given <- attr(sc, "given"); ps <- pairs_of(g)
  if (rule5) sc$y[sc$low] <- NA
  lab <- function(p) paste(p[1], "-", p[2]); omni <- NULL
  if (method %in% c("welch", "perm")) {
    pr <- do.call(rbind, lapply(targets, function(k) { x <- sc[sc$target == k, ]
      do.call(rbind, lapply(ps, function(p) { a <- x[x$group == p[1], ]; b <- x[x$group == p[2], ]
        if (st$paired) b <- b[match(a$unit, b$unit), ]; two(a$y, b$y, k, lab(p), method, st$paired, R) })) }))
    if (length(g) > 2 && !st$paired) omni <- do.call(rbind, lapply(targets, function(k) { x <- sc[sc$target == k & !is.na(sc$y), ]
      if (length(unique(x$group)) < length(g) || any(tapply(x$y, x$group, function(v) length(v) < 2 || sd(v) < 1e-10))) return(data.frame(target = k, stat = "", p = NA))
      o <- oneway.test(y ~ group, x)
      data.frame(target = k, stat = sprintf("F(%d, %s) = %s", as.integer(o$parameter[1]), f3(o$parameter[2], 1), f3(o$statistic)), p = if (method == "perm") perm_p(x$y, x$group, R) else o$p.value) }))
  } else if (method == "mixed") {
    pr <- NULL
    for (k in targets) { x <- sc[sc$target == k, ]
      L <- data.frame(unit = rep(paste(x$group, x$unit), 2), group = factor(rep(x$group, 2), g), A = rep(1:0, each = nrow(x)), B = c(x$a, x$c), other = c(x$b, x$d))
      if (st$paired) L$unit <- rep(x$unit, 2)
      L <- L[L$B + L$other > 0, ]; ctl <- lme4::glmerControl(optimizer = "bobyqa", calc.derivs = FALSE, check.nobs.vs.nRE = "ignore")
      f <- try(suppressMessages(suppressWarnings(lme4::glmer(cbind(B, other) ~ A * group + (1 + A | unit), L, binomial, control = ctl))), silent = TRUE)
      if (inherits(f, "try-error")) { for (p in ps) pr <- rbind(pr, row_of(k, lab(p), NA, NA, NA, "", NA)); if (length(g) > 2) omni <- rbind(omni, data.frame(target = k, stat = "", p = NA)); next }
      z <- contrasts_of(f, "A:group", g, ps, k, lab); pr <- rbind(pr, z$pairs); omni <- rbind(omni, z$omnibus)
    }
  } else if (method == "loglin") {
    pr <- NULL
    for (k in targets) { f <- try(fit_loglin(st, given, k, nAGQ), silent = TRUE)
      if (inherits(f, "try-error")) { for (p in ps) pr <- rbind(pr, row_of(k, lab(p), NA, NA, NA, "", NA)); if (length(g) > 2) omni <- rbind(omni, data.frame(target = k, stat = "", p = NA)); next }
      z <- contrasts_of(f, "cell:group", g, ps, k, lab); pr <- rbind(pr, z$pairs); omni <- rbind(omni, z$omnibus) }
  } else {                                                    # pooled: one table per group
    P <- group_scores(st, given, targets); pr <- NULL
    for (k in targets) { x <- P[P$target == k, ]
      for (p in ps) { a <- x[x$group == p[1], ]; b <- x[x$group == p[2], ]; e <- a$est - b$est; s <- sqrt(a$se^2 + b$se^2); pr <- rbind(pr, row_of(k, lab(p), e, e - 1.96 * s, e + 1.96 * s, sprintf("z = %s", f3(e / s)), 2 * pnorm(-abs(e / s)))) }
      if (length(g) > 2) { w <- 1 / x$se^2; q <- sum(w * (x$est - sum(w * x$est) / sum(w))^2); omni <- rbind(omni, data.frame(target = k, stat = sprintf("chi2(%d) = %s", length(g) - 1L, f3(q)), p = pchisq(q, length(g) - 1, lower.tail = FALSE))) } }
  }
  # Family: every difference examined (all the pairs of groups in all the transitions)
  if (!is.null(omni)) omni$p_adj <- p.adjust(omni$p, "holm")
  pr$p_adj <- p.adjust(pr$p, "holm")
  list(omnibus = omni, pairs = pr)
}

# Differences between groups in a mixed model; prefix: name of the coefficients of the groups, without the group.
# df: degrees of freedom of a t test, or Inf for z
contrasts_of <- function(f, prefix, g, ps, target, lab, df = Inf) {
  b <- lme4::fixef(f); V <- as.matrix(stats::vcov(f)); nm <- names(b); col <- function(h) paste0(prefix, h); q <- qt(.975, df); sym <- if (is.finite(df)) sprintf("t(%d)", as.integer(df)) else "z"
  ct <- function(h) { v <- setNames(numeric(length(b)), nm); if (h != g[1]) v[col(h)] <- 1; v }
  pr <- do.call(rbind, lapply(ps, function(p) { v <- ct(p[1]) - ct(p[2]); e <- sum(v * b); s <- sqrt(drop(v %*% V %*% v)); row_of(target, lab(p), e, e - q * s, e + q * s, sprintf("%s = %s", sym, f3(e / s)), 2 * pt(-abs(e / s), df)) }))
  om <- if (length(g) > 2) { i <- match(vapply(g[-1], col, ""), nm); w <- drop(b[i] %*% solve(V[i, i]) %*% b[i]); data.frame(target = target, stat = sprintf("chi2(%d) = %s", length(i), f3(w)), p = pchisq(w, length(i), lower.tail = FALSE)) }
  list(pairs = pr, omnibus = om)
}
# Mixed log-linear model of all the possible transitions, for codes that cannot repeat
fit_loglin <- function(st, given, target, nAGQ = 1) {
  ok <- possible_cells(st); tabs <- clean_tabs(st); S <- Reduce(`+`, tabs); use <- rowSums(S) > 0 | colSums(S) > 0; ok <- ok & outer(use, use, "&")
  L <- do.call(rbind, lapply(seq_along(tabs), function(i) data.frame(id = i, group = st$units$group[i], from = st$codes[row(ok)[ok]], to = st$codes[col(ok)[ok]], n = tabs[[i]][ok])))
  L$group <- factor(L$group, st$groups); L$cell <- as.numeric(L$from == given & L$to == target)
  suppressMessages(suppressWarnings(lme4::glmer(n ~ (from + to + cell) * group + (1 | id:from) + (1 | id:to) + (0 + cell | id), L, poisson, nAGQ = nAGQ, control = lme4::glmerControl(optimizer = "nloptwrap", calc.derivs = FALSE))))
}

# One table per group: log odds ratio, standard error, and adjusted residual of each group
group_scores <- function(st, given, targets) {
  tabs <- clean_tabs(st); ok <- possible_cells(st)
  do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(st$groups, function(h) { m <- Reduce(`+`, tabs[st$units$group == h]); x <- four(m, given, k)
    if (st$can_repeat) { if (min(x) == 0) x <- x + .5; e <- unname(log(x["a"] * x["d"] / (x["b"] * x["c"]))); s <- sqrt(sum(1 / x)); y <- four(m, given, k); r <- prod(c(sum(y[1:2]), sum(y[3:4]), y[1] + y[3], y[2] + y[4]))
      z <- unname((y["a"] * y["d"] - y["b"] * y["c"]) * sqrt(sum(y) / r)) }
    else { f <- fit_cell(m, given, k, ok, add = if (m[given, k] == 0) .5 else 0); e <- f[["est"]]; s <- f[["se"]]; z <- qi_residual(m, given, k, ok) }
    data.frame(target = k, group = h, n = sum(m), est = e, se = s, z = z) }))))
}
qi_residual <- function(m, given, target, ok) { use <- rowSums(m) > 0 | colSums(m) > 0; codes <- rownames(m); g <- row(m); t <- col(m); k <- ok & use[g] & use[t]
  d <- data.frame(n = m[k], r = factor(codes[g[k]]), s = factor(codes[t[k]])); f <- suppressWarnings(glm(n ~ r + s, poisson, d)); z <- residuals(f, "pearson") / sqrt(1 - hatvalues(f))
  unname(z[d$r == given & d$s == target]) }

# ---- Recommendation ----------------------------------------------------------------------
# Follows Figure 1 and Table 2 of the article. Conventions: fewer than 20 units (Bakeman et al., 1996);
# total below 5 (Bakeman & Quera, 2011). Conventions of the authors: "many" units below 5 = more than 20 %;
# if codes cannot repeat, a transition that occurs fewer than two times per unit, on average, in some group is rare.
RARE <- 2; MANY <- .20
recommend <- function(st, sc) {
  n <- table(factor(st$units$group, st$groups)); low <- if (nrow(sc)) max(tapply(sc$low, sc$target, mean)) else 0
  count <- tapply(sc$a, list(sc$target, sc$group), mean); valid <- min(tapply(!is.na(sc$y), list(sc$target, sc$group), sum)); many <- low > MANY
  rare <- if (st$can_repeat) character() else rownames(count)[apply(count, 1, min) < RARE]
  absent <- if (st$can_repeat) 0L else sum(vapply(clean_tabs(st), function(m) any(rowSums(m) == 0 & colSums(m) == 0), TRUE))
  out <- function(method, why, available) list(method = method, why = why, low = low, n = n, available = available, rare = rare, count = min(count), absent = absent)
  if (min(n) < 2 || (valid < 2 && !length(rare))) return(out("pooled", "pooled", "pooled"))
  enough <- min(n) > 2 && !st$paired
  av <- c("welch", "perm", if (enough && st$can_repeat) "mixed", if (enough && !st$can_repeat) "loglin", "pooled")
  few <- (if (st$paired) n[1] else sum(n)) < 20
  m <- if (many && "mixed" %in% av) "mixed" else if (length(rare) && "loglin" %in% av) "loglin" else if (few) "perm" else "welch"
  out(m, if (many && !m %in% c("mixed", "loglin")) paste0(m, "_low") else m, av)
}

# ---- Demonstration: the same association in two groups ------------------------------------
demo_same <- function(n1, n2, Q, tests, R = 5000, seed = 1) {
  set.seed(seed); or <- (1 + Q) / (1 - Q); pA <- .25; pB <- .20
  p0 <- if (abs(or - 1) < 1e-9) pB else uniroot(function(p) pA * plogis(qlogis(p) + log(or)) + (1 - pA) * p - pB, c(1e-6, 1 - 1e-6), tol = 1e-10)$root
  p1 <- plogis(qlogis(p0) + log(or)); crit <- qnorm(1 - .025 / tests)
  s <- function(N) { nA <- pmin(pmax(rbinom(R, N, pA), 1), N - 1); a <- rbinom(R, nA, p1); c <- rbinom(R, N - nA, p0); b <- nA - a; d <- N - nA - c
    z <- (a * d - b * c) * sqrt(N / (nA * (N - nA) * pmax(a + c, 1) * (b + d)))
    list(z = z, y = log((a + .5) * (d + .5) / ((b + .5) * (c + .5))), v = 1 / (a + .5) + 1 / (b + .5) + 1 / (c + .5) + 1 / (d + .5)) }
  x <- s(n1); y <- s(n2); s1 <- abs(x$z) > crit; s2 <- abs(y$z) > crit
  list(both = mean(s1 & s2), only1 = mean(s1 & !s2), only2 = mean(s2 & !s1), none = mean(!s1 & !s2), direct = mean(abs(x$y - y$y) / sqrt(x$v + y$v) > 1.96), crit = crit)
}
# Demonstration: codes that cannot repeat, no association. Expected score of A -> B in the 2 x 2 table
demo_base <- function(w) { w <- w / sum(w); K <- length(w); P <- matrix(w, K, K, byrow = TRUE); diag(P) <- 0; P <- P / rowSums(P)
  s <- w * (1 - w); s <- s / sum(s); J <- s * P; a <- J[1, 2]; b <- sum(J[1, ]) - a; c <- sum(J[, 2]) - a; log(a * (1 - a - b - c) / (b * c)) }
