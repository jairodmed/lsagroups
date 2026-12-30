# Table used in the analysis, code to repeat it, and a paragraph for the report
export_table <- function(st) { ok <- possible_cells(st); tabs <- clean_tabs(st); K <- length(st$codes)
  do.call(rbind, lapply(seq_along(tabs), function(i) data.frame(group = st$units$group[i], unit = st$units$unit[i], given = rep(st$codes, K), target = rep(st$codes, each = K), n = as.vector(tabs[[i]]), ok = as.vector(ok)))) }
q_ <- function(x) paste0("\"", gsub("([\\\\\"])", "\\\\\\1", x), "\"")

r_code <- function(st, given, targets, method, rule5, R, tr) {
  g <- st$groups; two <- length(g) == 2; L <- character(); add <- function(...) L <<- c(L, ...)
  add(paste0("# ", tr("Descargue la tabla con el bot\u00f3n de esta pesta\u00f1a y gu\u00e1rdela como transitions.csv", "Download the table with the button in this tab and save it as transitions.csv")),
      "d <- read.csv(\"transitions.csv\", fileEncoding = \"UTF-8\", colClasses = c(group = \"character\", unit = \"character\"))", "d <- subset(d, ok)",
      paste0("given <- ", q_(given)), paste0("targets <- c(", paste(q_(targets), collapse = ", "), ")"), paste0("groups <- c(", paste(q_(g), collapse = ", "), ")"), "")
  add("four <- function(x, k) {",
      "  a <- sum(x$n[x$given == given & x$target == k]); b <- sum(x$n[x$given == given]) - a",
      "  c <- sum(x$n[x$target == k]) - a; c(a = a, b = b, c = c, d = sum(x$n) - a - b - c) }")
  model <- function(plus) c("model <- function(x, k, add) {", paste0("  # ", tr("cuasiindependencia con un par\u00e1metro para la transici\u00f3n", "quasi-independence with one parameter for the transition")),
      "  used <- union(x$given[x$n > 0], x$target[x$n > 0]); x <- x[x$given %in% used & x$target %in% used, ]", "  x$cell <- as.numeric(x$given == given & x$target == k); x$m <- x$n + add",
      "  coef(summary(suppressWarnings(glm(m ~ given + target + cell, poisson, x))))[\"cell\", 1:2] }")
  score <- c("library(brglm2)   # install.packages(\"brglm2\")", paste0("# ", tr("cuasiindependencia con un par\u00e1metro para la transici\u00f3n y reducci\u00f3n del sesgo", "quasi-independence with one parameter for the transition, and bias reduction")), "score <- function(x, k) {",
      "  used <- union(x$given[x$n > 0], x$target[x$n > 0]); x <- x[x$given %in% used & x$target %in% used, ]", "  x$cell <- as.numeric(x$given == given & x$target == k)",
      "  coef(glm(n ~ given + target + cell, poisson, x, method = brglmFit))[[\"cell\"]] }")
  if (method == "loglin") { add("", "library(lme4)", paste0("# ", tr("modelo log-lineal mixto de todas las transiciones posibles", "mixed log-linear model of all the possible transitions")), "d$unit <- paste(d$group, d$unit); d$group <- factor(d$group, groups)", "for (k in targets) {",
      "  d$cell <- as.numeric(d$given == given & d$target == k)", "  fit <- glmer(n ~ (given + target + cell) * group + (1 | unit:given) + (1 | unit:target) + (0 + cell | unit), d, poisson,", "               control = glmerControl(optimizer = \"nloptwrap\", calc.derivs = FALSE))", "  b <- coef(summary(fit))", paste0("  cat(k, \"\\n\"); print(b[grep(\"^cell:group\", rownames(b)), , drop = FALSE])   # ", tr("diferencia respecto al primer grupo", "difference from the first group")), "}")
    return(paste(L, collapse = "\n")) }
  if (!st$can_repeat) add(if (method == "pooled") model() else score)
  if (method == "pooled") {
    add("", paste0("# ", tr("una tabla por grupo", "one table per group")), "d <- aggregate(n ~ group + given + target, d, sum)", "compare_two <- function(k, g1, g2) {",
        if (st$can_repeat) c("  f <- function(g) { x <- four(d[d$group == g, ], k); if (min(x) == 0) x <- x + .5", "    c(log(x[[\"a\"]] * x[[\"d\"]] / (x[[\"b\"]] * x[[\"c\"]])), sqrt(sum(1 / x))) }")
        else c("  f <- function(g) { x <- d[d$group == g, ]; model(x, k, .5 * (four(x, k)[[\"a\"]] == 0)) }"),
        "  x <- f(g1); y <- f(g2); e <- x[[1]] - y[[1]]; s <- sqrt(x[[2]]^2 + y[[2]]^2)", "  data.frame(target = k, group1 = g1, group2 = g2, difference = e, low = e - 1.96 * s, high = e + 1.96 * s, p = 2 * pnorm(-abs(e / s))) }",
        "pairs <- combn(groups, 2, simplify = FALSE)", "r <- do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(pairs, function(p) compare_two(k, p[1], p[2])))))",
        "r$p_holm <- p.adjust(r$p, \"holm\")", "print(r)")
  } else {
    add("", paste0("# ", tr("una fila por unidad y transici\u00f3n", "one row per unit and transition")), "u <- do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(split(d, paste(d$group, d$unit)), function(x) {",
        "  n <- four(x, k)", if (st$can_repeat) "  y <- log((n[[\"a\"]] + .5) * (n[[\"d\"]] + .5) / ((n[[\"b\"]] + .5) * (n[[\"c\"]] + .5)))" else "  y <- if (n[[\"a\"]] + n[[\"b\"]] == 0 || n[[\"a\"]] + n[[\"c\"]] == 0) NA else score(x, k)",
        if (st$can_repeat) "  if (n[[\"a\"]] + n[[\"b\"]] == 0 || n[[\"a\"]] + n[[\"c\"]] == 0) y <- NA",
        if (rule5 && method != "mixed") "  if (min(n[[1]] + n[[2]], n[[3]] + n[[4]], n[[1]] + n[[3]], n[[2]] + n[[4]]) < 5) y <- NA", "  data.frame(target = k, group = x$group[1], unit = x$unit[1], t(n), y = y) }))))", "u$group <- factor(u$group, groups)", "")
    if (method == "mixed") add("library(lme4)", "for (k in targets) {", "  x <- u[u$target == k, ]", "  long <- data.frame(unit = rep(paste(x$group, x$unit), 2), group = rep(x$group, 2), A = rep(1:0, each = nrow(x)),", "                     n_B = c(x$a, x$c), n_other = c(x$b, x$d))", "  long <- long[long$n_B + long$n_other > 0, ]",
        "  fit <- glmer(cbind(n_B, n_other) ~ A * group + (1 + A | unit), long, binomial,", "               control = glmerControl(optimizer = \"bobyqa\", calc.derivs = FALSE, check.nobs.vs.nRE = \"ignore\"))",
        paste0("  cat(k, \"\\n\"); print(coef(summary(fit)))   # ", tr("A:group = diferencia respecto al primer grupo", "A:group = difference from the first group")), "}")
    else {
      if (st$paired) add("pairs <- combn(groups, 2, simplify = FALSE)", "r <- do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(pairs, function(p) {", "  x <- merge(u[u$target == k & u$group == p[1], ], u[u$target == k & u$group == p[2], ], by = \"unit\"); t <- t.test(x$y.x, x$y.y, paired = TRUE)",
          "  data.frame(target = k, group1 = p[1], group2 = p[2], difference = unname(t$estimate), low = t$conf.int[1], high = t$conf.int[2], t = unname(t$statistic), df = unname(t$parameter), p = t$p.value) }))))", "r$p_holm <- p.adjust(r$p, \"holm\"); print(r)")
      else if (two) add("r <- do.call(rbind, lapply(targets, function(k) { t <- t.test(y ~ group, u[u$target == k, ])", "  data.frame(target = k, difference = unname(t$estimate[1] - t$estimate[2]), low = t$conf.int[1], high = t$conf.int[2], t = unname(t$statistic), df = unname(t$parameter), p = t$p.value) }))", "r$p_holm <- p.adjust(r$p, \"holm\"); print(r)")
      else add("for (k in targets) { cat(k, \"\\n\"); print(oneway.test(y ~ group, u[u$target == k, ])) }", "pairs <- combn(groups, 2, simplify = FALSE)", "r <- do.call(rbind, lapply(targets, function(k) do.call(rbind, lapply(pairs, function(p) {", "  t <- t.test(u$y[u$target == k & u$group == p[1]], u$y[u$target == k & u$group == p[2]])",
          "  data.frame(target = k, group1 = p[1], group2 = p[2], difference = unname(t$estimate[1] - t$estimate[2]), low = t$conf.int[1], high = t$conf.int[2], t = unname(t$statistic), df = unname(t$parameter), p = t$p.value) }))))", "r$p_holm <- p.adjust(r$p, \"holm\"); print(r)")
      if (method == "perm") add("", paste0("# ", tr("permutaciones: se reasignan unidades completas", "permutations: whole units are reassigned")), "set.seed(2026)",
          if (st$paired) c("permute <- function(k, p) { x <- merge(u[u$target == k & u$group == p[1], ], u[u$target == k & u$group == p[2], ], by = \"unit\"); d <- na.omit(x$y.x - x$y.y)", "  f <- function(d) abs(mean(d)) / (sd(d) / sqrt(length(d)))", sprintf("  s <- replicate(%d, f(d * sample(c(-1, 1), length(d), TRUE))); (1 + sum(s >= f(d) - 1e-9)) / %d }", R, R + 1L), "sapply(targets, function(k) sapply(pairs, function(p) permute(k, p)))")
          else c("permute <- function(k, p) { x <- na.omit(u[u$target == k & u$group %in% p, c(\"y\", \"group\")]); g <- factor(x$group); f <- function(g) oneway.test(x$y ~ g)$statistic", sprintf("  s <- replicate(%d, f(sample(g))); (1 + sum(s >= f(g) - 1e-9)) / %d }", R, R + 1L), if (two) "pairs <- list(groups)", "r <- do.call(rbind, lapply(targets, function(k) data.frame(target = k, pair = sapply(pairs, paste, collapse = \" - \"), p = sapply(pairs, function(p) permute(k, p)))))", "r$p_holm <- p.adjust(r$p, \"holm\"); print(r)"))
    }
  }
  paste(L, collapse = "\n")
}

p_text <- function(p) ifelse(is.na(p), "\u2013", ifelse(p < .001, "< .001", ifelse(p > .9995, "> .999", sub("^0", "", formatC(p, digits = 3, format = "f")))))
p_eq <- function(p, name) paste(name, ifelse(is.na(p), "= NA", ifelse(grepl("^[<>]", p_text(p)), p_text(p), paste("=", p_text(p)))))
num <- function(x) gsub("-", "\u2212", f3(x))
report <- function(st, sc, given, targets, method, res, rule5, R, tr) {
  n <- table(factor(st$units$group, st$groups)); T <- tapply(vapply(clean_tabs(st), sum, 0), factor(st$units$group, st$groups), sum); big <- function(x) format(x, big.mark = tr(".", ","), decimal.mark = tr(",", "."), trim = TRUE)
  pooled <- method == "pooled"; k <- length(targets); two <- length(st$groups) == 2
  grp <- paste(if (pooled) sprintf("%s (%s)", st$groups, sprintf(tr("%s transiciones", "%s transitions"), big(T))) else sprintf(tr("%s (%d unidades, %s transiciones)", "%s (%d units, %s transitions)"), st$groups, as.integer(n), big(T)), collapse = "; ")
  a <- sprintf(tr("Se compar\u00f3 entre grupos la asociaci\u00f3n de la conducta dada \u00ab%s\u00bb con la siguiente: %s. La familia const\u00f3 de %d %s: %s.", "We compared between groups the association of the given behavior \u201c%s\u201d with the next one: %s. The family consisted of %d %s: %s."),
    given, grp, k, if (k == 1) tr("transici\u00f3n", "transition") else tr("transiciones", "transitions"), paste(targets, collapse = ", "))
  sc_t <- if (st$can_repeat) tr("el logaritmo de la raz\u00f3n de odds de la tabla 2 \u00d7 2", "the log odds ratio of the 2 \u00d7 2 table") else tr("el par\u00e1metro de la transici\u00f3n en el modelo de cuasiindependencia, porque los c\u00f3digos no pod\u00edan repetirse", "the parameter of the transition in the model of quasi-independence, because codes could not repeat")
  low <- if (nrow(sc)) length(unique(paste(sc$group, sc$unit)[sc$low])) else 0
  b <- if (pooled) sprintf(tr("Se obtuvo una tabla por grupo, y el tama\u00f1o de la asociaci\u00f3n fue %s. Los grupos se compararon con la prueba z de la diferencia. Las conclusiones se limitan a los grupos observados, porque el an\u00e1lisis no tiene en cuenta las diferencias entre participantes.", "There was one table per group, and the size of the association was %s. Groups were compared with the z test of the difference. The conclusions are limited to the groups observed, because the analysis does not take the differences among participants into account."), sc_t)
    else if (method == "mixed") tr("Los grupos se compararon con una regresi\u00f3n log\u00edstica mixta (conducta dada \u00d7 grupo, con intercepto y pendiente aleatorios por unidad).", "Groups were compared with a mixed logistic regression (given behavior \u00d7 group, with random intercepts and slopes for units).")
    else if (method == "loglin") tr("Los grupos se compararon con un modelo log-lineal mixto de las transiciones posibles, con efectos aleatorios de la unidad en la frecuencia de cada c\u00f3digo y en la transici\u00f3n comparada.", "Groups were compared with a mixed log-linear model of the possible transitions, with random effects of the unit on the frequency of each code and on the transition compared.")
    else paste(sprintf(if (st$can_repeat) tr("La puntuaci\u00f3n de cada unidad fue %s, tras sumar .5 a cada frecuencia.", "The score of each unit was %s, with .5 added to each frequency.") else tr("La puntuaci\u00f3n de cada unidad fue %s, estimado con reducci\u00f3n del sesgo (Firth, 1993).", "The score of each unit was %s, estimated with bias reduction (Firth, 1993)."), sc_t),
      if (low == 0) tr("Ninguna unidad tuvo totales de fila o columna inferiores a 5.", "No unit had a row or column total below 5.") else sprintf(tr("En %d unidades alg\u00fan total de fila o columna fue inferior a 5 en alguna transici\u00f3n (%s).", "In %d units some row or column total was below 5 in some transition (%s)."), low, if (rule5) tr("esas puntuaciones se excluyeron", "those scores were excluded") else tr("se conservaron", "they were kept")),
      if (st$paired) tr("Las puntuaciones se compararon con la prueba t para datos emparejados", "Scores were compared with the paired t test") else if (two) tr("Las puntuaciones se compararon con la prueba t de Welch", "Scores were compared with Welch\u2019s t test") else tr("Las puntuaciones se compararon con el an\u00e1lisis de varianza de Welch", "Scores were compared with Welch\u2019s analysis of variance"),
      if (method == "perm") sprintf(tr("y los valores p se obtuvieron con permutaciones (%s).", "and p values were obtained with permutations (%s)."), if (st$paired && min(n) < 14) tr("todas las posibles", "all the possible ones") else big(R)) else tr("(prueba bilateral).", "(two-sided)."))
  c1 <- tr("Los valores p se corrigieron con el m\u00e9todo de Holm.", "The p values were adjusted with Holm\u2019s method.")
  pr <- res$pairs; one <- function(i) sprintf(tr("%s%s: diferencia = %s, IC del 95 %% [%s, %s], %s, %s", "%s%s: difference = %s, 95%% CI [%s, %s], %s, %s"), pr$target[i], if (two) "" else paste0(" (", pr$contrast[i], ")"), num(pr$est[i]), num(pr$lo[i]), num(pr$hi[i]), gsub("-", "\u2212", pr$stat[i]), p_eq(pr$p_adj[i], tr("p ajustada", "adjusted p")))
  ok <- which(!is.na(pr$est))
  o <- if (!is.null(res$omnibus)) paste0(tr("Comparaci\u00f3n global: ", "Overall comparison: "), paste(sprintf("%s, %s, %s", res$omnibus$target, sub("chi2", "\u03c7\u00b2", res$omnibus$stat), p_eq(res$omnibus$p_adj, tr("p ajustada", "adjusted p"))), collapse = "; "), ".")
  e <- if (length(ok)) paste0(if (two) paste0(tr("Diferencias en logaritmo de la raz\u00f3n de odds (", "Differences in log odds ratio ("), pr$contrast[1], "): ") else tr("Por pares: ", "Pairwise: "), paste(vapply(ok, one, ""), collapse = "; "), ".")
  ns <- any(!is.na(pr$p_adj) & pr$p_adj >= .05)
  z <- if (ns) tr("Las diferencias no significativas no demuestran que los grupos sean iguales; sus intervalos indican qu\u00e9 diferencias siguen siendo compatibles con los datos.", "Nonsignificant differences do not show that the groups are equal; their intervals indicate which differences remain compatible with the data.")
  paste(c(a, b, c1, o, e, z), collapse = " ")
}
