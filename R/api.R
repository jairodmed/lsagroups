#' lsagroups: compare transitions across groups in lag sequential analysis
#'
#' The question is whether a transition, a given behavior followed at Lag 1 by a target behavior, is
#' associated to a different degree in different groups. Prepare the data with [lsa_data()], compare the
#' groups with [compare_groups()], or open the application with [run_app()].
#' @keywords internal
#' @importFrom stats aggregate anova ave binomial coef glm hatvalues na.omit oneway.test p.adjust
#'   pchisq plogis pnorm poisson pt qlogis qnorm qt rbinom residuals sd setNames sigma t.test uniroot var vcov
#' @importFrom utils combn read.csv
"_PACKAGE"

keep_seed <- function(code) {          # evaluates code without changing the random numbers of the session
  env <- globalenv(); old <- if (exists(".Random.seed", env, inherits = FALSE)) get(".Random.seed", env)
  on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = env)) else assign(".Random.seed", old, env))
  code
}
MESSAGES <- c(columns = "The required columns were not found: group and code, or group, given, target, and n.",
  counts = "The column n must contain only nonnegative whole numbers.", empty = "There are empty cells in the group, unit, or code columns.",
  one_group = "More than one group is needed.", codes = "At least two codes are needed.")

#' Prepare the data
#'
#' @param data A data frame, or the path of a CSV file, in one of two formats: one row per event, in order, with
#'   the columns `group`, `unit`, `code`, and optionally `session`; or one row per transition with the columns
#'   `group`, `unit`, `given`, `target`, and `n`. Transitions not listed count as zero. Without the column `unit`,
#'   there is one table per group.
#' @param repeats Can a code follow itself? If `FALSE`, repetitions are excluded and the diagonal of the table is
#'   treated as structural zeros. The answer depends on the coding rules, not on the data.
#' @param never Codes that can never follow another.
#' @param paired Were the same units observed in all the groups (occasions or conditions)?
#' @return An object of class `lsa_data`.
#' @examples
#' x <- lsa_data(dyads)
#' x
#' @export
lsa_data <- function(data, repeats = TRUE, never = NULL, paired = FALSE) {
  if (is.character(data) && length(data) == 1) data <- read.csv(data, fileEncoding = "UTF-8")
  x <- tryCatch(read_study(as.data.frame(data)), error = function(e) { m <- conditionMessage(e); stop(if (m %in% names(MESSAGES)) MESSAGES[[m]] else m, call. = FALSE) })
  if (length(bad <- setdiff(never, x$codes))) stop("Codes not found in the data: ", paste(bad, collapse = ", "), call. = FALSE)
  if (paired && !x$same_ids) stop("If paired = TRUE, every group must contain the same units.", call. = FALSE)
  x$can_repeat <- isTRUE(repeats); x$never <- as.character(never); x$paired <- isTRUE(paired)
  structure(x, class = "lsa_data")
}
#' @export
print.lsa_data <- function(x, ...) {
  n <- table(factor(x$units$group, x$groups)); cat("Groups: ", paste0(names(n), " (", n, if (x$no_unit) " table)" else " units)", collapse = ", "), "\n", sep = "")
  cat("Codes: ", paste(x$codes, collapse = ", "), "\n", "Transitions: ", x$total, "; excluded as impossible: ", lost_transitions(x), "\n", sep = "")
  cat(if (x$can_repeat) "Codes can repeat: score of the 2 x 2 table\n" else "Codes cannot repeat: score of the model of quasi-independence\n"); invisible(x)
}
check <- function(x, given, targets) {
  if (!inherits(x, "lsa_data")) stop("Prepare the data with lsa_data() first.", call. = FALSE)
  if (length(given) != 1) stop("Choose one given behavior.", call. = FALSE)
  if (length(bad <- setdiff(c(given, targets), x$codes))) stop("Codes not found in the data: ", paste(bad, collapse = ", "), call. = FALSE)
  ok <- possible_cells(x)[given, targets]; if (!all(ok)) stop("Impossible transitions: ", paste(given, "->", targets[!ok], collapse = ", "), call. = FALSE)
}
check_other <- function(x, other) { if (is.null(other)) return(NULL); other <- matrix(as.character(as.matrix(other)), ncol = 2)
  if (!all(other %in% x$codes) || !all(possible_cells(x)[other])) stop("`other` must contain possible transitions, one per row (given, target).", call. = FALSE); other }

#' One score per unit
#'
#' If codes can repeat, the score is the log odds ratio of the 2 x 2 table with .5 added to each frequency. If not,
#' it is the parameter of the transition in the model of quasi-independence, estimated with the bias reduction of
#' Firth (1993). That parameter is a conditional association: it depends on the transitions considered possible and
#' on the other terms of the model.
#' @param x An object created with [lsa_data()].
#' @param given The given behavior.
#' @param targets One or more target behaviors.
#' @param other Optional. Further transitions with a parameter of their own, for sensitivity analyses: a matrix or
#'   data frame with one row per transition (given, target).
#' @return A data frame with one row per unit and target: frequencies `a`, `b`, `c`, and `d`; `low`, whether some row
#'   or column total is below 5; and the score `y`, missing if the unit never used one of the two codes.
#' @examples
#' x <- lsa_data(dyads, repeats = FALSE)   # changes of behavior only
#' head(score_units(x, "asks", "explains"))
#' @export
score_units <- function(x, given, targets, other = NULL) {
  check(x, given, targets); y <- unit_scores(x, given, targets, check_other(x, other)); attr(y, "given") <- given; y
}

#' Which analysis suits the data
#'
#' Permutations are recommended with fewer than 20 units (Bakeman et al., 1996) and a mixed model if more than 20% of
#' the units have some total below 5. If codes cannot repeat, a mixed log-linear model is recommended when the transition
#' occurs, on average, fewer than two times per unit in some group. The values of 20% and of two are conventions
#' of the authors.
#' @inheritParams score_units
#' @return A list with the method recommended, the methods available, and the figures on which the choice is based.
#' @examples
#' recommend_method(lsa_data(classroom), "question", "answer")$method
#' @export
recommend_method <- function(x, given, targets) { r <- recommend(x, score_units(x, given, targets)); names(r)[names(r) == "count"] <- "occurrences"; r }

#' Compare a transition between groups
#'
#' @inheritParams score_units
#' @param method `"auto"` follows [recommend_method()]. `"welch"`: Welch's test of the scores, or the paired test.
#'   `"perm"`: the same statistic with permutation of whole units. `"mixed"`: mixed logistic model of all the
#'   events, only if codes can repeat. `"loglin"`: mixed log-linear model, only if codes cannot repeat. `"pooled"`: one table
#'   per group, whose conclusions are limited to the groups observed.
#' @param exclude_low Exclude the scores of units with some total below 5?
#' @param R Number of permutations.
#' @param seed Seed of the permutations. The random numbers of the session are not affected.
#' @details The mixed models are conditional on the random effects and give more influence to the units with more events,
#'   so they do not estimate exactly the difference between mean scores. Choose the method before seeing the results.
#'   All the tests assume that units are independent. If they interact, see [compare_encounters()].
#' @return An object of class `lsa_comparison`. Its element `pairs` contains the differences (first group minus second),
#'   with unadjusted 95% confidence intervals and `p_adj`, adjusted with Holm's method for all the comparisons.
#'   With three or more groups, `omnibus` contains the overall tests.
#' @examples
#' x <- lsa_data(dyads)
#' r <- compare_groups(x, "asks", c("explains", "plays"))
#' r
#' @export
compare_groups <- function(x, given, targets, method = c("auto", "welch", "perm", "mixed", "loglin", "pooled"), exclude_low = FALSE, other = NULL, R = 9999, seed = 2026) {
  method <- match.arg(method); y <- score_units(x, given, targets, other); r <- recommend(x, y)
  if (method == "auto") method <- r$method
  if (!method %in% r$available) stop("The method \"", method, "\" cannot be applied to these data. Available: ", paste(r$available, collapse = ", "), call. = FALSE)
  if (!is.null(other) && !method %in% c("welch", "perm")) stop("`other` can only be used with \"welch\" and \"perm\".", call. = FALSE)
  z <- keep_seed(compare(x, y, method, R = R, seed = seed, rule5 = exclude_low))
  structure(c(z, list(method = method, recommended = r, scores = y, data = x, given = given, targets = targets, exclude_low = exclude_low, R = R)), class = "lsa_comparison")
}
LABELS <- c(welch = "one score per unit, Welch's test", perm = "one score per unit, permutation of units", mixed = "mixed logistic model", loglin = "mixed log-linear model", pooled = "one table per group (conclusions limited to the groups observed)",
  scores = "scores per encounter, mixed model", logistic = "all the events, mixed logistic model")
show_pairs <- function(d, given) { print(data.frame(transition = paste(given, "->", d$target), groups = d$contrast, difference = round(d$est, 2), `95% CI` = ifelse(is.na(d$est), "", sprintf("[%.2f, %.2f]", d$lo, d$hi)), statistic = d$stat, p = p_text(d$p), `adjusted p` = p_text(d$p_adj), check.names = FALSE), row.names = FALSE, right = FALSE)
  cat("Differences in log odds ratio. Intervals are not adjusted; significance is decided with the adjusted p (Holm).\n") }
#' @export
print.lsa_comparison <- function(x, ...) {
  m <- if (x$method == "welch" && x$data$paired) "one score per unit, paired t test" else LABELS[[x$method]]; cat("Method: ", m, "\n", sep = "")
  if (!is.null(x$omnibus)) { cat("\nOverall tests\n"); o <- x$omnibus; print(data.frame(transition = paste(x$given, "->", o$target), statistic = o$stat, p = p_text(o$p), `adjusted p` = p_text(o$p_adj), check.names = FALSE), row.names = FALSE, right = FALSE); cat("\n") }
  show_pairs(x$pairs, x$given); r <- x$recommended
  if (r$low > 0) cat(sprintf("Units with some total below 5: up to %.0f%% in a transition.\n", 100 * r$low))
  if (length(r$rare)) cat("Fewer than two occurrences per unit, on average, in some group: ", paste(r$rare, collapse = ", "), ". The scores are unreliable; prefer method = \"loglin\".\n", sep = "")
  if (r$absent > 0) cat("Units in which some code is missing: ", r$absent, ". Their scores have a different table of reference.\n", sep = "")
  if (x$method != r$method) cat("Method recommended for these data: ", r$method, "\n", sep = ""); invisible(x)
}

#' Units that interact with one another
#'
#' For encounters between two units, such as matches between teams. The model includes random effects of the unit, its
#' opponent or partner, and the encounter.
#' @param data A data frame with the columns `group`, `encounter`, `unit`, `given`, `target`, and `n`, with two units per encounter.
#' @inheritParams lsa_data
#' @inheritParams score_units
#' @param model `"scores"`: linear mixed model of one score per unit and encounter. `"logistic"`: mixed logistic model of all
#'   the events, with a random intercept and a random slope of the given behavior for the unit, the opponent, and
#'   the encounter; only if codes can repeat.
#' @param weights Only for the scores: `"equal"`, or `"precision"`, by the inverse of the sampling variance of each score
#'   (only if codes can repeat).
#' @details The models are not interchangeable. The first estimates the difference between the mean scores of a unit in an
#'   encounter; the second, a difference conditional on the random effects, in which encounters count according to their information.
#' @return An object of class `lsa_encounters`, with the element `pairs` as in [compare_groups()] and the fitted models in `fits`.
#' @examples
#' compare_encounters(games, "win", c("pass", "shoot"))
#' @export
compare_encounters <- function(data, given, targets, model = c("scores", "logistic"), weights = c("equal", "precision"), repeats = TRUE, never = NULL) {
  model <- match.arg(model); weights <- match.arg(weights); d <- as.data.frame(data); need <- c("group", "encounter", "unit", "given", "target", "n")
  if (!all(need %in% names(d))) stop("The data must contain the columns ", paste(need, collapse = ", "), ".", call. = FALSE)
  if (!repeats && (model == "logistic" || weights == "precision")) stop("If codes cannot repeat, only the scores with equal weights are available.", call. = FALSE)
  d$who <- paste(d$group, d$unit, sep = "\r"); d$where <- paste(d$group, d$encounter, sep = "\r"); u <- unique(d[c("group", "who", "where")])
  if (any(table(u$where) != 2)) stop("Every encounter must have exactly two units of the same group.", call. = FALSE)
  u$opponent <- vapply(seq_len(nrow(u)), function(i) u$who[u$where == u$where[i] & u$who != u$who[i]], "")
  x <- lsa_data(data.frame(group = d$group, unit = paste(d$unit, d$encounter, sep = "\r"), d[c("given", "target", "n")]), repeats, never); y <- score_units(x, given, targets)
  k <- match(paste(y$group, y$unit, sep = "\r"), paste(u$who, sub("^[^\r]*\r", "", u$where), sep = "\r")); y[c("who", "opponent", "where")] <- u[k, c("who", "opponent", "where")]; y$group <- factor(y$group, x$groups)
  g <- x$groups; ps <- pairs_of(g); lab <- function(p) paste(p[1], "-", p[2]); quiet <- function(f) suppressMessages(suppressWarnings(f)); df <- length(unique(u$who)) - length(g)
  fits <- lapply(targets, function(t) { z <- y[y$target == t, ]
    if (model == "scores") { v <- 1 / (z$a + .5) + 1 / (z$b + .5) + 1 / (z$c + .5) + 1 / (z$d + .5); z$w <- if (weights == "equal") 1 else mean(v) / v
      return(quiet(lme4::lmer(y ~ group + (1 | who) + (1 | opponent) + (1 | where), z, weights = z$w))) }
    L <- rbind(data.frame(z, hit = z$a, miss = z$b, A = 1), data.frame(z, hit = z$c, miss = z$d, A = 0))
    quiet(lme4::glmer(cbind(hit, miss) ~ A * group + (1 | who) + (0 + A | who) + (1 | opponent) + (0 + A | opponent) + (1 | where) + (0 + A | where), L, binomial, control = lme4::glmerControl(optimizer = "nloptwrap", calc.derivs = FALSE))) })
  names(fits) <- targets
  r <- do.call(rbind, lapply(targets, function(t) contrasts_of(fits[[t]], if (model == "scores") "group" else "A:group", g, ps, t, lab, if (model == "scores") df else Inf)$pairs)); r$p_adj <- p.adjust(r$p, "holm")
  structure(list(pairs = r, model = model, weights = weights, given = given, targets = targets, fits = fits, units = length(unique(u$who)), encounters = length(unique(u$where))), class = "lsa_encounters")
}
#' @export
print.lsa_encounters <- function(x, ...) { cat("Method: ", LABELS[[x$model]], if (x$model == "scores") paste0(" (weights: ", x$weights, ")"), "\n", x$units, " units in ", x$encounters, " encounters; random effects of the unit, the opponent, and the encounter\n", sep = ""); show_pairs(x$pairs, x$given); invisible(x) }

#' Text and code of a comparison
#'
#' `report_text()` drafts the paragraph for the report. `report_code()` writes R code that repeats the analysis
#' without this package, from the table returned by `report_data()`, which must be saved as transitions.csv.
#' @param x An object returned by [compare_groups()].  `report_data()` also accepts one returned by [lsa_data()].
#' @param language `"en"` or `"es"`.
#' @return A character string, or a data frame in `report_data()`.
#' @examples
#' x <- lsa_data(dyads)
#' r <- compare_groups(x, "asks", c("explains", "plays"))
#' cat(strwrap(report_text(r)), sep = "\n")
#' @export
report_text <- function(x, language = c("en", "es")) { l <- match.arg(language); report(x$data, x$scores, x$given, x$targets, x$method, x, x$exclude_low, x$R, function(es, en) if (l == "es") es else en) }
#' @rdname report_text
#' @export
report_code <- function(x, language = c("en", "es")) { l <- match.arg(language); r_code(x$data, x$given, x$targets, x$method, x$exclude_low, x$R, function(es, en) if (l == "es") es else en) }
#' @rdname report_text
#' @export
report_data <- function(x) export_table(if (inherits(x, "lsa_data")) x else x$data)

#' Open the application
#'
#' A bilingual application (English and Spanish) that explains why significance in only one group is not a difference,
#' recommends an analysis, and carries it out. It runs on the user's computer.
#' @param ... Arguments passed to [shiny::runApp()].
#' @return No value; it is called to open the application.
#' @examples
#' if (interactive()) run_app()
#' @export
run_app <- function(...) {
  need <- c("shiny", "bslib", "ggplot2"); miss <- need[!vapply(need, requireNamespace, TRUE, quietly = TRUE)]
  if (length(miss)) stop("The application needs these packages: ", paste(miss, collapse = ", "), call. = FALSE)
  shiny::runApp(system.file("app", package = "lsagroups"), ...)
}
