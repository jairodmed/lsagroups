# Runs the brglm2 listing of the article on the football data without repetitions and compares it with
# model_score(). Units with zero counts are the rule here; units that never used some code are created on purpose.
library(brglm2); source("R/functions.R")
codes <- c("recovery", "forward", "backward", "lateral", "set_piece", "shot")
raw <- read.csv("data/football_transitions.csv", fileEncoding = "UTF-8"); raw$unit <- paste(raw$tournament, raw$team)
d <- expand.grid(given = codes, target = codes, unit = sort(unique(raw$unit)), stringsAsFactors = FALSE)
d$n <- raw$n[match(paste(d$unit, d$given, d$target), paste(raw$unit, raw$given, raw$target))]; d$n[is.na(d$n)] <- 0
d$ok <- d$given != d$target & d$target != "set_piece"; full <- d
possible <- !diag(TRUE, 6); possible[, 5] <- FALSE
table_of <- function(x) { m <- matrix(0, 6, 6); m[cbind(match(x$given, codes), match(x$target, codes))] <- x$n * x$ok; m }
# --- listing of the article
d <- subset(d, ok)                               # possible cells only
d$cell <- d$given == "recovery" & d$target == "forward"
score <- function(x) {                           # x: data of one unit
  fit <- glm(n ~ given + target + cell, poisson, x, method = brglmFit)
  coef(fit)[["cellTRUE"]] }
y <- sapply(split(d, d$unit), score)             # one score per unit
# ---
own <- sapply(split(full, full$unit), function(x) model_score(table_of(x), 1, 2, possible))
zeros <- sapply(split(d, d$unit), function(x) sum(x$n == 0))
cat("Units:", length(y), " with at least one zero count:", sum(zeros > 0), " (up to", max(zeros), "of 25 cells)\nLargest discrepancy between brglm2 and model_score():", signif(max(abs(y - own)), 2), "\n")
men <- grepl("Men 2022", names(y)); print(t.test(y[men], y[!men]))
cat("Ten units, without the events of one code (backward):\n")
e <- subset(d, unit %in% names(y)[1:10]); e$n[e$given == "backward" | e$target == "backward"] <- 0
safe <- function(x) tryCatch(suppressWarnings(unname(score(x))), error = function(e) NA_real_)   # NA if the fit fails
kept <- sapply(split(e, e$unit), safe); removed <- sapply(split(subset(e, given != "backward" & target != "backward"), subset(e, given != "backward" & target != "backward")$unit), safe)
own <- sapply(split(e, e$unit), function(x) { x$ok <- TRUE; model_score(table_of(x), 1, 2, possible) })
print(round(cbind(code_kept = kept, code_removed = removed, model_score = own), 3))
