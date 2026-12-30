SOCCER <- "https://raw.githubusercontent.com/statsbomb/open-data/4b73468fc5b0f1950f9f66fada70ad3a4f9327cb/data"
soccer_file <- function() file.path(tools::R_user_dir("lsagroups", "cache"), "soccer_matches.rds")

soccer_code <- function(e) switch(e$type$name,
  "Pass" = if (isTRUE(e$pass$type$name %in% c("Corner", "Free Kick", "Throw-in", "Goal Kick", "Kick Off"))) "set_piece" else {
    a <- abs(e$pass$angle); if (a <= pi / 4) "forward" else if (a >= 3 * pi / 4) "backward" else "lateral" },
  "Shot" = "shot", "Ball Recovery" = if (isTRUE(e$ball_recovery$recovery_failure)) NA else "recovery",
  "Interception" = if (e$interception$outcome$name %in% c("Won", "Success", "Success In Play")) "recovery" else NA, NA)

# Transitions of one match: successive actions of the same team in the same possession and period
soccer_match <- function(E, group, id) {
  E <- E[order(vapply(E, function(e) as.numeric(e$index), 0))]; E <- Filter(function(e) e$period < 5 && e$team$name == e$possession_team$name, E)
  d <- data.frame(code = vapply(E, function(e) as.character(soccer_code(e)), ""), team = vapply(E, function(e) e$team$name, ""), possession = vapply(E, function(e) paste(e$period, e$possession), ""))
  d <- d[!is.na(d$code), ]; n <- nrow(d); same <- d$possession[-n] == d$possession[-1] & d$team[-n] == d$team[-1]
  x <- data.frame(group = group, encounter = id, unit = d$team[-n], given = d$code[-n], target = d$code[-1], n = 1)[same, ]
  aggregate(n ~ group + encounter + unit + given + target, x, sum)
}

#' Soccer data of the article
#'
#' Downloads the events of the FIFA World Cup 2022 (men) and the FIFA Women's World Cup 2023 from the open data of StatsBomb and counts the
#' transitions at Lag 1 of each team within each possession. The package does not include these data, because the user
#' agreement of StatsBomb does not allow them to be redistributed. By downloading them, the user accepts that
#' [agreement](https://github.com/statsbomb/open-data/blob/master/LICENSE.pdf), which requires publications to
#' name StatsBomb as the source and to show its logo.
#' @param by `"team"`, the totals of each team, or `"match"`, those of each team in each match, for [compare_encounters()].
#' @param folder Optional. A local copy of the folder `data` of <https://github.com/statsbomb/open-data>.
#' @param cache Keep the counts on this computer, in the cache folder of the user, so that they are downloaded only once? The application then offers
#'   them as an example. `FALSE` neither reads nor writes the cache.
#' @param quiet Do not show the progress?
#' @details The first time it downloads 130 files, about 380 MB, which can take several minutes. The package jsonlite is needed.
#'
#' Codes: `recovery`, ball recovery or interception won; `forward`, pass within 45 degrees of the direction of the opponent's goal;
#' `backward`, within 45 degrees of the opposite direction; `lateral`, any other pass; `set_piece`, corner, free kick, throw-in, goal
#' kick, or kick-off; and `shot`. Extra time is included, and penalty shoot-outs are not.
#' @return A data frame with the columns `group`, `encounter` (only by match), `unit`, `given`, `target`, and `n`.
#' @examples
#' \dontrun{
#' soccer <- soccer_data()
#' x <- lsa_data(soccer, never = "set_piece")
#' compare_groups(x, "recovery", c("lateral", "backward", "forward", "shot"))
#' }
#' @export
soccer_data <- function(by = c("team", "match"), folder = NULL, cache = TRUE, quiet = FALSE) {
  by <- match.arg(by); f <- soccer_file()
  if (cache && is.null(folder) && file.exists(f)) d <- readRDS(f) else {
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop("The package jsonlite is needed.", call. = FALSE)
    if (!quiet) message("Data provided by StatsBomb. Its user agreement applies: https://github.com/statsbomb/open-data/blob/master/LICENSE.pdf")
    old <- options(timeout = max(300, getOption("timeout"))); on.exit(options(old))
    base <- if (is.null(folder)) SOCCER else folder
    read <- function(p) { x <- NULL; for (i in 1:3) { x <- tryCatch(jsonlite::fromJSON(file.path(base, p), simplifyVector = FALSE), error = function(e) e); if (!inherits(x, "error")) return(x) }
      stop("The file ", p, " could not be read: ", conditionMessage(x), call. = FALSE) }
    m <- do.call(rbind, lapply(list(c("Men 2022", "43/106"), c("Women 2023", "72/107")), function(k) data.frame(group = k[1], id = vapply(read(paste0("matches/", k[2], ".json")), function(x) as.numeric(x$match_id), 0))))
    d <- do.call(rbind, lapply(seq_len(nrow(m)), function(i) { if (!quiet && (i == 1 || i %% 10 == 0)) message("Match ", i, " of ", nrow(m)); soccer_match(read(paste0("events/", m$id[i], ".json")), m$group[i], m$id[i]) }))
    d <- d[order(d$group, d$encounter, d$unit, d$given, d$target), ]; rownames(d) <- NULL
    if (cache) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE); saveRDS(d, f) }
  }
  if (by == "match") return(d)
  d <- aggregate(n ~ group + unit + given + target, d, sum); d <- d[order(d$group, d$unit, d$given, d$target), ]; rownames(d) <- NULL; d
}
