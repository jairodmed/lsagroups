# Prepares data/football_transitions.csv and data/football_by_match.csv from the StatsBomb open data. run_all.R calls it if they are missing:
# it needs the jsonlite package and downloads 128 files (about 380 MB once decompressed).
# FIFA World Cup 2022 (men) and FIFA Women's World Cup 2023, 64 matches and 32 teams each.
# From the main folder: Rscript R/football_data.R   (about 5 min, depending on the connection)
#
# Codes (actions of the team in possession, in order):
#   recovery   ball recovery, or interception won
#   forward    pass within 45 degrees of the direction of the opponent's goal
#   backward   pass within 45 degrees of the opposite direction
#   lateral    any other pass
#   set_piece  corner, free kick, throw-in, goal kick, or kick-off
#   shot       shot
# A transition joins two successive actions of the same team in the same possession and period.
# Extra time is included, and penalty shoot-outs are not. Other events are not coded.
base <- "https://raw.githubusercontent.com/statsbomb/open-data/4b73468fc5b0f1950f9f66fada70ad3a4f9327cb/data"
folder <- Sys.getenv("STATSBOMB_EVENTS", unset = "")   # optional folder with the event files
read <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)
code <- function(e) switch(e$type$name,
  "Pass" = if (isTRUE(e$pass$type$name %in% c("Corner", "Free Kick", "Throw-in", "Goal Kick", "Kick Off"))) "set_piece" else {
    a <- abs(e$pass$angle); if (a <= pi / 4) "forward" else if (a >= 3 * pi / 4) "backward" else "lateral" },
  "Shot" = "shot",
  "Ball Recovery" = if (isTRUE(e$ball_recovery$recovery_failure)) NA else "recovery",
  "Interception" = if (e$interception$outcome$name %in% c("Won", "Success", "Success In Play")) "recovery" else NA, NA)
match_transitions <- function(id, tournament) {
  E <- read(if (nzchar(folder)) file.path(folder, paste0(id, ".json")) else sprintf("%s/events/%s.json", base, id))
  E <- E[order(sapply(E, `[[`, "index"))]
  E <- Filter(function(e) e$period < 5 && e$team$name == e$possession_team$name, E)
  d <- data.frame(code = sapply(E, code), team = sapply(E, function(e) e$team$name),
                  possession = sapply(E, function(e) paste(e$period, e$possession)))
  d <- d[!is.na(d$code), ]; n <- nrow(d)
  same <- d$possession[-n] == d$possession[-1] & d$team[-n] == d$team[-1]
  data.frame(tournament, match = id, team = d$team[-n], given = d$code[-n], target = d$code[-1])[same, ]
}
library(parallel)
cores <- if (.Platform$OS.type == "windows") 1 else min(4, detectCores())
all <- do.call(rbind, lapply(list(c("Men 2022", "43/106"), c("Women 2023", "72/107")), function(k) {
  id <- sapply(read(sprintf("%s/matches/%s.json", base, k[2])), `[[`, "match_id")
  do.call(rbind, mclapply(id, match_transitions, tournament = k[1], mc.cores = cores))
}))
m <- aggregate(n ~ tournament + match + team + given + target, transform(all, n = 1), sum)
m <- m[order(m$tournament, m$match, m$team, m$given, m$target), ]
write.csv(m, "data/football_by_match.csv", row.names = FALSE, fileEncoding = "UTF-8")
n <- aggregate(n ~ tournament + team + given + target, transform(all, n = 1), sum)
n <- n[order(n$tournament, n$team, n$given, n$target), ]
write.csv(n, "data/football_transitions.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat(sum(n$n), "transitions,", nrow(unique(n[1:2])), "teams\n")
