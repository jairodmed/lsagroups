#' Simulated dyads
#'
#' Simulated transitions of 40 dyads of an adult and a child during play, 20 who attended a workshop and 20 controls, with 150 to
#' 260 transitions each. The association between "asks" and "explains" was simulated as stronger in the first group.
#' @format A data frame with the columns `group`, `unit`, `given`, `target`, and `n`.
"dyads"
#' Simulated class
#'
#' Simulated events of three groups of 12 students, with 30 to 60 events each.
#' @format A data frame with the columns `group`, `unit`, and `code`, one row per event in order.
"classroom"
#' Simulated games
#'
#' Simulated transitions of 24 teams in 48 games, 12 teams and 24 games in each of two leagues, for units that interact with
#' one another. The leagues do not differ in the association between "win" and "pass", which varies with the team, the opponent, and the game.
#' @format A data frame with the columns `group`, `encounter`, `unit`, `given`, `target`, and `n`.
"games"
#' Couples of Allison and Liker (1982)
#'
#' Behavior of the wife after each behavior of the husband in distressed and nondistressed couples (Table 1).
#' @format A data frame with the columns `group`, `given`, `target`, and `n`.
#' @source Allison, P. D., & Liker, J. K. (1982). Analyzing sequential categorical data on dyadic interaction: A comment on
#'   Gottman. *Psychological Bulletin, 91*(2), 393-403.
"couples"
