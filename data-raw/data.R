# Simulated data (dyads, classroom, games) and the frequencies of Allison and Liker (1982). No data from StatsBomb.
sim <- function(n_codes, w, N, b, sd = .25, repeats = TRUE) { ww <- w * exp(rnorm(length(w), 0, .2)); s <- integer(N + 1); s[1] <- sample(n_codes, 1, prob = ww)
  for (i in 1:N) { p <- ww; if (s[i] == 1) p[2] <- p[2] * exp(b); s[i + 1] <- sample(n_codes, 1, prob = p) }; s }
count <- function(s, codes) { x <- as.data.frame(table(given = codes[s[-length(s)]], target = codes[s[-1]]), responseName = "n", stringsAsFactors = FALSE); x[x$n > 0, ] }
set.seed(2026)
k <- c("asks", "explains", "praises", "plays", "other"); w <- c(.18, .22, .12, .30, .18)
dyads <- do.call(rbind, lapply(c("Workshop", "Control"), function(g) do.call(rbind, lapply(1:20, function(u) data.frame(group = g, unit = sprintf("%s%02d", substr(g, 1, 1), u),
  count(sim(5, w, sample(150:260, 1), rnorm(1, c(Workshop = 1.0, Control = .4)[[g]], .3)), k))))))
k2 <- c("win", "pass", "dribble", "shoot"); w2 <- c(.2, .45, .25, .1)
games <- do.call(rbind, lapply(c("League A", "League B"), function(g) { t <- sprintf("%s%02d", substr(g, 8, 8), 1:12); team <- setNames(rnorm(12, 0, .2), t); opp <- setNames(rnorm(12, 0, .3), t)
  do.call(rbind, lapply(1:4, function(r) { o <- c(1, 1 + (1:11 + r - 2) %% 11 + 1); o <- t[o]; do.call(rbind, lapply(1:6, function(j) { p <- c(o[j], o[13 - j]); m <- rnorm(1, 0, .2)
    do.call(rbind, lapply(1:2, function(z) data.frame(group = g, encounter = sprintf("%s-%d-%d", substr(g, 8, 8), r, j), unit = p[z], count(sim(4, w2, sample(90:160, 1), .4 + team[[p[z]]] + opp[[p[3 - z]]] + m), k2)))) })) })) }))
rownames(dyads) <- rownames(games) <- NULL
classroom <- read.csv("inst/app/data/simulated_class.csv")
couples <- data.frame(group = rep(c("Distressed", "Nondistressed"), each = 4), given = rep(rep(c("husband: yes", "husband: no"), each = 2), 2),
                      target = rep(c("wife: yes", "wife: no"), 4), n = c(76, 100, 79, 200, 80, 63, 43, 39))
for (x in c("dyads", "games", "classroom", "couples")) save(list = x, file = file.path("data", paste0(x, ".rda")), compress = "xz", version = 2)
