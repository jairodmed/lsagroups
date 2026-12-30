# Supplementary material: Comparing Transitions Across Groups in Lag Sequential Analysis

Run everything from this folder with `Rscript run_all.R` (R 4.3 or later; scripts 05, 08 to 11, and 13 need the package lme4, and script 12 needs brglm2). Seeds are fixed. Scripts 04 to 06, 08 to 11, and 13 use parallel processes and run on one core only under Windows after setting `mc.cores = 1`.

| Script | Content | In the article |
|---|---|---|
| R/functions.R | Score of the 2 x 2 table, score of the quasi-independence model with bias reduction, permutation of Welch's t | How to Compare Groups |
| R/01_example_couples.R | Couples of Allison and Liker (1982, Table 1) | First example |
| R/02_sim_one_group_only.R | Equal association, significant in only one group | Table 1 |
| R/03_example_football.R | 64 soccer teams, with and without repetitions | Tables 4 and 5 |
| R/04_sim_no_repeat.R | Codes that cannot repeat: base rates, unequal lengths, three corrections (part A); other associations in the table (part B) | Change the Score When Codes Cannot Repeat; Table 3 |
| R/05_sim_units.R | Pooled tables, scores, rule of 5, mixed model | Identify the Unit; Check the Units With Few Events |
| R/06_sim_few_units.R | Tests with few units | Choose the Test |
| R/07_figure.R | Figure 2 | Figure 2 |
| R/08_sim_few_events_no_repeat.R | Few events and codes that cannot repeat: scores, pooled tables, mixed model | Check the Units With Few Events |
| R/09_mixed_model_checks.R | Wald and likelihood-ratio tests, singular fits; pooled odds ratio | Identify the Unit; Check the Units With Few Events |
| R/10_dependence_between_teams.R | Teams that play each other: mixed models with the team, the opponent, and the match; calibration with the real calendar | Dependence Between Teams |
| R/11_rare_transition.R | Expected frequency of the transition and false positives; mixed log-linear model | Change the Score When Codes Cannot Repeat |
| R/12_check_article_code.R | Runs the brglm2 listing of the article on the football data, with empty cells and unused codes (package brglm2) | Change the Score When Codes Cannot Repeat |
| R/13_what_each_model_estimates.R | Why the mixed models of the football example differ (weights, further effects); scores when a code is missing | Dependence Between Teams; Change the Score When Codes Cannot Repeat |
| R/14_same_score.R | Difference between the two scores if every transition is possible | Change the Score When Codes Cannot Repeat |
| (main folder) | R package with the functions and the application | An R Package and an Application |
| R/football_data.R | Obtains data/football_transitions.csv and data/football_by_match.csv from the StatsBomb open data (run by run_all.R the first time) | Second example |

The score of the article is written with the package brglm2; `model_score()` gives the same estimate in base R. The environment variable `REPS` changes the number of replications (e.g., `REPS=50 Rscript R/04_sim_no_repeat.R A`).

The results are in `output/`. The soccer data are not included, because the user agreement of StatsBomb does not allow them to be redistributed. `R/football_data.R` downloads them from https://github.com/statsbomb/open-data (package jsonlite) and writes the transitions in `data/`; run_all.R calls it if they are missing. The function `soccer_data()` of the package does the same.
