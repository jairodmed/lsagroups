# From this folder: Rscript run_all.R   (about 45 min with 4 cores; scripts 04, 05, and 08 take most of it)
dir.create("data", showWarnings = FALSE); if (!file.exists("data/football_by_match.csv")) source("R/football_data.R")   # downloads the data of StatsBomb
for (f in c("01_example_couples", "02_sim_one_group_only", "03_example_football", "04_sim_no_repeat", "05_sim_units", "06_sim_few_units", "07_figure", "08_sim_few_events_no_repeat", "09_mixed_model_checks", "10_dependence_between_teams", "11_rare_transition", "12_check_article_code", "13_what_each_model_estimates", "14_same_score")) {
  cat(f, "\n"); out <- system2("Rscript", file.path("R", paste0(f, ".R")), stdout = TRUE)
  if (length(out)) writeLines(out, file.path("output", paste0(sub("example_|sim_", "", f), ".txt"))) }
writeLines(capture.output({ library(lme4); sessionInfo() }), "output/session_info.txt")
