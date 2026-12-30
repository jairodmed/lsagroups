# lsagroups

Compares transitions between groups after lag sequential analysis. It accompanies the article *Comparing Transitions Across Groups in Lag Sequential Analysis: A Practical Tutorial*. Version 0.1.0.

```r
install.packages("lme4")                                   # needed
install.packages(c("shiny", "bslib", "ggplot2", "brglm2", "jsonlite"))   # application, generated code, soccer data
install.packages("lsagroups_0.1.0.tar.gz", repos = NULL, type = "source")

library(lsagroups)
run_app()                                                  # application, in English and Spanish

x <- lsa_data(dyads)                                       # simulated data; codes can repeat
compare_groups(x, "asks", c("explains", "plays"))

y <- lsa_data(dyads, repeats = FALSE)                      # changes of behavior only
compare_groups(y, "asks", c("explains", "plays"))

# Soccer example of the article: downloads the data from StatsBomb the first time (380 MB, package jsonlite)
soccer <- soccer_data()
compare_groups(lsa_data(soccer, never = "set_piece"), "recovery", c("lateral", "backward", "forward", "shot"))
compare_encounters(soccer_data("match"), "recovery", "lateral", never = "set_piece")
```

| Function | Purpose |
|---|---|
| `lsa_data()` | Reads events or counts, and states whether codes can repeat |
| `recommend_method()` | Recommends an analysis, following Figure 1 and Table 2 of the article |
| `score_units()` | One score per participant, dyad, or team |
| `compare_groups()` | Differences between groups, with Holm's correction |
| `compare_encounters()` | Units that interact with one another |
| `report_text()`, `report_code()`, `report_data()` | Draft of the report, and code that repeats the analysis without this package |
| `soccer_data()` | Obtains the soccer data of the article |
| `run_app()` | Application |

The score for codes that cannot repeat is a methodological extension proposed in the article. Its validity depends on the information available and on the specification of the model.

**Castellano.** Paquete que acompaña al artículo. Compara transiciones entre grupos tras un análisis secuencial. El ejemplo del fútbol no se incluye: `soccer_data()` descarga los datos de StatsBomb. `run_app()` abre la aplicación, en castellano y en inglés; `report_text(r, "es")` redacta el informe en castellano. Con `run_app()`, la aplicación funciona en su ordenador y los datos no salen de él. En la versión web, el archivo se envía al servidor y se borra al cerrar la sesión.

## Web version

The folder `inst/app` can be served with Shiny Server once the package is installed on the server (R as administrator):

```sh
cp -r "$(Rscript -e 'cat(system.file("app", package = "lsagroups"))')" /srv/shiny-server/lsagroups
```

Under Shiny Server and ShinyProxy the application shows a notice about uploaded files and hides the soccer example. With another server, set the environment variable `LSAGROUPS_WEB=1` to obtain the same. The data of StatsBomb must not be offered on a public server.

The folder `analysis` contains the code and results of the article.

License: GPL-3. The package does not contain data from StatsBomb. `soccer_data()` downloads them from https://github.com/statsbomb/open-data, under the user agreement of StatsBomb. The examples `dyads`, `classroom`, and `games` are simulated.
