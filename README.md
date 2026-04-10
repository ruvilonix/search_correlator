This script tests correlation of search interest at the USA metro level, comparing a target search term with many other terms. First the target term is correlated with a "seed" word. If the p value is below 0.01, correlation is tested against up to 10 related search terms, as provided in the gtrendsR results. If any of these are more significant than the seed, related terms to the most significant are tested. And so on.

To use:

1. Install the [gtrendsR](https://github.com/PMassicotte/gtrendsR) package with `install.packages("gtrendsR")`.
2. Run the `fetch_target.R` script to get data for a specific term of interest, after seeting the file's `TARGET_TERM` variable to the term of interest.
3. Run the `trends_correlator.R` script to systematically test correlation with other terms.

The file used for seed words can be changed with the `SEED_FILE` variable. Some seed files are included in the repo (common words, diseases, and body parts).

Results are saved after every five seeds to `output/results_snapshot.csv`.

Retrieving too many results too quickly can lead to rate limiting/errors. The time between retrieval can be increased with the `SLEEP_TIME` variable. `ERROR_SLEEP_TIMES <- c(5, 20, 45, 90, 120)` specifies how long to delay after an error. For example, first the script will wait 5 seconds. If there is an error again, wait 20 seconds, and so on.

If the script is stopped and restarted, progress will not be lost for correlations already tested, except for the terms related to the seed word that is currently in progress.