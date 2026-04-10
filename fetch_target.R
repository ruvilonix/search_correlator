# ============================================================
# Run this once before starting trends_correlator.R
# ============================================================

library(gtrendsR)

TARGET_TERM <- "chronic fatigue syndrome"
TIME_RANGE  <- "2004-01-01 2026-03-24"

message("Fetching target: ", TARGET_TERM)

res <- gtrends(TARGET_TERM, geo = "US", time = TIME_RANGE)

df <- res$interest_by_dma
df$hits <- suppressWarnings(as.numeric(df$hits))
df <- df[!is.na(df$hits), ]

target <- list(
  term    = TARGET_TERM,
  time    = TIME_RANGE,
  fetched = Sys.time(),
  vals    = setNames(df$hits, df$location)
)

message(sprintf("Got %d DMAs", length(target$vals)))
print(head(target$vals, 10))

dir.create("data",   showWarnings = FALSE, recursive = TRUE)
saveRDS(target, "data/target_vals.rds")
message(sprintf("Saved to target_vals.rds  [%s | %s]", target$term, target$time))
