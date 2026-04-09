library(gtrendsR)

# ============================================================
# CONFIG
# ============================================================
TIME_RANGE  <- "2004-01-01 2026-03-24"
TOP_N       <- 20      # expand related queries for top N results by |r|
MAX_QUEUE   <- 2000    # cap queue size
RELATED_N   <- 10      # related queries to add per high-r term
SLEEP_MIN   <- 2
SLEEP_MAX   <- 5
SLEEP_ERROR <- 10
MIN_DMAS    <- 100     # skip term if fewer DMAs have data

# ============================================================
# HELPERS
# ============================================================

fetch_term <- function(term) {
  gtrends(term, geo = "US", time = TIME_RANGE)
}

extract_dma_vals <- function(res) {
  df <- res$interest_by_dma
  if (is.null(df) || nrow(df) == 0) return("no_data")
  df$hits <- suppressWarnings(as.numeric(df$hits))
  df <- df[!is.na(df$hits), ]
  if (nrow(df) < MIN_DMAS) return("too_few")
  setNames(df$hits, df$location)
}

extract_related <- function(res) {
  rq <- res$related_queries
  if (is.null(rq) || nrow(rq) == 0) return(character(0))
  top <- rq[rq$related_topics == "top", ]
  head(top$value, RELATED_N)
}

pearson_r <- function(a, b) {
  common <- intersect(names(a), names(b))
  if (length(common) < MIN_DMAS) return(NA_real_)
  cor(a[common], b[common], method = "pearson", use = "complete.obs")
}

save_state <- function(results, queue, seeds_remaining) {
  saveRDS(results,         "data/results.rds")
  saveRDS(queue,           "data/queue.rds")
  saveRDS(seeds_remaining, "data/seeds_remaining.rds")
}

# ============================================================
# STARTUP — resume or initialize
# ============================================================
if (file.exists("data/results.rds")) {
  message("Resuming from saved state...")
  results         <- readRDS("data/results.rds")
  queue           <- readRDS("data/queue.rds")
  seeds_remaining <- readRDS("data/seeds_remaining.rds")
} else {
  message("Starting fresh...")
  results         <- setNames(numeric(0), character(0))
  seeds_remaining <- character(0)
  queue           <- character(0)
}

# Always merge seeds.txt so new lines added later are picked up on restart
all_seeds       <- readLines("data/seeds.txt")
all_seeds       <- trimws(all_seeds[nchar(trimws(all_seeds)) > 0])
new_seeds       <- setdiff(all_seeds, c(names(results), queue, seeds_remaining))
seeds_remaining <- c(seeds_remaining, new_seeds)
if (length(new_seeds) > 0) message(sprintf("  [seeds.txt] %d new seeds added", length(new_seeds)))

# On a fresh start, kick off with the first 50
if (length(queue) == 0 && length(seeds_remaining) > 0) {
  queue           <- head(seeds_remaining, 50)
  seeds_remaining <- tail(seeds_remaining, -50)
}

message(sprintf("Visited: %d | Queue: %d | Seeds left: %d",
                length(results), length(queue), length(seeds_remaining)))

# ============================================================
# LOAD TARGET
# ============================================================
if (!file.exists("data/target_vals.rds")) stop("Run fetch_target.R first")
target      <- readRDS("data/target_vals.rds")
target_vals <- target$vals
message(sprintf("Target loaded: '%s' | %s | %d DMAs | fetched %s",
                target$term, target$time, length(target_vals),
                format(target$fetched, "%Y-%m-%d %H:%M")))

# ============================================================
# MAIN LOOP
# ============================================================
iter <- 0

while (length(queue) > 0) {
  iter <- iter + 1
  
  term <- trimws(queue[1])
  
  if (term %in% names(results) || nchar(term) == 0) {
    message(sprintf("[%d] '%s'  -> already seen", iter, term)) 
    queue <- queue[-1]
    next
  }
  
  # Refill queue from seeds if running low
  if (length(queue) < 20 && length(seeds_remaining) > 0) {
    n               <- min(50, length(seeds_remaining))
    queue           <- unique(c(queue, setdiff(seeds_remaining[1:n], names(results))))
    seeds_remaining <- seeds_remaining[-(1:n)]
    saveRDS(seeds_remaining, "data/seeds_remaining.rds")
    message(sprintf("  [Refill] +%d seeds, %d remaining", n, length(seeds_remaining)))
  }
  
  message(sprintf("[%d] '%s'  (queue: %d)", iter, term, length(queue)))
  
  tryCatch({
    res       <- fetch_term(term)
    term_vals <- extract_dma_vals(res)
    
    if (identical(term_vals, "no_data")) {
      message("  -> no data returned")
      results[term] <- NA
      Sys.sleep(SLEEP_ERROR)
    } else if (identical(term_vals, "too_few")) {
      message(sprintf("  -> skipped (too few DMAs)"))
      results[term] <- NA
    } else {
      r             <- pearson_r(target_vals, term_vals)
      results[term] <- r
      
      message(sprintf("  -> r = %s", ifelse(is.na(r), "NA", round(r, 3))))
      
      # Expand related queries if this term is in the top N by |r|
      top_r    <- sort(abs(results[!is.na(results)]), decreasing = TRUE)
      cutoff_r <- if (length(top_r) >= TOP_N) top_r[TOP_N] else 0
      
      if (!is.na(r) && abs(r) >= cutoff_r) {
        new_terms <- setdiff(extract_related(res), names(results))
        if (length(new_terms) > 0) {
          queue <- unique(c(new_terms, queue))
          if (length(queue) > MAX_QUEUE) queue <- queue[1:MAX_QUEUE]
          message(sprintf("  -> added %d related terms", length(new_terms)))
        }
      }
    }
    
    queue <- queue[-1]  # remove term only after results are saved
    save_state(results, queue, seeds_remaining)
    
    # Progress snapshot every 25 terms
    if (iter %% 25 == 0) {
      top <- sort(results[!is.na(results)], decreasing = TRUE)
      message("\n--- Top 10 so far ---")
      for (nm in names(head(top, 10))) message(sprintf("  %.3f  %s", top[nm], nm))
      message("---------------------\n")
      write.csv(
        data.frame(term = names(results), pearson_r = as.numeric(results))[
          order(-abs(as.numeric(results))), ],
        "data/results_snapshot.csv", row.names = FALSE
      )
    }
    
    Sys.sleep(runif(1, SLEEP_MIN, SLEEP_MAX))
    
  }, error = function(e) {
    message("  -> ERROR: ", e$message)
    queue <<- unique(c(queue, term))
    saveRDS(queue, "data/queue.rds")
    Sys.sleep(SLEEP_ERROR)
  })
}

# ============================================================
# FINAL OUTPUT
# ============================================================
res_df <- data.frame(term = names(results), pearson_r = as.numeric(results))
res_df <- res_df[order(-abs(res_df$pearson_r)), ]
write.csv(res_df, "data/results_final.csv", row.names = FALSE)
message("Done. Results written to data/results_final.csv")
print(head(res_df, 20))