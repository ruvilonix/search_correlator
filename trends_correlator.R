library(gtrendsR)

# ============================================================
# CONFIG
# ============================================================
TIME_RANGE  <- "2004-01-01 2026-03-24"
TOP_N       <- 20      # expand related queries for top N results by |p|
MAX_QUEUE   <- 2000    # cap queue size
RELATED_N   <- 10      # related queries to add per high-r term
SLEEP_MIN   <- 2
SLEEP_MAX   <- 5
SLEEP_ERROR <- 10
MIN_DMAS    <- 10     # skip term if fewer DMAs have data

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

cor_test <- function(a, b) {
  common <- intersect(names(a), names(b))
  if (length(common) < MIN_DMAS) return(list(r = NA_real_, p = NA_real_, n = length(common)))
  ct <- cor.test(a[common], b[common], method = "pearson")
  list(r = unname(ct$estimate), p = ct$p.value, n = length(common))
}

# results is a dataframe with columns: term, r, p, n_dmas
results_add <- function(results, term, r, p, n) {
  rbind(results, data.frame(term = term, r = r, p = p, n_dmas = n,
                            stringsAsFactors = FALSE))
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
  results         <- data.frame(term = character(0), r = numeric(0),
                                p = numeric(0), n_dmas = integer(0),
                                stringsAsFactors = FALSE)
  seeds_remaining <- character(0)
  queue           <- character(0)
}

# Always merge seeds.txt so new lines added later are picked up on restart
all_seeds       <- readLines("data/seeds.txt")
all_seeds       <- trimws(all_seeds[nchar(trimws(all_seeds)) > 0])
new_seeds       <- setdiff(all_seeds, c(results$term, queue, seeds_remaining))
seeds_remaining <- c(seeds_remaining, new_seeds)
if (length(new_seeds) > 0) message(sprintf("  [seeds.txt] %d new seeds added", length(new_seeds)))

# On a fresh start, kick off with the first 50
if (length(queue) == 0 && length(seeds_remaining) > 0) {
  queue           <- head(seeds_remaining, 50)
  seeds_remaining <- tail(seeds_remaining, -50)
}

message(sprintf("Visited: %d | Queue: %d | Seeds left: %d",
                nrow(results), length(queue), length(seeds_remaining)))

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
  
  if (term %in% results$term || nchar(term) == 0) {
    message(sprintf("[%d] '%s'  -> already seen", iter, term))  
    queue <- queue[-1]
    next
  }
  
  # Refill queue from seeds if running low
  if (length(queue) < 20 && length(seeds_remaining) > 0) {
    n               <- min(50, length(seeds_remaining))
    queue           <- unique(c(queue, setdiff(seeds_remaining[1:n], results$term)))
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
      results <- results_add(results, term, NA, NA, 0)
      Sys.sleep(SLEEP_ERROR)
    } else if (identical(term_vals, "too_few")) {
      message("  -> skipped (too few DMAs)")
      results <- results_add(results, term, NA, NA, 0)
    } else {
      ct <- cor_test(target_vals, term_vals)
      results <- results_add(results, term, ct$r, ct$p, ct$n)
      
      message(sprintf("  -> r = %s | p = %s | n = %d",
                      ifelse(is.na(ct$r), "NA", round(ct$r, 3)),
                      ifelse(is.na(ct$p), "NA", format(ct$p, scientific = TRUE, digits = 2)),
                      ct$n))
      
      # Expand related queries if this term is in the top N by p-value
      valid    <- results[!is.na(results$p), ]
      top_p    <- sort(valid$p)
      cutoff_p <- if (nrow(valid) >= TOP_N) top_p[TOP_N] else Inf
      
      if (!is.na(ct$p) && ct$p <= cutoff_p) {
        new_terms <- setdiff(extract_related(res), results$term)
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
      valid <- results[!is.na(results$p), ]
      top   <- valid[order(valid$p), ]
      message("\n--- Top 10 so far (by p-value) ---")
      for (i in seq_len(min(10, nrow(top)))) {
        message(sprintf("  r=%.3f  p=%s  n=%d  %s",
                        top$r[i],
                        format(top$p[i], scientific = TRUE, digits = 2),
                        top$n_dmas[i],
                        top$term[i]))
      }
      message("----------------------------------\n")
      write.csv(results[order(results$p), ], "data/results_snapshot.csv", row.names = FALSE)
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
res_df <- results[order(results$p), ]
write.csv(res_df, "data/results_final.csv", row.names = FALSE)
message("Done. Results written to data/results_final.csv")
print(head(res_df, 20))