library(gtrendsR)

# ============================================================
# CONFIG
# ============================================================
TIME_RANGE      <- "2004-01-01 2026-03-24"
MAX_QUEUE       <- 2000    # cap queue size
RELATED_N       <- 10      # related queries to fetch per term
SLEEP_MIN       <- 4
SLEEP_MAX       <- 10
SLEEP_ERROR     <- 25
MIN_DMAS        <- 10      # skip term if fewer DMAs have data
SEED_BATCH      <- 50      # how many seeds to load into queue at once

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

results_add <- function(results, term, r, p, n, depth, parent_term) {
  rbind(results, data.frame(
    term        = term,
    r           = r,
    p           = p,
    n_dmas      = n,
    depth       = depth,
    parent_term = parent_term,
    stringsAsFactors = FALSE
  ))
}

# queue is a data.frame: term | parent_p | depth | parent_term
queue_add <- function(queue, terms, parent_p, depth, parent_term, prepend=FALSE) {
  if (length(terms) == 0) return(queue)
  new_rows <- data.frame(
    term        = terms,
    parent_p    = parent_p,
    depth       = depth,
    parent_term = parent_term,
    stringsAsFactors = FALSE
  )
  if (prepend) rbind(new_rows, queue) else rbind(queue, new_rows)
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
  results <- data.frame(
    term        = character(0),
    r           = numeric(0),
    p           = numeric(0),
    n_dmas      = integer(0),
    depth       = integer(0),
    parent_term = character(0),
    stringsAsFactors = FALSE
  )
  # queue is now a data.frame, not a character vector
  queue <- data.frame(
    term        = character(0),
    parent_p    = numeric(0),
    depth       = integer(0),
    parent_term = character(0),
    stringsAsFactors = FALSE
  )
  seeds_remaining <- character(0)
}

# Merge seeds.txt so new seeds are picked up on restart
all_seeds       <- readLines("data/seeds.txt")
all_seeds       <- trimws(all_seeds[nchar(trimws(all_seeds)) > 0])
new_seeds       <- setdiff(all_seeds, c(results$term, queue$term, seeds_remaining))
seeds_remaining <- c(seeds_remaining, new_seeds)
if (length(new_seeds) > 0) message(sprintf("  [seeds.txt] %d new seeds added", length(new_seeds)))

# On a fresh start (or empty queue), load first batch of seeds.
# Seeds enter as depth=0, parent_p=Inf 
if (nrow(queue) == 0 && length(seeds_remaining) > 0) {
  n               <- min(SEED_BATCH, length(seeds_remaining))
  batch           <- seeds_remaining[1:n]
  seeds_remaining <- seeds_remaining[-(1:n)]
  queue <- queue_add(queue, batch,
                     parent_p    = Inf,
                     depth       = 0L,
                     parent_term = NA_character_)
}

message(sprintf("Visited: %d | Queue: %d | Seeds left: %d",
                nrow(results), nrow(queue), length(seeds_remaining)))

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

while (nrow(queue) > 0) {
  iter <- iter + 1
  
  term      <- trimws(queue$term[1])
  parent_p  <- queue$parent_p[1]
  depth     <- queue$depth[1]
  parent_tm <- queue$parent_term[1]
  
  # Skip already-visited or blank terms
  if (term %in% results$term || nchar(term) == 0) {
    message(sprintf("[%d] '%s'  -> already seen", iter, term))
    queue <- queue[-1, ]
    next
  }
  
  # Refill queue from seeds if running low
  if (nrow(queue) < 20 && length(seeds_remaining) > 0) {
    n               <- min(SEED_BATCH, length(seeds_remaining))
    batch           <- setdiff(seeds_remaining[1:n], results$term)
    seeds_remaining <- seeds_remaining[-(1:n)]
    queue <- queue_add(queue, batch,
                       parent_p    = Inf,
                       depth       = 0L,
                       parent_term = NA_character_)
    # Deduplicate queue on term, keeping first occurrence
    queue <- queue[!duplicated(queue$term), ]
    if (length(queue) > MAX_QUEUE) queue <- queue[1:MAX_QUEUE, ]
    saveRDS(seeds_remaining, "data/seeds_remaining.rds")
    message(sprintf("  [Refill] +%d seeds, %d remaining", n, length(seeds_remaining)))
  }
  
  message(sprintf("[%d] '%s'  depth=%d  (queue: %d)",
                  iter, term, depth,
                  nrow(queue)))
  
  tryCatch({
    res       <- fetch_term(term)
    term_vals <- extract_dma_vals(res)
    
    if (identical(term_vals, "no_data")) {
      message("  -> no data returned, requeueing")
      retry_row <- data.frame(term = term, parent_p = parent_p,
                              depth = depth, parent_term = parent_tm,
                              stringsAsFactors = FALSE)
      queue <- rbind(queue, retry_row)   # append to end
      Sys.sleep(SLEEP_ERROR)
      
    } else if (identical(term_vals, "too_few")) {
      message("  -> skipped (too few DMAs)")
      results <- results_add(results, term, NA, NA, 0L, depth, parent_tm)
      
    } else {
      ct <- cor_test(target_vals, term_vals)
      results <- results_add(results, term, ct$r, ct$p, ct$n, depth, parent_tm)
      
      message(sprintf("  -> r = %s | p = %s | n = %d",
                      ifelse(is.na(ct$r), "NA", round(ct$r, 3)),
                      ifelse(is.na(ct$p), "NA", format(ct$p, scientific = TRUE, digits = 2)),
                      ct$n))
      
      # -------------------------------------------------------
      # EXPANSION DECISION (tree-search with pruning)
      #
      # Expand this term's related queries if ALL of:
      #   1. p is not NA
      #   2. p beats the parent (child p < parent_p)
      # -------------------------------------------------------
      should_expand <- (
        !is.na(ct$p) &&
          ct$p < parent_p
      )
      
      if (should_expand) {
        new_terms <- setdiff(extract_related(res), c(results$term, queue$term))
        if (length(new_terms) > 0) {
          queue <- queue_add(queue, new_terms,
                             parent_p    = ct$p,
                             depth       = depth + 1L,
                             parent_term = term,
                             prepend     = TRUE)
          queue <- queue[!duplicated(queue$term), ]
          if (nrow(queue) > MAX_QUEUE) queue <- queue[1:MAX_QUEUE, ]
          message(sprintf("  -> expanded: +%d related terms (depth %d -> %d)",
                          length(new_terms), depth, depth + 1L))
        }
      } else if (!is.na(ct$p)) {
        message("  -> pruned")
      }
    }
    
    queue <- queue[queue$term != term, ]
    save_state(results, queue, seeds_remaining)
    
    # Progress snapshot every 25 terms
    if (iter %% 25 == 0) {
      valid <- results[!is.na(results$p), ]
      top   <- valid[order(valid$p), ]
      message("\n--- Top 30 so far (by p-value) ---")
      for (i in seq_len(min(30, nrow(top)))) {
        message(sprintf("  r=%.3f  p=%s  n=%d  depth=%d  %s",
                        top$r[i],
                        format(top$p[i], scientific = TRUE, digits = 2),
                        top$n_dmas[i],
                        top$depth[i],
                        top$term[i]))
      }
      message("----------------------------------\n")
      write.csv(results[order(results$p), ], "data/results_snapshot.csv", row.names = FALSE)
    }
    
    Sys.sleep(runif(1, SLEEP_MIN, SLEEP_MAX))
    
  }, error = function(e) { # TODO for null data, it immediately retries. for error, it adds to end of queue. make consistent
    message("  -> ERROR: ", e$message)
    # Re-add to front of queue to retry
    retry_row   <- data.frame(term = term, parent_p = parent_p,
                              depth = depth, parent_term = parent_tm,
                              stringsAsFactors = FALSE)
    queue <<- rbind(queue[queue$term != term, ], retry_row)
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