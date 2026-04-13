library(gtrendsR)

# ============================================================
# CONFIG
# ============================================================
TIME_RANGE   <- "2004-01-01 2026-03-24"
RELATED_N    <- 10
MIN_DMAS     <- 10
P_THRESHOLD  <- 0.01
SLEEP_TIME  <- 1
ERROR_SLEEP_TIMES <- c(5, 20, 45, 90, 120)
SEEDS_FILE <- "seeds/body_part_seeds.txt"

# ============================================================
# HELPERS
# ============================================================
fetch_term <- function(term) {
  gtrends(term, geo = "US", time = TIME_RANGE)
}

extract_dma_vals <- function(res) {
  df <- res$interest_by_dma
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df$hits <- suppressWarnings(as.numeric(df$hits))
  df <- df[!is.na(df$hits), ]
  if (nrow(df) < MIN_DMAS) return(NULL)
  setNames(df$hits, df$location)
}

extract_related <- function(res) {
  rq <- res$related_queries
  if (is.null(rq) || nrow(rq) == 0) return(character(0))
  top <- rq[rq$related_topics == "top", ]
  top$value
}

cor_with_target <- function(term_vals, target_vals) {
  common <- intersect(names(term_vals), names(target_vals))
  if (length(common) < MIN_DMAS) return(list(r = NA_real_, p = NA_real_, n = length(common)))
  ct <- cor.test(target_vals[common], term_vals[common], method = "pearson")
  list(r = unname(ct$estimate), p = ct$p.value, n = length(common))
}

fetch_and_score <- function(term, target_vals) {
  res <- fetch_term(term)
  vals <- extract_dma_vals(res)
  if (is.null(vals)) return(list(r = NA_real_, p = NA_real_, n = 0L, related = character(0)))
  ct <- cor_with_target(vals, target_vals)
  list(r = ct$r, p = ct$p, n = ct$n, related = extract_related(res))
}

commit_branch <- function(branch_results) {
  if (length(branch_results) == 0) return()
  new_rows <- do.call(rbind, lapply(names(branch_results), function(term) {
    x <- branch_results[[term]]
    data.frame(term=term, r=x$r, p=x$p, n_dmas=x$n,
               depth=x$depth, parent_term=x$parent_term,
               stringsAsFactors=FALSE)
  }))
  results <<- rbind(results, new_rows)
  saveRDS(results, "data/results.rds")
}

sleep_countdown <- function(seconds) {
  for (i in seq(seconds, 1)) {
    message(sprintf("\r      Waiting %ds...  ", i), appendLF = FALSE)
    Sys.sleep(1)
  }
  message("\r      Resuming...          ")
}

safe_fetch <- function(term, target_vals) {

  for (attempt in seq_along(ERROR_SLEEP_TIMES)) {
    result <- tryCatch({
      fetch_and_score(term, target_vals)
    }, error = function(e) {
      if (grepl("No data returned", e$message, fixed = TRUE)) {
        message(sprintf("      No data for '%s', skipping", term))
        return("NO_DATA")
      }
      message(sprintf("      ERROR (attempt %d/%d): %s — waiting %ds",
                      attempt, length(ERROR_SLEEP_TIMES), e$message, ERROR_SLEEP_TIMES[attempt]))
      sleep_countdown(ERROR_SLEEP_TIMES[attempt])
      NULL
    })
    
    if (identical(result, "NO_DATA")) return(NULL)
    if (!is.null(result)) return(result)
  }
  
  message(sprintf("      Failed after %d attempts, skipping '%s'", length(ERROR_SLEEP_TIMES), term))
  NULL
}

sleep <- function() Sys.sleep(SLEEP_TIME)

# ============================================================
# STATE
# ============================================================
dir.create("data",   showWarnings = FALSE, recursive = TRUE)
dir.create("output", showWarnings = FALSE, recursive = TRUE)

if (file.exists("data/results.rds")) {
  results <- readRDS("data/results.rds")
  message(sprintf("Resumed: %d terms already scored", nrow(results)))
} else {
  results <- data.frame(
    term = character(0), r = numeric(0), p = numeric(0),
    n_dmas = integer(0), depth = integer(0), parent_term = character(0),
    stringsAsFactors = FALSE
  )
}

# ============================================================
# LOAD TARGET
# ============================================================
if (!file.exists("data/target_vals.rds")) stop("Run fetch_target.R first")
target      <- readRDS("data/target_vals.rds")
target_vals <- target$vals
message(sprintf("Target: '%s' | %d DMAs", target$term, length(target_vals)))

# ============================================================
# BUILD SEED LIST (skip already-scored seeds)
# ============================================================

if (!file.exists(SEEDS_FILE)) stop(paste("Create a text file with one word per line at", SEEDS_FILE))

all_seeds <- readLines(SEEDS_FILE)
all_seeds <- trimws(all_seeds[nchar(trimws(all_seeds)) > 0])
all_seeds <- unique(all_seeds)
all_seeds <- all_seeds[!grepl("^#", all_seeds)] 
all_seeds <- tolower(all_seeds)
seeds     <- sample(setdiff(all_seeds, results$term))
message(sprintf("Seeds: %d total, %d already done, %d to go",
                length(all_seeds), length(all_seeds) - length(seeds), length(seeds)))

# ============================================================
# CORE: Greedy depth-first from a single seed
# ============================================================
explore_seed <- function(seed, target_vals) {
  branch_results <- list()
  
  message(sprintf("  [depth 0] '%s'", seed))
  res <- safe_fetch(seed, target_vals)
  if (is.null(res)) return(invisible())
  
  branch_results[[seed]] <- list(r=res$r, p=res$p, n=res$n, depth=0L, parent_term=NA_character_)
  message(sprintf("    r=%s  p=%s  n=%d",
                  ifelse(is.na(res$r), "NA", sprintf("%.3f", res$r)),
                  format(res$p, scientific = TRUE, digits = 2), res$n))
  sleep()
  
  if (is.na(res$p) || res$p > P_THRESHOLD) {
    message("    Seed p above threshold (or NA), no expansion")
    commit_branch(branch_results)
    return(invisible())
  }
  
  current_term    <- seed
  current_p       <- res$p
  current_related <- res$related
  depth           <- 0L
  
  repeat {
    depth <- depth + 1L
    
    children <- head(setdiff(current_related, c(results$term, names(branch_results))), RELATED_N)
    children <- children[nchar(trimws(children)) > 0]
    
    if (length(children) == 0) {
      message(sprintf("    No unseen children at depth %d, stopping", depth))
      commit_branch(branch_results) 
      break
    }
    
    message(sprintf("  [depth %d] Scoring %d children of '%s'", depth, length(children), current_term))
    child_results <- list()
    
    for (child in children) {
      message(sprintf("    '%s'", child))
      cr <- safe_fetch(child, target_vals)
      if (is.null(cr)) next
      
      branch_results[[child]] <- list(r=cr$r, p=cr$p, n=cr$n, depth=depth, parent_term=current_term)
      message(sprintf("      r=%s  p=%s  n=%d",
                      ifelse(is.na(cr$r), "NA", sprintf("%.3f", cr$r)),
                      format(cr$p, scientific = TRUE, digits = 2), cr$n))
      sleep()
      
      if (!is.na(cr$p)) child_results[[child]] <- cr
    }
    
    if (length(child_results) == 0) {
      message(sprintf("    No valid children at depth %d, stopping", depth))
      commit_branch(branch_results)
      break
    }
    
    child_ps   <- sapply(child_results, function(x) x$p)
    best_child <- names(which.min(child_ps))
    best_p     <- child_ps[best_child]
    
    if (best_p >= current_p) {
      message(sprintf("    Best child p=%s did not beat parent p=%s, stopping",
                      format(best_p, scientific = TRUE, digits = 2),
                      format(current_p, scientific = TRUE, digits = 2)))
      commit_branch(branch_results)
      break
    }
    
    message(sprintf("    -> Descending into '%s' (p=%s)",
                    best_child, format(best_p, scientific = TRUE, digits = 2)))
    
    current_term    <- best_child
    current_p       <- best_p
    current_related <- child_results[[best_child]]$related
  }
}

# ============================================================
# MAIN
# ============================================================
for (i in seq_along(seeds)) {
  if (seeds[i] %in% results$term) {
    message(sprintf("\n=== Seed %d/%d: '%s' — already scored, skipping ===", i, length(seeds), seeds[i]))
    next
  }
  message(sprintf("\n=== Seed %d/%d: '%s' ===", i, length(seeds), seeds[i]))
  explore_seed(seeds[i], target_vals)
  
  if (i %% 5 == 0) {
    valid <- results[!is.na(results$p), ]
    top   <- valid[order(valid$p), ]
    message("\n--- Top 20 so far ---")
    for (j in seq_len(min(20, nrow(top)))) {
      message(sprintf("  r=%.3f  p=%s  n=%d  d=%d  '%s'",
                      top$r[j], format(top$p[j], scientific = TRUE, digits = 2),
                      top$n_dmas[j], top$depth[j], top$term[j]))
    }
    message("---------------------\n")
    write.csv(results[order(results$p), ], "output/results_snapshot.csv", row.names = FALSE)
  }
}

# ============================================================
# FINAL
# ============================================================
results <- results[order(results$p), ]
write.csv(results, "output/results_final.csv", row.names = FALSE)
message("Done. Results written to output/results_final.csv")
print(head(results, 20))