# ======================================================================
#           SUPPLEMENTARY DATA OF Ruengsang et al., 2026
#
# Title:
# An integrative framework reveals that coordinating cell cycle with
# metabolism is required for the transition of cassava's fiber-rich
# to starchy root
# ======================================================================
# 1-CC-rMeCBM_synchronous.R
# This script implements the CC-rMeCBM hybrid model using synchronous
# updating and exhaustive attractor search. It identifies attractors,
# calculates basin sizes, assigns cell-cycle stage labels, and generates
# heatmaps to visualize attractor states.
#
# Implementation: BoolNet (R)
# Network size: 20 nodes
# Outputs: Attractors, transition table, basin sizes, stage labels,
#          attractor-state tables, and heatmaps.
# ======================================================================
#!/usr/bin/env Rscript
# BoolNet synchronous attractor analysis for the CC-rMeCBM hybrid model.
# The Python driver writes a .bn file whose Sucrose/T6P rules are derived
# from four COBRApy FBA solutions.
# ======================================================================

suppressPackageStartupMessages(library(BoolNet))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript 1-CC-rMeCBM_synchronous.R network.bn initial_state.csv output_dir")
}

network_file <- normalizePath(args[1], mustWork = TRUE)
initial_file <- normalizePath(args[2], mustWork = TRUE)
output_dir <- args[3]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

network <- loadNetwork(network_file)

# Check network validity and deterministic synchronous update structure.
if (!inherits(network, "BooleanNetwork")) {
  stop("The supplied .bn file did not load as a deterministic BooleanNetwork.")
}
if (anyDuplicated(network$genes)) {
  stop("Duplicate node names found in BoolNet network.")
}

message("BoolNet nodes: ", length(network$genes))
message("Searching all synchronous attractors using exhaustive search...")
message("This is exhaustive over all non-fixed nodes, not only the supplied initial state.")

# Exhaustive search is feasible for this 20-node model (at most 2^20 states).
# It also returns the transition table needed to trace the supplied initial state.
attr_info <- getAttractors(
  network,
  type = "synchronous",
  method = "exhaustive",
  canonical = TRUE,
  returnTable = TRUE
)

if (length(attr_info$attractors) == 0) {
  stop("BoolNet did not identify any attractors.")
}

# Decode and write all attractor states.
all_states <- list()
summary_rows <- list()

n_free <- sum(network$fixed == -1)
total_states <- 2^n_free

for (i in seq_along(attr_info$attractors)) {
  seq_df <- getAttractorSequence(attr_info, i)
  seq_df <- as.data.frame(seq_df)
  basin_size <- attr_info$attractors[[i]]$basinSize
  if (is.null(basin_size) || length(basin_size) == 0 || is.na(basin_size)) {
    basin_size <- NA_real_
  }

  seq_df$attractor_id <- i
  seq_df$state_in_cycle <- seq_len(nrow(seq_df))
  seq_df$basin_size <- as.numeric(basin_size)
  seq_df$basin_fraction <- if (!is.na(basin_size)) {
    as.numeric(basin_size) / total_states
  } else {
    NA_real_
  }

  # Place metadata first, followed by nodes in the BoolNet order.
  seq_df <- seq_df[, c(
    "attractor_id", "state_in_cycle", "basin_size", "basin_fraction",
    network$genes
  )]
  all_states[[i]] <- seq_df

  summary_rows[[i]] <- data.frame(
    attractor_id = i,
    period = nrow(seq_df),
    basin_size = as.numeric(basin_size),
    basin_fraction = if (!is.na(basin_size)) {
      as.numeric(basin_size) / total_states
    } else {
      NA_real_
    }
  )
}

attractors_df <- do.call(rbind, all_states)
summary_df <- do.call(rbind, summary_rows)

write.csv(
  attractors_df,
  file.path(output_dir, "attractors.csv"),
  row.names = FALSE
)
write.csv(
  summary_df,
  file.path(output_dir, "attractor_summary.csv"),
  row.names = FALSE
)

# Trace the supplied initial state manually. This deliberately permits an
# initial metabolite state (e.g. T6P=0) to differ from a constant feedback
# rule (e.g. T6P=1); BoolNet will update it on the first transition.
initial_df <- read.csv(initial_file, check.names = FALSE)
if (nrow(initial_df) != 1) {
  stop("initial_state.csv must contain exactly one row.")
}
if (!all(network$genes %in% names(initial_df))) {
  stop("Initial state is missing one or more BoolNet node columns.")
}
current <- as.integer(initial_df[1, network$genes])
names(current) <- network$genes
seen <- new.env(hash = TRUE, parent = emptyenv())
trajectory_states <- list()
step <- 0L
repeat {
  key <- paste(current, collapse = "")
  if (exists(key, envir = seen, inherits = FALSE)) break
  assign(key, step, envir = seen)
  trajectory_states[[length(trajectory_states) + 1L]] <- current
  next_state <- BoolNet::stateTransition(
    network, current, type = "synchronous"
  )
  current <- as.integer(next_state)
  names(current) <- network$genes
  step <- step + 1L
  if (step > 100000L) {
    stop("Initial-state trajectory exceeded 100000 steps without a repeated state.")
  }
}
path_df <- as.data.frame(do.call(rbind, trajectory_states))
names(path_df) <- network$genes
path_df$step <- seq_len(nrow(path_df)) - 1L
path_df <- path_df[, c("step", network$genes)]
write.csv(
  path_df,
  file.path(output_dir, "trajectory_from_initial.csv"),
  row.names = FALSE
)

writeLines(
  c(
    paste0("BoolNet version: ", as.character(packageVersion("BoolNet"))),
    paste0("Number of nodes: ", length(network$genes)),
    paste0("Number of fixed nodes: ", sum(network$fixed != -1)),
    paste0("Number of free nodes: ", n_free),
    paste0("State space searched: ", format(total_states, scientific = FALSE)),
    paste0("Number of attractors: ", length(attr_info$attractors)),
    paste0("Search method: exhaustive synchronous")
  ),
  file.path(output_dir, "boolnet_run_summary.txt")
)

message("Found ", length(attr_info$attractors), " synchronous attractor(s).")
message("Wrote attractors.csv, attractor_summary.csv, and trajectory_from_initial.csv.")
