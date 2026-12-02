# ======================================================================
#                         SUPPLEMENTARY DATA
#
# Title:
# An integrative framework reveals that coordinating cell cycle with
# metabolism is required for the transition of cassava's fiber-rich
# to starchy root
# ======================================================================
# 2-MeCC_asynchronous.R
# Exact asynchronous attractors and basin sizes for the 14-node MeCC model
#
# Uses the synchronous exhaustive transition table created by 1-MeCC_synchronous.R.
# Does NOT rerun synchronous attractor analysis.
#
# Outputs: attractors, basin sizes, and concise summary only.
# ======================================================================

suppressPackageStartupMessages({
  library(BoolNet)
  library(igraph)
})

# Keep this script in the same working directory used by 1-MeCC_synchronous.R.
# Change this path if your project folder differs.
setwd("~/Documents/Manuscripts/MS-CC-rMeCBM/SupplementaryInformation/1-MeCC-model/")

SYNC_DIR <- "MeCC_synchronous"
OUT_DIR  <- "MeCC_asynchronous"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

transition_file <- file.path(SYNC_DIR, "transition_table.csv")
network_file <- "MeCC.bnet"

if (!file.exists(transition_file)) {
  stop("Cannot find ", transition_file,
       ". Run 1-MeCC_synchronous.R once first; this script reuses its results.")
}
if (!file.exists(network_file)) {
  stop("Cannot find MeCC.bnet. Run 1-MeCC_synchronous.R once first.")
}

# Read the exhaustive synchronous transition table as a compact way to obtain
# all 2^14 states and their Boolean-rule target values without rerunning 1-Me.
tt <- read.csv(transition_file, check.names = FALSE)
initial_cols <- grep("^initialState\\.", names(tt), value = TRUE)
next_cols <- grep("^(successorState|nextState)\\.", names(tt), value = TRUE)

if (length(initial_cols) != 14L || length(next_cols) != 14L) {
  stop(
    "Could not identify 14 initial-state and 14 next-state columns in ",
    transition_file, ". Found ", length(initial_cols), " initial and ",
    length(next_cols), " next-state columns. Please check column names."
  )
}

genes <- sub("^initialState\\.", "", initial_cols)
next_genes <- sub("^(successorState|nextState)\\.", "", next_cols)
next_cols <- next_cols[match(genes, next_genes)]
if (anyNA(next_cols)) stop("Initial and next-state columns do not match by node name.")

S <- as.matrix(tt[, initial_cols, drop = FALSE])
F <- as.matrix(tt[, next_cols, drop = FALSE])
storage.mode(S) <- "integer"
storage.mode(F) <- "integer"
colnames(S) <- genes
colnames(F) <- genes

if (nrow(S) != 2^ncol(S)) stop("Transition table does not contain the complete state space.")

# Map every state bit pattern to a stable integer ID. IDs are internal only.
powers <- 2^(0:(ncol(S) - 1L))
state_id <- 1L + as.integer(drop(S %*% powers))
id_to_row <- match(seq_len(nrow(S)), state_id)
if (anyNA(id_to_row) || anyDuplicated(state_id)) {
  stop("State table does not contain unique IDs for the full state space.")
}

# For asynchronous updating, one node is selected per update. If the selected
# node already agrees with its Boolean target, the transition is a self-loop.
n_states <- nrow(S)
n_nodes <- ncol(S)
dest_id <- matrix(state_id, nrow = n_states, ncol = n_nodes) +
  (F - S) * matrix(powers, nrow = n_states, ncol = n_nodes, byrow = TRUE)
dest_row <- matrix(match(as.vector(dest_id), state_id),
                   nrow = n_states, ncol = n_nodes)
if (anyNA(dest_row)) stop("Could not map asynchronous successor states.")

# Construct the complete directed state-transition graph.
edge_from <- rep(seq_len(n_states), each = n_nodes)
edge_to <- as.vector(t(dest_row))
g <- igraph::graph_from_edgelist(cbind(edge_from, edge_to), directed = TRUE)
g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = FALSE)

# Strongly connected components are asynchronous attractors only when they are
# terminal: no outgoing edge leads to a different component.
comp <- igraph::components(g, mode = "strong")
membership <- comp$membership
component_ids <- sort(unique(membership))
terminal_components <- component_ids[vapply(component_ids, function(cid) {
  v <- which(membership == cid)
  out_neighbors <- unique(unlist(igraph::neighbors(g, v, mode = "out"), use.names = FALSE))
  length(setdiff(out_neighbors, v)) == 0L
}, logical(1))]

if (!length(terminal_components)) stop("No terminal asynchronous attractors found.")

# Reverse graph reachability gives the states that can reach each terminal SCC.
# Basins may overlap if a state can reach more than one terminal SCC.
reverse_g <- igraph::reverse_edges(g)
att_list <- vector("list", length(terminal_components))
summary_rows <- vector("list", length(terminal_components))

for (i in seq_along(terminal_components)) {
  cid <- terminal_components[i]
  att_rows <- which(membership == cid)
  att_ids <- state_id[att_rows]
  basin_rows <- unique(unlist(lapply(att_rows, function(v) {
    igraph::subcomponent(reverse_g, v = v, mode = "out")
  }), use.names = FALSE))
  basin_ids <- state_id[basin_rows]

  att_df <- as.data.frame(S[att_rows, , drop = FALSE])
  att_df$state_id <- att_ids
  att_df <- att_df[, c("state_id", genes), drop = FALSE]
  write.csv(att_df, file.path(OUT_DIR, sprintf("attractor_%02d_states.csv", i)),
            row.names = FALSE)

  basin_df <- data.frame(state_id = basin_ids)
  basin_df <- cbind(basin_df, as.data.frame(S[basin_rows, , drop = FALSE]))
  names(basin_df) <- c("state_id", genes)
  write.csv(basin_df, file.path(OUT_DIR, sprintf("basin_attractor_%02d.csv", i)),
            row.names = FALSE)

  att_list[[i]] <- att_df
  summary_rows[[i]] <- data.frame(
    update_scheme = "asynchronous_exhaustive",
    attractor_id = i,
    attractor_type = if (nrow(att_df) == 1L) "fixed_point" else "complex_SCC",
    attractor_states = nrow(att_df),
    basin_size_reachable = length(basin_ids),
    total_states = n_states,
    basin_percent_reachable = 100 * length(basin_ids) / n_states
  )
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(OUT_DIR, "asynchronous_summary.csv"), row.names = FALSE)
saveRDS(list(
  genes = genes,
  states = S,
  synchronous_targets = F,
  state_id = state_id,
  attractor_state_ids = lapply(att_list, function(x) x$state_id),
  basin_summary = summary_df,
  component_membership = membership,
  terminal_components = terminal_components
), file.path(OUT_DIR, "asynchronous_exhaustive_results.rds"))

cat("\nAsynchronous exhaustive analysis complete.\n")
cat("States:", n_states, "| Nodes:", n_nodes, "\n")
cat("Terminal asynchronous attractors:", nrow(summary_df), "\n\n")
print(summary_df)
cat("\nResults saved in:", normalizePath(OUT_DIR), "\n")
