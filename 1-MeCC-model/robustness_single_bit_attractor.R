# ======================================================================
#                         SUPPLEMENTARY DATA
#
# Title:
# An integrative framework reveals that coordinating cell cycle with
# metabolism is required for the transition of cassava's fiber-rich
# to starchy root
# ======================================================================
#!/usr/bin/env Rscript
# Single-truth-table-bit robustness analysis for the Boolean network.
# Adapted conceptually from the supplied "New recovered attractors by robustness
# analysis" supplementary example. Each run flips exactly one output bit in one
# node's Boolean truth table, then exhaustively enumerates synchronous attractors.
#
# Usage:
# Rscript robustness_Boolean network.R network_file output_dir
# Optional environment variables:
#   MAX_PERTURBATIONS=10  (debug subset; 0 or unset = all truth-table bits)
#   QUICK_TEST=TRUE       (same as MAX_PERTURBATIONS=10)

suppressPackageStartupMessages(library(BoolNet))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript robustness_Boolean network.R network_file output_dir")
}
network_file <- normalizePath(args[1], mustWork = TRUE)
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

max_pert <- suppressWarnings(as.integer(Sys.getenv("MAX_PERTURBATIONS", "0")))
if (is.na(max_pert)) max_pert <- 0L
if (toupper(Sys.getenv("QUICK_TEST", "FALSE")) == "TRUE" && max_pert == 0L) {
  max_pert <- 10L
}

net <- BoolNet::loadNetwork(network_file)
if (!inherits(net, "BooleanNetwork")) stop("Input did not load as a BoolNet BooleanNetwork.")
if (anyDuplicated(net$genes)) stop("Duplicate node names in network.")
n_free <- sum(net$fixed == -1)
total_states <- 2^n_free
message("Network nodes: ", length(net$genes), "; free nodes: ", n_free,
        "; state space: ", format(total_states, scientific = FALSE))

# A truth-table output vector is expected for each interaction. Fail loudly if
# the installed BoolNet version represents it differently rather than silently
# perturbing the wrong object.
for (i in seq_along(net$interactions)) {
  if (is.null(net$interactions[[i]]$input) || is.null(net$interactions[[i]]$func) ||
      !is.numeric(net$interactions[[i]]$func)) {
    stop("Unsupported BoolNet interaction structure at node ", net$genes[i],
         ". Inspect str(net$interactions[[i]]) for this BoolNet version.")
  }
}

# Encode a cycle independent of its starting point. Each state is encoded in
# network gene order; then the lexicographically smallest rotation is selected.
state_key <- function(mat) {
  if (is.data.frame(mat)) mat <- as.matrix(mat)
  apply(mat, 1, function(x) paste(as.integer(x), collapse = ""))
}
cycle_signature <- function(seq_df) {
  m <- as.matrix(seq_df[, net$genes, drop = FALSE])
  rows <- state_key(m)
  if (length(rows) <= 1L) return(rows[1])
  rotations <- vapply(seq_along(rows), function(k) {
    paste(c(rows[k:length(rows)], if (k > 1L) rows[seq_len(k - 1L)] else character()),
          collapse = "|")
  }, character(1))
  min(rotations)
}

enumerate_attractors <- function(network) {
  ai <- BoolNet::getAttractors(network, type = "synchronous",
                               method = "exhaustive", canonical = TRUE,
                               returnTable = FALSE)
  if (!length(ai$attractors)) return(list(summary = data.frame(), states = data.frame()))
  sums <- list(); states <- list()
  for (j in seq_along(ai$attractors)) {
    sq <- as.data.frame(BoolNet::getAttractorSequence(ai, j))
    # BoolNet generally names sequence columns using network$genes.
    if (!all(network$genes %in% names(sq))) {
      # Defensive fallback for sequence matrices returned without names.
      if (ncol(sq) == length(network$genes)) names(sq) <- network$genes
      else stop("Could not map attractor sequence columns to node names.")
    }
    sq <- sq[, network$genes, drop = FALSE]
    b <- ai$attractors[[j]]$basinSize
    if (is.null(b) || !length(b) || is.na(b)) b <- NA_real_
    sig <- cycle_signature(sq)
    sums[[j]] <- data.frame(attractor_id=j, period=nrow(sq),
                            basin_size=as.numeric(b),
                            basin_percent=if (!is.na(b)) 100*as.numeric(b)/total_states else NA_real_,
                            signature=sig, stringsAsFactors=FALSE)
    sq$attractor_id <- j
    sq$state_in_cycle <- seq_len(nrow(sq))
    sq$basin_size <- as.numeric(b)
    sq$basin_percent <- if (!is.na(b)) 100*as.numeric(b)/total_states else NA_real_
    states[[j]] <- sq[, c("attractor_id","state_in_cycle","basin_size","basin_percent",network$genes)]
  }
  list(summary=do.call(rbind, sums), states=do.call(rbind, states))
}

message("Enumerating baseline attractors...")
baseline <- enumerate_attractors(net)
if (!nrow(baseline$summary)) stop("No baseline attractors found.")
write.csv(baseline$summary, file.path(output_dir, "baseline_attractor_summary.csv"), row.names=FALSE)
write.csv(baseline$states, file.path(output_dir, "baseline_attractors.csv"), row.names=FALSE)

# Construct the full set of single-output-bit truth-table perturbations.
perturbations <- list()
for (target_idx in seq_along(net$interactions)) {
  target <- net$genes[target_idx]
  f <- net$interactions[[target_idx]]$func
  for (bit_idx in seq_along(f)) {
    perturbations[[length(perturbations)+1L]] <- list(
      target_idx=target_idx, target=target, bit_idx=bit_idx,
      original_bit=as.integer(f[bit_idx]), input=net$interactions[[target_idx]]$input
    )
  }
}
n_all <- length(perturbations)
if (max_pert > 0L && max_pert < n_all) {
  message("DEBUG mode: running first ", max_pert, " of ", n_all, " possible bit flips.")
  perturbations <- perturbations[seq_len(max_pert)]
} else {
  message("Running all ", n_all, " single-bit truth-table perturbations.")
}

baseline_sigs <- baseline$summary$signature
result_rows <- list()
changed_states <- list()
for (p in seq_along(perturbations)) {
  z <- perturbations[[p]]
  altered <- net
  altered$interactions[[z$target_idx]]$func[z$bit_idx] <- 1L - z$original_bit
  # getAttractors is exhaustive over all synchronous configurations.
  ans <- tryCatch(enumerate_attractors(altered), error=function(e) {
    message("Perturbation ", p, " failed (", z$target, ", truth-table bit ", z$bit_idx,
            "): ", conditionMessage(e)); NULL
  })
  if (is.null(ans) || !nrow(ans$summary)) next

  sigs <- ans$summary$signature
  new_idx <- which(!sigs %in% baseline_sigs)
  missing_idx <- which(!baseline_sigs %in% sigs)
  base_periods <- baseline$summary$period
  altered_periods <- ans$summary$period
  period_changed <- !identical(sort(base_periods), sort(altered_periods))
  has_change <- length(new_idx) > 0L || length(missing_idx) > 0L || period_changed
  result_rows[[length(result_rows)+1L]] <- data.frame(
    perturbation_id=p, node=z$target, truth_table_bit=z$bit_idx,
    truth_table_inputs=paste(net$genes[z$input], collapse=" & "),
    flipped_from=z$original_bit, flipped_to=1L-z$original_bit,
    n_attractors_baseline=nrow(baseline$summary),
    n_attractors_perturbed=nrow(ans$summary),
    baseline_periods=paste(base_periods, collapse=";"),
    perturbed_periods=paste(altered_periods, collapse=";"),
    new_attractors=length(new_idx), baseline_attractors_not_recovered=length(missing_idx),
    attractor_set_changed=has_change, stringsAsFactors=FALSE
  )
  if (has_change && length(new_idx)) {
    for (j in new_idx) {
      ss <- ans$states[ans$states$attractor_id == ans$summary$attractor_id[j], , drop=FALSE]
      ss$perturbation_id <- p
      ss$perturbed_node <- z$target
      ss$truth_table_bit <- z$bit_idx
      ss$flipped_from <- z$original_bit
      ss$flipped_to <- 1L-z$original_bit
      ss$change_class <- if (ans$summary$period[j] > max(base_periods)) "increased_period_or_new_cycle" else "new_attractor"
      changed_states[[length(changed_states)+1L]] <- ss
    }
  }
  # Include modified-period cycles even when the signature comparison regards
  # them as new; the same state table documents their basin sizes.
  if (has_change && !length(new_idx)) {
    for (j in seq_len(nrow(ans$summary))) {
      if (ans$summary$period[j] %in% base_periods) next
      ss <- ans$states[ans$states$attractor_id == ans$summary$attractor_id[j], , drop=FALSE]
      ss$perturbation_id <- p
      ss$perturbed_node <- z$target
      ss$truth_table_bit <- z$bit_idx
      ss$flipped_from <- z$original_bit
      ss$flipped_to <- 1L-z$original_bit
      ss$change_class <- "period_changed"
      changed_states[[length(changed_states)+1L]] <- ss
    }
  }
  if (p %% 10L == 0L || p == length(perturbations)) {
    message("Completed ", p, "/", length(perturbations), " perturbations.")
  }
}

results <- if (length(result_rows)) do.call(rbind, result_rows) else data.frame()
if (nrow(results)) {
  write.csv(results, file.path(output_dir, "all_single_bit_perturbations.csv"), row.names=FALSE)
  write.csv(results[results$attractor_set_changed, , drop=FALSE],
            file.path(output_dir, "changed_attractor_cases.csv"), row.names=FALSE)
} else {
  write.csv(data.frame(), file.path(output_dir, "all_single_bit_perturbations.csv"), row.names=FALSE)
  write.csv(data.frame(), file.path(output_dir, "changed_attractor_cases.csv"), row.names=FALSE)
}
if (length(changed_states)) {
  newdf <- do.call(rbind, changed_states)
  # Keep the node states in network order, with metadata first, mirroring the
  # supplementary example's bit-string listings and basin size/percentage.
  write.csv(newdf, file.path(output_dir, "new_recovered_attractors_by_robustness.csv"), row.names=FALSE)
  bits <- apply(newdf[, net$genes, drop=FALSE], 1, function(x) paste(as.integer(x), collapse=""))
  report <- data.frame(
    perturbation_id=newdf$perturbation_id, node=newdf$perturbed_node,
    truth_table_bit=newdf$truth_table_bit, flipped_from=newdf$flipped_from,
    flipped_to=newdf$flipped_to, attractor_id=newdf$attractor_id,
    state_in_cycle=newdf$state_in_cycle, period=NA_integer_,
    basin_size=newdf$basin_size, basin_percent=newdf$basin_percent,
    state_bitstring=bits, change_class=newdf$change_class
  )
  key <- paste(report$perturbation_id, report$attractor_id)
  for (k in unique(key)) {
    ix <- which(key == k)
    report$period[ix] <- length(ix)
  }
  write.csv(report, file.path(output_dir, "new_recovered_attractors_bitstrings.csv"), row.names=FALSE)
} else {
  write.csv(data.frame(), file.path(output_dir, "new_recovered_attractors_by_robustness.csv"), row.names=FALSE)
  write.csv(data.frame(), file.path(output_dir, "new_recovered_attractors_bitstrings.csv"), row.names=FALSE)
}

# Plot basin sizes/percentages for changed cases, analogous to the supplied
# supplementary example. Each bar represents one altered attractor/case.
if (requireNamespace("ggplot2", quietly=TRUE) && nrow(results)) {
  changed <- results[results$attractor_set_changed, , drop=FALSE]
  if (nrow(changed)) {
    grDevices::pdf(file.path(output_dir, "robustness_basin_sizes.pdf"), width=10, height=7)
    oldpar <- par(mar=c(9,4,3,1))
    # Use one point per perturbation; percentage labels reflect the changed
    # attractor basin only where a unique basin summary is available in the
    # detailed table. The detailed CSV is the authoritative output.
    plot(seq_len(nrow(changed)), changed$new_attractors, xaxt="n", pch=19,
         xlab="", ylab="Number of newly recovered attractors",
         main="Single-bit truth-table perturbation: attractor changes")
    axis(1, at=seq_len(nrow(changed)),
         labels=paste0(changed$node, "\nbit ", changed$truth_table_bit),
         las=2, cex.axis=0.7)
    dev.off()
    par(oldpar)
  }
}

writeLines(c(
  paste0("Input network: ", network_file),
  paste0("Nodes: ", length(net$genes)),
  paste0("Free nodes: ", n_free),
  paste0("Total configurations: ", format(total_states, scientific=FALSE)),
  paste0("Baseline attractors: ", nrow(baseline$summary)),
  paste0("Truth-table bit flips attempted: ", length(perturbations)),
  paste0("Changed attractor cases: ", if (nrow(results)) sum(results$attractor_set_changed) else 0),
  "Update semantics: synchronous",
  "Method: exhaustive attractor search after flipping one truth-table output bit"
), file.path(output_dir, "robustness_run_summary.txt"))

message("Finished. Outputs written to: ", normalizePath(output_dir))


# Human-readable supplementary-style PDF: one page per altered attractor.
bitfile <- file.path(output_dir, "new_recovered_attractors_bitstrings.csv")
if (file.exists(bitfile)) {
  repdf <- tryCatch(read.csv(bitfile, check.names=FALSE), error=function(e) data.frame())
  if (nrow(repdf)) {
    grDevices::pdf(file.path(output_dir, "new_recovered_attractors_by_robustness.pdf"),
                   width=8.27, height=11.69, onefile=TRUE)
    groups <- unique(paste(repdf$perturbation_id, repdf$attractor_id))
    for (g in groups) {
      d <- repdf[paste(repdf$perturbation_id, repdf$attractor_id) == g, , drop=FALSE]
      first <- d[1,]
      plot.new()
      par(usr=c(0,1,0,1))
      title(main="New recovered attractors by robustness analysis", cex.main=1.2)
      text(0.05, 0.93, adj=c(0,1),
           labels=paste0("Perturbation: ", first$node,
                         " | truth-table bit ", first$truth_table_bit,
                         " (", first$flipped_from, " -> ", first$flipped_to, ")"),
           cex=0.9)
      text(0.05, 0.88, adj=c(0,1),
           labels=paste0("Attractor period: ", nrow(d),
                         " | basin: ", format(first$basin_size, scientific=FALSE),
                         " configurations (", sprintf("%.2f", first$basin_percent), "%)"),
           cex=0.9)
      text(0.05, 0.82, adj=c(0,1),
           labels=paste0("Node order: ", paste(net$genes, collapse=", ")),
           cex=0.68)
      y <- 0.75
      for (i in seq_len(nrow(d))) {
        text(0.08, y, adj=c(0,1),
             labels=paste0(sprintf("%02d", d$state_in_cycle[i]), "  ",
                            d$state_bitstring[i]), family="mono", cex=0.9)
        y <- y - 0.035
        if (y < 0.06 && i < nrow(d)) {
          text(0.5, 0.03, "Attractor continues on next page", cex=0.7)
          # Most attractors fit on a page for this model; keep an overflow
          # safeguard for longer cycles.
          plot.new(); par(usr=c(0,1,0,1)); y <- 0.95
        }
      }
    }
    grDevices::dev.off()
  }
}
