# ======================================================================
#                         SUPPLEMENTARY DATA
#
# Title:
# An integrative framework reveals that coordinating cell cycle with
# metabolism is required for the transition of cassava's fiber-rich
# to starchy root
# ======================================================================
# 4-MeCC_robustness_analysis.R
# Cassava cell cycle Boolean model (MeCC, 14 nodes)
# ATTRACTOR ROBUSTNESS - the method adapted from Ortiz-Gutiérrez et al. (2015), 
# titled "A Dynamic Gene Regulatory Network Model That Recovers the Cyclic 
# Behavior of Arabidopsis thaliana Cell Cycle
#
# Uses BoolNet's own routines (the same ones behind
# testNetworkProperties / testAttractorRobustness):
#   - random networks: generateRandomNKNetwork with the same number
#     of genes and the same number of inputs per gene
#     (topology = "fixed", k = in-degrees of the real network)
#   - for each network: numSamples perturbed copies made with
#     perturbNetwork (bitflip, 1 bit)
#       A) one logical function
#       B) one state transition ("next configuration")
#   - value per network = % of original attractors found in the
#     perturbed copies
# Standalone: does not need the other scripts.
# Warning: This step may take a long time.
# ======================================================================

if (!requireNamespace("BoolNet", quietly = TRUE)) install.packages("BoolNet")
library(BoolNet)

# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------

quick_test    <- FALSE   # TRUE = small run to check everything works

PROJECT_DIR <- path.expand("~/Documents/Manuscripts/MS-CC-rMeCBM/SupplementaryInformation/1-MeCC-model/")
if (!dir.exists(PROJECT_DIR)) {
  stop("Directory not found: ", PROJECT_DIR)
}
if (!file.exists(file.path(PROJECT_DIR, "MeCC.bnet"))) {
  stop("MeCC.bnet not found in directory: ", PROJECT_DIR)
}
setwd(PROJECT_DIR)
cat("Project/output directory:", normalizePath(PROJECT_DIR), "\n")

n_random      <- 1000    # random networks (paper: 1000)
n_copies      <- 100     # perturbed copies per random network (paper: 100)
n_copies_real <- 100    # perturbed copies of the real network
                         # (paper used 100; more copies = less noise)
seed          <- 1
output_dir    <- "MeCC_robustness"

# Number of state transitions perturbed in each copy (panel B).
#   NULL = BoolNet default, max(1, 2^n/100) = 163 transitions for 14 genes.
#          This reproduces the paper's ~88% for the real network.
#   1    = exactly one transition; the real network then recovers its
#          attractor in ~99.9% of copies (an 11-state attractor is hit
#          by 1 of 16384 states), so panel B becomes uninformative.
transition_numStates <- NULL

if (quick_test) {
  n_random <- 30
  n_copies <- 20
  n_copies_real <- 100
}

n_cores <- if (.Platform$OS.type == "windows") {
  1
} else {
  max(1, parallel::detectCores() - 1)
}

pmap <- function(X, FUN) {
  if (n_cores > 1) {
    parallel::mclapply(X, FUN, mc.cores = n_cores, mc.set.seed = TRUE)
  } else {
    lapply(X, FUN)
  }
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
cat("Output directory:", normalizePath(output_dir), "\n")
cat(sprintf("Run settings: %d random networks; %d perturbed copies/network; %d copies/real network; %d core(s)\n",
            n_random, n_copies, n_copies_real, n_cores))

# ------------------------------------------------------------
# 1. Network
# ------------------------------------------------------------

net <- BoolNet::loadNetwork("MeCC.bnet")
n_genes <- length(net$genes)
if (n_genes != 14L) {
  stop("Expected the 14-node MeCC model, but MeCC.bnet contains ", n_genes, " nodes.")
}

# Number of inputs of each gene (same structure for the random networks)
k_i <- vapply(net$interactions, function(x) length(x$input), integer(1))
cat("In-degrees:", k_i, "\n")

# ------------------------------------------------------------
# 2. Robustness value of one network
# ------------------------------------------------------------
# BoolNet's testAttractorRobustness(network, accumulate, params):
# generates numSamples perturbed copies with perturbNetwork and
# returns the overall % of original attractors found in them.

test_attr_rob <- utils::getFromNamespace("testAttractorRobustness", "BoolNet")

robust_value <- function(network, perturb, n) {
  params <- list(
    perturb = perturb,
    method = "bitflip",
    maxNumBits = 1,
    numSamples = n
  )
  # number of state transitions perturbed per copy (transitions mode)
  if (perturb == "transitions" && !is.null(transition_numStates)) {
    params$numStates <- transition_numStates
  }

  tryCatch(
    as.numeric(test_attr_rob(network, accumulate = TRUE, params = params)),
    error = function(e) {
      message("robustness test failed: ", conditionMessage(e))
      NA_real_
    }
  )
}

# ------------------------------------------------------------
# 3. Real network
# ------------------------------------------------------------

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)

cat("\nReal network...\n")
t0 <- Sys.time()
real_functions <- robust_value(net, "functions", n_copies_real)
t_f <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
t0 <- Sys.time()
real_transitions <- robust_value(net, "transitions", n_copies_real)
t_t <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

if (is.na(real_functions) || is.na(real_transitions)) {
  stop("The robustness test failed for the real network (see messages above).")
}

cat(sprintf("Real network: %.1f%% (functions), %.1f%% (transitions)\n",
            real_functions, real_transitions))

est_min <- (t_f + t_t) / n_copies_real * n_copies * n_random / n_cores / 60
cat(sprintf("Rough time estimate for the random networks: ~%.0f min (%d cores)\n",
            est_min, n_cores))

# ------------------------------------------------------------
# 4. Random networks with the same in-degrees
# ------------------------------------------------------------

cat("\nRandom networks...\n")

one_random <- function(i) {
  rn <- BoolNet::generateRandomNKNetwork(
    n = n_genes,
    k = k_i,
    topology = "fixed",
    linkage = "uniform",
    functionGeneration = "uniform",
    noIrrelevantGenes = TRUE,
    simplify = FALSE
  )
  c(
    functions   = robust_value(rn, "functions",   n_copies),
    transitions = robust_value(rn, "transitions", n_copies)
  )
}

res <- pmap(seq_len(n_random), one_random)
res <- Filter(function(x) !inherits(x, "try-error") && length(x) == 2L, res)
if (!length(res)) {
  stop("All random-network robustness runs failed. Check the BoolNet version and error messages.")
}
mat <- do.call(rbind, res)

random_df <- data.frame(
  network_id = seq_len(nrow(mat)),
  pct_functions = mat[, "functions"],
  pct_transitions = mat[, "transitions"]
)
write.csv(random_df, file.path(output_dir, "random_network_results.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# 5. Summary (as in the figure caption)
# ------------------------------------------------------------

summarise_panel <- function(label, real, x) {
  x <- x[!is.na(x)]
  data.frame(
    perturbation = label,
    real_pct = round(real, 2),
    random_n = length(x),
    random_median = round(median(x), 2),
    random_mean = round(mean(x), 2),
    random_sd = round(sd(x), 2),
    random_q95 = round(as.numeric(quantile(x, 0.95)), 2),
    pct_random_below_real = round(100 * mean(x < real), 2)
  )
}

summary_df <- rbind(
  summarise_panel("functions",   real_functions,   random_df$pct_functions),
  summarise_panel("transitions", real_transitions, random_df$pct_transitions)
)
write.csv(summary_df, file.path(output_dir, "robustness_summary.csv"),
          row.names = FALSE)

cat("\nRobustness summary:\n")
print(summary_df)

# ------------------------------------------------------------
# 6. Histograms (A = functions, B = transitions)
# ------------------------------------------------------------

plot_robust_hist <- function(x, panel, real, xlab) {

  x <- x[!is.na(x)]
  q95 <- as.numeric(quantile(x, 0.95))
  rank_pct <- 100 * mean(x < real)

  h <- hist(x, breaks = seq(0, 100, by = 5), plot = FALSE)

  plot(
    h,
    col = "lightblue", border = "black",
    xlim = c(0, 100), xaxt = "n", las = 1,
    main = "", xlab = xlab, ylab = "Frequency"
  )
  axis(1, at = seq(0, 100, by = 10))

  abline(v = q95, col = "blue")
  text(q95 - 2, max(h$counts) * 0.85, "95% quantile", col = "blue", adj = 1)

  abline(v = real, col = "red")
  text(
    real - 2, max(h$counts) * 0.6,
    sprintf(">%.1f%% of\nrandom results", rank_pct),
    col = "red", adj = 1
  )

  mtext(paste0(panel, ")"), side = 3, adj = 1, font = 2, line = 0.4)
}

x_label <- "% of original attractors found in perturbed networks"

draw_both <- function() {
  par(mfrow = c(2, 1), mar = c(4.5, 4.5, 2, 1))
  plot_robust_hist(random_df$pct_functions,   "A", real_functions,   x_label)
  plot_robust_hist(random_df$pct_transitions, "B", real_transitions, x_label)
}

png(file.path(output_dir, "robustness_histograms.png"),
    width = 5.2, height = 9, units = "in", res = 300)
draw_both()
dev.off()

pdf(file.path(output_dir, "robustness_histograms.pdf"), width = 5.2, height = 9)
draw_both()
dev.off()

cat("\nDone. Output directory:\n")
cat(normalizePath(output_dir), "\n")


# ------------------------------------------------------------
# 7. Additional supplementary-style single-bit attractor/basin analysis
# ------------------------------------------------------------
# This is separate from the random-network histograms above.
# Uses a network-agnostic companion script with the MeCC.bnet input.
# Put robustness_single_bit_attractor.R beside this script, or set
# ROBUSTNESS_BIT_SCRIPT to its full path.

bit_script <- Sys.getenv("ROBUSTNESS_BIT_SCRIPT", unset = "")
if (!nzchar(bit_script)) {
  script_arg <- grep("^--file=", commandArgs(), value = TRUE)
  if (length(script_arg) > 0L) {
    this_file <- sub("^--file=", "", script_arg[1])
    candidate <- file.path(dirname(normalizePath(this_file)), "robustness_single_bit_attractor.R")
    if (file.exists(candidate)) bit_script <- candidate
  }
}

if (!nzchar(bit_script) || !file.exists(bit_script)) {
  warning(
    "Could not find robustness_single_bit_attractor.R. ",
    "The random-network robustness analysis and histograms completed, ",
    "but the supplementary single-bit attractor/basin report was skipped. ",
    "Place the companion script beside this script or set ROBUSTNESS_BIT_SCRIPT."
  )
} else {
  mecc_network <- normalizePath(file.path(PROJECT_DIR, "MeCC.bnet"), mustWork = TRUE)
  bit_out <- file.path(output_dir, "single_bit_attractor_robustness")
  message("\\nStarting MeCC single-bit truth-table perturbation analysis...")
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    args = c(
      shQuote(normalizePath(bit_script, mustWork = TRUE)),
      shQuote(mecc_network),
      shQuote(bit_out)
    )
  )
  if (!identical(status, 0L)) {
    warning("MeCC single-bit attractor analysis returned status ", status,
            ". See messages above.")
  }
}
