# ======================================================================
#                         SUPPLEMENTARY DATA
#
# Title:
# An integrative framework reveals that coordinating cell cycle with
# metabolism is required for the transition of cassava's fiber-rich
# to starchy root
# ======================================================================
# 1-MeCC_synchronous.R
# This script implements the MeCC Boolean model using synchronous
# updating and exhaustive attractor search. It identifies attractors,
# calculates basin sizes, assigns cell-cycle stage labels, and generates
# heatmaps to visualize attractor states.
#
# Implementation: BoolNet (R)
# Network size: 14 nodes
# Outputs: Attractors, transition table, basin sizes, stage labels,
#          attractor-state tables, and heatmaps.
# ======================================================================

# Set working directory
setwd("~/Documents/Manuscripts/MS-CC-rMeCBM/SupplementaryInformation/1-MeCC-model/")

# Install packages
if (!requireNamespace("BoolNet", quietly = TRUE)) {
  install.packages("BoolNet")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}

library(BoolNet)
library(ggplot2)

# ------------------------------------------------------------
# 1. Define the ORIGINAL Boolean rules
# ------------------------------------------------------------

rules <- c(
  "targets, factors",
  "CDKA_CYCD3, !SCF",
  "SCF, !APC & ((E2Fb & !RBR) | MYB3R1)",
  "RBR, (KRP3 | !CDKA_CYCD3) & ((E2Fa & !RBR) | MYB3R1)",
  "E2Fa, (E2Fa | !E2Fc) & !(CDKB1 & CYCA2) & !RBR",
  "E2Fb, E2Fa & !RBR",
  "E2Fc, !(SCF & !KRP3 & CDKA_CYCD3) & ((E2Fa & !RBR) | MYB3R1)",
  "E2Fe, !E2Fc | (E2Fb & !RBR)",
  "MYB73, E2Fb & !RBR",
  "MYB3R1, MYB73 | (MYB3R1 & CYCB1 & !KRP3)",
  "CYCB1, !APC & (MYB3R1)",
  "CDKB1, (E2Fb & !E2Fc) | MYB3R1",
  "CYCA2, !APC & MYB3R1",
  "KRP3, MYB3R1 & !(CDKB1 & CYCA2)",
  "APC, !E2Fe & ((E2Fa & !RBR) | MYB3R1 | MYB73)"
)

#"CYCB1, !APC & (MYB3R1 | (!KRP3 & E2Fb & !E2Fc))",
writeLines(rules, "MeCC.bnet")
net <- BoolNet::loadNetwork("MeCC.bnet")

cat("Nodes:\n")
print(net$genes)
stopifnot(length(net$genes) == 14)

# Row groups shown as brackets on the left of the heatmap.
# This network only has cell-cycle nodes. 
node_groups <- list(
  "Cell Cycle" = net$genes
)

# ------------------------------------------------------------
# 2. Cell cycle stage definition
# ------------------------------------------------------------

get_state_labels <- function(df, myb_gene = "MYB73") {
  vapply(seq_len(nrow(df)), function(k) {
    
    s <- unlist(df[k, , drop = FALSE])
    MYB <- s[[myb_gene]]
    
    if ((s[["CYCB1"]] == 0 && s[["CYCA2"]] == 0 && s[["MYB73"]] == 0 && ((s[["E2Fa"]] == 0 && s[["E2Fb"]] == 0 && s[["RBR"]] == 1) || 
                                                    ((s[["E2Fa"]] == 1 || s[["E2Fb"]] == 1) && s[["RBR"]] == 1))) || 
        all(s == 0) ||
        ((s[["CYCB1"]] == 1 || s[["CYCA2"]] == 1 || s[["CDKB1"]] == 1) && s[["APC"]] == 1 && s[["SCF"]] == 0 && s[["E2Fa"]]   == 0 )
        ) {
      "G1"
    } else if (s[["CYCB1"]] == 0 && s[["CYCA2"]] == 0 && s[["CDKA_CYCD3"]]  == 1 && s[["RBR"]] == 0 &&
               s[["E2Fa"]]   == 0 && s[["E2Fb"]]   == 0 && s[["E2Fc"]] == 0 && s[["MYB3R1"]] == 0 && s[["MYB73"]] == 0) {
      "G1/S"
    } else if (s[["CDKA_CYCD3"]]  == 1 && s[["RBR"]] == 0 &&
               s[["CYCB1"]] == 0 && s[["CYCA2"]] == 0 &&
               s[["MYB3R1"]] == 0 && s[["MYB73"]] == 0) {
      "S"
    } else if (( s[["CDKA_CYCD3"]]  == 1 &&
                (s[["CDKB1"]] == 1 || s[["CYCB1"]] == 1 || s[["CYCA2"]] == 1)) ||
               (s[["RBR"]] == 0 && (s[["E2Fa"]] == 1 || s[["E2Fb"]] == 1))) {
      "G2"
    } else if ((s[["RBR"]] == 1 && s[["CDKA_CYCD3"]]  == 0 &&
               (s[["CDKB1"]] == 0 || s[["CYCB1"]] == 0 || s[["CYCA2"]] == 0)) ||
              (s[["RBR"]] == 1 && (s[["E2Fa"]] == 1 || s[["E2Fb"]] == 1) && s[["MYB3R1"]] == 1)) {
      "G2/M"
    } else if (s[["CDKA_CYCD3"]]  == 0 && s[["E2Fb"]] == 0 && s[["E2Fa"]] == 0 && 
               (s[["CDKB1"]] == 1 && (s[["CYCB1"]] == 1 || s[["CYCA2"]] == 1))) {
      "M"
    } else {
      "Unclassified"   # do not force an unclassified state into G1
    }
  }, character(1))
}

# Rotate a limit cycle so T1 is the first G1 state after M.
# BoolNet starts the cycle at an arbitrary state; this makes every
# attractor read G1 -> G1/S -> S -> G2 -> G2/M -> M.
# Returns the row order to use.
rotate_to_G1 <- function(stages) {
  n <- length(stages)
  if (n < 2 || !any(stages == "G1") || all(stages == "G1")) {
    return(seq_len(n))
  }
  prev <- stages[c(n, seq_len(n - 1))]          # previous state (cyclic)
  starts <- which(stages == "G1" & prev != "G1")  # beginnings of G1 blocks
  if (length(starts) == 0) return(seq_len(n))
  after_m <- starts[prev[starts] %in% c("M", "G2/M")]
  k <- if (length(after_m) > 0) after_m[1] else starts[1]
  c(k:n, seq_len(k - 1))
}

# ------------------------------------------------------------
# 3. Heatmap function
# ------------------------------------------------------------
# state_df : one row per time point, one column per node (0/1)
# stages   : stage label for each time point (bottom axis)

plot_attractor_heatmap <- function(
    state_df, genes, stages, title_text, node_groups,
    file_base, cell_w = 0.6, cell_h = 0.34
) {
  
  n_genes <- length(genes)
  n_time  <- nrow(state_df)
  mat     <- as.matrix(state_df[, genes, drop = FALSE])
  
  # Custom display names for heatmap
  display_genes <- genes
  
  display_name_map <- c(
    "CDKA_CYCD3" = "CDKA-CYCD"
  )
  
  display_genes <- ifelse(
    genes %in% names(display_name_map),
    unname(display_name_map[genes]),
    genes
  )
  
  # as.vector(mat) runs gene by gene, each gene across all time points
  tile_df <- data.frame(
    x     = rep(seq_len(n_time), times = n_genes),
    y     = rep(n_genes:1, each = n_time),
    value = factor(as.vector(mat), levels = c(0, 1))
  )
  
  x_left  <- -3.1
  x_right <- n_time + 0.6
  y_bot   <- -1.4
  y_top   <- n_genes + 2.3
  pt <- function(p) p / 2.845276   # points -> ggplot millimetres
  
  p <- ggplot() +
    geom_tile(
      data = tile_df,
      aes(x = x, y = y, fill = value, colour = value),
      width = 1, height = 1, linewidth = 0.5
    ) +
    scale_fill_manual(
      values = c("0" = "white", "1" = "#595959"), guide = "none"
    ) +
    scale_colour_manual(
      values = c("0" = "grey92", "1" = "white"), guide = "none"
    ) +
    # Panel border
    annotate(
      "rect",
      xmin = 0.5, xmax = n_time + 0.5, ymin = 0.5, ymax = n_genes + 0.5,
      fill = NA, colour = "black", linewidth = 0.8
    ) +
    # Title (top left)
    annotate(
      "text", x = x_left + 0.1, y = n_genes + 1.8,
      label = title_text, hjust = 0, size = pt(12)
    ) +
    # Top axis: T1 ... Tn
    annotate(
      "segment",
      x = seq_len(n_time), xend = seq_len(n_time),
      y = n_genes + 0.5, yend = n_genes + 0.65
    ) +
    annotate(
      "text", x = seq_len(n_time), y = n_genes + 1.0,
      label = paste0("T", seq_len(n_time)), size = pt(12)
    ) +
    # Bottom axis: cell cycle stage of each state
    annotate(
      "segment",
      x = seq_len(n_time), xend = seq_len(n_time),
      y = 0.5, yend = 0.35
    ) +
    annotate(
      "text", x = seq_len(n_time), y = 0.0,
      label = stages, size = pt(11)
    ) +
    annotate(
      "text", x = (n_time + 1) / 2, y = -0.85,
      label = "Limit cycle attractor", fontface = "bold", size = pt(14)
    ) +
    # Left axis: node names
    annotate(
      "segment",
      x = 0.38, xend = 0.5, y = n_genes:1, yend = n_genes:1
    ) +
    annotate(
      "text",
      x = 0.3,
      y = n_genes:1,
      label = display_genes,
      hjust = 1,
      size = pt(12)
    ) +
    # "Components" title
    annotate(
      "text", x = -2.75, y = (n_genes + 1) / 2,
      label = "Components", angle = 90, fontface = "bold", size = pt(14)
    )
  
  # Group brackets (e.g. "Cell Cycle")
  bx <- -1.60
  for (g in names(node_groups)) {
    idx <- match(node_groups[[g]], genes)
    g_top <- n_genes - min(idx) + 1 + 0.42
    g_bot <- n_genes - max(idx) + 1 - 0.42
    p <- p +
      annotate("segment", x = bx, xend = bx, y = g_bot, yend = g_top) +
      annotate(
        "segment",
        x = bx, xend = bx + 0.3,
        y = c(g_bot, g_top), yend = c(g_bot, g_top)
      ) +
      annotate(
        "text", x = bx - 0.5, y = (g_top + g_bot) / 2,
        label = g, angle = 90, size = pt(12)
      )
  }
  
  p <- p +
    coord_cartesian(
      xlim = c(x_left, x_right), ylim = c(y_bot, y_top), expand = FALSE
    ) +
    theme_void() +
    theme(
      plot.margin = margin(0, 0, 0, 0),
      plot.background = element_rect(fill = "white", colour = NA)
    )
  
  w <- (x_right - x_left) * cell_w
  h <- (y_top - y_bot) * cell_h
  
  ggsave(paste0(file_base, ".png"), p, width = w, height = h,
         dpi = 300, bg = "white")
  ggsave(paste0(file_base, ".pdf"), p, width = w, height = h,
         bg = "white")
  
  invisible(p)
}

# ------------------------------------------------------------
# 4. Main analysis function 
# ------------------------------------------------------------

run_MeCC <- function(output_dir = "MeCC_synchronous") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  genes <- net$genes
  update_scheme <- "synchronous"
  n_genes <- length(genes)
  total_states <- 2^n_genes

  cat("\nUpdate scheme:", update_scheme, "\n")
  cat("Nodes:", n_genes, "\n")
  cat("State space:", total_states, "\n")

  # ----------------------------------------------------------
  # 4.1 Find all synchronous attractors by exhaustive search
  # ----------------------------------------------------------
  att <- BoolNet::getAttractors(
    net,
    type = "synchronous",
    method = "exhaustive",
    returnTable = TRUE
  )

  saveRDS(att, file.path(output_dir, "attractors_BoolNet.rds"))
  n_att <- length(att$attractors)
  cat("Number of attractors:", n_att, "\n")

  # ----------------------------------------------------------
  # 4.2 Extract attractor sequences and assign stage labels
  # ----------------------------------------------------------
  attractor_tables <- vector("list", n_att)

  for (i in seq_len(n_att)) {
    seq_i <- tryCatch(
      BoolNet::getAttractorSequence(att, i),
      error = function(e) {
        warning(sprintf(
          "Could not extract attractor %d: %s",
          i, conditionMessage(e)
        ))
        NULL
      }
    )

    if (is.null(seq_i)) next

    seq_df <- as.data.frame(seq_i)

    if (ncol(seq_df) != length(genes)) {
      warning(sprintf(
        "Attractor %d has %d columns; expected %d. Skipping.",
        i, ncol(seq_df), length(genes)
      ))
      next
    }

    # Match the network's gene order explicitly.
    if (all(genes %in% colnames(seq_df))) {
      seq_df <- seq_df[, genes, drop = FALSE]
    } else {
      colnames(seq_df) <- genes
      seq_df <- seq_df[, genes, drop = FALSE]
    }

    seq_df[] <- lapply(seq_df, function(x) as.integer(as.character(x)))
    stages_i <- get_state_labels(seq_df)

    # Rotate only the display order; preserve cyclic transition order.
    ord <- rotate_to_G1(stages_i)
    seq_df <- seq_df[ord, , drop = FALSE]
    stages_i <- stages_i[ord]
    rownames(seq_df) <- NULL

    seq_df$attractor_id <- i
    seq_df$state_in_cycle <- seq_len(nrow(seq_df))
    seq_df$cell_cycle_stage <- stages_i

    cat(
      "Attractor", i, "stages:",
      paste(stages_i, collapse = " -> "), "\n"
    )

    attractor_tables[[i]] <- seq_df

    write.csv(
      seq_df,
      file.path(output_dir, sprintf("attractor_%02d_states.csv", i)),
      row.names = FALSE
    )
  }

  valid_tables <- Filter(Negate(is.null), attractor_tables)

  if (length(valid_tables) > 0) {
    write.csv(
      do.call(rbind, valid_tables),
      file.path(output_dir, "all_attractor_states.csv"),
      row.names = FALSE
    )
  }

  # ----------------------------------------------------------
  # 4.3 Calculate exact basin sizes from the exhaustive table
  # ----------------------------------------------------------
  basin_results <- vector("list", n_att)
  basin_sizes <- rep(NA_integer_, n_att)

  for (i in seq_len(n_att)) {
    basin_results[[i]] <- tryCatch(
      BoolNet::getBasinOfAttraction(att, i),
      error = function(e) {
        warning(sprintf(
          "Failed to calculate basin for attractor %d: %s",
          i, conditionMessage(e)
        ))
        NULL
      }
    )

    if (!is.null(basin_results[[i]])) {
      basin_sizes[i] <- nrow(as.data.frame(basin_results[[i]]))
    }
  }

  basin_summary <- data.frame(
    update_scheme = rep(update_scheme, n_att),
    attractor_id = seq_len(n_att),
    period = vapply(
      attractor_tables,
      function(x) {
        if (is.null(x)) NA_integer_ else as.integer(nrow(x))
      },
      integer(1)
    ),
    basin_size = basin_sizes,
    total_states = rep(as.integer(total_states), n_att),
    basin_percent = 100 * basin_sizes / total_states
  )

  write.csv(
    basin_summary,
    file.path(output_dir, "basin_summary.csv"),
    row.names = FALSE
  )

  for (i in seq_len(n_att)) {
    if (!is.null(basin_results[[i]])) {
      write.csv(
        as.data.frame(basin_results[[i]]),
        file.path(
          output_dir,
          sprintf("basin_attractor_%02d.csv", i)
        ),
        row.names = FALSE
      )
    }
  }

  # ----------------------------------------------------------
  # 4.4 Plot attractor heatmaps
  # ----------------------------------------------------------
  for (i in seq_len(n_att)) {
    tab <- attractor_tables[[i]]
    if (is.null(tab)) next

    pct <- basin_summary$basin_percent[i]
    pct_label <- if (is.na(pct)) "NA" else sprintf("%.2f%%", pct)

    title_i <- sprintf(
      "Synchronous | attractor %d | period %d | basin %s",
      i, nrow(tab), pct_label
    )

    plot_attractor_heatmap(
      state_df = tab[, genes, drop = FALSE],
      genes = genes,
      stages = tab$cell_cycle_stage,
      title_text = title_i,
      node_groups = node_groups,
      file_base = file.path(
        output_dir, sprintf("attractor_%02d_heatmap", i)
      )
    )
  }

  # ----------------------------------------------------------
  # 4.5 Export the exhaustive synchronous transition table
  # ----------------------------------------------------------
  transition_table <- tryCatch(
    as.data.frame(BoolNet::getTransitionTable(att)),
    error = function(e) {
      warning(sprintf(
        "Could not export transition table: %s",
        conditionMessage(e)
      ))
      NULL
    }
  )

  if (!is.null(transition_table)) {
    write.csv(
      transition_table,
      file.path(output_dir, "transition_table.csv"),
      row.names = FALSE
    )
  }

  # ----------------------------------------------------------
  # 4.6 Export analysis summary
  # ----------------------------------------------------------
  summary_df <- data.frame(
    metric = c(
      "update_scheme",
      "number_of_nodes",
      "total_state_space",
      "number_of_attractors"
    ),
    value = c(
      update_scheme,
      n_genes,
      total_states,
      n_att
    )
  )

  write.csv(
    summary_df,
    file.path(output_dir, "analysis_summary.csv"),
    row.names = FALSE
  )

  cat("\nBasin summary:\n")
  print(basin_summary)

  cat("\nOutput directory:\n")
  cat(normalizePath(output_dir), "\n")

  invisible(list(
    network = net,
    attractors = att,
    attractor_states = attractor_tables,
    basin_results = basin_results,
    basin_summary = basin_summary,
    transition_table = transition_table
  ))
}

# ------------------------------------------------------------
# 5. Run synchronous analysis only
# ------------------------------------------------------------
result_sync <- run_MeCC(
  output_dir = "MeCC_synchronous"
)
