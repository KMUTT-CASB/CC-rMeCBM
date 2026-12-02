# ======================================================================
#                         SUPPLEMENTARY DATA
#
# Title:
# An integrative framework reveals that coordinating cell cycle with
# metabolism is required for the transition of cassava's fiber-rich
# to starchy root
# ======================================================================
# 3-MeCC_mutant_validation.R
# Cassava MeCC Model Validation (Loss & Gain of Function)
# ======================================================================

# 1. Load dependencies
suppressPackageStartupMessages({
  library(BoolNet)
  library(ggplot2)
})

PROJECT_DIR <- path.expand(
  "~/Documents/Manuscripts/MS-CC-rMeCBM/SupplementaryInformation/1-MeCC-model/"
)

if (!dir.exists(PROJECT_DIR)) {
  stop("Directory not found: ", PROJECT_DIR)
}
if (!file.exists(file.path(PROJECT_DIR, "MeCC.bnet"))) {
  stop("MeCC.bnet not found in directory: ", PROJECT_DIR)
}

setwd(PROJECT_DIR)
cat("Project/output directory:", normalizePath(PROJECT_DIR), "\n")

# Source the shared stage-label helper
helper_file <- file.path(PROJECT_DIR, "1-MeCC_synchronous.R")
if (!file.exists(helper_file)) {
  stop("Required helper file not found: ", helper_file)
}
source(helper_file)

if (!exists("get_state_labels", mode = "function") ||
    !exists("rotate_to_G1", mode = "function")) {
  stop("The helper file must define get_state_labels() and rotate_to_G1().")
}


# 2. Custom function for perturbation heatmap
plot_perturbed_heatmap <- function(
    state_df, genes, stages, title_text, node_groups,
    file_base, perturbed_gene, pert_type,
    cell_w = 0.75, cell_h = 0.34
) {
  n_genes <- length(genes)
  n_time  <- nrow(state_df)
  
  mat <- as.matrix(state_df[, genes, drop = FALSE])
  
  tile_df <- data.frame(
    x = rep(seq_len(n_time), times = n_genes),
    y = rep(n_genes:1, each = n_time),
    value = factor(as.vector(mat), levels = c(0, 1))
  )
  
  x_left  <- -3.1
  x_right <- n_time + 0.6
  y_bot   <- -1.4
  y_top   <- n_genes + 3.0
  
  pt <- function(p) p / 2.845276
  
  # Green for GoF; red for LoF
  pert_color <- ifelse(pert_type == "GoF", "#228B22", "#E31A1C")
  pert_idx <- match(perturbed_gene, genes)
  
  if (is.na(pert_idx)) {
    stop("Perturbed gene not found in genes: ", perturbed_gene)
  }
  
  y_idx <- n_genes - pert_idx + 1
  
  text_colors <- rep("black", n_genes)
  text_colors[pert_idx] <- pert_color
  
  text_fonts <- rep("plain", n_genes)
  text_fonts[pert_idx] <- "bold"
  
  # Display-only label mapping; retain the original internal node ID.
  display_genes <- genes
  display_genes[display_genes == "CDKA_CYCD3"] <- "CDKA-CYCD"
  
  p <- ggplot() +
    geom_tile(
      data = tile_df,
      aes(x = x, y = y, fill = value, colour = value),
      width = 1, height = 1, linewidth = 0.5
    ) +
    scale_fill_manual(
      values = c("0" = "white", "1" = "#595959"),
      guide = "none"
    ) +
    scale_colour_manual(
      values = c("0" = "grey92", "1" = "white"),
      guide = "none"
    ) +
    # Heatmap border
    annotate(
      "rect",
      xmin = 0.5, xmax = n_time + 0.5,
      ymin = 0.5, ymax = n_genes + 0.5,
      fill = NA, colour = "black", linewidth = 0.5
    ) +
    # Highlight perturbed gene
    annotate(
      "rect",
      xmin = 0.5, xmax = n_time + 0.5,
      ymin = y_idx - 0.5, ymax = y_idx + 0.5,
      fill = NA, colour = pert_color, linewidth = 1.0
    ) +
    # Two-line title, positioned above the T labels
    annotate(
      "text",
      x = x_left + 0.1, y = n_genes + 2.45,
      label = title_text, hjust = 0, vjust = 0.5,
      lineheight = 1.05, size = pt(10)
    ) +
    # Top axis: T1 ... Tn
    annotate(
      "segment",
      x = seq_len(n_time), xend = seq_len(n_time),
      y = n_genes + 0.5, yend = n_genes + 0.65
    ) +
    annotate(
      "text",
      x = seq_len(n_time), y = n_genes + 1.0,
      label = paste0("T", seq_len(n_time)),
      size = pt(11)
    ) +
    # Bottom axis
    annotate(
      "segment",
      x = seq_len(n_time), xend = seq_len(n_time),
      y = 0.5, yend = 0.35
    ) +
    annotate(
      "text",
      x = seq_len(n_time), y = 0.0,
      label = stages, size = pt(10)
    ) +
    annotate(
      "text",
      x = (n_time + 1) / 2, y = -0.85,
      label = "Limit cycle attractor",
      fontface = "bold", size = pt(13)
    ) +
    # Left axis: node names
    annotate(
      "segment",
      x = 0.38, xend = 0.5,
      y = n_genes:1, yend = n_genes:1
    ) +
    annotate(
      "text",
      x = 0.3, y = n_genes:1,
      label = display_genes, hjust = 1,
      size = pt(11),
      colour = text_colors,
      fontface = text_fonts
    ) +
    # Components label
    annotate(
      "text",
      x = -2.75, y = (n_genes + 1) / 2,
      label = "Components", angle = 90,
      fontface = "bold", size = pt(13)
    )
  
  # Group brackets
  bx <- -1.35
  
  for (g in names(node_groups)) {
    idx <- match(node_groups[[g]], genes)
    idx <- idx[!is.na(idx)]
    
    if (length(idx) == 0) next
    
    g_top <- n_genes - min(idx) + 1 + 0.42
    g_bot <- n_genes - max(idx) + 1 - 0.42
    
    p <- p +
      annotate(
        "segment",
        x = bx, xend = bx, y = g_bot, yend = g_top
      ) +
      annotate(
        "segment",
        x = bx, xend = bx + 0.3,
        y = c(g_bot, g_top), yend = c(g_bot, g_top)
      ) +
      annotate(
        "text",
        x = bx - 0.5, y = (g_top + g_bot) / 2,
        label = g, angle = 90, size = pt(11)
      )
  }
  
  p <- p +
    coord_cartesian(
      xlim = c(x_left, x_right),
      ylim = c(y_bot, y_top),
      expand = FALSE,
      clip = "off"
    ) +
    theme_void() +
    theme(
      plot.margin = margin(5, 8, 5, 8),
      plot.background = element_rect(
        fill = "white", colour = NA
      )
    )
  
  w <- max(4.5, (x_right - x_left) * cell_w)
  h <- (y_top - y_bot) * cell_h
  
  ggsave(
    paste0(file_base, ".png"),
    p, width = w, height = h, dpi = 300, bg = "white"
  )
  ggsave(
    paste0(file_base, ".pdf"),
    p, width = w, height = h, bg = "white"
  )
  
  invisible(p)
}


# 3. Initial setup
original_bnet_file <- "MeCC.bnet"

if (!file.exists(original_bnet_file)) {
  stop("Error: 'MeCC.bnet' not found in the current working directory.")
}

original_rules <- readLines(original_bnet_file)
net <- BoolNet::loadNetwork(original_bnet_file)
genes <- net$genes

node_groups <- list("Cell Cycle" = genes)

main_outdir <- "MeCC_synchronous_perturbations"
dir.create(main_outdir, recursive = TRUE, showWarnings = FALSE)

cat(
  "Starting in silico validation (Loss and Gain of Function) for",
  length(genes), "nodes...\n\n"
)

perturbation_summary <- list()


# 4. Loop through each gene: LoF (0) and GoF (1)
for (gene in genes) {
  for (pert_type in c("LoF", "GoF")) {
    
    pert_val <- ifelse(pert_type == "LoF", 0, 1)
    
    cat(sprintf(
      "\nAnalyzing %s -> %s (node fixed to %d)\n",
      gene, pert_type, pert_val
    ))
    
    out_dir <- file.path(
      main_outdir,
      paste0(pert_type, "_", gene)
    )
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Replace the logical rule of the perturbed gene with a constant
    pert_rules <- original_rules
    gene_idx <- grep(
      paste0("^\\s*", gene, "\\s*,"),
      pert_rules
    )
    
    if (length(gene_idx) != 1) {
      warning("Could not uniquely locate the rule for gene ", gene)
      next
    }
    
    pert_rules[gene_idx] <- paste0(gene, ", ", pert_val)
    
    pert_bnet_file <- file.path(
      out_dir,
      paste0("perturbed_model_", pert_type, "_", gene, ".bnet")
    )
    writeLines(pert_rules, pert_bnet_file)
    
    pert_net <- BoolNet::loadNetwork(pert_bnet_file)
    
    # Exhaustive synchronous search; returnTable=TRUE is required
    # for the complete state-to-attractor assignment table.
    att <- BoolNet::getAttractors(
      pert_net,
      type = "synchronous",
      method = "exhaustive",
      returnTable = TRUE
    )
    
    n_att <- length(att$attractors)
    
    # ------------------------------------------------------------
    # Calculate basin sizes from the exhaustive assignment table
    # ------------------------------------------------------------
    if (is.null(att$stateInfo) ||
        is.null(att$stateInfo$attractorAssignment)) {
      stop(
        "BoolNet did not return attractorAssignment for ",
        pert_type, " ", gene,
        ". Check the BoolNet version and exhaustive search result."
      )
    }
    
    assignment <- as.integer(
      att$stateInfo$attractorAssignment
    )
    
    if (length(assignment) == 0 || anyNA(assignment)) {
      stop(
        "Attractor assignment is empty or contains NA for ",
        pert_type, " ", gene
      )
    }
    
    if (any(assignment < 1 | assignment > n_att)) {
      stop(
        "Attractor assignment contains indices outside 1..n_att for ",
        pert_type, " ", gene
      )
    }
    
    # Number of initial states assigned to each attractor
    basin_sizes <- tabulate(
      assignment,
      nbins = n_att
    )
    
    # All states represented in the exhaustive transition table
    total_states <- length(assignment)
    
    basin_percent <- basin_sizes / total_states * 100
    
    if (sum(basin_sizes) != total_states) {
      stop(
        "Basin-size check failed for ",
        pert_type, " ", gene
      )
    }
    
    cat("\nBasin size summary:\n")
    cat("Perturbation:", gene, "=", pert_val, "\n")
    cat("Number of genes in network:", length(genes), "\n")
    cat("Number of initial states evaluated:", total_states, "\n")
    cat("Number of attractors:", n_att, "\n")
    
    for (i in seq_len(n_att)) {
      cat(sprintf(
        "Attractor %d: %s states (%.2f%%)\n",
        i,
        format(basin_sizes[i], big.mark = ","),
        basin_percent[i]
      ))
    }
    
    cat(sprintf(
      "Total: %s states (%.2f%%)\n\n",
      format(sum(basin_sizes), big.mark = ","),
      sum(basin_percent)
    ))
    
    # Save complete BoolNet attractor object
    saveRDS(
      att,
      file.path(out_dir, "attractors_BoolNet.rds")
    )
    
    all_attractors <- list()
    periods_i <- integer(0)
    
    # ------------------------------------------------------------
    # Export and plot each attractor
    # ------------------------------------------------------------
    for (i in seq_len(n_att)) {
      
      seq_i <- tryCatch(
        as.data.frame(
          BoolNet::getAttractorSequence(att, i)
        ),
        error = function(e) {
          warning(
            "Could not extract attractor ", i,
            " for ", gene, ": ", conditionMessage(e)
          )
          NULL
        }
      )
      
      if (is.null(seq_i)) next
      
      if (ncol(seq_i) != length(genes)) {
        stop(
          "Unexpected number of columns in attractor ",
          i, " for ", gene
        )
      }
      
      names(seq_i) <- genes
      
      seq_i[] <- lapply(
        seq_i,
        function(x) as.integer(as.character(x))
      )
      
      stages_i <- get_state_labels(
        seq_i[, genes, drop = FALSE]
      )
      
      ord <- rotate_to_G1(stages_i)
      
      seq_i <- seq_i[ord, , drop = FALSE]
      stages_i <- stages_i[ord]
      
      seq_i$attractor_id <- i
      seq_i$state_in_cycle <- seq_len(nrow(seq_i))
      seq_i$cell_cycle_stage <- stages_i
      
      all_attractors[[i]] <- seq_i
      periods_i <- c(periods_i, nrow(seq_i))
      
      csv_filename <- file.path(
        out_dir,
        sprintf("attractor_%02d.csv", i)
      )
      write.csv(
        seq_i,
        csv_filename,
        row.names = FALSE
      )
      
      # Basin size for this attractor
      title_i <- sprintf(
        paste0(
          "Perturbation: %s = %d | Attractor %d | Period = %d\n",
          "Basin size = %s states (%.2f%%)"
        ),
        gene,
        pert_val,
        i,
        nrow(seq_i),
        format(basin_sizes[i], big.mark = ","),
        basin_percent[i]
      )
      
      heatmap_base <- file.path(
        out_dir,
        sprintf("heatmap_attractor_%02d", i)
      )
      
      plot_perturbed_heatmap(
        state_df = seq_i[, genes, drop = FALSE],
        genes = genes,
        stages = stages_i,
        title_text = title_i,
        node_groups = node_groups,
        file_base = heatmap_base,
        perturbed_gene = gene,
        pert_type = pert_type
      )
    }
    
    # Save all attractor states in one CSV
    if (length(all_attractors) > 0) {
      all_combined <- do.call(rbind, all_attractors)
      
      write.csv(
        all_combined,
        file.path(out_dir, "all_attractors_combined.csv"),
        row.names = FALSE
      )
    }
    
    # Save one row per perturbation, including basin-size details
    perturbation_summary[[
      length(perturbation_summary) + 1L
    ]] <- data.frame(
      gene = gene,
      perturbation = pert_type,
      fixed_value = pert_val,
      n_attractors = n_att,
      total_initial_states = total_states,
      basin_sizes = paste(basin_sizes, collapse = ";"),
      basin_percentages = paste(
        round(basin_percent, 4),
        collapse = ";"
      ),
      periods = if (length(periods_i)) {
        paste(periods_i, collapse = ";")
      } else {
        ""
      },
      output_folder = out_dir,
      stringsAsFactors = FALSE
    )
  }
}


# 5. Save overall perturbation summary
if (length(perturbation_summary) > 0) {
  summary_df <- do.call(rbind, perturbation_summary)
  
  write.csv(
    summary_df,
    file.path(
      main_outdir,
      "mutant_validation_summary.csv"
    ),
    row.names = FALSE
  )
}

cat(
  "\nValidation completed. Results are in: ",
  normalizePath(main_outdir),
  "\n",
  sep = ""
)

# Display warnings generated during this run, if any
if (length(warnings()) > 0) {
  cat("\nWarnings generated during this run:\n")
  print(warnings())
}
