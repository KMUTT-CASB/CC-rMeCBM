library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(tidyverse)

# Read input files
summary_df <- read_csv(
  "random_network_robustness_summary.csv",
  show_col_types = FALSE
)

random_df <- read_csv(
  "random_network_robustness.csv",
  show_col_types = FALSE
)

# Extract model results from summary file
model_results <- summary_df %>%
  mutate(
    metric = recode(
      perturbation,
      "functions" = "Functions",
      "transitions" = "Transitions"
    )
  ) %>%
  transmute(
    metric,
    model_value = real_percent,
    percentile = percent_random_below_real
  )

print(model_results)

# ============================================================
# 3. Convert random network data to long format
# ============================================================

df_long <- df %>%
  select(pct_functions, pct_transitions) %>%
  rename(
    Functions = pct_functions,
    Transitions = pct_transitions
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "metric",
    values_to = "random_value"
  ) %>%
  filter(is.finite(random_value))

# ============================================================
# 4. Calculate percentile using current random dataset
# ============================================================

model_results <- model_results %>%
  rowwise() %>%
  mutate(
    percentile = {
      x <- df_long$random_value[
        df_long$metric == metric
      ]
      x <- x[is.finite(x)]
      
      if (length(x) == 0) {
        NA_real_
      } else {
        100 * mean(x < model_value)
      }
    }
  ) %>%
  ungroup()

# Display actual values
cat("\nUpdated CC-rMeCBM robustness results:\n")
print(model_results)

# ============================================================
# 5. Plot function
# ============================================================

plot_histogram <- function(metric_name, panel_title) {
  
  random_data <- df_long %>%
    filter(metric == metric_name)
  
  model_data <- model_results %>%
    filter(metric == metric_name)
  
  if (nrow(model_data) != 1) {
    stop("Missing or duplicated model result: ", metric_name)
  }
  
  model_value <- model_data$model_value
  percentile <- model_data$percentile
  
  annotation_label <- paste0(
    "CC-rMeCBM model = ",
    sprintf("%.1f", model_value), "%\n",
    "Above ",
    sprintf("%.1f", percentile),
    "% of random networks"
  )
  
  ggplot(random_data, aes(x = random_value)) +
    
    # Random network distribution
    geom_histogram(
      binwidth = 5,
      boundary = 0,
      fill = "grey75",
      color = "white",
      linewidth = 0.3
    ) +
    
    # Actual model result
    geom_vline(
      xintercept = model_value,
      color = "red",
      linewidth = 1.1,
      linetype = "dashed"
    ) +
    
    # Dynamic annotation
    annotate(
      "text",
      x = 98,
      y = Inf,
      label = annotation_label,
      hjust = 1,
      vjust = 1.5,
      size = 5,
      color = "black",
      lineheight = 1.2
    ) +
    
    scale_x_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, 20),
      expand = expansion(mult = c(0, 0))
    ) +
    
    scale_y_continuous(
      breaks = seq(0, 300, 100),
      expand = expansion(mult = c(0, 0.05))
    ) +
    
    labs(
      title = panel_title,
      x = "Original attractors recovered (%)",
      y = "Number of random networks"
    ) +
    
    theme_classic(base_size = 16) +
    
    theme(
      plot.title = element_text(
        size = 17,
        face = "bold",
        hjust = 0
      ),
      axis.title = element_text(
        size = 16,
        color = "black"
      ),
      axis.text = element_text(
        size = 14,
        color = "black"
      ),
      axis.line = element_line(linewidth = 0.7),
      axis.ticks = element_line(linewidth = 0.7),
      plot.margin = margin(12, 15, 12, 12),
      panel.spacing = unit(1.5, "lines")
    )
}

# ============================================================
# 6. Create panels
# ============================================================

p1 <- plot_histogram(
  "Functions",
  "(a) Perturbing one Boolean function"
)

p2 <- plot_histogram(
  "Transitions",
  "(b) Perturbing state transitions"
)

p <- p1 + p2 +
  plot_layout(ncol = 2)

print(p)

# ============================================================
# 7. Export
# ============================================================

ggsave(
  "CC_rMeCBM_robustness_histogram.png",
  p,
  width = 12,
  height = 5.5,
  dpi = 600
)

ggsave(
  "CC_rMeCBM_robustness_histogram.pdf",
  p,
  width = 12,
  height = 5.5
)

# ============================================================
# 8. Print summary
# ============================================================

cat("\nFinal model results:\n")
print(model_results)

cat("\nRandom network observations:\n")
print(
  df_long %>%
    group_by(metric) %>%
    summarise(
      n = n(),
      mean = mean(random_value),
      median = median(random_value),
      .groups = "drop"
    )
)
