# ==============================================================================
# Script: 02_analysis/00b_export_Fig_DAGs.R
# Purpose: Render revised DAG 1A, 1B, & 1C (Optimized for Portrait PDF/Word)
# ==============================================================================

# ==============================================================================
# Script: 02_analysis/00_Fig_DAGs.R
# Purpose: Render revised DAG 1A, 1B, & 1C (Optimized for 6.5" Portrait PDF/Word)
# ==============================================================================

library(tidyverse)
library(ggplot2)
library(patchwork)
library(grid)
library(stringr)

# ------------------------------------------------------------------------------
# 1. Directory & Color Palette Setup
# ------------------------------------------------------------------------------
proj_dir    <- file.path(getwd(), "Rcode_for_paper")
master_out  <- file.path(proj_dir, "Outputs")
fig_out_dir <- file.path(master_out, "figures")

dir.create(fig_out_dir, showWarnings = FALSE, recursive = TRUE)

color_salmon <- "#F8AFA6"  # Soft Pink
color_prey   <- "#A8E6CF"  # Soft Light Green
color_pred   <- "#D7C4B7"  # Soft Light Brown

# ------------------------------------------------------------------------------
# 2. Rectangular Node DAG Engine (Exact Box-Edge Anchoring)
# ------------------------------------------------------------------------------
render_dag_panel <- function(nodes_df, edges_df, panel_title) {
  
  default_box_w <- 1.12
  default_box_h <- 0.56
  
  if (!"box_w" %in% names(nodes_df)) nodes_df$box_w <- default_box_w
  if (!"box_h" %in% names(nodes_df)) nodes_df$box_h <- default_box_h
  
  for (col in c("x_mid_override", "y_mid_override", 
                "x_start_override", "y_start_override", 
                "x_end_override", "y_end_override")) {
    if (!col %in% names(edges_df)) edges_df[[col]] <- NA_real_
  }
  
  nodes_df <- nodes_df %>%
    mutate(
      wrap_w = if_else(grepl("Prey/Competitor|Alt Prey", label), 16L, 11L),
      label_wrapped = map2_chr(label, wrap_w, ~ str_wrap(.x, width = .y))
    )
  
  edge_coords <- edges_df %>%
    left_join(nodes_df %>% select(node, x_from = x, y_from = y, w_from = box_w, h_from = box_h), by = c("from" = "node")) %>%
    left_join(nodes_df %>% select(node, x_to = x, y_to = y, w_to = box_w, h_to = box_h), by = c("to" = "node")) %>%
    mutate(
      dx = x_to - x_from,
      dy = y_to - y_from,
      
      # Rectangle boundary intersection
      t_from = pmin(ifelse(abs(dx) > 1e-6, (w_from / 2) / abs(dx), Inf),
                    ifelse(abs(dy) > 1e-6, (h_from / 2) / abs(dy), Inf)),
      t_to   = pmin(ifelse(abs(dx) > 1e-6, (w_to   / 2) / abs(dx), Inf),
                    ifelse(abs(dy) > 1e-6, (h_to   / 2) / abs(dy), Inf)),
      
      x_start_calc = x_from + dx * t_from,
      y_start_calc = y_from + dy * t_from,
      x_end_calc   = x_to   - dx * t_to,
      y_end_calc   = y_to   - dy * t_to,
      
      x_start = ifelse(!is.na(x_start_override), x_start_override, x_start_calc),
      y_start = ifelse(!is.na(y_start_override), y_start_override, y_start_calc),
      x_end   = ifelse(!is.na(x_end_override),   x_end_override,   x_end_calc),
      y_end   = ifelse(!is.na(y_end_override),   y_end_override,   y_end_calc),
      
      x_mid   = ifelse(!is.na(x_mid_override), x_mid_override, (x_start + x_end) / 2),
      y_mid   = ifelse(!is.na(y_mid_override), y_mid_override, (y_start + y_end) / 2)
    )
  
  p <- ggplot() +
    geom_segment(
      data = edge_coords,
      aes(x = x_start, y = y_start, xend = x_end, yend = y_end),
      arrow = arrow(length = unit(0.24, "cm"), type = "closed"),
      color = "gray25", linewidth = 1.0
    ) +
    geom_tile(
      data = nodes_df,
      aes(x = x, y = y, width = box_w, height = box_h, fill = fill_color),
      color = "black", linewidth = 0.95
    ) +
    geom_text(
      data = nodes_df,
      aes(x = x, y = y, label = label_wrapped),
      color = "black", fontface = "bold", size = 2.65, lineheight = 0.88
    ) +
    # Draw hypothesis labels on top so boxes never clip text
    geom_label(
      data = edge_coords,
      aes(x = x_mid, y = y_mid, label = hyp_code),
      fill = alpha("white", 0.92), color = "navy", fontface = "bold", size = 2.65,
      label.padding = unit(0.08, "lines"), linewidth = 0
    ) +
    scale_fill_identity() +
    coord_cartesian(xlim = c(-0.15, 6.50), ylim = c(0.15, 3.65), clip = "off") +
    labs(title = panel_title) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", size = 9.5, hjust = 0, margin = margin(b = 3)),
      plot.margin = margin(5, 10, 5, 10),
      panel.background = element_rect(fill = "white", color = "gray80", linewidth = 0.8)
    )
  
  return(p)
}

# ------------------------------------------------------------------------------
# 3. DAG 1A: Sequential Mediation Model (Shared Core Triangle)
# ------------------------------------------------------------------------------
nodes_1a <- tribble(
  ~node,      ~x,    ~y,    ~label,                  ~fill_color,  ~box_w,
  "PreyNCC",  0.65,  3.20,  "Prey/Competitor (NCC)", color_prey,   1.42,
  "PredNCC",  0.65,  0.60,  "Predators (NCC)",       color_pred,   1.12,
  "Growth",   2.65,  2.65,  "Salmon Growth",         color_salmon, 1.12,
  "CPUE",     2.65,  1.35,  "Salmon Abundance",      color_salmon, 1.12,
  "SAR",      4.35,  2.00,  "Salmon SAR",            color_salmon, 1.05,
  "PreyAK",   5.75,  3.20,  "Prey/Competitor (AK)",  color_prey,   1.42,
  "PredAK",   5.75,  0.60,  "Predators (AK)",        color_pred,   1.12
)

edges_1a <- tribble(
  ~from,      ~to,      ~hyp_code, ~x_mid_override, ~y_mid_override, ~x_start_override, ~y_start_override, ~x_end_override, ~y_end_override,
  "PreyNCC",  "Growth", "H1a (+)", 1.72,            3.02,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "PredNCC",  "CPUE",   "H2a (-)", 1.38,            1.22,            0.65,              0.88,              2.09,            1.35,
  "Growth",   "CPUE",   "H1b (+)", 3.05,            2.00,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "CPUE",     "SAR",    "H4a (+)", 3.52,            1.55,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "PreyAK",   "SAR",    "H1e (+)", 5.32,            2.62,            5.75,              2.92,              4.88,            2.08,
  "PredAK",   "SAR",    "H2c (-)", 5.32,            1.38,            5.75,              0.88,              4.88,            1.92
)

# ------------------------------------------------------------------------------
# 4. DAG 1B: Converging Model (Identical Core Triangle)
# ------------------------------------------------------------------------------
nodes_1b <- nodes_1a

edges_1b <- tribble(
  ~from,      ~to,      ~hyp_code, ~x_mid_override, ~y_mid_override, ~x_start_override, ~y_start_override, ~x_end_override, ~y_end_override,
  "PreyNCC",  "Growth", "H1a (+)", 1.72,            3.02,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "PredNCC",  "CPUE",   "H2a (-)", 1.38,            1.22,            0.65,              0.88,              2.09,            1.35,
  "Growth",   "SAR",    "H1c (+)", 3.52,            2.45,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "CPUE",     "SAR",    "H4a (+)", 3.52,            1.55,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "PreyAK",   "SAR",    "H1e (+)", 5.32,            2.62,            5.75,              2.92,              4.88,            2.08,
  "PredAK",   "SAR",    "H2c (-)", 5.32,            1.38,            5.75,              0.88,              4.88,            1.92
)

# ------------------------------------------------------------------------------
# 5. DAG 1C: Converging Model with Symmetric Alt Prey / SST Above Predators
# ------------------------------------------------------------------------------
nodes_1c <- tribble(
  ~node,         ~x,    ~y,    ~label,                  ~fill_color,  ~box_w,
  "PreyNCC",     0.65,  3.20,  "Prey/Competitor (NCC)", color_prey,   1.42,
  "AltPreyNCC",  0.65,  1.80,  "Alt Prey / SST NCC",    color_prey,   1.12,
  "PredNCC",     0.65,  0.55,  "Predators (NCC)",       color_pred,   1.12,
  "Growth",      2.65,  2.65,  "Salmon Growth",         color_salmon, 1.12,
  "CPUE",        2.65,  1.35,  "Salmon Abundance",      color_salmon, 1.12,
  "SAR",         4.35,  2.00,  "Salmon SAR",            color_salmon, 1.05,
  "PreyAK",      5.50,  3.25,  "Prey/Competitor (AK)",  color_prey,   1.42,
  "AltPreyAK",   5.80,  1.80,  "Alt Prey / SST AK",     color_prey,   1.12,
  "PredAK",      5.80,  0.55,  "Predators (AK)",        color_pred,   1.12
)

edges_1c <- tribble(
  ~from,         ~to,        ~hyp_code, ~x_mid_override, ~y_mid_override, ~x_start_override, ~y_start_override, ~x_end_override, ~y_end_override,
  "PreyNCC",     "Growth",   "H1a (+)", 1.72,            3.02,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  # Vertical down from AltPreyNCC -> PredNCC
  "AltPreyNCC",  "PredNCC",  "H3a/c",   0.32,            1.18,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  # Top-right of PredNCC (1.21, 0.72) -> left side of Abundance (2.09, 1.35)
  "PredNCC",     "CPUE",     "H2a (-)", 1.62,            1.22,            1.21,              0.72,              2.09,            1.35,
  "Growth",      "SAR",      "H1c (+)", 3.52,            2.45,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  "CPUE",        "SAR",      "H4a (+)", 3.52,            1.55,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  # Bottom-left of PreyAK -> top-right of SAR
  "PreyAK",      "SAR",      "H1e (+)", 5.15,            2.68,            5.35,              2.97,              4.88,            2.12,
  # Vertical down from AltPreyAK -> PredAK on outside right
  "AltPreyAK",   "PredAK",   "H3b/c",   6.14,            1.18,            NA_real_,          NA_real_,          NA_real_,        NA_real_,
  # Top-left of PredAK (5.24, 0.75) -> bottom-right of SAR (4.88, 1.88), passing cleanly left of AltPreyAK
  "PredAK",      "SAR",      "H2c (-)", 4.82,            1.32,            5.24,              0.75,              4.88,            1.88
)

p_1a <- render_dag_panel(nodes_1a, edges_1a, "DAG 1A: Sequential Mediation Model")
p_1b <- render_dag_panel(nodes_1b, edges_1b, "DAG 1B: Converging Model")
p_1c <- render_dag_panel(nodes_1c, edges_1c, "DAG 1C: Converging Model with Alt Prey & SST Driven Predators")

# ------------------------------------------------------------------------------
# 6. Combine & Export PNG + PDF
# ------------------------------------------------------------------------------
combined_dag <- p_1a / p_1b / p_1c

fig_png_path <- file.path(fig_out_dir, "obj0_fig0_Conceptual_DAGs.png")
fig_pdf_path <- file.path(fig_out_dir, "obj0_fig0_Conceptual_DAGs.pdf")

ggsave(fig_png_path, plot = combined_dag, width = 6.5, height = 8.5, units = "in", dpi = 300)
ggsave(fig_pdf_path, plot = combined_dag, width = 6.5, height = 8.5, units = "in", dpi = 300)

print(combined_dag)