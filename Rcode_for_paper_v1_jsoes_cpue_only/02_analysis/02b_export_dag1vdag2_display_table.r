# ==============================================================================
# Script: 02_analysis/02b_export_dag1vdag2_display_table.r
# Purpose: Table S2: Resolution of topology - early vs late growth effects
#          (24-Year Panel A and 19-Year Panel B)
# ==============================================================================

library(tidyverse)

proj_dir       <- file.path(getwd(), "Rcode_for_paper")
data_out_dir   <- file.path(proj_dir, "Outputs", "data")
base_sweep_dir <- "C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/2026_10_23_SEM/shiftLisa_1_Lisa_22oct26"

# 1. Load Long (24-Year) and Short (19-Year) Sweeps
res_1a_long_raw  <- read_csv(file.path(base_sweep_dir, "DAG1A_long",  "SEMresultsByClus.csv"), show_col_types = FALSE)
res_1b_long_raw  <- read_csv(file.path(base_sweep_dir, "DAG1B_long",  "SEMresultsByClus.csv"), show_col_types = FALSE)
res_1a_short_raw <- read_csv(file.path(base_sweep_dir, "DAG1A_short", "SEMresultsByClus.csv"), show_col_types = FALSE)
res_1b_short_raw <- read_csv(file.path(base_sweep_dir, "DAG1B_short", "SEMresultsByClus.csv"), show_col_types = FALSE)

# 2. Filter Valid Models (Liberal Thresholds) & Slice Top 10
filter_top10_sem <- function(df) {
  df %>%
    filter(
      !is.na(AIC),
      p_Chi2 >= 0.05,
      CFI    >= 0.80,
      SRMR   <= 0.10,
      AGFI   >= 0.80
    ) %>%
    arrange(AIC) %>%
    slice_head(n = 10)
}

build_panel_block <- function(raw_a, raw_b, panel_banner) {
  top_a <- filter_top10_sem(raw_a)
  top_b <- filter_top10_sem(raw_b)
  
  header_row <- tibble(
    Rank        = paste0("\\multicolumn{12}{l}{\\textbf{", panel_banner, "}}"),
    `1A_AIC`    = "", `1A_CFI` = "", `1A_SRMR` = "", `1A_AGFI` = "", `1A_p_Chi2` = "",
    `1B_AIC`    = "", `1B_CFI` = "", `1B_SRMR` = "", `1B_AGFI` = "", `1B_p_Chi2` = "",
    Delta_AIC   = ""
  )
  
  body_rows <- tibble(
    Rank        = as.character(1:10),
    `1A_AIC`    = sprintf("%.2f", top_a$AIC),
    `1A_CFI`    = sprintf("%.3f", top_a$CFI),
    `1A_SRMR`   = sprintf("%.3f", top_a$SRMR),
    `1A_AGFI`   = sprintf("%.3f", top_a$AGFI),
    `1A_p_Chi2` = sprintf("%.3f", top_a$p_Chi2),
    `1B_AIC`    = sprintf("%.2f", top_b$AIC),
    `1B_CFI`    = sprintf("%.3f", top_b$CFI),
    `1B_SRMR`   = sprintf("%.3f", top_b$SRMR),
    `1B_AGFI`   = sprintf("%.3f", top_b$AGFI),
    `1B_p_Chi2` = sprintf("%.3f", top_b$p_Chi2),
    Delta_AIC   = sprintf("%.2f", top_a$AIC - top_b$AIC)
  )
  
  bind_rows(header_row, body_rows)
}

# 3. Combine Panel A (24-Yr) & Panel B (19-Yr) and Export Display CSV
table_s2_display <- bind_rows(
  build_panel_block(res_1a_long_raw,  res_1b_long_raw,  "Panel A: Long / 24-Year Sweep (1998--2021)"),
  build_panel_block(res_1a_short_raw, res_1b_short_raw, "Panel B: Short / 19-Year Sweep (2003--2021)")
)

write_csv(table_s2_display, file.path(data_out_dir, "obj1_tableS2_dag1AvB_display.csv"))
cat("Saved obj1_tableS2_dag1AvB_display.csv with both 24-yr and 19-yr panels!\n")