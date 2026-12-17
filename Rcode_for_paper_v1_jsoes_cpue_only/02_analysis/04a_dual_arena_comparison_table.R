# ==============================================================================
# Script: 02_analysis/04a_dual_arena_comparison_table.R
# Purpose: Transparent Single- vs. Dual-Arena SEM Comparison Table
#          Row 1: Single-Arena Baseline (NCC: Growth + CPUE + Hake -> SAR)
#          Rows 2+: Dual-Arena (+ Subarctic PreyAK + Gated Predators & Pink Salmon)
# Outputs:
#   - Outputs/data/obj4_data_dual_arena_comparison_24yr.csv
#   - Outputs/tables/obj4_table1_dual_arena_comparison_24yr.[pdf|png]
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(lavaan)
  library(gt)
})

# ------------------------------------------------------------------------------
# STEP 0: SETUP PATHS & DATA
# ------------------------------------------------------------------------------
proj_dir     <- file.path(getwd(), "Rcode_for_paper")
master_out   <- file.path(proj_dir, "Outputs")
data_out_dir <- file.path(master_out, "data")
tbl_out_dir  <- file.path(master_out, "tables")

dir.create(data_out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tbl_out_dir, showWarnings = FALSE, recursive = TRUE)

raw_csv_path <- file.path(proj_dir, "metadata", "sem_altprey_data_1998_2021_10212026.csv")
if (!file.exists(raw_csv_path)) {
  stop("Missing master raw altprey dataset at: ", raw_csv_path)
}

raw_df_master <- read.csv(raw_csv_path, stringsAsFactors = FALSE, row.names = 1)
raw_df_master <- raw_df_master[, names(raw_df_master) != "" & !is.na(names(raw_df_master))]

# Complete cases for 24-year series
valid_cols <- names(raw_df_master)[colSums(!is.na(raw_df_master)) == 24]
df_raw <- raw_df_master %>%
  select(all_of(valid_cols)) %>%
  filter(complete.cases(.))

scale_custom_bounds <- function(x, a = 0.0, b = 1.0) {
  rng <- range(x, na.rm = TRUE)
  if (rng[1] == rng[2]) return(rep((a + b) / 2, length(x)))
  a + (b - a) * ((x - rng[1]) / (rng[2] - rng[1]))
}

df_base <- df_raw %>%
  mutate(across(where(is.numeric) & !matches("Year|year"), ~ scale_custom_bounds(.x, 0.0, 1.0)))

# Structural variable anchors
target_growth   <- "X06_DFA_IGF_mu_smoltyr"
target_prey_ncc <- if ("X05_DFA_abundSardine_smoltyr" %in% names(df_base)) "X05_DFA_abundSardine_smoltyr" else "X04_marketsquid_GAM_smoltyr"
target_cpue     <- "X07_cpue_IntSprJunHW_smoltyr"
hake_col        <- "X09_DFA_HakeAge5Plus_smoltyr"
target_prey_ak  <- "X12_DFA_EGOA_DFA_lowerTrophic_smoltyr"
target_sar      <- "X16_DFA_sar_UCsprCh_smoltyr"
pink_col        <- "X14_pinkSalmonNorthAmerica_smoltyr"

stopifnot(pink_col %in% names(df_base))

# Load Objective 3 deliverables
peff_ts_path    <- file.path(data_out_dir, "obj3_data_peff_timeseries_24yr.csv")
peff_sweep_path <- file.path(data_out_dir, "obj3_data_peff_sweep_all_models_24yr.csv")

if (!file.exists(peff_ts_path) || !file.exists(peff_sweep_path)) {
  stop("Missing Objective 3 deliverables. Run script 03_effective_predation_peff_pipeline.R first.")
}

peff_ts_df    <- read_csv(peff_ts_path, show_col_types = FALSE)
peff_sweep_df <- read_csv(peff_sweep_path, show_col_types = FALSE)

# Helper to format beta (p) cleanly
fmt_bp <- function(b, p) {
  if (is.na(b) || is.na(p)) return("—")
  sprintf("%.2f (%.2f)", b, p)
}

# ------------------------------------------------------------------------------
# STEP 1: FIT SINGLE-ARENA BASELINE MODEL (NCC ONLY)
# ------------------------------------------------------------------------------
sem_base <- paste0(
  target_growth, " ~ ", target_prey_ncc, "\n",
  target_cpue,   " ~ ", hake_col, "\n"
)

sem_single <- paste0(
  sem_base,
  target_sar, " ~ ", target_growth, " + ", target_cpue
)

fit_single <- sem(sem_single, data = df_base, missing = "ML", warn = FALSE)
aic_single <- as.numeric(fitMeasures(fit_single, "aic"))
r2_single  <- as.numeric(inspect(fit_single, "r2")[[target_sar]])
pe_single  <- parameterEstimates(fit_single, standardized = TRUE)

row_single <- tibble(
  arena_type     = "Single-Arena Baseline (NCC Only)",
  model_label    = "NCC Baseline (Growth + CPUE + Hake)",
  gating_clean   = "—",
  b_growth       = pe_single %>% filter(lhs == target_sar,  rhs == target_growth) %>% pull(std.all) %>% first(),
  p_growth       = pe_single %>% filter(lhs == target_sar,  rhs == target_growth) %>% pull(pvalue)  %>% first(),
  b_cpue         = pe_single %>% filter(lhs == target_sar,  rhs == target_cpue)   %>% pull(std.all) %>% first(),
  p_cpue         = pe_single %>% filter(lhs == target_sar,  rhs == target_cpue)   %>% pull(pvalue)  %>% first(),
  b_hake         = pe_single %>% filter(lhs == target_cpue, rhs == hake_col)      %>% pull(std.all) %>% first(),
  p_hake         = pe_single %>% filter(lhs == target_cpue, rhs == hake_col)      %>% pull(pvalue)  %>% first(),
  b_prey_ak      = NA_real_,
  p_prey_ak      = NA_real_,
  b_ocean        = NA_real_,
  p_ocean        = NA_real_,
  r2_sar         = round(r2_single, 2),
  aic            = round(aic_single, 2),
  delta_aic      = 0.00
)

# ------------------------------------------------------------------------------
# STEP 2: FIT DUAL-ARENA MODELS (SIGNIFICANT GATED PREDATORS + PINK SALMON)
# ------------------------------------------------------------------------------
sig_ocean_candidates <- peff_sweep_df %>%
  filter(years_set == "24yr", mod_beta < 0, mod_p <= 0.05) %>%
  arrange(mod_aic)

dual_rows <- list()

# 2A. Gated Subarctic Predators (from Objective 3 sweep)
for (i in seq_len(nrow(sig_ocean_candidates))) {
  cand <- sig_ocean_candidates[i, ]
  p_col <- cand$predator
  clean_pname <- gsub("^(X08_|X09_|X10_|X11_|X15_)", "", p_col)
  peff_col_name <- paste0("Peff_", clean_pname)
  if (!peff_col_name %in% names(peff_ts_df)) next
  
  df_fit <- df_base
  df_fit$P_ocean <- peff_ts_df[[peff_col_name]]
  
  sem_dual <- paste0(
    sem_base,
    target_sar, " ~ ", target_growth, " + ", target_cpue, " + ", target_prey_ak, " + P_ocean"
  )
  fit_dual <- sem(sem_dual, data = df_fit, missing = "ML", warn = FALSE)
  if (is.null(fit_dual) || !lavInspect(fit_dual, "converged")) next
  
  aic_dual <- as.numeric(fitMeasures(fit_dual, "aic"))
  r2_dual  <- as.numeric(inspect(fit_dual, "r2")[[target_sar]])
  pe_dual  <- parameterEstimates(fit_dual, standardized = TRUE)
  
  clean_label <- gsub("DFA_|_predAK", "", clean_pname)
  clean_label <- gsub("_smoltyr|_adultyr", "", clean_label)
  
  gating_str <- cand$mod_variant
  gating_str <- gsub("Joint Temp \\+ AltPrey", "Temp+Prey", gating_str)
  gating_str <- gsub("AltPrey Buffered", "Prey", gating_str)
  gating_str <- gsub("AltPrey Only", "Prey", gating_str)
  gating_str <- gsub("Temp Overlap Only", "Temp", gating_str)
  gating_str <- gsub("Temp Only", "Temp", gating_str)
  
  dual_rows[[length(dual_rows) + 1]] <- tibble(
    arena_type   = "Dual-Arena (+ Subarctic Alaska)",
    model_label  = clean_label,
    gating_clean = gating_str,
    b_growth     = pe_dual %>% filter(lhs == target_sar,  rhs == target_growth)  %>% pull(std.all) %>% first(),
    p_growth     = pe_dual %>% filter(lhs == target_sar,  rhs == target_growth)  %>% pull(pvalue)  %>% first(),
    b_cpue       = pe_dual %>% filter(lhs == target_sar,  rhs == target_cpue)    %>% pull(std.all) %>% first(),
    p_cpue       = pe_dual %>% filter(lhs == target_sar,  rhs == target_cpue)    %>% pull(pvalue)  %>% first(),
    b_hake       = pe_dual %>% filter(lhs == target_cpue, rhs == hake_col)       %>% pull(std.all) %>% first(),
    p_hake       = pe_dual %>% filter(lhs == target_cpue, rhs == hake_col)       %>% pull(pvalue)  %>% first(),
    b_prey_ak    = pe_dual %>% filter(lhs == target_sar,  rhs == target_prey_ak) %>% pull(std.all) %>% first(),
    p_prey_ak    = pe_dual %>% filter(lhs == target_sar,  rhs == target_prey_ak) %>% pull(pvalue)  %>% first(),
    b_ocean      = pe_dual %>% filter(lhs == target_sar,  rhs == "P_ocean")      %>% pull(std.all) %>% first(),
    p_ocean      = pe_dual %>% filter(lhs == target_sar,  rhs == "P_ocean")      %>% pull(pvalue)  %>% first(),
    r2_sar       = round(r2_dual, 2),
    aic          = round(aic_dual, 2),
    delta_aic    = round(aic_dual - aic_single, 2)
  )
}

# 2B. North American Pink Salmon (X14_pinkSalmonNorthAmerica_smoltyr)
df_pink <- df_base
df_pink$P_ocean <- df_base[[pink_col]]

sem_pink <- paste0(
  sem_base,
  target_sar, " ~ ", target_growth, " + ", target_cpue, " + ", target_prey_ak, " + P_ocean"
)
fit_pink <- sem(sem_pink, data = df_pink, missing = "ML", warn = FALSE)

if (!is.null(fit_pink) && lavInspect(fit_pink, "converged")) {
  aic_pink <- as.numeric(fitMeasures(fit_pink, "aic"))
  r2_pink  <- as.numeric(inspect(fit_pink, "r2")[[target_sar]])
  pe_pink  <- parameterEstimates(fit_pink, standardized = TRUE)
  
  dual_rows[[length(dual_rows) + 1]] <- tibble(
    arena_type   = "Dual-Arena (+ Subarctic Alaska)",
    model_label  = "Pink_Salmon_NA",
    gating_clean = "Direct (Un-gated)",
    b_growth     = pe_pink %>% filter(lhs == target_sar,  rhs == target_growth)  %>% pull(std.all) %>% first(),
    p_growth     = pe_pink %>% filter(lhs == target_sar,  rhs == target_growth)  %>% pull(pvalue)  %>% first(),
    b_cpue       = pe_pink %>% filter(lhs == target_sar,  rhs == target_cpue)    %>% pull(std.all) %>% first(),
    p_cpue       = pe_pink %>% filter(lhs == target_sar,  rhs == target_cpue)    %>% pull(pvalue)  %>% first(),
    b_hake       = pe_pink %>% filter(lhs == target_cpue, rhs == hake_col)       %>% pull(std.all) %>% first(),
    p_hake       = pe_pink %>% filter(lhs == target_cpue, rhs == hake_col)       %>% pull(pvalue)  %>% first(),
    b_prey_ak    = pe_pink %>% filter(lhs == target_sar,  rhs == target_prey_ak) %>% pull(std.all) %>% first(),
    p_prey_ak    = pe_pink %>% filter(lhs == target_sar,  rhs == target_prey_ak) %>% pull(pvalue)  %>% first(),
    b_ocean      = pe_pink %>% filter(lhs == target_sar,  rhs == "P_ocean")      %>% pull(std.all) %>% first(),
    p_ocean      = pe_pink %>% filter(lhs == target_sar,  rhs == "P_ocean")      %>% pull(pvalue)  %>% first(),
    r2_sar       = round(r2_pink, 2),
    aic          = round(aic_pink, 2),
    delta_aic    = round(aic_pink - aic_single, 2)
  )
}

dual_df <- bind_rows(dual_rows) %>% arrange(aic)
comp_df <- bind_rows(row_single, dual_df)

# Save Clean CSV
write_csv(comp_df, file.path(data_out_dir, "obj4_data_dual_arena_comparison_24yr.csv"))

# ------------------------------------------------------------------------------
# STEP 3: CONSTRUCT VERTICAL GT COMPARISON TABLE
# ------------------------------------------------------------------------------
table_dual_gt <- comp_df %>%
  rowwise() %>%
  mutate(
    Growth_Disp = fmt_bp(b_growth, p_growth),
    CPUE_Disp   = fmt_bp(b_cpue, p_cpue),
    Hake_Disp   = fmt_bp(b_hake, p_hake),
    PreyAK_Disp = fmt_bp(b_prey_ak, p_prey_ak),
    Ocean_Disp  = fmt_bp(b_ocean, p_ocean),
    dAIC_Disp   = ifelse(arena_type == "Single-Arena Baseline (NCC Only)", "0.00 (Ref)", sprintf("%+.2f", delta_aic))
  ) %>%
  ungroup() %>%
  select(
    arena_type, model_label, gating_clean,
    Growth_Disp, CPUE_Disp, Hake_Disp, PreyAK_Disp, Ocean_Disp,
    r2_sar, aic, dAIC_Disp
  ) %>%
  gt(groupname_col = "arena_type") %>%
  tab_header(
    title = md("**Table 4. Single- vs. Dual-Arena SEM Comparisons: Adding Subarctic Alaska Consumers**"),
    subtitle = "Standardized path coefficients β (p-value) predicting smolt-to-adult survival (SAR) when adding Subarctic prey and individual predators/competitors to the Early Marine NCC baseline."
  ) %>%
  tab_spanner(
    label = "Early Marine NCC Paths",
    columns = c(Growth_Disp, CPUE_Disp, Hake_Disp)
  ) %>%
  tab_spanner(
    label = "Subarctic Alaska Paths",
    columns = c(PreyAK_Disp, Ocean_Disp)
  ) %>%
  tab_spanner(
    label = "Model Fit",
    columns = c(r2_sar, aic, dAIC_Disp)
  ) %>%
  cols_label(
    model_label  = md("**Model / Subarctic Taxon**"),
    gating_clean = md("**Gating**"),
    Growth_Disp  = md("**Growth<br>β (p)**"),
    CPUE_Disp    = md("**CPUE<br>β (p)**"),
    Hake_Disp    = md("**Hake → CPUE<br>β (p)**"),
    PreyAK_Disp  = md("**Prey<sub>AK</sub><br>β (p)**"),
    Ocean_Disp   = md("**P<sub>subarctic</sub><br>β (p)**"),
    r2_sar       = md("**R<sup>2</sup>**"),
    aic          = md("**AIC**"),
    dAIC_Disp    = md("**ΔAIC**")
  ) %>%
  cols_align(align = "left", columns = c(model_label, gating_clean)) %>%
  cols_align(align = "center", columns = c(Growth_Disp, CPUE_Disp, Hake_Disp, PreyAK_Disp, Ocean_Disp, r2_sar, aic, dAIC_Disp)) %>%
  cols_width(
    model_label  ~ px(115),
    gating_clean ~ px(74),
    Growth_Disp  ~ px(62),
    CPUE_Disp    ~ px(62),
    Hake_Disp    ~ px(62),
    PreyAK_Disp  ~ px(62),
    Ocean_Disp   ~ px(62),
    r2_sar       ~ px(34),
    aic          ~ px(42),
    dAIC_Disp    ~ px(54)
  ) %>%
  # Highlight the Single-Arena Baseline reference row subtly
  tab_style(
    style = list(cell_fill(color = "#F3F4F6"), cell_text(weight = "bold")),
    locations = cells_body(rows = comp_df$arena_type == "Single-Arena Baseline (NCC Only)")
  ) %>%
  # Highlight Dual-Arena models that substantially improve AIC over the Single-Arena baseline
  tab_style(
    style = list(cell_fill(color = "#E8F5E9"), cell_text(color = "#1B5E20", weight = "bold")),
    locations = cells_body(
      columns = c(dAIC_Disp),
      rows = comp_df$delta_aic <= -2.0
    )
  ) %>%
  tab_source_note(
    source_note = md(
      "**Notes:** All models include the shared Early Marine NCC measurement structure (`Growth ~ Sardine_NCC` and `CPUE ~ Hake_Age5Plus`). **Single-Arena Baseline** fits `SAR ~ Growth + CPUE` (with `CPUE ~ Hake`) only. **Dual-Arena** models add Subarctic lower-trophic prey (`PreyAK`) and either an ecologically gated predator index (`Peff`) or direct North American Pink Salmon abundance (`X14_pinkSalmonNorthAmerica_smoltyr`). Shaded ΔAIC cells (≤ −2.0) indicate substantial improvement over the Single-Arena baseline."
    )
  ) %>%
  tab_options(
    table.font.size            = px(7.8),
    heading.title.font.size    = px(9.5),
    heading.subtitle.font.size = px(7.4),
    column_labels.font.size    = px(7.4),
    column_labels.font.weight  = "bold",
    row_group.font.size        = px(8.0),
    row_group.font.weight      = "bold",
    data_row.padding           = px(2.0),
    column_labels.padding      = px(2.5),
    source_notes.font.size     = px(6.8),
    source_notes.padding       = px(3.5)
  )
print(table_dual_gt)

gtsave(table_dual_gt, file.path(tbl_out_dir, "obj4_table1_dual_arena_comparison_24yr.pdf"))
gtsave(table_dual_gt, file.path(tbl_out_dir, "obj4_table1_dual_arena_comparison_24yr.png"), vwidth = 680, vheight = 420)

cat("\nDual-Arena comparison complete! Saved CSV and PDF/PNG to Outputs.\n")


#EXCLUDE AKPREY--------------------
# ==============================================================================
# STEP 4: ALTERNATIVE DUAL-ARENA COMPARISON EXCLUDING PreyAK (WITH REDUCED MODELS)
# ==============================================================================
cat("\nFitting Dual-Arena models excluding PreyAK (SAR ~ Growth + CPUE + P_subarctic)...\n")

row_single_no_ak <- row_single %>%
  select(-b_prey_ak, -p_prey_ak)

dual_rows_no_ak    <- list()
reduced_rows_no_ak <- list()

# Helper to fit a single Dual-Arena candidate (full + reduced if Growth p > 0.05)
fit_dual_candidate_no_ak <- function(p_vec, label_str, gating_str) {
  df_fit <- df_base
  df_fit$P_ocean <- p_vec
  
  # 1. Full Dual-Arena (SAR ~ Growth + CPUE + P_ocean)
  sem_dual_no_ak <- paste0(
    sem_base,
    target_sar, " ~ ", target_growth, " + ", target_cpue, " + P_ocean"
  )
  fit_dual <- sem(sem_dual_no_ak, data = df_fit, missing = "ML", warn = FALSE)
  if (is.null(fit_dual) || !lavInspect(fit_dual, "converged")) return(NULL)
  
  aic_dual <- as.numeric(fitMeasures(fit_dual, "aic"))
  r2_dual  <- as.numeric(inspect(fit_dual, "r2")[[target_sar]])
  pe_dual  <- parameterEstimates(fit_dual, standardized = TRUE)
  
  b_gr <- pe_dual %>% filter(lhs == target_sar,  rhs == target_growth) %>% pull(std.all) %>% first()
  p_gr <- pe_dual %>% filter(lhs == target_sar,  rhs == target_growth) %>% pull(pvalue)  %>% first()
  b_cp <- pe_dual %>% filter(lhs == target_sar,  rhs == target_cpue)   %>% pull(std.all) %>% first()
  p_cp <- pe_dual %>% filter(lhs == target_sar,  rhs == target_cpue)   %>% pull(pvalue)  %>% first()
  b_hk <- pe_dual %>% filter(lhs == target_cpue, rhs == hake_col)      %>% pull(std.all) %>% first()
  p_hk <- pe_dual %>% filter(lhs == target_cpue, rhs == hake_col)      %>% pull(pvalue)  %>% first()
  b_oc <- pe_dual %>% filter(lhs == target_sar,  rhs == "P_ocean")     %>% pull(std.all) %>% first()
  p_oc <- pe_dual %>% filter(lhs == target_sar,  rhs == "P_ocean")     %>% pull(pvalue)  %>% first()
  
  full_row <- tibble(
    arena_type   = "Dual-Arena (+ Subarctic Alaska)",
    model_label  = label_str,
    gating_clean = gating_str,
    b_growth     = b_gr,
    p_growth     = p_gr,
    b_cpue       = b_cp,
    p_cpue       = p_cp,
    b_hake       = b_hk,
    p_hake       = p_hk,
    b_ocean      = b_oc,
    p_ocean      = p_oc,
    r2_sar       = round(r2_dual, 2),
    aic          = round(aic_dual, 2),
    delta_aic    = round(aic_dual - aic_single, 2)
  )
  
  # 2. If NCC Growth is non-significant (p > 0.05), fit reduced model dropping Growth -> SAR
  red_row <- NULL
  if (!is.na(p_gr) && p_gr > 0.05) {
    sem_red_no_ak <- paste0(
      sem_base,
      target_sar, " ~ ", target_cpue, " + P_ocean"
    )
    fit_red <- sem(sem_red_no_ak, data = df_fit, missing = "ML", warn = FALSE)
    
    if (!is.null(fit_red) && lavInspect(fit_red, "converged")) {
      aic_red <- as.numeric(fitMeasures(fit_red, "aic"))
      r2_red  <- as.numeric(inspect(fit_red, "r2")[[target_sar]])
      pe_red  <- parameterEstimates(fit_red, standardized = TRUE)
      
      red_row <- tibble(
        arena_type   = "Dual-Arena Reduced (NCC Growth Dropped, p > 0.05)",
        model_label  = paste0(label_str, " (- Growth)"),
        gating_clean = gating_str,
        b_growth     = NA_real_,
        p_growth     = NA_real_,
        b_cpue       = pe_red %>% filter(lhs == target_sar,  rhs == target_cpue) %>% pull(std.all) %>% first(),
        p_cpue       = pe_red %>% filter(lhs == target_sar,  rhs == target_cpue) %>% pull(pvalue)  %>% first(),
        b_hake       = pe_red %>% filter(lhs == target_cpue, rhs == hake_col)    %>% pull(std.all) %>% first(),
        p_hake       = pe_red %>% filter(lhs == target_cpue, rhs == hake_col)    %>% pull(pvalue)  %>% first(),
        b_ocean      = pe_red %>% filter(lhs == target_sar,  rhs == "P_ocean")   %>% pull(std.all) %>% first(),
        p_ocean      = pe_red %>% filter(lhs == target_sar,  rhs == "P_ocean")   %>% pull(pvalue)  %>% first(),
        r2_sar       = round(r2_red, 2),
        aic          = round(aic_red, 2),
        delta_aic    = round(aic_red - aic_single, 2)
      )
    }
  }
  
  list(full = full_row, reduced = red_row)
}

# 4A. Gated Subarctic Predators (without PreyAK)
for (i in seq_len(nrow(sig_ocean_candidates))) {
  cand <- sig_ocean_candidates[i, ]
  p_col <- cand$predator
  clean_pname <- gsub("^(X08_|X09_|X10_|X11_|X15_)", "", p_col)
  peff_col_name <- paste0("Peff_", clean_pname)
  if (!peff_col_name %in% names(peff_ts_df)) next
  
  clean_label <- gsub("DFA_|_predAK", "", clean_pname)
  clean_label <- gsub("_smoltyr|_adultyr", "", clean_label)
  
  gating_str <- cand$mod_variant
  gating_str <- gsub("Joint Temp \\+ AltPrey", "Temp+Prey", gating_str)
  gating_str <- gsub("AltPrey Buffered", "Prey", gating_str)
  gating_str <- gsub("AltPrey Only", "Prey", gating_str)
  gating_str <- gsub("Temp Overlap Only", "Temp", gating_str)
  gating_str <- gsub("Temp Only", "Temp", gating_str)
  
  res <- fit_dual_candidate_no_ak(peff_ts_df[[peff_col_name]], clean_label, gating_str)
  if (!is.null(res)) {
    dual_rows_no_ak[[length(dual_rows_no_ak) + 1]] <- res$full
    if (!is.null(res$reduced)) {
      reduced_rows_no_ak[[length(reduced_rows_no_ak) + 1]] <- res$reduced
    }
  }
}

# 4B. North American Pink Salmon (without PreyAK)
res_pink <- fit_dual_candidate_no_ak(df_base[[pink_col]], "Pink_Salmon_NA", "Direct (Un-gated)")
if (!is.null(res_pink)) {
  dual_rows_no_ak[[length(dual_rows_no_ak) + 1]] <- res_pink$full
  if (!is.null(res_pink$reduced)) {
    reduced_rows_no_ak[[length(reduced_rows_no_ak) + 1]] <- res_pink$reduced
  }
}

dual_df_no_ak    <- bind_rows(dual_rows_no_ak)    %>% arrange(aic)
reduced_df_no_ak <- bind_rows(reduced_rows_no_ak) %>% arrange(aic)
comp_df_no_ak    <- bind_rows(row_single_no_ak, dual_df_no_ak, reduced_df_no_ak)

# Save Clean CSV
write_csv(comp_df_no_ak, file.path(data_out_dir, "obj4_data_dual_arena_comparison_excl_akprey_24yr.csv"))

# Construct GT table (excluding PreyAK, including Reduced models where Growth p > 0.05)
table_dual_gt <- comp_df_no_ak %>%
  rowwise() %>%
  mutate(
    Growth_Disp = fmt_bp(b_growth, p_growth),
    CPUE_Disp   = fmt_bp(b_cpue, p_cpue),
    Hake_Disp   = fmt_bp(b_hake, p_hake),
    Ocean_Disp  = fmt_bp(b_ocean, p_ocean),
    dAIC_Disp   = ifelse(arena_type == "Single-Arena Baseline (NCC Only)", "0.00 (Ref)", sprintf("%+.2f", delta_aic))
  ) %>%
  ungroup() %>%
  select(
    arena_type, model_label, gating_clean,
    Growth_Disp, CPUE_Disp, Hake_Disp, Ocean_Disp,
    r2_sar, aic, dAIC_Disp
  ) %>%
  gt(groupname_col = "arena_type") %>%
  tab_header(
    title = md("**Table 4. Single- vs. Dual-Arena SEM Comparisons: Adding Subarctic Alaska Consumers**"),
    subtitle = "Standardized path coefficients β (p-value) predicting smolt-to-adult survival (SAR) when adding Subarctic consumers to the Early Marine NCC baseline (excluding PreyAK), plus reduced models dropping non-significant NCC Growth (p > 0.05)."
  ) %>%
  tab_spanner(
    label = "Early Marine NCC Paths",
    columns = c(Growth_Disp, CPUE_Disp, Hake_Disp)
  ) %>%
  tab_spanner(
    label = "Subarctic Path",
    columns = c(Ocean_Disp)
  ) %>%
  tab_spanner(
    label = "Model Fit",
    columns = c(r2_sar, aic, dAIC_Disp)
  ) %>%
  cols_label(
    model_label  = md("**Model / Subarctic Taxon**"),
    gating_clean = md("**Gating**"),
    Growth_Disp  = md("**Growth<br>β (p)**"),
    CPUE_Disp    = md("**CPUE<br>β (p)**"),
    Hake_Disp    = md("**Hake → CPUE<br>β (p)**"),
    Ocean_Disp   = md("**P<sub>subarctic</sub><br>β (p)**"),
    r2_sar       = md("**R<sup>2</sup>**"),
    aic          = md("**AIC**"),
    dAIC_Disp    = md("**ΔAIC**")
  ) %>%
  cols_align(align = "left", columns = c(model_label, gating_clean)) %>%
  cols_align(align = "center", columns = c(Growth_Disp, CPUE_Disp, Hake_Disp, Ocean_Disp, r2_sar, aic, dAIC_Disp)) %>%
  cols_width(
    model_label  ~ px(140),
    gating_clean ~ px(78),
    Growth_Disp  ~ px(66),
    CPUE_Disp    ~ px(66),
    Hake_Disp    ~ px(66),
    Ocean_Disp   ~ px(68),
    r2_sar       ~ px(36),
    aic          ~ px(44),
    dAIC_Disp    ~ px(56)
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#F3F4F6"), cell_text(weight = "bold")),
    locations = cells_body(rows = comp_df_no_ak$arena_type == "Single-Arena Baseline (NCC Only)")
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#E8F5E9"), cell_text(color = "#1B5E20", weight = "bold")),
    locations = cells_body(
      columns = c(dAIC_Disp),
      rows = comp_df_no_ak$delta_aic <= -2.0
    )
  ) %>%
  tab_source_note(
    source_note = md(
      "**Notes:** All models retain the shared Early Marine NCC equations (`Growth ~ Sardine_NCC` and `CPUE ~ Hake_Age5Plus`) so AIC values are directly comparable across all rows. **Single-Arena Baseline** fits `SAR ~ Growth + CPUE`. **Dual-Arena** models add a single Subarctic consumer (`P_subarctic`) without `PreyAK`. **Dual-Arena Reduced** models drop the `Growth -> SAR` path for candidates where `Growth` was non-significant (p > 0.05) in the full Dual-Arena fit. Shaded ΔAIC cells (≤ −2.0) indicate substantial improvement over the Single-Arena baseline."
    )
  ) %>%
  tab_options(
    table.font.size            = px(8.0),
    heading.title.font.size    = px(9.5),
    heading.subtitle.font.size = px(7.5),
    column_labels.font.size    = px(7.5),
    column_labels.font.weight  = "bold",
    row_group.font.size        = px(8.0),
    row_group.font.weight      = "bold",
    data_row.padding           = px(2.0),
    column_labels.padding      = px(2.5),
    source_notes.font.size     = px(6.8),
    source_notes.padding       = px(3.5)
  )

print(table_dual_gt)
gtsave(table_dual_gt, file.path(tbl_out_dir, "obj4_table1_dual_arena_comparison_excl_akprey_24yr.pdf"))
gtsave(table_dual_gt, file.path(tbl_out_dir, "obj4_table1_dual_arena_comparison_excl_akprey_24yr.png"), vwidth = 660, vheight = 480)

cat("\nDual-Arena comparison (excluding PreyAK, with reduced models) complete! Saved CSV and PDF/PNG to Outputs.\n")



#export for quarto--------------
# Save pre-formatted display CSV for direct Quarto rendering
disp_df_no_ak <- comp_df_no_ak %>%
  rowwise() %>%
  mutate(
    Growth_Disp = fmt_bp(b_growth, p_growth),
    CPUE_Disp   = fmt_bp(b_cpue, p_cpue),
    Hake_Disp   = fmt_bp(b_hake, p_hake),
    Ocean_Disp  = fmt_bp(b_ocean, p_ocean),
    r2_Disp     = sprintf("%.2f", r2_sar),
    aic_Disp    = sprintf("%.2f", aic),
    dAIC_Disp   = ifelse(
      arena_type == "Single-Arena Baseline (NCC Only)",
      "0.00 (Ref)",
      ifelse(delta_aic <= -2.0, sprintf("\\textbf{%+.2f}", delta_aic), sprintf("%+.2f", delta_aic))
    )
  ) %>%
  ungroup() %>%
  select(
    arena_type, model_label, gating_clean,
    Growth_Disp, CPUE_Disp, Hake_Disp, Ocean_Disp,
    r2_Disp, aic_Disp, dAIC_Disp
  )

write_csv(disp_df_no_ak, file.path(data_out_dir, "obj4_table1_dual_arena_excl_akprey_display.csv"))
