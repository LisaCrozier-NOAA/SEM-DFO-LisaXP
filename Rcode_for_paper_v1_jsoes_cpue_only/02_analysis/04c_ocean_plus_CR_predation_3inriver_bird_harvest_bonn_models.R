# ==============================================================================
# Script: 02_analysis/04_ocean_plus_CR_predation_3inriver_bird_harvest_bonn_models.R
# Purpose: Objective 4 - Multi-Basin Life-Stage Bottlenecks (24-Year Complete Cases)
#          Single: SAR ~ Growth + CPUE
#          Dual:   SAR ~ Growth + CPUE + PreyAK + P_ocean_eff
#          Triple: SAR ~ Growth + CPUE + PreyAK + P_ocean_eff + Harvest + Birds + Tailrace
# Outputs:
#   - Outputs/data/obj4_data_ocean_plus_CR_3inriver_24yr.csv
#   - Outputs/tables/obj4_table1_ocean_plus_CR_3inriver_24yr.[pdf|png]

#uses Script: 01_data_prep/04_harvest_bird_pinniped_data.R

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

# Load merged dataset produced by 01_data_prep/04_harvest_bird_pinniped_data.R
merged_csv_path <- file.path(proj_dir, "metadata", "sem_data_with_harvest_bird_pinn_predation.csv")
if (!file.exists(merged_csv_path)) {
  stop("Missing merged dataset at: ", merged_csv_path,
       "\nRun 01_data_prep/04_harvest_bird_pinniped_data.R first.")
}

raw_df_master <- read.csv(merged_csv_path, stringsAsFactors = FALSE)
raw_df_master <- raw_df_master[, names(raw_df_master) != "" & !is.na(names(raw_df_master))]

# Complete cases for 24-year series (all 3 in-river series have complete 1998-2021 values)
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
  mutate(across(where(is.numeric) & !matches("Year|year|smoltyr|return_yr"), ~ scale_custom_bounds(.x, 0.0, 1.0)))

# Structural variable anchors
target_growth   <- "X06_DFA_IGF_mu_smoltyr"
target_prey_ncc <- if ("X05_DFA_abundSardine_smoltyr" %in% names(df_base)) "X05_DFA_abundSardine_smoltyr" else "X04_marketsquid_GAM_smoltyr"
target_cpue     <- "X07_cpue_IntSprJunHW_smoltyr"
hake_col        <- "X09_DFA_HakeAge5Plus_smoltyr"
target_prey_ak  <- "X12_DFA_EGOA_DFA_lowerTrophic_smoltyr"
target_sar      <- "X16_DFA_sar_UCsprCh_smoltyr"

# Three separate instantaneous mortality indicators from 04_harvest_bird_pinniped_data.R
harv_col <- "f_harv_z1_5"
bird_col <- "f_bird"
pinn_col <- "f_pinn"

stopifnot(all(c(harv_col, bird_col, pinn_col) %in% names(df_base)))

# Load Objective 3 deliverables
peff_ts_path    <- file.path(data_out_dir, "obj3_data_peff_timeseries_24yr.csv")
peff_sweep_path <- file.path(data_out_dir, "obj3_data_peff_sweep_all_models_24yr.csv")

if (!file.exists(peff_ts_path) || !file.exists(peff_sweep_path)) {
  stop("Missing Objective 3 deliverables. Run script 03_effective_predation_peff_pipeline.R first.")
}

peff_ts_df    <- read_csv(peff_ts_path, show_col_types = FALSE)
peff_sweep_df <- read_csv(peff_sweep_path, show_col_types = FALSE)

# ------------------------------------------------------------------------------
# STEP 1: FIT BASELINE SINGLE-ARENA MODEL (NCC ONLY)
# ------------------------------------------------------------------------------
cat("Fitting Single-Arena baseline model (Early Marine NCC only)...\n")

sem_single <- paste0(
  target_growth, " ~ ", target_prey_ncc, "\n",
  target_cpue,   " ~ ", hake_col, "\n",
  target_sar,    " ~ ", target_growth, " + ", target_cpue
)
fit_single <- sem(sem_single, data = df_base, missing = "ML", warn = FALSE)
aic_single <- as.numeric(fitMeasures(fit_single, "aic"))
r2_single  <- as.numeric(inspect(fit_single, "r2")[[target_sar]])
pe_single  <- parameterEstimates(fit_single, standardized = TRUE)

b_growth_single <- pe_single %>% filter(lhs == target_sar, rhs == target_growth) %>% pull(std.all)
b_cpue_single   <- pe_single %>% filter(lhs == target_sar, rhs == target_cpue) %>% pull(std.all)

cat(sprintf("Single-Arena Baseline: AIC = %.2f | R2(SAR) = %.2f | Beta_Growth = %.2f | Beta_CPUE = %.2f\n\n",
            aic_single, r2_single, b_growth_single, b_cpue_single))

# ------------------------------------------------------------------------------
# STEP 2: FILTER STATISTICALLY SIGNIFICANT (p <= 0.05) SUBARCTIC PREDATORS
# ------------------------------------------------------------------------------
sig_ocean_candidates <- peff_sweep_df %>%
  filter(years_set == "24yr", mod_beta < 0, mod_p <= 0.05) %>%
  arrange(mod_aic)

cat(sprintf("Evaluating %d statistically significant (p <= 0.05) subarctic predators across arenas.\n",
            nrow(sig_ocean_candidates)))

# ------------------------------------------------------------------------------
# STEP 3: FIT DUAL- AND TRIPLE-ARENA MODELS (3 SEPARATE IN-RIVER TERMS)
# ------------------------------------------------------------------------------
results_list <- list()

for (i in seq_len(nrow(sig_ocean_candidates))) {
  cand <- sig_ocean_candidates[i, ]
  p_col <- cand$predator
  clean_pname <- gsub("^(X08_|X09_|X10_|X11_|X15_)", "", p_col)
  peff_col_name <- paste0("Peff_", clean_pname)
  
  if (!peff_col_name %in% names(peff_ts_df)) next
  
  df_fit <- df_base
  df_fit$P_ocean_eff <- peff_ts_df[[peff_col_name]]
  
  sem_base <- paste0(
    target_growth, " ~ ", target_prey_ncc, "\n",
    target_cpue,   " ~ ", hake_col, "\n"
  )
  
  # Dual-Arena (NCC Smolt + Subarctic Marine)
  sem_dual <- paste0(
    sem_base,
    target_sar, " ~ ", target_growth, " + ", target_cpue, " + ", target_prey_ak, " + P_ocean_eff"
  )
  fit_dual <- sem(sem_dual, data = df_fit, missing = "ML", warn = FALSE)
  aic_dual <- as.numeric(fitMeasures(fit_dual, "aic"))
  r2_dual  <- as.numeric(inspect(fit_dual, "r2")[[target_sar]])
  pe_dual  <- parameterEstimates(fit_dual, standardized = TRUE)
  p_ocean_dual <- pe_dual %>% filter(lhs == target_sar, rhs == "P_ocean_eff")
  
  # Triple-Arena (NCC Smolt + Subarctic Marine + Harvest + Birds + Tailrace Pinnipeds)
  sem_triple <- paste0(
    sem_base,
    target_sar, " ~ ", target_growth, " + ", target_cpue, " + ", target_prey_ak,
    " + P_ocean_eff + ", harv_col, " + ", bird_col, " + ", pinn_col
  )
  fit_triple <- sem(sem_triple, data = df_fit, missing = "ML", warn = FALSE)
  
  if (!is.null(fit_triple) && lavInspect(fit_triple, "converged")) {
    aic_triple <- as.numeric(fitMeasures(fit_triple, "aic"))
    r2_triple  <- as.numeric(inspect(fit_triple, "r2")[[target_sar]])
    pe_triple  <- parameterEstimates(fit_triple, standardized = TRUE)
    
    p_ocean_trip <- pe_triple %>% filter(lhs == target_sar, rhs == "P_ocean_eff")
    p_harv_trip  <- pe_triple %>% filter(lhs == target_sar, rhs == harv_col)
    p_bird_trip  <- pe_triple %>% filter(lhs == target_sar, rhs == bird_col)
    p_pinn_trip  <- pe_triple %>% filter(lhs == target_sar, rhs == pinn_col)
    
    clean_label <- gsub("DFA_|_predAK", "", clean_pname)
    clean_label <- gsub("_smoltyr|_adultyr", "", clean_label)
    
    results_list[[length(results_list) + 1]] <- tibble(
      ocean_predator       = clean_label,
      mod_mechanism        = cand$mod_variant,
      alt_prey             = cand$mod_prey,
      
      # Single-Arena Baseline Reference
      single_aic           = round(aic_single, 2),
      single_r2            = round(r2_single, 2),
      
      # Dual-Arena
      dual_aic             = round(aic_dual, 2),
      delta_aic_dual_v_sng = round(aic_dual - aic_single, 2),
      dual_r2              = round(r2_dual, 2),
      dual_b_ocean         = round(p_ocean_dual$std.all[1], 2),
      dual_p_ocean         = round(p_ocean_dual$pvalue[1], 3),
      
      # Triple-Arena (Separate In-River Terms)
      triple_aic           = round(aic_triple, 2),
      delta_aic_trp_v_dual = round(aic_triple - aic_dual, 2),
      triple_r2            = round(r2_triple, 2),
      triple_b_ocean       = round(p_ocean_trip$std.all[1], 2),
      triple_p_ocean       = round(p_ocean_trip$pvalue[1], 3),
      triple_b_harv        = round(p_harv_trip$std.all[1], 2),
      triple_p_harv        = round(p_harv_trip$pvalue[1], 3),
      triple_b_bird        = round(p_bird_trip$std.all[1], 2),
      triple_p_bird        = round(p_bird_trip$pvalue[1], 3),
      triple_b_pinn        = round(p_pinn_trip$std.all[1], 2),
      triple_p_pinn        = round(p_pinn_trip$pvalue[1], 3)
    )
  }
}

arena_df <- bind_rows(results_list) %>% arrange(triple_aic)

# Save Clean CSV
write_csv(arena_df, file.path(data_out_dir, "obj4_data_ocean_plus_CR_3inriver_24yr.csv"))

# ------------------------------------------------------------------------------
# STEP 4: CONSTRUCT PUBLICATION GT TABLE (TIGHT PORTRAIT FIT)
# ------------------------------------------------------------------------------
cat("Compiling publication table for Objective 4 (3 separate in-river terms)...\n")

table_obj4_gt <- arena_df %>%
  mutate(
    Dual_Ocean_Disp = paste0(sprintf("%.2f", dual_b_ocean), " (", sprintf("%.2f", dual_p_ocean), ")"),
    Trip_Ocean_Disp = paste0(sprintf("%.2f", triple_b_ocean), " (", sprintf("%.2f", triple_p_ocean), ")"),
    Trip_Harv_Disp  = paste0(sprintf("%.2f", triple_b_harv), " (", sprintf("%.2f", triple_p_harv), ")"),
    Trip_Bird_Disp  = paste0(sprintf("%.2f", triple_b_bird), " (", sprintf("%.2f", triple_p_bird), ")"),
    Trip_Pinn_Disp  = paste0(sprintf("%.2f", triple_b_pinn), " (", sprintf("%.2f", triple_p_pinn), ")"),
    
    # Clean mechanism strings
    mod_mech_clean  = mod_mechanism,
    mod_mech_clean  = gsub("Joint Temp \\+ AltPrey", "Temp+Prey", mod_mech_clean),
    mod_mech_clean  = gsub("AltPrey Buffered", "Prey", mod_mech_clean),
    mod_mech_clean  = gsub("AltPrey Only", "Prey", mod_mech_clean),
    mod_mech_clean  = gsub("Temp Overlap Only", "Temp", mod_mech_clean),
    mod_mech_clean  = gsub("Temp Only", "Temp", mod_mech_clean)
  ) %>%
  select(
    ocean_predator, mod_mech_clean,
    Dual_Ocean_Disp, dual_r2, dual_aic, delta_aic_dual_v_sng,
    Trip_Ocean_Disp, Trip_Harv_Disp, Trip_Bird_Disp, Trip_Pinn_Disp,
    triple_r2, triple_aic, delta_aic_trp_v_dual
  ) %>%
  gt() %>%
  tab_header(
    title = md("**Table 4. Multi-Arena Life-Stage Bottlenecks: Decomposed In-River Removals**"),
    subtitle = "Single (NCC), Dual (+ Subarctic), and Triple Arena (+ Separate Zone 1-5 Harvest, Estuary Birds [RTR], and Tailrace Pinnipeds [ACOE])."
  ) %>%
  tab_spanner(
    label = "Dual-Arena (+ Subarctic Alaska)",
    columns = c(Dual_Ocean_Disp, dual_r2, dual_aic, delta_aic_dual_v_sng)
  ) %>%
  tab_spanner(
    label = "Triple-Arena (+ Separate In-River Mortality Components)",
    columns = c(Trip_Ocean_Disp, Trip_Harv_Disp, Trip_Bird_Disp, Trip_Pinn_Disp,
                triple_r2, triple_aic, delta_aic_trp_v_dual)
  ) %>%
  cols_label(
    ocean_predator       = md("**Predator**"),
    mod_mech_clean       = md("**Gating**"),
    Dual_Ocean_Disp      = md("**P<sub>ocean</sub><br>β (p)**"),
    dual_r2              = md("**R<sup>2</sup>**"),
    dual_aic             = md("**AIC**"),
    delta_aic_dual_v_sng = md("**ΔAIC<br>(D−S)**"),
    Trip_Ocean_Disp      = md("**P<sub>ocean</sub><br>β (p)**"),
    Trip_Harv_Disp       = md("**Harvest<br>β (p)**"),
    Trip_Bird_Disp       = md("**Birds<br>β (p)**"),
    Trip_Pinn_Disp       = md("**Tailrace<br>β (p)**"),
    triple_r2            = md("**R<sup>2</sup>**"),
    triple_aic           = md("**AIC**"),
    delta_aic_trp_v_dual = md("**ΔAIC<br>(T−D)**")
  ) %>%
  cols_align(align = "left", columns = c(ocean_predator, mod_mech_clean)) %>%
  cols_align(align = "center", columns = c(Dual_Ocean_Disp, dual_r2, dual_aic, delta_aic_dual_v_sng,
                                           Trip_Ocean_Disp, Trip_Harv_Disp, Trip_Bird_Disp, Trip_Pinn_Disp,
                                           triple_r2, triple_aic, delta_aic_trp_v_dual)) %>%
  cols_width(
    ocean_predator       ~ px(90),
    mod_mech_clean       ~ px(58),
    Dual_Ocean_Disp      ~ px(56),
    dual_r2              ~ px(30),
    dual_aic             ~ px(38),
    delta_aic_dual_v_sng ~ px(40),
    Trip_Ocean_Disp      ~ px(56),
    Trip_Harv_Disp       ~ px(56),
    Trip_Bird_Disp       ~ px(56),
    Trip_Pinn_Disp       ~ px(56),
    triple_r2            ~ px(30),
    triple_aic           ~ px(38),
    delta_aic_trp_v_dual ~ px(40)
  ) %>%
  
  tab_style(
    style = list(cell_fill(color = "#E8F5E9"), cell_text(color = "#1B5E20", weight = "bold")),
    locations = cells_body(
      columns = c(delta_aic_dual_v_sng),
      rows = delta_aic_dual_v_sng < -2.0
    )
  ) %>%
  tab_style(
    style = list(cell_fill(color = "#E8F5E9"), cell_text(color = "#1B5E20", weight = "bold")),
    locations = cells_body(
      columns = c(delta_aic_trp_v_dual),
      rows = delta_aic_trp_v_dual < -2.0
    )
  ) %>%
  tab_source_note(
    source_note = md(sprintf(
      "**Single-Arena Baseline (Coastal NCC only):** AIC = %.2f, R<sup>2</sup>(SAR) = %.2f (Growth β = %.2f, CPUE β = %.2f). In-river instantaneous mortality terms: Harvest (Zones 1–5, Joint Staffs Report), Birds (estuary avian predation, RTR), and Tailrace (Bonneville pinnipeds, ACOE). Shaded cells denote ΔAIC ≤ −2.0.",
      aic_single, r2_single, b_growth_single, b_cpue_single
    ))
  ) %>%
  tab_options(
    table.font.size            = px(7.5),
    heading.title.font.size    = px(9.5),
    heading.subtitle.font.size = px(7.2),
    column_labels.font.size    = px(7.2),
    column_labels.font.weight  = "bold",
    data_row.padding           = px(1.2),
    column_labels.padding      = px(2),
    source_notes.font.size     = px(6.5),
    source_notes.padding       = px(3)
  )

print(table_obj4_gt)

gtsave(table_obj4_gt, file.path(tbl_out_dir, "obj4_table1_ocean_plus_CR_3inriver_24yr.pdf"))
gtsave(table_obj4_gt, file.path(tbl_out_dir, "obj4_table1_ocean_plus_CR_3inriver_24yr.png"), vwidth = 710, vheight = 420)

cat("\nObjective 4 (3-term in-river) complete! Files exported to Outputs/data and Outputs/tables.\n")
