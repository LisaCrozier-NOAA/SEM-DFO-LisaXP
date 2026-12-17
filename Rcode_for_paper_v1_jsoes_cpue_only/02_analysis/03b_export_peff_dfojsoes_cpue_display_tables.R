# ==============================================================================
# Script: 02_analysis/03b_export_peff_display_tables.R
# Purpose: Build ready-to-print Quarto display CSVs from saved Peff sweep CSVs
# ==============================================================================

library(tidyverse)

proj_dir       <- file.path(getwd(), "Rcode_for_paper")
data_out_dir   <- file.path(proj_dir, "Outputs", "data")
crosswalk_path <- file.path(proj_dir, "metadata", "master_name_crosswalk.csv")

# 1. Load saved sweep summaries (no model re-running needed)
res_24 <- read_csv(file.path(data_out_dir, "obj3_data_peff_sweep_all_models_24yr_dfojsoes_cpue_dfa.csv"), show_col_types = FALSE)
res_19 <- read_csv(file.path(data_out_dir, "obj3_data_peff_sweep_all_models_19yr_dfojsoes_cpue_dfa.csv"), show_col_types = FALSE)

# 2. Load predator name crosswalk
lookup_dict <- character(0)
if (file.exists(crosswalk_path)) {
  cw <- read_csv(crosswalk_path, show_col_types = FALSE)
  lookup_dict <- c(setNames(cw$LisaName, cw$dfa_cols), setNames(cw$LisaName, cw$DFAname))
}

# Remove the 24-char truncation so full names fill line 1 cleanly
shorten_pred_label <- function(x) {
  x <- gsub("^(X08_|X09_|X10_|X11_|X15_)", "", x)
  x <- gsub("DFA_", "", x)
  x <- gsub("_predAK", "", x)
  x <- gsub("Biomass", "", x)
  return(x)
}

# 3. Format & export clean display CSVs
export_peff_display_csv <- function(sweep_df, out_csv_path) {
  sweep_df %>%
    mutate(
      raw_mod_variant = mod_variant,
      Predator_Clean = case_when(
        predator %in% names(lookup_dict) ~ shorten_pred_label(lookup_dict[predator]),
        TRUE ~ shorten_pred_label(predator)
      ),
      Predator_Clean = gsub("_", " ", Predator_Clean),
      # Put smoltyr / adultyr onto line 2 without truncating line 1
      Predator_Clean = gsub("\\s+(smoltyr|adultyr)$", " \\\\newline \\1", Predator_Clean),
      
      # Clean Mechanism labels: remove "Only" and "Joint"; put AltPrey on line 2
      mod_variant_clean = case_when(
        grepl("Joint Temp", mod_variant)   ~ sub("Joint Temp\\s*\\+\\s*", "Temp \\\\newline ", mod_variant),
        grepl("AltPrey Buffered", mod_variant) ~ sub("AltPrey Buffered", "AltPrey", mod_variant),
        grepl("Temp Overlap Only", mod_variant) ~ "Temp",
        grepl("Nominal Biomass", mod_variant)   ~ "Base (Nominal)",
        TRUE                                    ~ mod_variant
      ),
      
      # Put Prey 2 onto line 2 whenever "+" is present in Alt. Prey Pool
      mod_prey_clean = gsub("_", " ", mod_prey),
      mod_prey_clean = gsub("\\s*\\+\\s*", " + \\\\newline ", mod_prey_clean),
      
      base_str = paste0(sprintf("%.2f", base_beta), " (", sprintf("%.2f", base_p), ")"),
      mod_str  = paste0(sprintf("%.2f", mod_beta), " (", sprintf("%.2f", mod_p), ")"),
      daic_str = sprintf("%.2f", delta_aic),
      
      Base_Display = case_when(
        (raw_mod_variant == "Nominal Biomass (Base)" | mod_variant_clean == "Base (Nominal)") &
          base_p <= 0.05 & base_beta < 0 ~ paste0("\\textcolor[HTML]{1B5E20}{\\textbf{", base_str, "}}"),
        base_beta > 0 & base_p < 0.20   ~ paste0("\\textcolor[HTML]{B71C1C}{\\textbf{", base_str, "}}"),
        TRUE                            ~ base_str
      ),
      Mod_Display = if_else(
        (raw_mod_variant != "Nominal Biomass (Base)" & mod_variant_clean != "Base (Nominal)") &
          mod_p <= 0.05 & mod_beta < 0,
        paste0("\\textcolor[HTML]{1B5E20}{\\textbf{", mod_str, "}}"),
        mod_str
      ),
      Delta_Display = if_else(
        delta_aic < 0,
        paste0("\\textcolor[HTML]{1B5E20}{\\textbf{", daic_str, "}}"),
        daic_str
      ),
      Base_AIC_Display = sprintf("%.2f", base_aic),
      Mod_AIC_Display  = sprintf("%.2f", mod_aic)
    ) %>%
    arrange(mod_aic) %>%
    select(
      Predator_Clean, Base_Display, Base_AIC_Display,
      mod_variant_clean, mod_prey_clean, Mod_Display, Mod_AIC_Display, Delta_Display
    ) %>%
    write_csv(out_csv_path)
}
export_peff_display_csv(res_24, file.path(data_out_dir, "obj3_table_display_24yr.csv"))
export_peff_display_csv(res_19, file.path(data_out_dir, "obj3_table_display_19yr.csv"))
