
#01_data_prep/dfo_cpue_dfa_corr.r

#check whether new dfo/jsoes dfa has similar corr w/ NCC pred: YES!!!! lower, but still strongest w/ hake

# ==============================================================
# Dataset: sem_altprey_data_1998_2021_10212026.csv 
# Baseline column: X07_cpue_IntSprJunHW_smoltyr | New column: X07_dfa_jsoes_dfo_smoltyr
# Correlation between Old X07 and New DFA: 0.757 
# ==============================================================
#                           covariate r_old_X07 rank_old r_new_DFA rank_new delta_r
#        X09_DFA_HakeAge5Plus_smoltyr    -0.865        1    -0.681        1   0.185
#              X08_Loons_8_WS_smoltyr     0.596        3     0.558        2  -0.038
#       X08_commonMurre_JSOES_smoltyr     0.823        2     0.544        3  -0.279
#        X08_Large_gulls_7_WS_smoltyr     0.405        4     0.310        4  -0.094
#        X08_DFA_DC_corm_3_WS_smoltyr    -0.017        6    -0.017        5   0.001
#  X09_DFA_ChinAbundSnakeFall_smoltyr    -0.039        5    -0.008        6   0.030
# > # File 2: sem_master_peff_zscored.csv
# > sem_master_raw <- read.csv(master_out_path, stringsAsFactors = FALSE)
# > res_master     <- check_dfa_correlations(sem_master_raw, "sem_master_peff_zscored.csv")
# 
# ==============================================================
# Dataset: sem_master_peff_zscored.csv 
# Baseline column: X07_cpue_IntSprJunHW_smoltyr | New column: X07_dfa_jsoes_dfo_smoltyr
# Correlation between Old X07 and New DFA: 0.757 
# ==============================================================
#                           covariate r_old_X07 rank_old r_new_DFA rank_new delta_r
#        X09_DFA_HakeAge5Plus_smoltyr    -0.865        1    -0.681        1   0.185
#              X08_Loons_8_WS_smoltyr     0.596        3     0.558        2  -0.038
#       X08_commonMurre_JSOES_smoltyr     0.823        2     0.544        3  -0.279
#        X08_Large_gulls_7_WS_smoltyr     0.405        4     0.310        4  -0.094
#        X08_DFA_DC_corm_3_WS_smoltyr    -0.017        6    -0.017        5   0.001
#  X09_DFA_ChinAbundSnakeFall_smoltyr    -0.039        5    -0.008        6   0.030
# > 
# 


library(dplyr)
library(tidyr)

# --- Configuration & Paths ---
rootdir   <- "C:/Users/Lisa.Crozier/Documents/Marine survival/SEM-DFO-LisaXP/Rcode_for_paper"
path      <- "C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/analyzeAKindices"
outputDir <- file.path(rootdir, "metadata")
data_outputDir <- file.path(rootdir, "Outputs/data")


# --- 1. Save the Standalone Combined DFA Output ---
# Ensure dfa_index has a clean, standardized column name
dfa_export <- dfa_index %>%
  select(year, dfa_cpue, dfa_se, lower_95, upper_95)

write.csv(
  dfa_export,
  file = file.path(outputDir, "jsoes_dfo_combined_dfa_1998_2021.csv"),
  row.names = FALSE
)

# --- 2. Helper Function to Merge & Run Correlation Diagnostics ---
check_dfa_correlations <- function(df, dataset_label) {
  # Detect year column name ('year' vs 'Year')
  yr_col <- intersect(c("year", "Year"), names(df))[1]
  if (is.na(yr_col)) stop("No 'year' or 'Year' column found in ", dataset_label)
  
  # Join dfa_cpue (and dfa_se) onto the master dataset
  df_updated <- df %>%
    left_join(
      dfa_export %>% select(year, X07_dfa_jsoes_dfo_smoltyr = dfa_cpue, X07_dfa_jsoes_dfo_se = dfa_se),
      by = setNames("year", yr_col)
    )
  
  # Locate the baseline X07 column (e.g., X07_cpue_IntSprJunHW_smoltyr) and all X08_/X09_ candidates
  x07_base <- grep("^X07_cpue_IntSprJunHW", names(df_updated), value = TRUE)[1]
  cand_cols <- grep("^(X08_|X09_)", names(df_updated), value = TRUE)
  
  if (is.na(x07_base)) {
    warning("Baseline X07_cpue_IntSprJunHW column not found in ", dataset_label)
    return(list(data = df_updated, cors = NULL))
  }
  
  # Compute pairwise correlations for both Old JSOES (X07) and New Combined DFA
  cor_summary <- lapply(cand_cols, function(col) {
    c_old <- suppressWarnings(cor(df_updated[[x07_base]], df_updated[[col]], use = "pairwise.complete.obs"))
    c_new <- suppressWarnings(cor(df_updated[["X07_dfa_jsoes_dfo_smoltyr"]], df_updated[[col]], use = "pairwise.complete.obs"))
    
    data.frame(
      covariate  = col,
      r_old_X07  = round(c_old, 3),
      r_new_DFA  = round(c_new, 3),
      abs_r_old  = abs(c_old),
      abs_r_new  = abs(c_new),
      delta_r    = round(c_new - c_old, 3)
    )
  }) %>%
    bind_rows() %>%
    arrange(desc(abs_r_new)) %>%
    mutate(
      rank_old = rank(-abs_r_old, ties.method = "min"),
      rank_new = row_number()
    ) %>%
    select(covariate, r_old_X07, rank_old, r_new_DFA, rank_new, delta_r)
  
  cat("\n==============================================================\n")
  cat("Dataset:", dataset_label, "\n")
  cat("Baseline column:", x07_base, "| New column: X07_dfa_jsoes_dfo_smoltyr\n")
  cat("Correlation between Old X07 and New DFA:", 
      round(cor(df_updated[[x07_base]], df_updated[["X07_dfa_jsoes_dfo_smoltyr"]], use = "pairwise.complete.obs"), 3), "\n")
  cat("==============================================================\n")
  print(cor_summary, row.names = FALSE)
  
  return(list(data = df_updated, cors = cor_summary))
}

# --- 3. Process & Update Both SEM Master Files ---
# (Note: uses 'proj_dir' and 'data_dir' from your environment; falls back to 'rootdir' if needed)
if (!exists("proj_dir")) proj_dir <- rootdir
if (!exists("data_dir")) data_dir <- file.path(rootdir, "metadata")

sem_altprey_path <- file.path(proj_dir, "metadata", "sem_altprey_data_1998_2021_10212026.csv")
master_out_path  <- file.path(data_outputDir, "sem_master_peff_zscored.csv")

# File 1: sem_altprey_data_1998_2021_10212026.csv
sem_altprey_raw <- read.csv(sem_altprey_path, stringsAsFactors = FALSE,row.names = 1)
res_altprey     <- check_dfa_correlations(sem_altprey_raw, "sem_altprey_data_1998_2021_10212026.csv")
write.csv(res_altprey$data, sem_altprey_path, row.names = FALSE)

# File 2: sem_master_peff_zscored.csv
sem_master_raw <- read.csv(master_out_path, stringsAsFactors = FALSE)
res_master     <- check_dfa_correlations(sem_master_raw, "sem_master_peff_zscored.csv")
write.csv(res_master$data, master_out_path, row.names = FALSE)
