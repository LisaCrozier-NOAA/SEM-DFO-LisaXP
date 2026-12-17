
#Supplementary Table describing model indicators
#03_figs_tables/Supp_01_indicator_list.r


library(lubridate)
library(tidyverse)
library(readxl)

proj_dir     <- file.path(getwd(), "Rcode_for_paper")
master_out   <- file.path(proj_dir, "Outputs")
data_out_dir <- file.path(master_out, "data")
table_out_dir <- file.path(master_out, "tables")
fig_out_dir <- file.path(master_out, "figures")
plot_out_dir <- file.path(master_out, "plots")

path_doug<-c("C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/analyzeAKindices",
             "C:/Users/Lisa.Crozier C drive from work/Marine survival/Doug results/analyzeAKindices")[1]

doug_indicators<-read.csv(file.path(path_doug,"archive/indicators.csv"),na.strings = c("","NA"),fileEncoding = "CP1252");names(doug_indicators)


# ------------------------------------------------------------------------------
# 1. CLEAN REGION & SUBREGION
# ------------------------------------------------------------------------------
doug_guilds <- read.csv(file.path(path_doug, "guilds.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA")) %>%
  select(-any_of("mismatch_09oct26_vs_shortName"))

guilds <- doug_guilds %>%
  filter(!is.na(Lisa_22oct26)) %>%
  select(node, SEMnode, region, subregion, Lisa_22oct26, indicator, shortName, source_short, source_raw,Reference) %>%
  arrange(node) %>%
  mutate(
    region = case_when(
      shortName %in% c("HCI") ~ "NCC",
      shortName %in% c("harbour_seal_DFO_Coastwide ", "ssl_est_wholerange_adultyr", "Killer_whales_NR_BC_adultyr",
                       "iphc20halibut", "iphc20longnoseSkate", "iphc20bigSkate", "harbour_seal_DFO_WCVI") ~ "AK",
      node %in% c("X01", "X02", "X03", "X04", "X05", "X06", "X07", "X08", "X09", "X10", "X11", "X16") ~ "NCC",
      node %in% c("X12", "X13", "X14", "X15") ~ "AK",
      .default = region
    ),
    subregion = case_when(
      shortName %in% c("sleeperSharkBSAI_predAK", "sleeperSharkBSAI_predAK_adultyr", "salmonSharkBSAI_predAK",
                       "salmonSharkBSAI_predAK_adultyr", "spinyDogfishBSAI_predAK", "spinyDogfishBSAI_predAK_adultyr") ~ "BSAI",
      shortName %in% c("Sablefish_AK_stock_assessment") ~ "AK",
      shortName %in% c("WGOA_DFA_lowerTrophic") ~ "WGOA",
      shortName %in% c("zoop_EGoA", "EGOA_DFA_lowerTrophic") ~ "EGOA",
      shortName %in% c("crestedAuk_WAI", "leastAuk_WAI") ~ "WAI",
      shortName %in% c("ssl_est_wholerange_adultyr", "halibutBiomassAge8plus_predAK_adultyr") ~ "WA/BC/AK",
      shortName %in% c("harbour_seal_DFO_Coastwide ", "estAbundHerringRecruits", "Killer_whales_NR_BC_adultyr",
                       "iphc20halibut", "iphc20longnoseSkate", "iphc20bigSkate", "harbour_seal_DFO_WCVI",
                       "HerringSSB_BCcoast_wcvi_cc_prd") ~ "BC",
      shortName %in% c("lagAbundAnchovy", "abundHerring", "abundSardine", "iphc20halibut", "iphc20longnoseSkate",
                       "iphc20bigSkate", "harbour_seal_DFO_WCVI", "biomassAmphShelfSum", "biomassDecaShelfSum",
                       "biomassEuphShelfSum", "biomassMysidShelfSum") ~ "WCVI",
      shortName %in% c("HakeAge1_2025", "HakeAge5Plus_2025") ~ "NCC",
      node %in% c("X01", "X02", "X03", "X04", "X05", "X06", "X07", "X08", "X09", "X10", "X11") ~ "WA/OR",
      .default = subregion
    ),
      across(everything(), ~ replace_na(as.character(.x), "-")),
      subregion = case_when(
        subregion == "GoA"     ~ "GOA",
        subregion == "EGoA"    ~ "EGOA",
        subregion == "WGoA"    ~ "WGOA",
        subregion == "BCcoast" ~ "BC",
        TRUE                   ~ subregion
      ),
      
  )

# ------------------------------------------------------------------------------
# 2. TAG INDICATORS ABSORBED INTO DFAs (FROM rankedIndicators.csv)
# ------------------------------------------------------------------------------
ranked_path <- "C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/2026_10_23_SEM/shiftLisa_1_Lisa_22oct26/DFA/rankedIndicators.csv"
ranked_df   <- read.csv(ranked_path, stringsAsFactors = FALSE)

dfa_shortnames <- ranked_df %>%
  filter(trimws(type) == "DFA") %>%
  separate_rows(rankedIndicators, sep = "\\s+-\\s+") %>%
  mutate(shortName_clean = trimws(rankedIndicators)) %>%
  filter(shortName_clean != "") %>%
  pull(shortName_clean) %>%
  unique()



table_s1_display <- guilds %>%
  mutate(
    shortName_clean = trimws(as.character(shortName)),
    src_clean       = trimws(as.character(source_short)),
        Lisa_22oct26 = if_else(
          shortName_clean %in% dfa_shortnames,
          paste0(Lisa_22oct26, " (DFA)"),
          Lisa_22oct26
        ),
    
    # 1. Consolidated Spatial Scale
    Scale_Disp = case_when(
      src_clean %in% c("ACOE", "ODFW", "CCIEA_website") & !grepl("ChinAbund", shortName_clean) ~ "Point / Colony",
      shortName_clean %in% c("crestedAuk_WAI", "leastAuk_WAI", "capelin_WGoA", "sitkaHerring_EGoA", "zoop_EGoA") ~ "Point / Colony",
      src_clean %in% c("NHL", "WPbirds") ~ "Transect Line",
      src_clean %in% c("JSOES", "NWFSC_WCGFS") ~ "Survey Grid",
      grepl("^iphc20|^biomass.*ShelfSum$", shortName_clean) ~ "Survey Grid",
      shortName_clean %in% c("lagAbundAnchovy", "abundHerring", "abundSardine", "hakeFishery_WA") ~ "Regional Domain",
      src_clean %in% c("MuhlingB_SDM", "Ferris_et_al_2025", "erddap", "AFSC_reem_ecoweb", "DFObccm") ~ "Regional Domain",
      grepl("BSAI|GoA", shortName_clean) & grepl("Shark|Dogfish", shortName_clean) ~ "Regional Domain",
      TRUE ~ "Stock / Basin"
    ),
    
    # 2. Data Type
    Type_Disp = case_when(
      shortName_clean %in% c("HCI", "SST_EGOA_junaug", "SST_NCC_aprjun") ~ "Ocean Model",
      src_clean == "MuhlingB_SDM" ~ "Spatial Model",
      shortName_clean %in% c("lagAbundAnchovy", "abundHerring", "abundSardine",
                             "iphc20bigSkate", "iphc20longnoseSkate", "iphc20halibut",
                             "biomassAmphShelfSum", "biomassDecaShelfSum",
                             "biomassEuphShelfSum", "biomassMysidShelfSum") ~ "Spatial Model",
      grepl("Shark|Dogfish", shortName_clean) & grepl("predAK", shortName_clean) ~ "Empirical Index",
      shortName_clean %in% c("copeLogBiomassNorth", "copeLogBiomassSouth",
                             "NHLlogSum_win_05", "NHLlogSum_win_15", "NHLlogSum_win_25",
                             "ChinAbund_SnakeFall", "ChinAbund_SnakeSprSum", "ChinAbund_UpColSpr",
                             "pinkSalmon_2025", "pinkSalmonAsia_2025", "pinkSalmonNorthAmerica_2025",
                             "sar_UCsprCh", "sar_SRsprCh", "hakeFishery_WA") ~ "Empirical Index",
      src_clean == "Ferris_et_al_2025" ~ "Empirical Index",
      src_clean %in% c("JSOES", "WPbirds", "NHL", "CCIEA_website", "NWFSC_WCGFS", "ACOE", "ODFW", "AKIEA_website") ~ "Direct Survey",
      TRUE ~ "Population Model"
    ),
    
    Row_ID      = row_number(),
    Source_Disp = gsub("_", " ", src_clean),
    Ref_Disp    = gsub("_", " ", trimws(replace_na(as.character(Reference), "")))
  ) %>%
  select(
    Row_ID,
    SEMnode,
    subregion,
    Lisa_22oct26,
    indicator,
    Source_Disp,
    Scale_Disp,
    Type_Disp,
    Ref_Disp
  )

write_csv(table_s1_display, file.path(data_out_dir, "obj0_table_S1_display.csv"))

# Quick helper: print Row_ID ranges grouped by Source_Disp
table_s1_display %>%
  group_by(Source_Disp) %>%
  summarize(n = n(), rows = paste(Row_ID, collapse = ", "), .groups = "drop") %>%
  print(n = 50)

table_s1_display %>% count(Type_Disp, Scale_Disp)

head(table_s1_display)
