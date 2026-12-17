#Updates to guilds.csv


library(dplyr)

path_doug<-c("C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/analyzeAKindices",
             "C:/Users/Lisa.Crozier C drive from work/Marine survival/Doug results/analyzeAKindices")[1]

# Start with Doug's newly pulled version
guilds <- read.csv(file.path(path_doug, "guilds.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))

# Changes to WS birds -------------
ws_grouped <- c(
  "Marbled_mrlt_WS", "Pelagic_corm_WS", "Red_throated_loon_WS", "Tufted_puff_WS",
  "Common_loon_WS", "Pigeon_guil_WS", "Sooty_shrw_WS", "Brandt_s_corm_WS",
  "Herring_gull_WS", "Pacific_loon_WS", "Short_tailed_shrw_WS", "Brown_peli_WS",
  "California_gull_WS", "DC_corm_WS", "Pink_footed_shrw_WS", "Common_murre_WS",
  "Caspian_tern_WS", "G_W_western_gull_WS", "Rhinoceros_aukl_WS", "Western_grebe_WS"
)

ws_rare <- c(
  "Flesh_footed_shrw_WS", "Laysan_alba_WS", "Bullers_shrw_WS", "Long_tailed_jaeg_WS",
  "Manx_shrw_WS", "Scripp_s_mrlt_WS", "Thayer_s_gull_WS", "Arctic_tern_WS",
  "Red_necked_grebe_WS"
)

ws_notsalmonpred <- c(
  "Black_legged_kitt_WS", "Ring_billed_gull_WS", "Northern_fulm_WS", "Antarctic_skua_WS",
  "Common_tern_WS", "Fork_tailed_s_p_WS", "Lesser_s_p_WS", "Parasitic_jaeg_WS",
  "Pomarine_jaeg_WS", "Short_billed_gull_WS", "Black_footed_alba_WS", "Bonaparte_s_gull_WS",
  "Heerman_s_gull_WS", "Ancient_mrlt_WS"
)

guilds <- guilds %>%
  mutate(
    exclusionReason = case_when(
      shortName %in% ws_grouped       ~ "grouped",
      shortName %in% ws_rare          ~ "rare",
      shortName %in% ws_notsalmonpred ~ "notsalmonpred?",
      TRUE ~ exclusionReason
    ),
    
    replacementShortName = case_when(
      shortName %in% c("Marbled_mrlt_WS", "Tufted_puff_WS", "Pigeon_guil_WS", "Rhinoceros_aukl_WS") ~ "Fish_eating_alcids_5_WS_2026",
      shortName %in% c("Pelagic_corm_WS", "Brandt_s_corm_WS")                                     ~ "Cormorants_4_WS_2026",
      shortName %in% c("Red_throated_loon_WS", "Common_loon_WS", "Pacific_loon_WS")               ~ "Loons_8_WS_2026",
      shortName %in% c("Herring_gull_WS", "California_gull_WS", "G_W_western_gull_WS")            ~ "Large_gulls_7_WS_2026",
      shortName %in% c("Short_tailed_shrw_WS", "Pink_footed_shrw_WS")                             ~ "Shearwaters_11_WS_2026",
      shortName == "Sooty_shrw_WS"                                                                ~ "Sooty_shrw_10_WS_2026",
      shortName == "Brown_peli_WS"                                                                ~ "Brown_peli_1_WS_2026",
      shortName == "DC_corm_WS"                                                                   ~ "DC_corm_3_WS_2026",
      shortName == "Common_murre_WS"                                                              ~ "Common_murre_9_WS_2026",
      shortName == "Caspian_tern_WS"                                                              ~ "Caspian_tern_2_WS_2026",
      shortName == "Western_grebe_WS"                                                             ~ "Western_grebe_6_WS_2026",
      TRUE ~ replacementShortName
    )
  )



# Species list for the Cheryl JSOES forage file update (21 indicators)---------
cheryl_forage_species <- c(
  "EggyolkJelly_", "WaterJelly_", "MoonJelly", "PyrosomaAtlanticum", "SeaNettle",
  "hake_NCC", "surfSmelt_NCC", "whiteBaitSmelt_NCC", "yoyRock_JSOES_NCC",
  "marketSquid_NCC", "chubMack_NCC", "juvChum_NCC", "pompano_NCC",
  "CaliforniaMarketSquid", "PacificPompano", "Sablefish__JSOES",
  "northAnch_NCC", "sardine_NCC", "herring_NCC", "jackMack_NCC", "spinyDog_NCC"
)

guilds <- guilds %>%
  mutate(
    source_short = case_when(
      shortName == "IchNear_2026"                                                      ~ "NHL",
      shortName %in% c("surfSmelt_NCC", "whiteBaitSmelt_NCC", "yoyRock_JSOES_NCC")     ~ "JSOES",
      shortName == "blackRockfish_SA"                                                  ~ "Status Report 2023 Washington",
      shortName %in% c("sar_SRsprCh", "sar_UCsprCh")                                   ~ "CBR_DART_website",
      shortName == "SST_EGOA_junaug"                                                   ~ "AFSC_reem_ecoweb",
      TRUE ~ source_short
    ),
    
    source_raw = case_when(
      source_raw == "BenningtonS_Annual_species_summary9024.csv"                       ~ "BenningtonS_Annual_species_summary_20260403.csv",
      shortName %in% cheryl_forage_species                                             ~ "MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx",
      shortName == "IchNear_2026"                                                      ~ "2025-stoplight-raw-data.csv",
      shortName %in% c("HakeAge1_2025", "HakeAge1", "HakeAge5Plus", "HakeAge5Plus_2025") ~ "Age1Hake2024Assessment.csv",
      shortName == "blackRockfish_SA"                                                  ~ "BlackRockfish from Status Report 2023 WA State.xlsx",
      shortName == "lingcodSA"                                                         ~ "LIngcod table 18 from status report 2021.csv",
      shortName %in% c("Killer_whales_NR_BC", "Killer_whales_NR_BC_adultyr")           ~ "NRKW_pop_abundance.csv",
      shortName %in% c("WGOA_DFA_lowerTrophic", "WGOA_DFA_midTrophic", "WGOA_DFA_seabirds") ~ "WGOA_4trends.RDS",
      shortName %in% c("EGOA_DFA_lowerTrophic", "EGOA_DFA_midTrophic", "EGOA_DFA_seabirds") ~ "EGOA_4trends.RDS",
      shortName == "SST_EGOA_junaug"                                                   ~ "https://apps-afsc.fisheries.noaa.gov/refm/reem/ecoweb/Index.php?ID=9",
      TRUE ~ source_raw
    )
  )


#References and node ----------
# Standalone mutate block for node and Reference
guilds <- guilds %>%
  mutate(
    # 1. Node update
    node = if_else(shortName == "spinyDog_NCC", "X09", node),
    
    # 2. Populate new Reference column
    Reference = case_when(
      source_short == "JSOES"                                                                ~ "Teel_et_al_2015",
      source_short == "Hake_stock_assessment"                                                ~ "Grandin_et_al_2024",
      source_short == "NWFSC_WCGFS"                                                          ~ "Keller_et_al_2017",
      source_short == "Status Report 2023 Washington"                                        ~ "Cope_et_al_2023",
      source_short == "Lingcod_Stock_Assessment"                                             ~ "Taylor_et_al_2021",
      source_short == "Ferris_et_al_2025" | shortName == "SST_EGOA_junaug"                   ~ "Ferris_et_al_2025",
      source_short == "Shark_Stock_Assessment"                                               ~ "Tribuzio et al 2023",
      source_short == "CBR_DART_website"                                                     ~ "CBR_2024",
      shortName == "IchNear_2026"                                                            ~ "https://www.fisheries.noaa.gov/west-coast/science-data/ocean-conditions-indicators-trends",
      shortName %in% c("Killer_whales_NR_BC", "Killer_whales_NR_BC_adultyr")                 ~ "DFO_2023",
      shortName %in% c("harbour_seal_DFO_WCVI", "harbour_seal_DFO_Coastwide")                ~ "DFO (2022; SAR 2022/034)",
      shortName == "HerringSSB_BCcoast_wcvi_cc_prd"                                          ~ "DFO 2024; SR 2024/001",
      shortName == "SST_NCC_aprjun_DFObccm"                                                  ~ "Pena_et_al_2019",
      TRUE ~ NA_character_
    )
  )

guilds_to_save <- guilds %>%
  mutate(
    Lisa_22oct26 = if_else(is.na(Lisa_22oct26), "", as.character(Lisa_22oct26)),
    shiftLisa_1_Lisa_22oct26 = if_else(is.na(shiftLisa_1_Lisa_22oct26), "", as.character(shiftLisa_1_Lisa_22oct26)),
    Reference = if_else(is.na(Reference), "", as.character(Reference))
  )

write.csv(
  guilds_to_save,
  file.path(path_doug, "guilds.csv"),
  row.names = FALSE,
  quote = FALSE,
  na = "NA"
)
