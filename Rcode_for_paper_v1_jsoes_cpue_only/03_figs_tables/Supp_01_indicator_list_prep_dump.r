

#Supplementary Table describing model indicators
#03_figs_tables/Supp_01_indicator_list.r
#top section shows fixes I made in excel to reconcile Doug's "verified" source column with what I want in the final table
#prep for paper" section exports a table for quarto

#Methods notes on FRAM survey data:
#Available annually from 2003-2024, with minimum depth of about 50m. 
# We extracted cpue from 50-200 m and north of 46degrees latitude 
#Ref: Keller, Wallace and Methot, 2017, The Northwest Fisheries Science Center's West Coast Groundfish Bottom Trawl Survey: History, Design and Description DOI: 10.7289/V5/TM-NWFSC-136

#New merge problem
#my guilds.csv
#"C:\Users\Lisa.Crozier\Documents\Marine survival\Doug results\indicator notes\guilds_Lisa_12102026.csv"
#doug's guilds.csv


#fixed in excel (file.path(path_doug,"guilds.csv")) -------------------
      # guilds$node[guilds$shortName=="spinyDog_NCC"] <-"X09"
      # guilds[guilds$source_raw=="BenningtonS_Annual_species_summary9024.csv","source_raw"] <-"BenningtonS_Annual_species_summary_20260403.csv"
      # guilds[guilds$shortName %in% c("surfSmelt_NCC","whiteBaitSmelt_NCC", "yoyRock_JSOES_NCC", "northAnch_NCC" ,"sardine_NCC" ,"herring_NCC"),"source_raw"] <-"MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx"
      # guilds[guilds$source_raw=="DFO","source_raw"] <-"dfo_data_out.csv"
      # guilds[guilds$source_raw=="Taylor_et_al_2021",c("source_raw","Reference")] <-c("LIngcod table 18 from status report 2021.csv","Taylor_et_al_2021")
      # guilds[guilds$source_raw=="Cam Freshwater and Thomas; see 25jun26 e-mail from Lisa",c("source_raw","Reference")] <-c("NRKW_pop_abundance.csv","DFO_2023")
      # guilds[guilds$source_raw=="Grandin_et_al_2024","source_raw"] <-"Age1Hake2024Assessment.csv"
      # 
      # guilds %>%
      #   mutate(Reference=case_when(
      #     source_short=="Hake_stock_assessment" ~ "Grandin_et_al_2024"
      #     source_short=="NWFSC_WCGFS" ~ "Keller_et_al_2017"
      #     shortName=="IchNear_2026" ~ "https://www.fisheries.noaa.gov/west-coast/science-data/ocean-conditions-indicators-trends"
      #   ))


# files were renamed to 
# 1. add the contact person as a prefix and sometimes an email date 
#       (e.g., BenningtonS_Annual_species_summary9024.csv=Annual_species_summary_20260403.csv,
#         MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx=Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl)
# 2. website (e.g., https://www.fisheries.noaa.gov/west-coast/science-data/ocean-conditions-indicators-trends = 2025-stoplight-raw-data.csv)

library(lubridate)
library(tidyverse)
library(readxl)


#reconcile sources----------------
conflict_path<-"C:/Users/Lisa.Crozier/Documents/Marine survival/SEM-DFO-LisaXP/Doug_code/verifySources_24nov26.xlsx"

path_pc<-"C:/Users/Lisa.Crozier C drive from work/Marine survival/Doug results/analyzeAKindices"
path_doug<-c("C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/analyzeAKindices",
             "C:/Users/Lisa.Crozier C drive from work/Marine survival/Doug results/analyzeAKindices")[1]

doug_indicators<-read.csv(file.path(path_doug,"archive/indicators.csv"),na.strings = c("","NA"),fileEncoding = "CP1252");names(doug_indicators)
conflicts<-read_xlsx(conflict_path);names(conflicts)

doug_guilds<-read.csv(file.path(path_doug,"guilds.csv"),stringsAsFactors = TRUE,na.strings = c("","NA"))%>% select(-mismatch_09oct26_vs_shortName) 
guilds<-doug_guilds  %>% 
  filter(!is.na(Lisa_21oct26)) %>% 
  select(ID,node,SEMnode,region,subregion,Lisa_21oct26,indicator,shortName,source_short,source_raw,Reference) %>%
  arrange(node);guilds %>% head()

guilds1<-left_join(guilds  ,conflicts %>% select(indicator,verified),by="indicator");names(guilds1)

#add a note for the one's that I fixed in excel
g2<-guilds1 %>%
  filter(verified !="yes") %>%
  mutate(fixed=case_when(
    source_raw=="BenningtonS_Annual_species_summary_20260403.csv" ~1,
    source_raw=="Age1Hake2024Assessment.csv" ~1,
    source_raw=="2025-stoplight-raw-data.csv" ~1,
    source_raw=="MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx" ~1,
    source_raw=="LIngcod table 18 from status report 2021.csv" ~1,
    source_raw=="harbour_seals.rda" ~1,
    source_raw=="herring_spawning_biomass.rda" ~1,
    source_raw=="NRKW_pop_abundance.csv" ~1,
    source_raw=="EGOA_4trends.RDS" ~1,
    source_raw=="WGOA_4trends.RDS" ~1,
    source_raw=="Shark_Stock_Assessment" ~1,
    source_raw=="BlackRockfish from Status Report 2023 WA State.xlsx" ~1,
    .default = 0
  )) %>%
  select(verified,source_raw,fixed,shortName,source_short,Reference)%>%
  mutate(verified = str_trunc(as.character(verified), width = 60, side = "left")) %>%
  arrange(source_short)

#check what was fixed (fixed=1) and what needs to be fixed next (fixed=0)
g2 %>% filter(fixed==1)
g2 %>% filter(fixed==0)



#Remaining Problems:-----------
# indicator     Lisa_21oct26         shortName         source_raw                                                                                                       verified
# 1 HakeAge5Plus_2025 09.PredFishNCC_b HakeAge5Plus_2025 Grandin_et_al_2024 actually from C:/Users/dougj/Documents/QEDA/NWFSC/ECOTRAN/fromLisa/SEM_data_28may25/Age1Hake2024Assessment.csv
  #I can't find this file, but shouldn't it be HakeAge5Plus_2025.csv?

# indicator Lisa_21oct26        shortName                                                   source_raw                                                                          verified
# 10        Lmu_IntSprMayH  06.Cond1NCC   Lmu_IntSprMayH                MorganC_1998_to_2022_Chinook_All_7.27.23.xlsx                                  actually from SEM-DFO-NMFS/NCCWorkflow/data_2024
# 11 cpue_IntSprJunHW_2025  07.Cond2NCC cpue_IntSprJunHW MorganC_Crozier_Hippe_Yearling_Int_Sp_F_Chinook_8.25.25.xlsx actually from Markus_Min_Trawl_CTD_Chl_Nuts_Thorson_Scheuerell_5.15.25_FINAL.xlsx


# guilds[guilds$source_raw=="DFO",]
#   ID      node SEMnode region subregion     Lisa_21oct26                 indicator           shortName source_short source_raw Reference
#   66 192  X09 PredNCC   WCVI      WCVI 09.PredFishNCC_b       iphc20_bigskate_all      iphc20bigSkate          DFO        DFO      <NA>
#   67 181  X09 PredNCC   WCVI      WCVI   09.PredFishNCC  iphc20_longnoseskate_all iphc20longnoseSkate          DFO        DFO      <NA>
#   68 180  X09 PredNCC   WCVI      WCVI   09.PredFishNCC iphc20_pacifichalibut_all       iphc20halibut          DFO        DFO      <NA>
  

#prep for paper pt 1----------
#clean up region--------------
doug_guilds<-read.csv(file.path(path_doug,"guilds.csv"),stringsAsFactors = TRUE,na.strings = c("","NA"))%>% select(-mismatch_09oct26_vs_shortName) 
guilds<-doug_guilds  %>% 
  filter(!is.na(Lisa_21oct26)) %>% 
  select(node,SEMnode,region,subregion,Lisa_21oct26,indicator,shortName,source_short,source_raw,Reference) %>%
  arrange(node);guilds %>% head()

guilds <- guilds %>%
  mutate(
    region = case_when(
      shortName %in% c("HCI") ~ "NCC",
      shortName %in% c("harbour_seal_DFO_Coastwide ","ssl_est_wholerange_adultyr","Killer_whales_NR_BC_adultyr","iphc20halibut","iphc20longnoseSkate","iphc20bigSkate","harbour_seal_DFO_WCVI") ~ "AK",
      node %in% c("X01", "X02" , "X03","X04","X05","X06","X07","X08","X09","X10","X11","X16") ~ "NCC",
      node %in% c( "X12" , "X13","X14","X15") ~ "AK",
      .default = region
    ),
    subregion = case_when(
      shortName %in% c("sleeperSharkBSAI_predAK", "sleeperSharkBSAI_predAK_adultyr","salmonSharkBSAI_predAK","salmonSharkBSAI_predAK_adultyr","spinyDogfishBSAI_predAK","spinyDogfishBSAI_predAK_adultyr") ~ "BSAI",
      shortName %in% c("Sablefish_AK_stock_assessment") ~ "AK",
      shortName %in% c("WGOA_DFA_lowerTrophic") ~ "WGOA",
      shortName %in% c("zoop_EGoA",  "EGOA_DFA_lowerTrophic") ~ "EGOA",
      shortName %in% c("crestedAuk_WAI", "leastAuk_WAI") ~ "WAI",
      shortName %in% c("ssl_est_wholerange_adultyr","halibutBiomassAge8plus_predAK_adultyr") ~ "WA/BC/AK",
      shortName %in% c("harbour_seal_DFO_Coastwide ","estAbundHerringRecruits","Killer_whales_NR_BC_adultyr","iphc20halibut","iphc20longnoseSkate","iphc20bigSkate","harbour_seal_DFO_WCVI",
                       "HerringSSB_BCcoast_wcvi_cc_prd") ~ "BC",
      shortName %in% c("lagAbundAnchovy","abundHerring","abundSardine","iphc20halibut","iphc20longnoseSkate","iphc20bigSkate","harbour_seal_DFO_WCVI",
                       "biomassAmphShelfSum",   "biomassDecaShelfSum",   "biomassEuphShelfSum"  , "biomassMysidShelfSum") ~ "WCVI",
      shortName  %in% c("HakeAge1_2025","HakeAge5Plus_2025") ~ "NCC",
      node %in% c("X01", "X02", "X03","X04","X05","X06","X07","X08","X09","X10","X11") ~ "WA/OR",
      .default = as.character(subregion)
    )
  )

head(guilds)

#add Notes for indicator descriptions (needs more work)-------------
guilds2<- left_join(guilds, doug_indicators %>%select(indicator,Notes),by="indicator") 
guilds2 <- guilds2 %>%
  mutate(
    Notes2 = case_when(
      source_raw == "BenningtonS_Annual_species_summary_20260403.csv" ~ "check_methods: ??irregular surveys from Westport WA, prevalence in spring (presence over entire transect, Apr-Jun)",
      source_raw == "MorganC_Bird_Density_qy1_Crosstab_Crozier_CAAU_COMU_SOSH_8.5.25.xlsx" ~ "Anomaly of log density (ln(bird density/km-1)+1)",
      source_raw == "MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx" ~ "Prevalence (Nstations present/total stations)",
      source_raw == "https://oceanview.pfeg.noaa.gov/erddap/files/cciea_SM_ORWA_CH_ABND/" ~ "Abundance (observed mean/standard deviation) of annual escapement by natural origin Fall-run Chinook salmon to the lower mainstem Snake River system",
      source_raw == "https://oceanview.pfeg.noaa.gov/erddap/files/cciea_B_AS_DIET/" ~ Notes,
      source_raw == "Age1Hake2024Assessment.csv" ~ Notes,
      source_raw == "https://apps-afsc.fisheries.noaa.gov/refm/reem/ecoweb/Index.php?ID=9" & shortName=="zoop_EGoA" ~ "Zooplankton density (number per m3) in Icy Strait in summer",
      source_raw == "https://apps-afsc.fisheries.noaa.gov/refm/reem/ecoweb/Index.php?ID=9"  & shortName=="capelin_WGoA" ~ "Percent biomass of capelin from rhinoceros auklets chick diets at Middleton Island (ISRC) or across multiple bird spp per DFA",
      source_raw == "https://apps-afsc.fisheries.noaa.gov/refm/reem/ecoweb/Index.php?ID=9" ~ "Reproductive success:N nests with fledged chicks/N nests with eggs",
      #     source_raw == "FisherJ_NH05_NH25_Northern_Southern_Cope_Biomass_033026.xlsx " ~ "AK",
      .default = Notes
    ))
  

write.csv(guilds2,file.path(data_out_dir,"indicator_list_long_notes.csv"))


#verify changes----
    guilds2 %>% filter(source_raw == "MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx")
    guilds2 %>% filter(grepl("cciea_SM_ORWA_CH_ABND",source_raw))


   
#prep for paper pt 2----------
   proj_dir     <- file.path(getwd(), "Rcode_for_paper")
   master_out   <- file.path(proj_dir, "Outputs")
   data_out_dir <- file.path(master_out, "data")
   table_out_dir <- file.path(master_out, "tables")
   fig_out_dir <- file.path(master_out, "figures")
   plot_out_dir <- file.path(master_out, "plots")
   
   guilds2<- read.csv(file.path(data_out_dir,"indicator_list_long_notes.csv"))

      guilds3<-guilds2 %>%
     select(SEMnode,region,subregion,node,Lisa_21oct26,shortName,source_short,Reference, Notes2) %>% 
     rename(Guild_Index=node,
            SEM_Node=SEMnode,
            Region = region,
            subregion = subregion,
            Guild_Name=Lisa_21oct26,
            Indicator = shortName,
            Source = source_short,
            Notes = Notes2)
   
   head(guilds3)
   nrow(guilds3)
   
   
   # Save clean display CSV for Quarto & Word export------
   # Update Table S1 display CSV with breakable camelCase & cleaner spacing
   # 1. Clean text and insert breakable spaces in camelCase / URLs / underscores
   # 1. Clean text, replace all underscores with spaces (including subregion), and escape & / %
   guilds3_clean <- guilds3 %>%
     mutate(
       across(everything(), ~ replace_na(as.character(.x), "-")),
       subregion = case_when(
         subregion == "GoA"     ~ "GOA",
         subregion == "EGoA"    ~ "EGOA",
         subregion == "WGoA"    ~ "WGOA",
         subregion == "BCcoast" ~ "BC",
         TRUE                   ~ subregion
       ),
       across(c(subregion, Guild_Name, Indicator, Source, Reference, Notes), ~ gsub("_", " ", .x)),
       across(c(Guild_Name, Indicator, Source, Reference), ~ gsub("([a-z])([A-Z])", "\\1 \\2", .x)),
       Reference = gsub("/", "/ ", Reference),
       Reference = gsub(";", "; ", Reference),
       Notes     = gsub("/", "/ ", Notes),
       across(everything(), ~ gsub("([&%])", "\\\\\\1", .x))
     )
   
   # 2. Insert full-width bold SEM_Node header rows and build row_seps
   sem_nodes <- unique(guilds3_clean$SEM_Node)
   s1_grouped_list <- list()
   row_seps <- character(0)
   
   for (node_idx in seq_along(sem_nodes)) {
     node_name <- sem_nodes[node_idx]
     sub_df <- guilds3_clean %>% filter(SEM_Node == node_name)
     
     # Full-width bold banner row for the SEM_Node
     header_row <- tibble(
       subregion   = paste0("\\multicolumn{7}{l}{\\textbf{SEM Node: ", node_name, "}}"),
       Guild_Index = "",
       Guild_Name  = "",
       Indicator   = "",
       Source      = "",
       Reference   = "",
       Notes       = ""
     )
     
     body_rows <- sub_df %>%
       select(subregion, Guild_Index, Guild_Name, Indicator, Source, Reference, Notes)
     
     s1_grouped_list[[length(s1_grouped_list) + 1]] <- bind_rows(header_row, body_rows)
     
     # Separators: rule right below the SEM_Node header, thick rule when Index changes, blank space between SEM_Nodes
     node_seps <- character(nrow(body_rows) + 1)
     node_seps[1] <- "\\midrule\\addlinespace[2pt]"
     
     if (nrow(body_rows) > 1) {
       for (r in seq_len(nrow(body_rows) - 1)) {
         if (body_rows$Guild_Index[r] != body_rows$Guild_Index[r + 1]) {
           node_seps[r + 1] <- "\\addlinespace[3pt]\\specialrule{1.2pt}{1pt}{3pt}"
         } else {
           node_seps[r + 1] <- "\\addlinespace[1.5pt]"
         }
       }
     }
     
     # Whole blank space before the next SEM_Node banner (except after the very last row)
     if (node_idx < length(sem_nodes)) {
       node_seps[length(node_seps)] <- "\\addlinespace[10pt]\\midrule\\addlinespace[2pt]"
     }
     
     row_seps <- c(row_seps, node_seps)
   }
   
   s1_final <- bind_rows(s1_grouped_list)
   # Drop the trailing separator after the final row of the table
   row_seps <- row_seps[seq_len(nrow(s1_final) - 1)]
   
   write_csv(s1_final, file.path(data_out_dir, "obj0_table_S1_display.csv"))
   saveRDS(row_seps, file.path(data_out_dir, "obj0_table_S1_linesep.rds"))
   
   
   
#ALL DUMP FROM HERE===========================   
   
   
   #try 2----------
   # 1. Check row and column counts
   cat("Doug dimensions:", dim(doug_guilds), "\n")
   cat("Lisa dimensions:", dim(lisa_guilds), "\n")
   
   # 2. Check added/removed columns
   cat("\nColumns only in Doug's:", setdiff(names(doug_guilds), names(lisa_guilds)), "\n")
   cat("Columns only in Lisa's:", setdiff(names(lisa_guilds), names(doug_guilds)), "\n")
   
   # 3. Check added/removed rows by ID
   cat("\nIDs only in Doug's:", setdiff(doug_guilds$ID, lisa_guilds$ID), "\n")
   cat("IDs only in Lisa's:", setdiff(lisa_guilds$ID, doug_guilds$ID), "\n")
   
   
   # Align by ID
   shared_ids <- intersect(doug_guilds$ID, lisa_guilds$ID)
   d_sub <- doug_guilds[match(shared_ids, doug_guilds$ID), ]
   l_sub <- lisa_guilds[match(shared_ids, lisa_guilds$ID), ]
   
   shared_cols <- intersect(names(d_sub), names(l_sub))
   
   # Print differences for every shared column
   for (col in shared_cols) {
     d_val <- as.character(d_sub[[col]])
     l_val <- as.character(l_sub[[col]])
     
     is_diff <- (is.na(d_val) != is.na(l_val)) | (!is.na(d_val) & !is.na(l_val) & d_val != l_val)
     
     if (any(is_diff)) {
       cat("\n=== Differences in column:", col, "===\n")
       print(data.frame(
         ID = shared_ids[is_diff],
         shortName = d_sub$shortName[is_diff],
         Doug = d_val[is_diff],
         Lisa = l_val[is_diff]
       ))
     }
   }
   
   # Also summarize the non-NA entries in your new Reference column
   cat("\n=== Non-NA values in Lisa's Reference column ===\n")
   print(l_sub[!is.na(l_sub$Reference), c("ID", "shortName", "source_short", "source_raw", "Reference")])
   
   #checks----------
   shared_ids <- intersect(guilds$ID, lisa_guilds$ID)
   
   all.equal(
     guilds[match(shared_ids, guilds$ID), c("exclusionReason", "replacementShortName")],
     lisa_guilds[match(shared_ids, lisa_guilds$ID), c("exclusionReason", "replacementShortName")],
     check.attributes = FALSE
   )
   
   shared_ids <- intersect(guilds$ID, lisa_guilds$ID)
   
   all.equal(
     guilds[match(shared_ids, guilds$ID), c("source_short", "source_raw")],
     lisa_guilds[match(shared_ids, lisa_guilds$ID), c("source_short", "source_raw")],
     check.attributes = FALSE
   )
   # Should return: TRUE
   
   shared_ids <- intersect(guilds$ID, lisa_guilds$ID)
   
   # 1. Verify your new node and Reference columns match Lisa's file
   all.equal(
     guilds[match(shared_ids, guilds$ID), c("node", "Reference")],
     lisa_guilds[match(shared_ids, lisa_guilds$ID), c("node", "Reference")],
     check.attributes = FALSE
   )
   # Should return: TRUE
   
   # 2. Verify Doug's incl2026 and SEMnode were preserved untouched
   all.equal(
     guilds[match(shared_ids, guilds$ID), c("incl2026", "SEMnode")],
     doug_guilds[match(shared_ids, doug_guilds$ID), c("incl2026", "SEMnode")],
     check.attributes = FALSE
   )
   # Should return: TRUE
   
   #--------------
   shared_ids <- intersect(guilds$ID, lisa_guilds$ID)
   
   g_sub <- guilds[match(shared_ids, guilds$ID), ]
   l_sub <- lisa_guilds[match(shared_ids, lisa_guilds$ID), ]
   
   # 1. Compare Lisa_22oct26 vs Lisa_21oct26
   cat("=== Comparing Lisa_22oct26 (Doug) vs Lisa_21oct26 (Lisa) ===\n")
   d_val <- as.character(g_sub$Lisa_22oct26)
   l_val <- as.character(l_sub$Lisa_21oct26)
   
   is_diff_1 <- (is.na(d_val) != is.na(l_val)) | (!is.na(d_val) & !is.na(l_val) & d_val != l_val)
   
   if (any(is_diff_1)) {
     print(data.frame(
       ID = shared_ids[is_diff_1],
       shortName = g_sub$shortName[is_diff_1],
       Doug_22oct26 = d_val[is_diff_1],
       Lisa_21oct26 = l_val[is_diff_1]
     ))
   } else {
     cat("100% IDENTICAL!\n")
   }
   
   # 2. Compare shiftLisa_1_Lisa_22oct26 vs shiftLisa_1_Lisa_21oct26
   cat("\n=== Comparing shiftLisa_1_Lisa_22oct26 (Doug) vs shiftLisa_1_Lisa_21oct26 (Lisa) ===\n")
   d_shift <- as.character(g_sub$shiftLisa_1_Lisa_22oct26)
   l_shift <- as.character(l_sub$shiftLisa_1_Lisa_21oct26)
   
   is_diff_2 <- (is.na(d_shift) != is.na(l_shift)) | (!is.na(d_shift) & !is.na(l_shift) & d_shift != l_shift)
   
   if (any(is_diff_2)) {
     print(data.frame(
       ID = shared_ids[is_diff_2],
       shortName = g_sub$shortName[is_diff_2],
       Doug_shift_22oct26 = d_shift[is_diff_2],
       Lisa_shift_21oct26 = l_shift[is_diff_2]
     ))
   } else {
     cat("100% IDENTICAL!\n")
   }
   
   
   #final check before commiting---------
   shared_ids <- intersect(guilds$ID, lisa_guilds$ID)
   
   g_sub <- guilds[match(shared_ids, guilds$ID), ]
   l_sub <- lisa_guilds[match(shared_ids, lisa_guilds$ID), ]
   
   shared_cols <- intersect(names(g_sub), names(l_sub))
   
   cat("=== Column Differences (New guilds vs. Old lisa_guilds) ===\n")
   cat("Only in new guilds:", paste(setdiff(names(guilds), names(lisa_guilds)), collapse = ", "), "\n")
   cat("Only in old lisa_guilds:", paste(setdiff(names(lisa_guilds), names(guilds)), collapse = ", "), "\n\n")
   
   cat("=== Value Differences Across All", length(shared_cols), "Shared Columns ===\n")
   any_diffs <- FALSE
   
   for (col in shared_cols) {
     g_val <- as.character(g_sub[[col]])
     l_val <- as.character(l_sub[[col]])
     
     is_diff <- (is.na(g_val) != is.na(l_val)) | (!is.na(g_val) & !is.na(l_val) & g_val != l_val)
     
     if (any(is_diff)) {
       any_diffs <- TRUE
       cat("\n--- Differences in column:", col, "---\n")
       print(data.frame(
         ID = shared_ids[is_diff],
         shortName = g_sub$shortName[is_diff],
         New_guilds = g_val[is_diff],
         Old_lisa_guilds = l_val[is_diff]
       ))
     }
   }
   
   if (!any_diffs) {
     cat("ZERO value differences across all shared columns!\n")
   }
   
   
   readLines(file.path(path_doug, "guilds.csv"), n = 2)
   
   # Guild updates 12/10/2026
   
   library(dplyr)
   
   guilds <- read.csv(file.path(path_doug, "guilds.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
   
   # Ensure Reference column exists
   if (!"Reference" %in% names(guilds)) {
     guilds$Reference <- NA_character_
   }
   
   # Lists of IDs/values from your diff
   cheryl_forage_ids <- c(
     50, 51, 52, 53, 54, 57, 73, 74, 75, 77, 78, 
     80, 81, 84, 85, 86, 87, 92, 95, 182, 185
   )
   
   guilds <- guilds %>%
     mutate(
       # 1. Node update
       node = if_else(shortName == "spinyDog_NCC", "X09", node),
       
       # 2. Populate Reference before overwriting source_raw values
       Reference = case_when(
         source_raw == "Taylor_et_al_2021" ~ "Taylor_et_al_2021",
         source_raw == "Cam Freshwater and Thomas; see 25jun26 e-mail from Lisa" ~ "DFO_2023",
         source_raw == "Grandin_et_al_2024" | source_short == "Hake_stock_assessment" ~ "Grandin_et_al_2024",
         source_short == "NWFSC_WCGFS" ~ "Keller_et_al_2017",
         shortName == "IchNear_2026" ~ "https://www.fisheries.noaa.gov/west-coast/science-data/ocean-conditions-indicators-trends",
         TRUE ~ Reference
       ),
       
       # 3. All source_raw updates from your diff
       source_raw = case_when(
         source_raw == "BenningtonS_Annual_species_summary9024.csv" ~ "BenningtonS_Annual_species_summary_20260403.csv",
         ID %in% cheryl_forage_ids ~ "MorganC_Crozier_Forage_NCC_JSOES_prevalence_2025_2.9.26 from Cheryl.xlsx",
         source_raw == "DFO" ~ "dfo_data_out.csv",
         source_raw == "Taylor_et_al_2021" ~ "LIngcod table 18 from status report 2021.csv",
         source_raw == "Cam Freshwater and Thomas; see 25jun26 e-mail from Lisa" ~ "NRKW_pop_abundance.csv",
         source_raw == "Grandin_et_al_2024" ~ "Age1Hake2024Assessment.csv",
         shortName == "IchNear_2026" ~ "2025-stoplight-raw-data.csv",
         shortName == "blackRockfish_SA" ~ "BlackRockfish from Status Report 2023 WA State.xlsx",
         ID %in% c(255, 256, 262) ~ "WGOA_4trends.RDS",
         ID %in% c(257, 258, 263) ~ "EGOA_4trends.RDS",
         shortName == "SST_EGOA_junaug" ~ "https://apps-afsc.fisheries.noaa.gov/refm/reem/ecoweb/Index.php?ID=9",
         TRUE ~ source_raw
       )
     )
   
   
   
   
   #"C:\Users\Lisa.Crozier\Documents\Marine survival\Doug results\2026_10_23_SEM\shiftLisa_1_Lisa_22oct26\DFA\rankedIndicators.csv"
   library(lubridate)
   library(tidyverse)
   library(readxl)
   path_doug<-c("C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/analyzeAKindices",
                "C:/Users/Lisa.Crozier C drive from work/Marine survival/Doug results/analyzeAKindices")[1]
   
   doug_indicators<-read.csv(file.path(path_doug,"archive/indicators.csv"),na.strings = c("","NA"),fileEncoding = "CP1252");names(doug_indicators)
   
   #clean up region--------------
   doug_guilds<-read.csv(file.path(path_doug,"guilds.csv"),stringsAsFactors = TRUE,na.strings = c("","NA"))%>% select(-mismatch_09oct26_vs_shortName) 
   guilds<-doug_guilds  %>% 
     filter(!is.na(Lisa_22oct26)) %>% 
     select(node,SEMnode,region,subregion,Lisa_22oct26,indicator,shortName,source_short,source_raw,Reference) %>%
     arrange(node);guilds %>% head()
   
   guilds <- guilds %>%
     mutate(
       region = case_when(
         shortName %in% c("HCI") ~ "NCC",
         shortName %in% c("harbour_seal_DFO_Coastwide ","ssl_est_wholerange_adultyr","Killer_whales_NR_BC_adultyr","iphc20halibut","iphc20longnoseSkate","iphc20bigSkate","harbour_seal_DFO_WCVI") ~ "AK",
         node %in% c("X01", "X02" , "X03","X04","X05","X06","X07","X08","X09","X10","X11","X16") ~ "NCC",
         node %in% c( "X12" , "X13","X14","X15") ~ "AK",
         .default = region
       ),
       subregion = case_when(
         shortName %in% c("sleeperSharkBSAI_predAK", "sleeperSharkBSAI_predAK_adultyr","salmonSharkBSAI_predAK","salmonSharkBSAI_predAK_adultyr","spinyDogfishBSAI_predAK","spinyDogfishBSAI_predAK_adultyr") ~ "BSAI",
         shortName %in% c("Sablefish_AK_stock_assessment") ~ "AK",
         shortName %in% c("WGOA_DFA_lowerTrophic") ~ "WGOA",
         shortName %in% c("zoop_EGoA",  "EGOA_DFA_lowerTrophic") ~ "EGOA",
         shortName %in% c("crestedAuk_WAI", "leastAuk_WAI") ~ "WAI",
         shortName %in% c("ssl_est_wholerange_adultyr","halibutBiomassAge8plus_predAK_adultyr") ~ "WA/BC/AK",
         shortName %in% c("harbour_seal_DFO_Coastwide ","estAbundHerringRecruits","Killer_whales_NR_BC_adultyr","iphc20halibut","iphc20longnoseSkate","iphc20bigSkate","harbour_seal_DFO_WCVI",
                          "HerringSSB_BCcoast_wcvi_cc_prd") ~ "BC",
         shortName %in% c("lagAbundAnchovy","abundHerring","abundSardine","iphc20halibut","iphc20longnoseSkate","iphc20bigSkate","harbour_seal_DFO_WCVI",
                          "biomassAmphShelfSum",   "biomassDecaShelfSum",   "biomassEuphShelfSum"  , "biomassMysidShelfSum") ~ "WCVI",
         shortName  %in% c("HakeAge1_2025","HakeAge5Plus_2025") ~ "NCC",
         node %in% c("X01", "X02", "X03","X04","X05","X06","X07","X08","X09","X10","X11") ~ "WA/OR",
         .default = as.character(subregion)
       )
     )
   
   head(guilds)
   
   #Separate DFA from straggler in Table S1
   # ------------------------------------------------------------------------------
   # TAG INDICATORS ABSORBED INTO DFAs (FROM rankedIndicators.csv)
   # ------------------------------------------------------------------------------
   ranked_path <- "C:/Users/Lisa.Crozier/Documents/Marine survival/Doug results/2026_10_23_SEM/shiftLisa_1_Lisa_22oct26/DFA/rankedIndicators.csv"
   ranked_df   <- read.csv(ranked_path, stringsAsFactors = FALSE)
   
   # Extract unique shortNames that belong to a row where type == "DFA"
   dfa_shortnames <- ranked_df %>%
     filter(trimws(type) == "DFA") %>%
     separate_rows(rankedIndicators, sep = "\\s+-\\s+") %>%
     mutate(shortName_clean = trimws(rankedIndicators)) %>%
     filter(shortName_clean != "") %>%
     pull(shortName_clean) %>%
     unique()
   
   # Append " (DFA)" to Lisa_22oct26 for matching indicators (trimmed for trailing spaces like "harbour_seal_DFO_Coastwide ")
   guilds <- guilds %>%
     mutate(
       shortName_clean = trimws(as.character(shortName)),
       Lisa_22oct26 = if_else(
         shortName_clean %in% dfa_shortnames,
         paste0(as.character(Lisa_22oct26), " (DFA)"),
         as.character(Lisa_22oct26)
       )
     ) %>%
     select(-shortName_clean)
   
   # Quick diagnostic check of matched vs unmatched DFA names
   cat("Matched DFA indicators:", sum(trimws(as.character(guilds$shortName)) %in% dfa_shortnames), "\n")
   unmatched_dfa <- setdiff(dfa_shortnames, trimws(as.character(guilds$shortName)))
   if (length(unmatched_dfa) > 0) {
     cat("DFA names in rankedIndicators.csv not found in guilds$shortName:\n")
     print(unmatched_dfa)
   }
   