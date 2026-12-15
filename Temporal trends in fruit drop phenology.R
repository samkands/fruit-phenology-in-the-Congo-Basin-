

##Load the data directly, without applying the filtering procedures or joining climate data (Ready for analysis)
luki_fruit_drop <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruit drop phenology\\luki_drop.csv")
yanagmbi_fruit_drop <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruit drop phenology\\yangambi_drop.csv")


# YANGAMBI FOREST FRUITING PHENOLOGY ANALYSIS

# Study period: 1938–1956


# 1. WORKING DIRECTORY


setwd("E:/PAPER 1")



# 2. REQUIRED PACKAGES


required_packages <- c(
  "dplyr",
  "stringr",
  "tidyr",
  "raster",
  "ape",
  "phytools",
  "V.PhyloMaker",
  "phyr"
)

new_packages <- required_packages[
  !(required_packages %in%
      installed.packages()[, "Package"])
]

if (length(new_packages) > 0) {
  install.packages(new_packages)
}

library(dplyr)
library(stringr)
library(tidyr)
library(raster)
library(ape)
library(phytools)
library(V.PhyloMaker)
library(phyr)



# 3. LOAD RAW PHENOLOGY DATA


full_data <-
  readRDS(
    "PhenoDRC.rds"
  )



# 4. RAW FRUITING DATA FILTERING

yangambi_drop <-
  full_data %>%
  
  dplyr::filter(
    phenophase == "fruit_drop",
    value == 1,
    !is.na(species),
    species != "sp.",
    species != "NA"
  ) %>%
  
  dplyr::mutate(
    
    species =
      stringr::str_extract(
        species,
        "^[a-z0-9_]+"
      ),
    
    historical_genus_species =
      stringr::str_extract(
        historical_genus_species,
        "^[A-Za-z0-9_]+\\s+[a-z0-9_]+"
      )
  ) %>%
  
  dplyr::filter(
    !is.na(species)
  )



# 5. TAXONOMIC AND SPATIAL CLEANING


yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::select(
    -dplyr::any_of(
      c(
        "latitude",
        "longitude",
        "elevation",
        "Id",
        "id",
        "specie_qa",
        "species_qa",
        "historical_common_name",
        "species"
      )
    )
  ) %>%
  
  dplyr::relocate(
    historical_genus_species,
    family,
    genus,
    .after = coord_type
  ) %>%
  
  dplyr::filter(
    !is.na(historical_genus_species)
  ) %>%
  
  dplyr::mutate(
    historical_genus_species =
      stringr::str_squish(
        historical_genus_species
      )
  ) %>%
  
  dplyr::filter(
    
    !stringr::str_detect(
      historical_genus_species,
      stringr::regex(
        "\\b(sp|spp|cf|cfr)\\b",
        ignore_case = TRUE
      )
    ),
    
    stringr::str_detect(
      historical_genus_species,
      "\\s+"
    ),
    
    !is.na(site),
    !is.na(year),
    !is.na(week),
    !is.na(doy),
    !is.na(genus),
    !is.na(family)
  )



# 6. RENAME SPECIES AND MAKE TREE-SAFE


yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::rename(
    species =
      historical_genus_species
  ) %>%
  
  dplyr::mutate(
    species =
      stringr::str_replace_all(
        stringr::str_trim(species),
        "\\s+",
        "_"
      )
  )



# 7. KEEP SITE-LEVEL RECORDS


yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::filter(
    coord_type == "site"
  ) %>%
  
  dplyr::select(
    -coord_type
  )



# 8. EXTRACT YANGAMBI


yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::filter(
    site == "Yangambi",
    year >= 1938,
    year <= 1956
  )



# 9. CHECK STUDY PERIOD


cat("\n============================================================\n")
cat("YANGAMBI STUDY PERIOD\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    yangambi_drop
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    yangambi_drop$species
  ),
  "\n"
)

cat(
  "Years:",
  min(
    yangambi_drop$year
  ),
  "-",
  max(
    yangambi_drop$year
  ),
  "\n"
)

print(
  table(
    yangambi_drop$year
  )
)



# 10. SAVE RAW YANGAMBI STUDY-PERIOD DATA


write.csv(
  yangambi_drop,
  file =
    "Yangambi_fruiting_1938_1956_raw.csv",
  row.names = FALSE
)



# 11. CLIMATE DATA


setwd("E:/CLIMATE DATA")


yangambi_tmp_nc <-
  raster::brick(
    "cru_ts4.09.1901.2024.tmp.dat.nc",
    varname = "tmp"
  )


yangambi_pre_nc <-
  raster::brick(
    "cru_ts4.09.1901.2024.pre.dat.nc",
    varname = "pre"
  )



# 12. YANGAMBI COORDINATES


yangambi_sites <- data.frame(
  site = "Yangambi",
  latitude = 0.7623637,
  longitude = 24.46295
)


yangambi_study_years <-
  1938:1956



# 13. CHECK CLIMATE LAYERS

cat("\n============================================================\n")
cat("YANGAMBI CLIMATE DATA\n")
cat("============================================================\n")

cat(
  "Temperature layers:",
  raster::nlayers(
    yangambi_tmp_nc
  ),
  "\n"
)

cat(
  "Precipitation layers:",
  raster::nlayers(
    yangambi_pre_nc
  ),
  "\n"
)

stopifnot(
  raster::nlayers(
    yangambi_tmp_nc
  ) ==
    raster::nlayers(
      yangambi_pre_nc
    )
)



# 14. CREATE CRU TS TIME INDEX


yangambi_full_time <-
  expand.grid(
    month = 1:12,
    year = 1901:2024
  )

yangambi_full_time <-
  yangambi_full_time[
    order(
      yangambi_full_time$year,
      yangambi_full_time$month
    ),
  ]

rownames(
  yangambi_full_time
) <- NULL


stopifnot(
  nrow(
    yangambi_full_time
  ) ==
    raster::nlayers(
      yangambi_tmp_nc
    )
)



# 15. SELECT STUDY-YEAR CLIMATE LAYERS


yangambi_climate_index <-
  which(
    yangambi_full_time$year %in%
      yangambi_study_years
  )


stopifnot(
  length(
    yangambi_climate_index
  ) ==
    length(
      yangambi_study_years
    ) * 12
)


yangambi_time_subset <-
  yangambi_full_time[
    yangambi_climate_index,
  ]



# 16. EXTRACT MONTHLY CLIMATE


yangambi_tmp_all <-
  raster::extract(
    yangambi_tmp_nc,
    yangambi_sites[
      ,
      c(
        "longitude",
        "latitude"
      )
    ]
  )


yangambi_pre_all <-
  raster::extract(
    yangambi_pre_nc,
    yangambi_sites[
      ,
      c(
        "longitude",
        "latitude"
      )
    ]
  )


yangambi_tmp_all <-
  as.matrix(
    yangambi_tmp_all
  )

yangambi_pre_all <-
  as.matrix(
    yangambi_pre_all
  )


yangambi_tmp_vals <-
  yangambi_tmp_all[
    ,
    yangambi_climate_index,
    drop = FALSE
  ]

yangambi_pre_vals <-
  yangambi_pre_all[
    ,
    yangambi_climate_index,
    drop = FALSE
  ]



# 17. ANNUAL CLIMATE SUMMARY


yangambi_climate_summary <-
  data.frame(
    
    site = "Yangambi",
    
    year =
      yangambi_study_years,
    
    mean_temp =
      vapply(
        
        yangambi_study_years,
        
        function(y) {
          
          mean(
            yangambi_tmp_vals[
              1,
              yangambi_time_subset$year == y
            ],
            na.rm = TRUE
          )
          
        },
        
        numeric(1)
      ),
    
    total_precip =
      vapply(
        
        yangambi_study_years,
        
        function(y) {
          
          sum(
            yangambi_pre_vals[
              1,
              yangambi_time_subset$year == y
            ],
            na.rm = TRUE
          )
          
        },
        
        numeric(1)
      )
  )


print(
  yangambi_climate_summary
)


write.csv(
  yangambi_climate_summary,
  file =
    "Yangambi_annual_climate_1938_1956.csv",
  row.names = FALSE
)



# 18. RETURN TO PAPER 1


setwd("E:/PAPER 1")



# 19. TAXONOMIC CORRECTIONS


yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::mutate(
    
    genus =
      dplyr::case_when(
        
        species ==
          "Caloncoba_welwitschii" ~
          "Oncoba",
        
        species ==
          "Cistanthera_dewevrei" ~
          "Nesogordonia",
        
        species ==
          "Dialium_excelsum" ~
          "Dialium",
        
        species ==
          "Guarea_cedrata" ~
          "Guarea",
        
        species ==
          "Ixora_radiata" ~
          "Ixora",
        
        species ==
          "Oxyanthus_speciosus" ~
          "Oxyanthus",
        
        species ==
          "Parinarium_glabrum" ~
          "Maranthes",
        
        species ==
          "Pithecellobium_dinklagei" ~
          "Samanea",
        
        TRUE ~
          as.character(genus)
      ),
    
    family =
      dplyr::case_when(
        
        species ==
          "Caloncoba_welwitschii" ~
          "Salicaceae",
        
        species ==
          "Cistanthera_dewevrei" ~
          "Malvaceae",
        
        species ==
          "Dialium_excelsum" ~
          "Fabaceae",
        
        species ==
          "Guarea_cedrata" ~
          "Meliaceae",
        
        species ==
          "Ixora_radiata" ~
          "Rubiaceae",
        
        species ==
          "Oxyanthus_speciosus" ~
          "Rubiaceae",
        
        species ==
          "Parinarium_glabrum" ~
          "Chrysobalanaceae",
        
        species ==
          "Pithecellobium_dinklagei" ~
          "Fabaceae",
        
        TRUE ~
          as.character(family)
      )
  )



# 20. CHECK TAXONOMIC CONFLICTS


yangambi_taxonomic_check <-
  yangambi_drop %>%
  
  dplyr::group_by(
    species
  ) %>%
  
  dplyr::summarise(
    
    n_genus =
      dplyr::n_distinct(genus),
    
    n_family =
      dplyr::n_distinct(family),
    
    genera =
      paste(
        unique(genus),
        collapse = "; "
      ),
    
    families =
      paste(
        unique(family),
        collapse = "; "
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    n_genus > 1 |
      n_family > 1
  )


cat("\n============================================================\n")
cat("YANGAMBI TAXONOMIC CONFLICT CHECK\n")
cat("============================================================\n")

print(
  yangambi_taxonomic_check
)

cat(
  "Remaining conflicts:",
  nrow(
    yangambi_taxonomic_check
  ),
  "\n"
)



# 21. CALCULATE ANNUAL PHENOLOGY



yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::group_by(
    species,
    genus,
    family,
    year
  ) %>%
  
  dplyr::filter(
    sum(!is.na(doy)) >= 5
  ) %>%
  
  dplyr::summarise(
    
    n_obs =
      sum(!is.na(doy)),
    
    onset_doy =
      quantile(
        doy,
        0.10,
        na.rm = TRUE,
        type = 7
      ),
    
    end_doy =
      quantile(
        doy,
        0.90,
        na.rm = TRUE,
        type = 7
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::mutate(
    
    site = "Yangambi",
    
    duration_doy =
      end_doy -
      onset_doy
  ) %>%
  
  dplyr::left_join(
    yangambi_climate_summary,
    by = c(
      "site",
      "year"
    )
  ) %>%
  
  dplyr::mutate(
    
    year_c =
      year - 1938,
    
    precip_100 =
      total_precip / 100
  ) %>%
  
  dplyr::select(
    site,
    family,
    genus,
    species,
    year,
    n_obs,
    onset_doy,
    end_doy,
    duration_doy,
    mean_temp,
    total_precip,
    year_c,
    precip_100
  )



# 22. SPECIES TEMPORAL COVERAGE — DESCRIPTIVE ONLY


yangambi_species_year_coverage <-
  yangambi_drop %>%
  
  dplyr::group_by(
    species,
    genus,
    family
  ) %>%
  
  dplyr::summarise(
    
    n_years =
      dplyr::n_distinct(year),
    
    first_year =
      min(year),
    
    last_year =
      max(year),
    
    .groups = "drop"
  ) %>%
  
  dplyr::arrange(
    n_years
  )


cat("\n============================================================\n")
cat("YANGAMBI SPECIES TEMPORAL COVERAGE\n")
cat("============================================================\n")

print(
  summary(
    yangambi_species_year_coverage$n_years
  )
)

print(
  table(
    yangambi_species_year_coverage$n_years
  )
)



cat(
  "\nNO minimum number of years is applied.\n"
)

cat(
  "All species with valid annual phenology are retained.\n"
)



# 24. CHECK FINAL PHENOLOGY


cat("\n============================================================\n")
cat("YANGAMBI ANNUAL PHENOLOGY\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    yangambi_drop
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    yangambi_drop$species
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    yangambi_drop$year
  ),
  "\n"
)



# 25. SAVE FINAL PHENOLOGY


write.csv(
  yangambi_drop,
  file =
    "Yangambi_fruit_drop_phenology_ALL_species.csv",
  row.names = FALSE
)


# 26. PHENOLOGY SANITY CHECK


cat("\n============================================================\n")
cat("YANGAMBI PHENOLOGY SANITY CHECK\n")
cat("============================================================\n")

cat(
  "Onset numeric:",
  is.numeric(
    yangambi_drop$onset_doy
  ),
  "\n"
)

cat(
  "Onset range:",
  paste(
    range(
      yangambi_drop$onset_doy,
      na.rm = TRUE
    ),
    collapse = " - "
  ),
  "\n"
)

cat(
  "Onset <1:",
  sum(
    yangambi_drop$onset_doy < 1,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Onset >365:",
  sum(
    yangambi_drop$onset_doy > 365,
    na.rm = TRUE
  ),
  "\n"
)



# ============================================================
# 27. CREATE CLEAN YANGAMBI SPECIES LIST
# ============================================================

yangambi_sp_list <-
  yangambi_drop %>%
  
  dplyr::select(
    species,
    genus,
    family
  ) %>%
  
  dplyr::distinct() %>%
  
  dplyr::mutate(
    family = dplyr::case_when(
      
      # ------------------------------------------------------
      # Genus-specific family corrections
      # ------------------------------------------------------
      
      genus == "Erythrophleum" ~ "Fabaceae",
      genus == "Hexalobus" ~ "Annonaceae",
      genus == "Mammea" ~ "Calophyllaceae",
      genus == "Musanga" ~ "Urticaceae",
      genus == "Schrebera" ~ "Oleaceae",
      genus == "Staudtia" ~ "Myristicaceae",
      
      # ------------------------------------------------------
      # Family-name corrections to match the phylogeny
      # ------------------------------------------------------
      
      family == "Leguminosae" ~ "Fabaceae",
      family == "Achariaceae" ~ "Salicaceae",
      family == "Icacinaceae" ~ "Metteniusaceae",
      family == "Schlegeliaceae" ~ "Thomandersiaceae",
      
      TRUE ~ as.character(family)
    )
  ) %>%
  
  dplyr::mutate(
    species =
      gsub(
        " ",
        "_",
        species
      )
  ) %>%
  
  dplyr::filter(
    species != "Scottellia_klaineana"
  ) %>%
  
  as.data.frame()


# Reset row names

rownames(
  yangambi_sp_list
) <- NULL


# ============================================================
# 28. REMOVE KNOWN UNMATCHED TAXA
# ============================================================

yangambi_taxa_not_in_tree <- c(
  
  "Dalhausia_africana",
  "Mozoneurum_angolense",
  "Platysepalum_chevalieri",
  "Schefflerodendron_usamb",
  "Schefflerodendron_usambarense"
)


yangambi_sp_list <-
  yangambi_sp_list %>%
  
  dplyr::filter(
    !species %in%
      yangambi_taxa_not_in_tree
  )


# ============================================================
# 29. ENSURE ONE RECORD PER SPECIES
# ============================================================

yangambi_sp_list <-
  yangambi_sp_list %>%
  
  dplyr::distinct(
    species,
    .keep_all = TRUE
  )


# ============================================================
# 30. CHECK CLEAN SPECIES LIST
# ============================================================

cat("\n============================================================\n")
cat("YANGAMBI CLEAN SPECIES LIST\n")
cat("============================================================\n")

cat(
  "Number of species:",
  dplyr::n_distinct(
    yangambi_sp_list$species
  ),
  "\n"
)

cat(
  "Number of genera:",
  dplyr::n_distinct(
    yangambi_sp_list$genus
  ),
  "\n"
)

cat(
  "Number of families:",
  dplyr::n_distinct(
    yangambi_sp_list$family
  ),
  "\n"
)

cat("\nFamily counts:\n")

print(
  yangambi_sp_list %>%
    dplyr::count(
      family,
      sort = TRUE
    )
)


# ============================================================
# 31. LOAD V.PHYLOMAKER DATA
# ============================================================

data(
  GBOTB.extended
)

data(
  nodes.info.1
)

nodes.info.1 <-
  as.data.frame(
    nodes.info.1
  )


# ============================================================
# 32. BUILD INITIAL YANGAMBI PHYLOGENY
# ============================================================

yangambi_phylo_result <-
  V.PhyloMaker::phylo.maker(
    
    sp.list =
      yangambi_sp_list,
    
    tree =
      GBOTB.extended,
    
    nodes =
      nodes.info.1,
    
    scenarios =
      "S3"
  )


yangambi_phy <-
  yangambi_phylo_result$scenario.3


# ============================================================
# 33. CHECK TAXA ABSENT FROM INITIAL TREE
# ============================================================

yangambi_species_not_in_tree <-
  setdiff(
    yangambi_sp_list$species,
    yangambi_phy$tip.label
  )


cat("\n============================================================\n")
cat("YANGAMBI INITIAL PHYLOGENY\n")
cat("============================================================\n")

cat(
  "Species in list:",
  dplyr::n_distinct(
    yangambi_sp_list$species
  ),
  "\n"
)

cat(
  "Tree tips:",
  length(
    yangambi_phy$tip.label
  ),
  "\n"
)

cat(
  "Absent from tree:",
  length(
    yangambi_species_not_in_tree
  ),
  "\n"
)

cat("\nSpecies absent from tree:\n")

print(
  yangambi_species_not_in_tree
)


# ============================================================
# 34. REMOVE FINAL UNMATCHED TAXA
# ============================================================

yangambi_taxa_not_in_tree_final <- c(
  
  "Bosquiea_angolensis",
  "Clitandra_rirrhoza",
  "Majidra_multijuga",
  "Pitherolobium_dinklagei",
  "popowia_lucida",
  
  "Dalhausia_africana",
  "Mozoneurum_angolense",
  "Platysepalum_chevalieri",
  "Schefflerodendron_usamb",
  "Schefflerodendron_usambarense"
)


yangambi_sp_list <-
  yangambi_sp_list %>%
  
  dplyr::filter(
    !species %in%
      yangambi_taxa_not_in_tree_final
  )


# ============================================================
# 35. CHECK FINAL SPECIES LIST
# ============================================================

cat("\n============================================================\n")
cat("YANGAMBI FINAL SPECIES LIST\n")
cat("============================================================\n")

cat(
  "Final number of species:",
  dplyr::n_distinct(
    yangambi_sp_list$species
  ),
  "\n"
)

cat(
  "Final number of genera:",
  dplyr::n_distinct(
    yangambi_sp_list$genus
  ),
  "\n"
)

cat(
  "Final number of families:",
  dplyr::n_distinct(
    yangambi_sp_list$family
  ),
  "\n"
)


# ============================================================
# 36. REBUILD FINAL YANGAMBI PHYLOGENY
# ============================================================

yangambi_phylo_result <-
  V.PhyloMaker::phylo.maker(
    
    sp.list =
      yangambi_sp_list,
    
    tree =
      GBOTB.extended,
    
    nodes =
      nodes.info.1,
    
    scenarios =
      "S3"
  )


yangambi_phy <-
  yangambi_phylo_result$scenario.3


# ============================================================
# 37. FINAL SPECIES–TREE MATCHING CHECK
# ============================================================

yangambi_species_not_in_tree_final <-
  setdiff(
    yangambi_sp_list$species,
    yangambi_phy$tip.label
  )


yangambi_tree_not_in_data_final <-
  setdiff(
    yangambi_phy$tip.label,
    yangambi_sp_list$species
  )


cat("\n============================================================\n")
cat("FINAL YANGAMBI SPECIES–TREE MATCHING\n")
cat("============================================================\n")

cat(
  "Species in final list:",
  dplyr::n_distinct(
    yangambi_sp_list$species
  ),
  "\n"
)

cat(
  "Tree tips:",
  length(
    yangambi_phy$tip.label
  ),
  "\n"
)

cat(
  "Species in list but absent from tree:",
  length(
    yangambi_species_not_in_tree_final
  ),
  "\n"
)

cat(
  "Tree tips absent from species list:",
  length(
    yangambi_tree_not_in_data_final
  ),
  "\n"
)

cat("\nSpecies in list but absent from tree:\n")

print(
  yangambi_species_not_in_tree_final
)

cat("\nTree tips absent from species list:\n")

print(
  yangambi_tree_not_in_data_final
)


# ============================================================
# 38. CHECK FOR DUPLICATE SPECIES
# ============================================================

cat("\n============================================================\n")
cat("DUPLICATE SPECIES CHECK\n")
cat("============================================================\n")

yangambi_duplicate_species <-
  yangambi_sp_list %>%
  
  dplyr::count(
    species
  ) %>%
  
  dplyr::filter(
    n > 1
  )


print(
  yangambi_duplicate_species
)


# ============================================================
# 39. CHECK FOR DUPLICATE TREE TIPS
# ============================================================

yangambi_duplicate_tree_tips <-
  yangambi_phy$tip.label[
    duplicated(
      yangambi_phy$tip.label
    )
  ]


cat("\nDuplicate tree tips:\n")

print(
  yangambi_duplicate_tree_tips
)


# ============================================================
# 40. FINAL PHYLOGENY SUMMARY
# ============================================================

cat("\n============================================================\n")
cat("FINAL YANGAMBI PHYLOGENY SUMMARY\n")
cat("============================================================\n")

cat(
  "Final species list:",
  dplyr::n_distinct(
    yangambi_sp_list$species
  ),
  "\n"
)

cat(
  "Final phylogeny tips:",
  length(
    yangambi_phy$tip.label
  ),
  "\n"
)

cat(
  "Unmatched species:",
  length(
    yangambi_species_not_in_tree_final
  ),
  "\n"
)

cat(
  "Extra tree tips:",
  length(
    yangambi_tree_not_in_data_final
  ),
  "\n"
)

cat(
  "Duplicate species:",
  nrow(
    yangambi_duplicate_species
  ),
  "\n"
)

cat(
  "Duplicate tree tips:",
  length(
    yangambi_duplicate_tree_tips
  ),
  "\n"
)


# ============================================================
# 41. CREATE YANGAMBI PHYLOGENETIC COVARIANCE MATRIX
# ============================================================

yangambi_phy_cov <-
  ape::vcv(
    yangambi_phy,
    corr = TRUE
  )


# ============================================================
# 42. CHECK FULL COVARIANCE MATRIX
# ============================================================

cat("\n============================================================\n")
cat("YANGAMBI FULL PHYLOGENETIC COVARIANCE MATRIX\n")
cat("============================================================\n")

cat(
  "Number of species:",
  nrow(yangambi_phy_cov),
  "\n"
)

cat(
  "Matrix dimensions:",
  paste(
    dim(yangambi_phy_cov),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Rows and columns identical:",
  identical(
    rownames(yangambi_phy_cov),
    colnames(yangambi_phy_cov)
  ),
  "\n"
)

cat(
  "Species names match tree tips:",
  identical(
    rownames(yangambi_phy_cov),
    yangambi_phy$tip.label
  ),
  "\n"
)


# ============================================================
# 43. CHECK YANGAMBI DROP AGAINST PHYLOGENY
# ============================================================

yangambi_species_missing_from_phylogeny <-
  setdiff(
    unique(yangambi_drop$species),
    rownames(yangambi_phy_cov)
  )


cat("\n============================================================\n")
cat("SPECIES IN YANGAMBI DROP BUT NOT IN PHYLOGENY\n")
cat("============================================================\n")

cat(
  "Number of missing species:",
  length(
    yangambi_species_missing_from_phylogeny
  ),
  "\n"
)

print(
  yangambi_species_missing_from_phylogeny
)


# ============================================================
# 44. CREATE PHYLOGENY-COMPATIBLE PGLMM DATASET
# ============================================================

yangambi_drop <-
  yangambi_drop %>%
  
  dplyr::filter(
    !species %in%
      yangambi_species_missing_from_phylogeny
  )


# ============================================================
# 45. CHECK YANGAMBI PGLMM DATASET
# ============================================================

cat("\n============================================================\n")
cat("YANGAMBI PGLMM DATASET\n")
cat("============================================================\n")

cat(
  "Rows in original yangambi_drop:",
  nrow(yangambi_drop),
  "\n"
)

cat(
  "Rows after removing unmatched species:",
  nrow(yangambi_drop),
  "\n"
)

cat(
  "Species in original yangambi_drop:",
  dplyr::n_distinct(
    yangambi_drop$species
  ),
  "\n"
)

cat(
  "Species in yangambi_drop:",
  dplyr::n_distinct(
    yangambi_drop$species
  ),
  "\n"
)


# ============================================================
# 46. VERIFY ALL REMAINING SPECIES ARE IN PHYLOGENY
# ============================================================

yangambi_species_not_in_phylogeny <-
  setdiff(
    unique(
      yangambi_drop$species
    ),
    rownames(
      yangambi_phy_cov
    )
  )


cat(
  "Remaining species absent from phylogeny:",
  length(
    yangambi_species_not_in_phylogeny
  ),
  "\n"
)

print(
  yangambi_species_not_in_phylogeny
)


# ============================================================
# 47. CREATE MODEL-SPECIFIC SPECIES LIST
# ============================================================

yangambi_species_model <-
  unique(
    yangambi_drop$species
  )


# ============================================================
# 48. CREATE MODEL-SPECIFIC PHYLOGENETIC
#     COVARIANCE MATRIX
# ============================================================

yangambi_phy_cov_model <-
  yangambi_phy_cov[
    yangambi_species_model,
    yangambi_species_model
  ]


# ============================================================
# 49. CHECK MODEL-SPECIFIC COVARIANCE MATRIX
# ============================================================

cat("\n============================================================\n")
cat("YANGAMBI PGLMM COVARIANCE MATRIX\n")
cat("============================================================\n")

cat(
  "Number of species:",
  nrow(
    yangambi_phy_cov_model
  ),
  "\n"
)

cat(
  "Matrix dimensions:",
  paste(
    dim(
      yangambi_phy_cov_model
    ),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Rows and columns identical:",
  identical(
    rownames(
      yangambi_phy_cov_model
    ),
    colnames(
      yangambi_phy_cov_model
    )
  ),
  "\n"
)

cat(
  "All PGLMM species represented:",
  all(
    unique(
      yangambi_drop$species
    ) %in%
      rownames(
        yangambi_phy_cov_model
      )
  ),
  "\n"
)


# ============================================================
# 50. FINAL SPECIES MATCHING CHECK
# ============================================================

yangambi_species_in_data_not_cov <-
  setdiff(
    unique(
      yangambi_drop$species
    ),
    rownames(
      yangambi_phy_cov_model
    )
  )


yangambi_species_in_cov_not_data <-
  setdiff(
    rownames(
      yangambi_phy_cov_model
    ),
    unique(
      yangambi_drop$species
    )
  )


cat("\n============================================================\n")
cat("FINAL PGLMM SPECIES MATCHING\n")
cat("============================================================\n")

cat(
  "Species in PGLMM data but not covariance matrix:",
  length(
    yangambi_species_in_data_not_cov
  ),
  "\n"
)

cat(
  "Species in covariance matrix but not PGLMM data:",
  length(
    yangambi_species_in_cov_not_data
  ),
  "\n"
)

cat(
  "Exact species match:",
  setequal(
    unique(
      yangambi_drop$species
    ),
    rownames(
      yangambi_phy_cov_model
    )
  ),
  "\n"
)


# ============================================================
# 51. SAVE FULL PHYLOGENETIC COVARIANCE MATRIX
# ============================================================

write.csv(
  yangambi_phy_cov,
  file =
    "Yangambi_phylogenetic_covariance_ALL_species.csv",
  row.names = TRUE
)


# ============================================================
# 52. SAVE PGLMM-SPECIFIC COVARIANCE MATRIX
# ============================================================

write.csv(
  yangambi_phy_cov_model,
  file =
    "Yangambi_phylogenetic_covariance_PGLMM.csv",
  row.names = TRUE
)


# ============================================================
# 53. FINAL CHECK
# ============================================================

cat("\n============================================================\n")
cat("FINAL YANGAMBI PGLMM SETUP\n")
cat("============================================================\n")

cat(
  "PGLMM data rows:",
  nrow(
    yangambi_drop
  ),
  "\n"
)

cat(
  "PGLMM species:",
  dplyr::n_distinct(
    yangambi_drop$species
  ),
  "\n"
)

cat(
  "Phylogeny tips:",
  length(
    yangambi_phy$tip.label
  ),
  "\n"
)

cat(
  "Covariance matrix:",
  paste(
    dim(
      yangambi_phy_cov_model
    ),
    collapse = " x "
  ),
  "\n"
)

cat(
  "Species match:",
  setequal(
    unique(
      yangambi_drop$species
    ),
    rownames(
      yangambi_phy_cov_model
    )
  ),
  "\n"
)

cat(
  "Ready for Yangambi PGLMM:",
  length(
    yangambi_species_in_data_not_cov
  ) == 0 &&
    setequal(
      unique(
        yangambi_drop$species
      ),
      rownames(
        yangambi_phy_cov_model
      )
    ),
  "\n"
)
saveRDS(
  yangambi_phy_cov,
  file =
    "Yangambi_phylogenetic_covariance_ALL_species.rds"
)



# 41. BLOMBERG'S K — ONSET


yangambi_trait_onset_df <-
  yangambi_drop %>%
  
  dplyr::group_by(
    species
  ) %>%
  
  dplyr::summarise(
    
    trait_value =
      mean(
        onset_doy,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    is.finite(trait_value)
  )


yangambi_trait_onset <-
  yangambi_trait_onset_df$trait_value

names(
  yangambi_trait_onset
) <-
  yangambi_trait_onset_df$species



# 42. BLOMBERG'S K — END

yangambi_trait_end_df <-
  yangambi_drop %>%
  
  dplyr::group_by(
    species
  ) %>%
  
  dplyr::summarise(
    
    trait_value =
      mean(
        end_doy,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    is.finite(trait_value)
  )


yangambi_trait_end <-
  yangambi_trait_end_df$trait_value

names(
  yangambi_trait_end
) <-
  yangambi_trait_end_df$species



# 43. BLOMBERG'S K — DURATION

yangambi_trait_duration_df <-
  yangambi_drop %>%
  
  dplyr::group_by(
    species
  ) %>%
  
  dplyr::summarise(
    
    trait_value =
      mean(
        duration_doy,
        na.rm = TRUE
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    is.finite(trait_value)
  )


yangambi_trait_duration <-
  yangambi_trait_duration_df$trait_value

names(
  yangambi_trait_duration
) <-
  yangambi_trait_duration_df$species

# 44. ALIGN TRAITS TO PHYLOGENY


yangambi_common_onset <-
  intersect(
    names(yangambi_trait_onset),
    yangambi_phy$tip.label
  )

yangambi_phy_onset <-
  ape::keep.tip(
    yangambi_phy,
    yangambi_common_onset
  )

yangambi_trait_aligned_onset <-
  yangambi_trait_onset[
    yangambi_phy_onset$tip.label
  ]


yangambi_common_end <-
  intersect(
    names(yangambi_trait_end),
    yangambi_phy$tip.label
  )

yangambi_phy_end <-
  ape::keep.tip(
    yangambi_phy,
    yangambi_common_end
  )

yangambi_trait_aligned_end <-
  yangambi_trait_end[
    yangambi_phy_end$tip.label
  ]


yangambi_common_duration <-
  intersect(
    names(yangambi_trait_duration),
    yangambi_phy$tip.label
  )

yangambi_phy_duration <-
  ape::keep.tip(
    yangambi_phy,
    yangambi_common_duration
  )

yangambi_trait_aligned_duration <-
  yangambi_trait_duration[
    yangambi_phy_duration$tip.label
  ]



# 45. CHECK TRAIT ALIGNMENT


stopifnot(
  
  identical(
    names(
      yangambi_trait_aligned_onset
    ),
    yangambi_phy_onset$tip.label
  ),
  
  identical(
    names(
      yangambi_trait_aligned_end
    ),
    yangambi_phy_end$tip.label
  ),
  
  identical(
    names(
      yangambi_trait_aligned_duration
    ),
    yangambi_phy_duration$tip.label
  ),
  
  !anyNA(
    yangambi_trait_aligned_onset
  ),
  
  !anyNA(
    yangambi_trait_aligned_end
  ),
  
  !anyNA(
    yangambi_trait_aligned_duration
  )
)



# 46. BLOMBERG'S K


set.seed(123)


yangambi_K_onset <-
  phytools::phylosig(
    
    tree =
      yangambi_phy_onset,
    
    x =
      yangambi_trait_aligned_onset,
    
    method =
      "K",
    
    test =
      TRUE,
    
    nsim =
      999
  )


yangambi_K_end <-
  phytools::phylosig(
    
    tree =
      yangambi_phy_end,
    
    x =
      yangambi_trait_aligned_end,
    
    method =
      "K",
    
    test =
      TRUE,
    
    nsim =
      999
  )


yangambi_K_duration <-
  phytools::phylosig(
    
    tree =
      yangambi_phy_duration,
    
    x =
      yangambi_trait_aligned_duration,
    
    method =
      "K",
    
    test =
      TRUE,
    
    nsim =
      999
  )


print(
  yangambi_K_onset
)

print(
  yangambi_K_end
)

print(
  yangambi_K_duration
)



# 47. BLOMBERG'S K RESULTS


yangambi_K_results <-
  data.frame(
    
    Trait = c(
      "Fruiting onset",
      "Fruiting end",
      "Fruiting duration"
    ),
    
    Blomberg_K = c(
      yangambi_K_onset$K,
      yangambi_K_end$K,
      yangambi_K_duration$K
    ),
    
    P_value = c(
      yangambi_K_onset$P,
      yangambi_K_end$P,
      yangambi_K_duration$P
    )
  )


print(
  yangambi_K_results
)


write.csv(
  yangambi_K_results,
  file =
    "Yangambi_Blomberg_K_ALL_species.csv",
  row.names = FALSE
)


# Trait              Blomberg_K    P_value
# Fruiting onset     0.10931399    0.01101101
# Fruiting end       0.10821538    0.02502503
# Fruiting duration  0.09710517    0.08008008
#
# Fruit drop onset and Fruit drop show significant but weak phylogenetic signal (P < 0.05).
# Fruit drop duration shows weak and non-significant phylogenetic signal (P > 0.05).


# 51. YANGAMBI ONSET PGLMM — REML


yangambi_trend_onset_REML <-
  phyr::pglmm(
    
    onset_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      yangambi_drop,
    
    family =
      "gaussian",
    
    cov_ranef =
      list(
        species =
          yangambi_phy_cov_model
      ),
    
    REML =
      TRUE
  )


summary(
  yangambi_trend_onset_REML
)


# Model:
# onset_doy ~ year_c

# Model fit:
# logLik = -10373
# AIC    = 20759
# BIC    = 20790

# Random effects:
#                      Variance    Std.Dev
# 1|species             3110.9180   55.7756
# 1|species__           3232.7313   56.8571
# 0 + year_c|species       1.4755    1.2147
# 0 + year_c|species__     0.0119    0.1091
# residual               4645.6332   68.1589

# Fixed effects:
#                Value    Std.Error   Zscore    Pvalue
# (Intercept)  140.42612   36.99629   3.7957   0.0001472 ***
# year_c         0.62092    0.43456   1.4289   0.1530443

# Significance codes:
# *** p < 0.001
# **  p < 0.01
# *   p < 0.05
# .   p < 0.1

# 52. YANGAMBI END PGLMM — REML


yangambi_trend_end_REML <-
  phyr::pglmm(
    
    end_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      yangambi_drop,
    
    family =
      "gaussian",
    
    cov_ranef =
      list(
        species =
          yangambi_phy_cov_model
      ),
    
    REML =
      TRUE
  )


summary(
  yangambi_trend_end_REML
)


# Model:
# end_doy ~ year_c

# Model fit:
# logLik = -11285
# AIC    = 22584
# BIC    = 22614

# Random effects:
#                      Variance    Std.Dev
# 1|species             4.780e+04   218.6403
# 1|species__           1.738e+06  1318.2123
# 0 + year_c|species    1.395e+00     1.1810
# 0 + year_c|species__  1.128e-02     0.1062
# residual              3.830e+03    61.8894

# Fixed effects:
#                Value    Std.Error   Zscore    Pvalue
# (Intercept)  262.22791  820.14614   0.3197   0.74917
# year_c        -1.20959    0.41635  -2.9052   0.00367 **

# Significance codes:
# *** p < 0.001
# **  p < 0.01
# *   p < 0.05
# .   p < 0.1
# 53. YANGAMBI DURATION PGLMM — REML


yangambi_trend_duration_REML <-
  phyr::pglmm(
    
    duration_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      yangambi_drop,
    
    family =
      "gaussian",
    
    cov_ranef =
      list(
        species =
          yangambi_phy_cov_model
      ),
    
    REML =
      TRUE
  )


summary(
  yangambi_trend_duration_REML
)

# Model:
# duration_doy ~ year_c

# Model fit:
# logLik = -12115
# AIC    = 24245
# BIC    = 24275

# Random effects:
#                      Variance    Std.Dev
# 1|species             3.215e+07  5.670e+03
# 1|species__           1.455e+07  3.814e+03
# 0 + year_c|species    1.741e+01  4.173e+00
# 0 + year_c|species__  4.662e-03  6.828e-02
# residual              4.458e+03  6.677e+01

# Fixed effects:
#                Value    Std.Error   Zscore    Pvalue
# (Intercept)  119.05674  2485.67434   0.0479   0.961798
# year_c        -1.47007     0.55633  -2.6424   0.008232 **

# Significance codes:
# *** p < 0.001
# **  p < 0.01
# *   p < 0.05
# .   p < 0.1
# 55. SAVE FINAL PGLMM DATA


write.csv(
  yangambi_pglmm_data,
  file =
    "Yangambi_PGLMM_data_ALL_species.csv",
  row.names = FALSE
)



# 56. FINAL YANGAMBI CHECK


cat("\n\n============================================================\n")
cat("YANGAMBI ANALYSIS COMPLETE\n")
cat("============================================================\n")

cat(
  "Study period: 1938–1956\n"
)

cat(
  "Annual phenology rows:",
  nrow(
    yangambi_phenology_all_species
  ),
  "\n"
)

cat(
  "Species before phylogenetic matching:",
  dplyr::n_distinct(
    yangambi_phenology_all_species$species
  ),
  "\n"
)

cat(
  "Species in PGLMM:",
  dplyr::n_distinct(
    yangambi_pglmm_data$species_tree
  ),
  "\n"
)

cat(
  "PGLMM rows:",
  nrow(
    yangambi_pglmm_data
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    yangambi_pglmm_data$year
  ),
  "\n"
)

cat(
  "\nNO minimum number of years was applied to species.\n"
)

cat(
  "Only species-year combinations with >=5 valid DOY\n"
)

cat(
  "observations were used to calculate annual phenology.\n"
)

cat(
  "\n============================================================\n"
)

###TEMPORAL TRENDS FOR LUKI




# LUKI FOREST FRUITING PHENOLOGY ANALYSIS

#
# Study period: 1947–1957


# WORKING DIRECTORY


setwd("E:/PAPER 1")



# REQUIRED PACKAGES


required_packages <- c(
  "dplyr",
  "stringr",
  "tidyr",
  "raster",
  "ape",
  "phytools",
  "V.PhyloMaker",
  "phyr"
)

new_packages <- required_packages[
  !(required_packages %in%
      installed.packages()[, "Package"])
]

if (length(new_packages) > 0) {
  install.packages(new_packages)
}

library(dplyr)
library(stringr)
library(tidyr)
library(raster)
library(ape)
library(phytools)
library(V.PhyloMaker)
library(phyr)



# LOAD RAW PHENOLOGY DATA


full_data <- readRDS(
  "PhenoDRC.rds"
)

cat(
  "Total rows in raw dataset:",
  nrow(full_data),
  "\n"
)



# RAW FRUIT DROP DATA FILTERING


fruit_drop <- full_data %>%
  
  dplyr::filter(
    phenophase == "fruit_drop",
    value == 1,
    !is.na(species),
    species != "sp.",
    species != "NA"
  ) %>%
  
  dplyr::mutate(
    
    species =
      stringr::str_extract(
        species,
        "^[a-z0-9_]+"
      ),
    
    historical_genus_species =
      stringr::str_extract(
        historical_genus_species,
        "^[A-Za-z0-9_]+\\s+[a-z0-9_]+"
      )
  ) %>%
  
  dplyr::filter(
    !is.na(species)
  )



# TAXONOMIC AND SPATIAL CLEANING


fruit_drop <- fruit_drop %>%
  
  dplyr::select(
    -dplyr::any_of(
      c(
        "latitude",
        "longitude",
        "elevation",
        "Id",
        "id",
        "specie_qa",
        "species_qa",
        "historical_common_name",
        "species"
      )
    )
  ) %>%
  
  dplyr::relocate(
    historical_genus_species,
    family,
    genus,
    .after = coord_type
  ) %>%
  
  dplyr::filter(
    !is.na(historical_genus_species)
  ) %>%
  
  dplyr::mutate(
    historical_genus_species =
      stringr::str_squish(
        historical_genus_species
      )
  ) %>%
  
  dplyr::filter(
    
    !stringr::str_detect(
      historical_genus_species,
      stringr::regex(
        "\\b(sp|spp|cf|cfr)\\b",
        ignore_case = TRUE
      )
    ),
    
    stringr::str_detect(
      historical_genus_species,
      "\\s+"
    ),
    
    !is.na(site),
    !is.na(year),
    !is.na(week),
    !is.na(doy),
    !is.na(genus),
    !is.na(family)
  )



# CHECK CLEANED RAW DATA


cat("\n============================================================\n")
cat("LUKI RAW CLEANING CHECK\n")
cat("============================================================\n")

cat(
  "Rows remaining:",
  nrow(fruit_drop),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    fruit_drop$historical_genus_species
  ),
  "\n"
)

cat(
  "Sites:",
  dplyr::n_distinct(
    fruit_drop$site
  ),
  "\n"
)

cat("\nSites:\n")
print(
  unique(
    fruit_drop$site
  )
)



# RENAME SPECIES AND MAKE TREE-SAFE


fruit_drop <- fruit_drop %>%
  
  dplyr::rename(
    species =
      historical_genus_species
  ) %>%
  
  dplyr::mutate(
    species =
      stringr::str_replace_all(
        stringr::str_trim(species),
        "\\s+",
        "_"
      )
  )



# KEEP SITE-LEVEL RECORDS


fruit_drop <- fruit_drop %>%
  
  dplyr::filter(
    coord_type == "site"
  ) %>%
  
  dplyr::select(
    -coord_type
  )



# SAVE CLEANED FRUITING DATA


write.csv(
  fruit_drop,
  file =
    "fruit_drop.csv",
  row.names = FALSE
)



# EXTRACT LUKI

luki_drop <- fruit_drop %>%
  
  dplyr::filter(
    site == "Luki"
  ) %>%
  
  dplyr::filter(
    year >= 1947,
    year <= 1957
  )



# CHECK STUDY YEARS

cat("\n============================================================\n")
cat("LUKI STUDY PERIOD\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(luki_drop),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(luki_drop$species),
  "\n"
)

cat(
  "Years:",
  min(luki_drop$year, na.rm = TRUE),
  "-",
  max(luki_drop$year, na.rm = TRUE),
  "\n"
)

cat(
  "Number of years:",
  dplyr::n_distinct(luki_drop$year),
  "\n"
)

cat("\nUnique years:\n")

print(
  sort(
    unique(
      luki_drop$year
    )
  )
)

cat("\nObservations per year:\n")

print(
  table(
    luki_drop$year
  )
)


# SAVE RAW LUKI STUDY-PERIOD DATA


write.csv(
  luki_drop,
  file =
    "luki_drop.csv",
  row.names = FALSE
)



# CLIMATE DATA


setwd("E:/CLIMATE DATA")



# Load CRU TS temperature


luki_tmp_nc <- raster::brick(
  "cru_ts4.09.1901.2024.tmp.dat.nc",
  varname = "tmp"
)



# Load CRU TS precipitation


luki_pre_nc <- raster::brick(
  "cru_ts4.09.1901.2024.pre.dat.nc",
  varname = "pre"
)



# Luki coordinates


luki_sites <- data.frame(
  site = "Luki",
  latitude = -5.62,
  longitude = 13.17
)



# Study years


luki_study_years <- 1947:1957



# CHECK CLIMATE LAYERS


cat("\n============================================================\n")
cat("LUKI CLIMATE DATA\n")
cat("============================================================\n")

cat(
  "Temperature layers:",
  raster::nlayers(
    luki_tmp_nc
  ),
  "\n"
)

cat(
  "Precipitation layers:",
  raster::nlayers(
    luki_pre_nc
  ),
  "\n"
)

stopifnot(
  raster::nlayers(luki_tmp_nc) ==
    raster::nlayers(luki_pre_nc)
)



# CREATE CRU TS TIME INDEX


luki_full_time <- expand.grid(
  month = 1:12,
  year = 1901:2024
)

luki_full_time <-
  luki_full_time[
    order(
      luki_full_time$year,
      luki_full_time$month
    ),
  ]

rownames(
  luki_full_time
) <- NULL


stopifnot(
  nrow(luki_full_time) ==
    raster::nlayers(luki_tmp_nc)
)



# SELECT LUKI CLIMATE MONTHS


luki_climate_index <- which(
  luki_full_time$year %in%
    luki_study_years
)

stopifnot(
  length(luki_climate_index) ==
    length(luki_study_years) * 12
)

luki_time_subset <-
  luki_full_time[
    luki_climate_index,
  ]



# EXTRACT MONTHLY CLIMATE


luki_tmp_all <- raster::extract(
  luki_tmp_nc,
  luki_sites[
    ,
    c(
      "longitude",
      "latitude"
    )
  ]
)

luki_pre_all <- raster::extract(
  luki_pre_nc,
  luki_sites[
    ,
    c(
      "longitude",
      "latitude"
    )
  ]
)


luki_tmp_all <- as.matrix(
  luki_tmp_all
)

luki_pre_all <- as.matrix(
  luki_pre_all
)


luki_tmp_vals <- luki_tmp_all[
  ,
  luki_climate_index,
  drop = FALSE
]

luki_pre_vals <- luki_pre_all[
  ,
  luki_climate_index,
  drop = FALSE
]



# ANNUAL CLIMATE SUMMARY


luki_climate_summary <- data.frame(
  
  site = "Luki",
  
  year =
    luki_study_years,
  
  mean_temp =
    vapply(
      luki_study_years,
      
      function(y) {
        
        mean(
          luki_tmp_vals[
            1,
            luki_time_subset$year == y
          ],
          na.rm = TRUE
        )
        
      },
      
      numeric(1)
    ),
  
  total_precip =
    vapply(
      luki_study_years,
      
      function(y) {
        
        sum(
          luki_pre_vals[
            1,
            luki_time_subset$year == y
          ],
          na.rm = TRUE
        )
        
      },
      
      numeric(1)
    )
)


print(
  luki_climate_summary
)


write.csv(
  luki_climate_summary,
  file =
    "Luki_annual_climate_1947_1957.csv",
  row.names = FALSE
)



# RETURN TO PAPER 1


setwd("E:/PAPER 1")


# CALCULATE ANNUAL PHENOLOGY


luki_drop <-
  luki_drop %>%
  
  dplyr::group_by(
    species,
    genus,
    family,
    year
  ) %>%
  
  dplyr::filter(
    sum(!is.na(doy)) >= 5
  ) %>%
  
  dplyr::summarise(
    
    n_obs =
      sum(!is.na(doy)),
    
    onset_doy =
      quantile(
        doy,
        0.10,
        na.rm = TRUE,
        type = 7
      ),
    
    end_doy =
      quantile(
        doy,
        0.90,
        na.rm = TRUE,
        type = 7
      ),
    
    .groups = "drop"
  ) %>%
  
  dplyr::mutate(
    
    site = "Luki",
    
    duration_doy =
      end_doy -
      onset_doy
  ) %>%
  
  dplyr::left_join(
    luki_climate_summary,
    by = c(
      "site",
      "year"
    )
  ) %>%
  
  dplyr::mutate(
    
    year_c =
      year - 1947,
    
    precip_100 =
      total_precip / 100
  ) %>%
  
  dplyr::select(
    site,
    family,
    genus,
    species,
    year,
    n_obs,
    onset_doy,
    end_doy,
    duration_doy,
    mean_temp,
    total_precip,
    year_c,
    precip_100
  )



# CHECK FINAL LUKI PHENOLOGY


cat("\n============================================================\n")
cat("FINAL LUKI ANNUAL PHENOLOGY\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    luki_drop
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    luki_drop$species
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    luki_drop$year
  ),
  "\n"
)


print(
  summary(
    luki_drop
  )
)






# PHENOLOGY SANITY CHECKS


cat("\n============================================================\n")
cat("LUKI PHENOLOGY SANITY CHECK\n")
cat("============================================================\n")

cat(
  "Onset numeric:",
  is.numeric(
    luki_drop$onset_doy
  ),
  "\n"
)

cat(
  "Onset range:",
  paste(
    range(
      luki_drop$onset_doy,
      na.rm = TRUE
    ),
    collapse = " - "
  ),
  "\n"
)

cat(
  "Onset <1:",
  sum(
    luki_drop$onset_doy < 1,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Onset >365:",
  sum(
    luki_drop$onset_doy > 365,
    na.rm = TRUE
  ),
  "\n"
)



# CREATE SPECIES LIST FOR PHYLOGENY


luki_sp_list <- luki_drop %>%
  
  dplyr::select(
    species,
    genus,
    family
  ) %>%
  
  dplyr::distinct() %>%
  
  dplyr::mutate(
    
    family =
      dplyr::case_when(
        
        genus == "Erythrophleum" ~
          "Fabaceae",
        
        genus == "Hexalobus" ~
          "Annonaceae",
        
        genus == "Mammea" ~
          "Calophyllaceae",
        
        genus == "Musanga" ~
          "Urticaceae",
        
        genus == "Schrebera" ~
          "Oleaceae",
        
        genus == "Staudtia" ~
          "Myristicaceae",
        
        TRUE ~
          as.character(family)
      )
  ) %>%
  
  dplyr::mutate(
    species =
      gsub(
        " ",
        "_",
        species
      )
  ) %>%
  
  as.data.frame()


rownames(
  luki_sp_list
) <- NULL



# 28. LOAD V.PHYLOMAKER DATA


data(
  GBOTB.extended
)

data(
  nodes.info.1
)

nodes.info.1 <-
  as.data.frame(
    nodes.info.1
  )



# BUILD LUKI PHYLOGENY


luki_phylo_result <-
  V.PhyloMaker::phylo.maker(
    
    sp.list =
      luki_sp_list,
    
    tree =
      GBOTB.extended,
    
    nodes =
      nodes.info.1,
    
    scenarios =
      "S3"
  )


luki_phy <-
  luki_phylo_result$scenario.3



# 30. CHECK LUKI PHYLOGENY


luki_species_not_in_tree <-
  setdiff(
    luki_sp_list$species,
    luki_phy$tip.label
  )


cat("\n============================================================\n")
cat("LUKI PHYLOGENY\n")
cat("============================================================\n")

cat(
  "Species in species list:",
  dplyr::n_distinct(
    luki_sp_list$species
  ),
  "\n"
)

cat(
  "Tree tips:",
  length(
    luki_phy$tip.label
  ),
  "\n"
)

cat(
  "Species absent from tree:",
  length(
    luki_species_not_in_tree
  ),
  "\n"
)

print(
  luki_species_not_in_tree
)



# REMOVE ONLY SPECIES ABSENT FROM PHYLOGENY


luki_drop <-
  luki_drop %>%
  
  dplyr::mutate(
    species_tree =
      as.character(species)
  ) %>%
  
  dplyr::filter(
    species_tree %in%
      luki_phy$tip.label
  )



# FINAL LUKI SPECIES COUNT


cat("\n============================================================\n")
cat("LUKI FINAL PHYLOGENETIC DATASET\n")
cat("============================================================\n")

cat(
  "Species:",
  dplyr::n_distinct(
    luki_drop$species_tree
  ),
  "\n"
)

cat(
  "Rows:",
  nrow(
    luki_drop
  ),
  "\n"
)



# SAVE FINAL TREE


ape::write.tree(
  luki_phy,
  file =
    "Luki_phylogenetic_tree_ALL_species.newick"
)


write.csv(
  luki_sp_list,
  file =
    "Luki_cleaned_species_list_ALL_species.csv",
  row.names = FALSE
)



# CREATE PHYLOGENETIC COVARIANCE MATRIX


luki_phy_cov <-
  ape::vcv(
    luki_phy,
    corr = TRUE
  )



# CHECK COVARIANCE MATRIX


cat("\n============================================================\n")
cat("LUKI PHYLOGENETIC COVARIANCE MATRIX\n")
cat("============================================================\n")

cat(
  "Dimensions:",
  nrow(luki_phy_cov),
  "x",
  ncol(luki_phy_cov),
  "\n"
)

cat(
  "Symmetric:",
  isTRUE(
    all.equal(
      luki_phy_cov,
      t(luki_phy_cov)
    )
  ),
  "\n"
)

cat(
  "Names match tree:",
  identical(
    rownames(luki_phy_cov),
    luki_phy$tip.label
  ),
  "\n"
)


write.csv(
  luki_phy_cov,
  file =
    "Luki_phylogenetic_covariance_drop.csv",
  row.names = TRUE
)

saveRDS(
  luki_phy_cov,
  file =
    "Luki_phylogenetic_covariance_drop.rds"
)



# BLOMBERG'S K — ONSET


luki_trait_onset_df <-
  luki_drop %>%
  
  dplyr::group_by(
    species_tree
  ) %>%
  
  dplyr::summarise(
    trait_value =
      mean(
        onset_doy,
        na.rm = TRUE
      ),
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    is.finite(trait_value)
  )


luki_trait_onset <-
  luki_trait_onset_df$trait_value

names(
  luki_trait_onset
) <-
  luki_trait_onset_df$species_tree



# BLOMBERG'S K — END


luki_trait_end_df <-
  luki_drop %>%
  
  dplyr::group_by(
    species_tree
  ) %>%
  
  dplyr::summarise(
    trait_value =
      mean(
        end_doy,
        na.rm = TRUE
      ),
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    is.finite(trait_value)
  )


luki_trait_end <-
  luki_trait_end_df$trait_value

names(
  luki_trait_end
) <-
  luki_trait_end_df$species_tree



# BLOMBERG'S K — DURATION


luki_trait_duration_df <-
  luki_drop %>%
  
  dplyr::group_by(
    species_tree
  ) %>%
  
  dplyr::summarise(
    trait_value =
      mean(
        duration_doy,
        na.rm = TRUE
      ),
    .groups = "drop"
  ) %>%
  
  dplyr::filter(
    is.finite(trait_value)
  )


luki_trait_duration <-
  luki_trait_duration_df$trait_value

names(
  luki_trait_duration
) <-
  luki_trait_duration_df$species_tree



# ALIGN TRAITS TO PHYLOGENY


luki_common_onset <-
  intersect(
    names(luki_trait_onset),
    luki_phy$tip.label
  )

luki_phy_onset <-
  ape::keep.tip(
    luki_phy,
    luki_common_onset
  )

luki_trait_aligned_onset <-
  luki_trait_onset[
    luki_phy_onset$tip.label
  ]


luki_common_end <-
  intersect(
    names(luki_trait_end),
    luki_phy$tip.label
  )

luki_phy_end <-
  ape::keep.tip(
    luki_phy,
    luki_common_end
  )

luki_trait_aligned_end <-
  luki_trait_end[
    luki_phy_end$tip.label
  ]


luki_common_duration <-
  intersect(
    names(luki_trait_duration),
    luki_phy$tip.label
  )

luki_phy_duration <-
  ape::keep.tip(
    luki_phy,
    luki_common_duration
  )

luki_trait_aligned_duration <-
  luki_trait_duration[
    luki_phy_duration$tip.label
  ]



# CHECK ALIGNMENT


stopifnot(
  
  identical(
    names(luki_trait_aligned_onset),
    luki_phy_onset$tip.label
  ),
  
  identical(
    names(luki_trait_aligned_end),
    luki_phy_end$tip.label
  ),
  
  identical(
    names(luki_trait_aligned_duration),
    luki_phy_duration$tip.label
  ),
  
  !anyNA(
    luki_trait_aligned_onset
  ),
  
  !anyNA(
    luki_trait_aligned_end
  ),
  
  !anyNA(
    luki_trait_aligned_duration
  )
)



# BLOMBERG'S K


set.seed(123)


luki_K_onset <-
  phytools::phylosig(
    
    tree =
      luki_phy_onset,
    
    x =
      luki_trait_aligned_onset,
    
    method =
      "K",
    
    test =
      TRUE,
    
    nsim =
      999
  )


luki_K_end <-
  phytools::phylosig(
    
    tree =
      luki_phy_end,
    
    x =
      luki_trait_aligned_end,
    
    method =
      "K",
    
    test =
      TRUE,
    
    nsim =
      999
  )


luki_K_duration <-
  phytools::phylosig(
    
    tree =
      luki_phy_duration,
    
    x =
      luki_trait_aligned_duration,
    
    method =
      "K",
    
    test =
      TRUE,
    
    nsim =
      999
  )


print(
  luki_K_onset
)

print(
  luki_K_end
)

print(
  luki_K_duration
)



# BLOMBERG'S K RESULTS TABLE


luki_K_results <-
  data.frame(
    
    Trait = c(
      "Fruiting onset",
      "Fruiting end",
      "Fruiting duration"
    ),
    
    Blomberg_K = c(
      luki_K_onset$K,
      luki_K_end$K,
      luki_K_duration$K
    ),
    
    P_value = c(
      luki_K_onset$P,
      luki_K_end$P,
      luki_K_duration$P
    )
  )


print(
  luki_K_results
)


write.csv(
  luki_K_results,
  file =
    "Luki_Blomberg_K_ALL_species.csv",
  row.names = FALSE
)

# Blomberg's K phylogenetic signal

# Trait                  Blomberg_K    P_value
# Fruit_drop onset         0.1765327     0.3993994
# Fruit_drop end           0.1690403     0.3933934
# Fruit_drop duration      0.1179645     0.7467467

# All P-values > 0.05, indicating no significant phylogenetic
# signal for fruit drop onset, fruit drop end, or fruit drop duration.



# PREPARE LUKI PGLMM DATA


luki_drop <- luki_drop %>%
  dplyr::mutate(
    species_tree = as.character(species_tree)
  ) %>%
  dplyr::filter(
    species_tree %in% luki_phy$tip.label
  )



# MODEL-SPECIFIC COVARIANCE MATRIX


luki_model_species <-
  unique(
    luki_drop$species_tree
  )


luki_phy_cov_model <-
  luki_phy_cov[
    luki_model_species,
    luki_model_species,
    drop = FALSE
  ]



# CHECK PGLMM DATA


cat("\n============================================================\n")
cat("LUKI PGLMM DATA\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    luki_drop
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    luki_drop$species_tree
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    luki_drop$year
  ),
  "\n"
)

cat(
  "Covariance dimensions:",
  nrow(
    luki_phy_cov_model
  ),
  "x",
  ncol(
    luki_phy_cov_model
  ),
  "\n"
)



# LUKI ONSET PGLMM — REML


luki_trend_onset_REML <-
  phyr::pglmm(
    
    onset_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      luki_drop,
    
    family =
      "gaussian",
    
    cov_ranef =
      list(
        species =
          luki_phy_cov_model
      ),
    
    REML =
      TRUE
  )


summary(
  luki_trend_onset_REML
)


# Model:
# onset_doy ~ year_c

# Model fit:
# logLik = -5441
# AIC    = 10896
# BIC    = 10921

# Random effects:
#                      Variance       Std.Dev
# 1|species             1.837e+03      42.86395
# 1|species__           3.485e+02      18.66928
# 0 + year_c|species    8.673e-03       0.09313
# 0 + year_c|species__  3.654e-01       0.60448
# residual              6.336e+03      79.59639

# Fixed effects:
#                Value    Std.Error   Zscore       Pvalue
# (Intercept)  126.65073   12.40208   10.2121    < 2.2e-16 ***
# year_c        -4.87269    0.92441   -5.2711    1.356e-07 ***


# LUKI END PGLMM — REML


luki_trend_end_REML <-
  phyr::pglmm(
    
    end_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      luki_drop,
    
    family =
      "gaussian",
    
    cov_ranef =
      list(
        species =
          luki_phy_cov_model
      ),
    
    REML =
      TRUE
  )


summary(
  luki_trend_end_REML
)


# Model:
# end_doy ~ year_c

# Model fit:
# logLik = -5506
# AIC    = 11025
# BIC    = 11051

# Random effects:
#                      Variance    Std.Dev
# 1|species              3868.9     62.20
# 1|species__             801.5     28.31
# 0 + year_c|species      171.0     13.08
# 0 + year_c|species__    185.7     13.63
# residual               5086.5     71.32

# Fixed effects:
#                Value    Std.Error   Zscore    Pvalue
# (Intercept)  270.2112    17.7522   15.2213   <2e-16 ***
# year_c        -4.8573     7.5326   -0.6448    0.519


# LUKI DURATION PGLMM — REML


luki_trend_duration_REML <-
  phyr::pglmm(
    
    duration_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      luki_drop,
    
    family =
      "gaussian",
    
    cov_ranef =
      list(
        species =
          luki_phy_cov_model
      ),
    
    REML =
      TRUE
  )


summary(
  luki_trend_duration_REML
)



# Model:
# duration_doy ~ year_c

# Model fit:
# logLik = -5560
# AIC    = 11135
# BIC    = 11160

# Random effects:
#                      Variance    Std.Dev
# 1|species             2668.3597   51.656
# 1|species__            191.5961   13.842
# 0 + year_c|species        0.3283    0.573
# 0 + year_c|species__      2.2664    1.505
# residual               8182.2190   90.456

# Fixed effects:
#                Value    Std.Error   Zscore    Pvalue
# (Intercept)  142.8099    10.9912   12.9931   <2e-16 ***
# year_c         1.3107     1.3143    0.9973    0.3186

# Significance codes:
# *** p < 0.001
# **  p < 0.01
# *   p < 0.05
# .   p < 0.1


#  SAVE LUKI MODELS


saveRDS(
  luki_trend_onset_REML,
  file =
    "Luki_onset_PGLMM_REML_ALL_species.rds"
)

saveRDS(
  luki_trend_end_REML,
  file =
    "Luki_end_PGLMM_REML_ALL_species.rds"
)

saveRDS(
  luki_trend_duration_REML,
  file =
    "Luki_duration_PGLMM_REML_ALL_species.rds"
)


