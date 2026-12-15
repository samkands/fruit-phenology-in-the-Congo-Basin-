

##Load the data directly, without applying the filtering procedures or joining climate (Ready for analysis)

luki_fruiting <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruiting phenology\\yangambi_pglmm_data.csv")
yanagmbi_fruiting <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruiting phenology\\luki_pglmm_data.csv")


##Best climate sensitivity models


summary(luki_onset_interaction)
summary(luki_end_additive)
summary(luki_duration_additive)
summary(yangambi_onset_additive)
summary(yangambi_end_additive)
summary(yangambi_duration_temp_precip_interaction_mode)

##___________________________________________________
###PART 1. LUKI FRUCTIFICATION


# LUKI FOREST FRUITING PHENOLOGY ANALYSIS

#
# Study period: 1947–1957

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


luki_full_data <- readRDS(
  "PhenoDRC.rds"
)

cat(
  "Total rows in raw dataset:",
  nrow(luki_full_data),
  "\n"
)



# 4. RAW FRUITING DATA FILTERING


luki_fruiting_raw <- luki_full_data %>%
  
  dplyr::filter(
    phenophase == "fruit",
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


luki_fruiting_raw <- luki_fruiting_raw %>%
  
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



# 6. CHECK CLEANED RAW DATA


cat("\n============================================================\n")
cat("LUKI RAW CLEANING CHECK\n")
cat("============================================================\n")

cat(
  "Rows remaining:",
  nrow(luki_fruiting_raw),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    luki_fruiting_raw$historical_genus_species
  ),
  "\n"
)

cat(
  "Sites:",
  dplyr::n_distinct(
    luki_fruiting_raw$site
  ),
  "\n"
)

cat("\nSites:\n")
print(
  unique(
    luki_fruiting_raw$site
  )
)



# 7. RENAME SPECIES AND MAKE TREE-SAFE


luki_fruiting_raw <- luki_fruiting_raw %>%
  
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



# 8. KEEP SITE-LEVEL RECORDS


luki_fruiting_raw <- luki_fruiting_raw %>%
  
  dplyr::filter(
    coord_type == "site"
  ) %>%
  
  dplyr::select(
    -coord_type
  )



# 9. SAVE CLEANED FRUITING DATA


write.csv(
  luki_fruiting_raw,
  file =
    "fruiting_data_cleaned.csv",
  row.names = FALSE
)



# 10. EXTRACT LUKI

luki_fruiting_1947_1957 <- luki_fruiting_raw %>%
  
  dplyr::filter(
    site == "Luki"
  ) %>%
  
  dplyr::filter(
    year >= 1947,
    year <= 1957
  )



# 11. CHECK STUDY YEARS


cat("\n============================================================\n")
cat("LUKI STUDY PERIOD\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(luki_fruiting_1947_1957),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    luki_fruiting_1947_1957$species
  ),
  "\n"
)

cat(
  "Years:",
  min(
    luki_fruiting_1947_1957$year
  ),
  "-",
  max(
    luki_fruiting_1947_1957$year
  ),
  "\n"
)

print(
  sort(
    unique(
      luki_fruiting_1947_1957$year
    )
  )
)

print(
  table(
    luki_fruiting_1947_1957$year
  )
)



# 12. SAVE RAW LUKI STUDY-PERIOD DATA


write.csv(
  luki_fruiting_1947_1957,
  file =
    "Luki_fruiting_1947_1957_raw.csv",
  row.names = FALSE
)



# 13. CLIMATE DATA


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



# 14. CHECK CLIMATE LAYERS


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



# 15. CREATE CRU TS TIME INDEX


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



# 16. SELECT LUKI CLIMATE MONTHS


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



# 17. EXTRACT MONTHLY CLIMATE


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



# 18. ANNUAL CLIMATE SUMMARY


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



# 19. RETURN TO PAPER 1


setwd("E:/PAPER 1")



# 20. CHECK SPECIES-YEAR OBSERVATIONS


luki_species_year_obs <- luki_fruiting_1947_1957 %>%
  
  dplyr::group_by(
    species,
    genus,
    family,
    year
  ) %>%
  
  dplyr::summarise(
    n_obs =
      sum(!is.na(doy)),
    .groups = "drop"
  )


cat("\n============================================================\n")
cat("LUKI SPECIES-YEAR OBSERVATIONS\n")
cat("============================================================\n")

print(
  summary(
    luki_species_year_obs$n_obs
  )
)



# 21. SPECIES TEMPORAL COVERAGE


luki_species_year_coverage <-
  luki_species_year_obs %>%
  
  dplyr::filter(
    n_obs >= 5
  ) %>%
  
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
cat("LUKI SPECIES COVERAGE\n")
cat("============================================================\n")

print(
  summary(
    luki_species_year_coverage$n_years
  )
)

print(
  table(
    luki_species_year_coverage$n_years
  )
)



# 22. KEEP ALL SPECIES


cat(
  "\nIMPORTANT: NO MINIMUM NUMBER OF YEARS IS APPLIED.\n"
)

cat(
  "All species remain in the analysis.\n"
)


# 23. CALCULATE ANNUAL PHENOLOGY


luki_phenology_all_species <-
  luki_fruiting_1947_1957 %>%
  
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



# 24. CHECK FINAL LUKI PHENOLOGY


cat("\n============================================================\n")
cat("FINAL LUKI ANNUAL PHENOLOGY\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    luki_phenology_all_species
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    luki_phenology_all_species$species
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    luki_phenology_all_species$year
  ),
  "\n"
)


print(
  summary(
    luki_phenology_all_species
  )
)



# 25. SAVE FINAL PHENOLOGY DATA


write.csv(
  luki_phenology_all_species,
  file =
    "Luki_fruiting_phenology_ALL_species.csv",
  row.names = FALSE
)



# 26. PHENOLOGY SANITY CHECKS


cat("\n============================================================\n")
cat("LUKI PHENOLOGY SANITY CHECK\n")
cat("============================================================\n")

cat(
  "Onset numeric:",
  is.numeric(
    luki_phenology_all_species$onset_doy
  ),
  "\n"
)

cat(
  "Onset range:",
  paste(
    range(
      luki_phenology_all_species$onset_doy,
      na.rm = TRUE
    ),
    collapse = " - "
  ),
  "\n"
)

cat(
  "Onset <1:",
  sum(
    luki_phenology_all_species$onset_doy < 1,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Onset >365:",
  sum(
    luki_phenology_all_species$onset_doy > 365,
    na.rm = TRUE
  ),
  "\n"
)



# 27. CREATE SPECIES LIST FOR PHYLOGENY


luki_sp_list <- luki_phenology_all_species %>%
  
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



# 29. BUILD LUKI PHYLOGENY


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



# 31. REMOVE ONLY SPECIES ABSENT FROM PHYLOGENY


luki_phenology_all_species <-
  luki_phenology_all_species %>%
  
  dplyr::mutate(
    species_tree =
      as.character(species)
  ) %>%
  
  dplyr::filter(
    species_tree %in%
      luki_phy$tip.label
  )



# 32. FINAL LUKI SPECIES COUNT


cat("\n============================================================\n")
cat("LUKI FINAL PHYLOGENETIC DATASET\n")
cat("============================================================\n")

cat(
  "Species:",
  dplyr::n_distinct(
    luki_phenology_all_species$species_tree
  ),
  "\n"
)

cat(
  "Rows:",
  nrow(
    luki_phenology_all_species
  ),
  "\n"
)



# 33. SAVE FINAL TREE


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



# 34. CREATE PHYLOGENETIC COVARIANCE MATRIX


luki_phy_cov <-
  ape::vcv(
    luki_phy,
    corr = TRUE
  )



# 35. CHECK COVARIANCE MATRIX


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
    "Luki_phylogenetic_covariance_ALL_species.csv",
  row.names = TRUE
)

saveRDS(
  luki_phy_cov,
  file =
    "Luki_phylogenetic_covariance_ALL_species.rds"
)



# 36. BLOMBERG'S K — ONSET


luki_trait_onset_df <-
  luki_phenology_all_species %>%
  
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



# 37. BLOMBERG'S K — END


luki_trait_end_df <-
  luki_phenology_all_species %>%
  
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



# 38. BLOMBERG'S K — DURATION


luki_trait_duration_df <-
  luki_phenology_all_species %>%
  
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



# 39. ALIGN TRAITS TO PHYLOGENY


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



# 40. CHECK ALIGNMENT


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



# 41. BLOMBERG'S K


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



# 42. BLOMBERG'S K RESULTS TABLE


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


#Trait Blomberg_K   P_value
#1    Fruiting onset  0.1993835 0.3473473
#2      Fruiting end  0.2014596 0.3093093
#3 Fruiting duration  0.2171674 0.1511512

write.csv(
  luki_K_results,
  file =
    "Luki_Blomberg_K_ALL_species.csv",
  row.names = FALSE
)



# 43. PREPARE LUKI PGLMM DATA


luki_pglmm_data <-
  luki_phenology_all_species %>%
  
  dplyr::mutate(
    species_tree =
      as.character(
        species_tree
      )
  ) %>%
  
  dplyr::filter(
    species_tree %in%
      luki_phy$tip.label
  )



# 44. MODEL-SPECIFIC COVARIANCE MATRIX


luki_model_species <-
  unique(
    luki_pglmm_data$species_tree
  )


luki_phy_cov_model <-
  luki_phy_cov[
    luki_model_species,
    luki_model_species,
    drop = FALSE
  ]


# ============================================================
# 45. CHECK PGLMM DATA
# ============================================================

cat("\n============================================================\n")
cat("LUKI PGLMM DATA\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    luki_pglmm_data
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    luki_pglmm_data$species_tree
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    luki_pglmm_data$year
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



write.csv(
  luki_pglmm_data,
  file =
    "luki_pglmm_data.csv",
  row.names = FALSE
)

#MODELS TESTING

#2.1. ONSET

luki_onset_temp_precip_mode <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_pglmm_data,
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(luki_onset_temp_precip_interaction_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC
# -6467     12950  12981
#
# Random effects:
#             Variance  Std.Dev
# 1|species   1.038e+03   32.221
# 1|species__ 4.784e+01    6.917
# 1|year      2.612e+07 5110.537
# residual    3.734e+03   61.110
#
# Fixed effects:
#                     Value      Std.Error   Zscore   Pvalue
# (Intercept)       71.69898    1800.42349   0.0398   0.9682
# temp_z            20.87094    1595.01857   0.0131   0.9896
# precip_z          -0.75608    1601.36501  -0.0005   0.9996
# temp_z:precip_z   27.08675    3176.75157   0.0085   0.9932


luki_onset_temp_precip_interaction_mode <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_pglmm_data,
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)


summary(luki_onset_temp_precip_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC
# -6467     12948  12975
#
# Random effects:
#             Variance  Std.Dev
# 1|species   1.040e+03   32.256
# 1|species__ 4.754e+01    6.895
# 1|year      2.571e+07 5070.726
# residual    3.734e+03   61.106
#
# Fixed effects:
#                Value     Std.Error   Zscore   Pvalue
# (Intercept)   79.6444    1528.9752    0.0521   0.9585
# temp_z        19.3952    1573.2479    0.0123   0.9902
# precip_z      -1.2525    1587.8411   -0.0008   0.9994



# 2.2 Luki – Fruiting termination


luki_end_temp_precip_mode <- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_pglmm_data,
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(luki_end_temp_precip_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC
# -6672     13359  13386
#
# Random effects:
#             Variance  Std.Dev
# 1|species   1.910e+03   43.71
# 1|species__ 2.769e+02   16.64
# 1|year      6.344e+07 7964.74
# residual    5.133e+03   71.64
#
# Fixed effects:
#                Value      Std.Error   Zscore   Pvalue
# (Intercept)  283.1641    2401.6151    0.1179   0.9061
# temp_z         7.3819    2471.1461    0.0030   0.9976
# precip_z      -2.1089    2494.0681   -0.0008   0.9993

luki_end_temp_precip_interaction_mode <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_pglmm_data,
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)


summary(luki_end_temp_precip_interaction_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC
# -6672     13360  13391
#
# Random effects:
#             Variance  Std.Dev
# 1|species   1.907e+03   43.67
# 1|species__ 2.877e+02   16.96
# 1|year      5.810e+07 7622.48
# residual    5.130e+03   71.62
#
# Fixed effects:
#                    Value     Std.Error   Zscore   Pvalue
# (Intercept)      281.7509    2685.3806    0.1049   0.9164
# temp_z             7.6511    2379.0045    0.0032   0.9974
# precip_z          -2.0209    2388.4704   -0.0008   0.9993
# temp_z:precip_z    4.9154    4738.1934    0.0010   0.9992

# 2.3 Luki – Fruiting duration


luki_duration_temp_precip_mode <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_pglmm_data,
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(luki_duration_temp_precip_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -6748     13510  13538 
#
# Random effects:
#              Variance Std.Dev
# 1|species   3.292e+03   57.38
# 1|species__ 1.657e+02   12.87
# 1|year      5.375e+07 7331.36
# residual    5.725e+03   75.66
#
# Fixed effects:
#                 Value  Std.Error  Zscore Pvalue
# (Intercept)  201.47030 2210.62992  0.0911 0.9274
# temp_z       -12.10807 2274.63303 -0.0053 0.9958
# precip_z      -0.72928 2295.73218 -0.0003 0.9997

luki_duration_temp_precip_interaction_mode <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_pglmm_data,
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(luki_duration_temp_precip_interaction_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -6752     13520  13551 
#
# Random effects:
#              Variance  Std.Dev
# 1|species   3.308e+03    57.51
# 1|species__ 1.526e+02    12.35
# 1|year      1.027e+08 10131.93
# residual    5.727e+03    75.67
#
# Fixed effects:
#                    Value Std.Error  Zscore Pvalue
# (Intercept)      207.9067 3569.4367  0.0582 0.9536
# temp_z           -13.3279 3162.2127 -0.0042 0.9966
# precip_z          -1.1372 3174.7949 -0.0004 0.9997
# temp_z:precip_z  -22.3791 6298.0861 -0.0036 0.9972


##NONE OF THE MODELS ABOVE WERE TAKEN 

#SENSITIVITY ANALYSIS
# Species-level random effect without species__
# LUKI SENSITIVITY ANALYSIS
# Luki – Fruiting onset


luki_onset_additive <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = luki_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_onset_additive)

# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -6418  12848  12871 
#
# Random effects:
#          Variance Std.Dev
# 1|species     1140   33.76
# 1|year        1209   34.77
# residual      3775   61.44
#
# Fixed effects:
#              Value Std.Error  Zscore    Pvalue    
# (Intercept) 80.8741   11.0706  7.3053 2.766e-13 ***
# temp_z      19.3288   10.9564  1.7642   0.07771 .  
# precip_z    -1.2569   11.0538 -0.1137   0.90947    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

luki_onset_interaction <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = luki_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_onset_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -6417  12848  12875 
#
# Random effects:
#           Variance Std.Dev
# 1|species   1151.9   33.94
# 1|year       999.1   31.61
# residual    3772.7   61.42
#
# Fixed effects:
#                    Value Std.Error  Zscore    Pvalue    
# (Intercept)     72.96668  11.73864  6.2159 5.102e-10 ***
# temp_z          20.81258  10.05238  2.0704   0.03841 *  
# precip_z        -0.76478  10.08642 -0.0758   0.93956    
# temp_z:precip_z 27.06304  20.00998  1.3525   0.17622    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



# Luki – Fruiting termination


luki_end_additive <- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = luki_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_end_additive)

# summary(luki_end_additive)
# Linear mixed model fit by maximum likelihood
#
# Call:end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -6618  13248  13272 
#
# Random effects:
#           Variance Std.Dev
# 1|species   2461.0   49.61
# 1|year       777.1   27.88
# residual    5202.9   72.13
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 281.0741    9.7536 28.8176 <2e-16 ***
# temp_z        7.2593    8.9370  0.8123 0.4166    
# precip_z     -2.0474    9.0125 -0.2272  0.8203    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

luki_end_interaction <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = luki_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_end_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -6618  13250  13278 
#
# Random effects:
#           Variance Std.Dev
# 1|species     2458   49.57
# 1|year         776   27.86
# residual      5203   72.13
#
# Fixed effects:
#                    Value Std.Error  Zscore Pvalue    
# (Intercept)     279.6637   11.0554 25.2965 <2e-16 ***
# temp_z            7.5282    8.9860  0.8378 0.4022    
# precip_z         -1.9586    9.0124 -0.2173 0.8280    
# temp_z:precip_z   4.8489   17.8804  0.2712 0.7862    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


#Luki – Fruiting duration


luki_duration_additive <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = luki_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_duration_additive)
# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -6694  13400  13424 
#
# Random effects:
#           Variance Std.Dev
# 1|species   3587.7   59.90
# 1|year       913.1   30.22
# residual    5798.6   76.15
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 198.8633   10.8140 18.3895 <2e-16 ***
# temp_z      -12.1009    9.6718 -1.2512 0.2109    
# precip_z     -0.6994    9.7537 -0.0717 0.9428    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

luki_duration_interaction <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = luki_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_duration_interaction)

# summary(luki_duration_interaction)
# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -6693  13401  13428 
#
# Random effects:
#           Variance Std.Dev
# 1|species   3618.2   60.15
# 1|year       806.1   28.39
# residual    5792.7   76.11
#
# Fixed effects:
#                    Value Std.Error  Zscore Pvalue    
# (Intercept)     205.3713   11.6542 17.6221 <2e-16 ***
# temp_z          -13.3416    9.1796 -1.4534 0.1461    
# precip_z         -1.1088    9.2058 -0.1204 0.9041    
# temp_z:precip_z -22.3717   18.2647 -1.2249 0.2206    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



##YANGAMBI MODELS


yangambi_full_data <-
  readRDS(
    "PhenoDRC.rds"
  )

# 4. RAW FRUITING DATA FILTERING

yangambi_fruiting_raw <-
  yangambi_full_data %>%
  
  dplyr::filter(
    phenophase == "fruit",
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


yangambi_fruiting_raw <-
  yangambi_fruiting_raw %>%
  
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


yangambi_fruiting_raw <-
  yangambi_fruiting_raw %>%
  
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


yangambi_fruiting_raw <-
  yangambi_fruiting_raw %>%
  
  dplyr::filter(
    coord_type == "site"
  ) %>%
  
  dplyr::select(
    -coord_type
  )



# 8. EXTRACT YANGAMBI


yangambi_fruiting_1938_1956 <-
  yangambi_fruiting_raw %>%
  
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
    yangambi_fruiting_1938_1956
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    yangambi_fruiting_1938_1956$species
  ),
  "\n"
)

cat(
  "Years:",
  min(
    yangambi_fruiting_1938_1956$year
  ),
  "-",
  max(
    yangambi_fruiting_1938_1956$year
  ),
  "\n"
)

print(
  table(
    yangambi_fruiting_1938_1956$year
  )
)



# 10. SAVE RAW YANGAMBI STUDY-PERIOD DATA


write.csv(
  yangambi_fruiting_1938_1956,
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


yangambi_fruiting_1938_1956 <-
  yangambi_fruiting_1938_1956 %>%
  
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
  yangambi_fruiting_1938_1956 %>%
  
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



yangambi_phenology_all_species <-
  yangambi_fruiting_1938_1956 %>%
  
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
  yangambi_phenology_all_species %>%
  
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
    yangambi_phenology_all_species
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    yangambi_phenology_all_species$species
  ),
  "\n"
)

cat(
  "Years:",
  dplyr::n_distinct(
    yangambi_phenology_all_species$year
  ),
  "\n"
)



# 25. SAVE FINAL PHENOLOGY


write.csv(
  yangambi_phenology_all_species,
  file =
    "Yangambi_fruiting_phenology_ALL_species.csv",
  row.names = FALSE
)


# 26. PHENOLOGY SANITY CHECK


cat("\n============================================================\n")
cat("YANGAMBI PHENOLOGY SANITY CHECK\n")
cat("============================================================\n")

cat(
  "Onset numeric:",
  is.numeric(
    yangambi_phenology_all_species$onset_doy
  ),
  "\n"
)

cat(
  "Onset range:",
  paste(
    range(
      yangambi_phenology_all_species$onset_doy,
      na.rm = TRUE
    ),
    collapse = " - "
  ),
  "\n"
)

cat(
  "Onset <1:",
  sum(
    yangambi_phenology_all_species$onset_doy < 1,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "Onset >365:",
  sum(
    yangambi_phenology_all_species$onset_doy > 365,
    na.rm = TRUE
  ),
  "\n"
)



# 27. CREATE CLEAN SPECIES LIST


yangambi_sp_list <-
  yangambi_phenology_all_species %>%
  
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
  
  dplyr::filter(
    species !=
      "Scottellia_klaineana"
  ) %>%
  
  as.data.frame()


rownames(
  yangambi_sp_list
) <- NULL



# 28. REMOVE KNOWN UNMATCHED TAXA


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



# 29. ENSURE ONE RECORD PER SPECIES


yangambi_sp_list <-
  yangambi_sp_list %>%
  
  dplyr::distinct(
    species,
    .keep_all = TRUE
  )



# 30. LOAD V.PHYLOMAKER DATA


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



# 31. BUILD INITIAL YANGAMBI PHYLOGENY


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



# 32. CHECK TAXA ABSENT FROM TREE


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

print(
  yangambi_species_not_in_tree
)



# 33. REMOVE FINAL UNMATCHED TAXA


yangambi_taxa_not_in_tree_final <- c(
  "Bosquiea_angolensis",
  "Majidra_multijuga"
)


yangambi_sp_list <-
  yangambi_sp_list %>%
  
  dplyr::filter(
    !species %in%
      yangambi_taxa_not_in_tree_final
  )



# 34. REBUILD FINAL PHYLOGENY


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



# 35. FINAL PHYLOGENY CHECK


yangambi_species_absent_final <-
  setdiff(
    yangambi_sp_list$species,
    yangambi_phy$tip.label
  )


cat("\n============================================================\n")
cat("FINAL YANGAMBI PHYLOGENY\n")
cat("============================================================\n")

cat(
  "Tree tips:",
  length(
    yangambi_phy$tip.label
  ),
  "\n"
)

cat(
  "Species absent:",
  length(
    yangambi_species_absent_final
  ),
  "\n"
)

print(
  yangambi_species_absent_final
)



# 36. MATCH PHENOLOGY TO PHYLOGENY


yangambi_phenology_all_species <-
  yangambi_phenology_all_species %>%
  
  dplyr::mutate(
    
    species_tree =
      as.character(
        species
      )
  ) %>%
  
  dplyr::filter(
    species_tree %in%
      yangambi_phy$tip.label
  )



# 37. FINAL YANGAMBI SPECIES COUNT


cat("\n============================================================\n")
cat("YANGAMBI FINAL PHYLOGENETIC DATASET\n")
cat("============================================================\n")

cat(
  "Species:",
  dplyr::n_distinct(
    yangambi_phenology_all_species$species_tree
  ),
  "\n"
)

cat(
  "Rows:",
  nrow(
    yangambi_phenology_all_species
  ),
  "\n"
)



# 38. SAVE YANGAMBI TREE


ape::write.tree(
  yangambi_phy,
  file =
    "Yangambi_phylogenetic_tree_ALL_species.newick"
)


write.csv(
  yangambi_sp_list,
  file =
    "Yangambi_cleaned_species_list_ALL_species.csv",
  row.names = FALSE
)



# 39. PHYLOGENETIC COVARIANCE MATRIX


yangambi_phy_cov <-
  ape::vcv(
    yangambi_phy,
    corr = TRUE
  )



# 40. CHECK COVARIANCE MATRIX


cat("\n============================================================\n")
cat("YANGAMBI PHYLOGENETIC COVARIANCE MATRIX\n")
cat("============================================================\n")

cat(
  "Dimensions:",
  nrow(
    yangambi_phy_cov
  ),
  "x",
  ncol(
    yangambi_phy_cov
  ),
  "\n"
)

cat(
  "Symmetric:",
  isTRUE(
    all.equal(
      yangambi_phy_cov,
      t(yangambi_phy_cov)
    )
  ),
  "\n"
)

cat(
  "Names match tree:",
  identical(
    rownames(yangambi_phy_cov),
    yangambi_phy$tip.label
  ),
  "\n"
)


write.csv(
  yangambi_phy_cov,
  file =
    "Yangambi_phylogenetic_covariance_ALL_species.csv",
  row.names = TRUE
)

saveRDS(
  yangambi_phy_cov,
  file =
    "Yangambi_phylogenetic_covariance_ALL_species.rds"
)



# 41. BLOMBERG'S K — ONSET


yangambi_trait_onset_df <-
  yangambi_phenology_all_species %>%
  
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


yangambi_trait_onset <-
  yangambi_trait_onset_df$trait_value

names(
  yangambi_trait_onset
) <-
  yangambi_trait_onset_df$species_tree



# 42. BLOMBERG'S K — END


yangambi_trait_end_df <-
  yangambi_phenology_all_species %>%
  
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


yangambi_trait_end <-
  yangambi_trait_end_df$trait_value

names(
  yangambi_trait_end
) <-
  yangambi_trait_end_df$species_tree



# 43. BLOMBERG'S K — DURATION


yangambi_trait_duration_df <-
  yangambi_phenology_all_species %>%
  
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


yangambi_trait_duration <-
  yangambi_trait_duration_df$trait_value

names(
  yangambi_trait_duration
) <-
  yangambi_trait_duration_df$species_tree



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



#Trait  Blomberg_K   P_value
#1    Fruiting onset 0.037548044 0.2742743
#2      Fruiting end 0.006025136 0.9309309
#3 Fruiting duration 0.019973594 0.5015015

write.csv(
  yangambi_K_results,
  file =
    "Yangambi_Blomberg_K_ALL_species.csv",
  row.names = FALSE
)



# 48. PREPARE YANGAMBI PGLMM DATA


yangambi_pglmm_data <-
  yangambi_phenology_all_species %>%
  
  dplyr::mutate(
    species_tree =
      as.character(
        species_tree
      )
  ) %>%
  
  dplyr::filter(
    species_tree %in%
      yangambi_phy$tip.label
  )



# 49. MODEL-SPECIFIC COVARIANCE MATRIX


yangambi_model_species <-
  unique(
    yangambi_pglmm_data$species_tree
  )


yangambi_phy_cov_model <-
  yangambi_phy_cov[
    yangambi_model_species,
    yangambi_model_species,
    drop = FALSE
  ]



# 50. CHECK PGLMM DATA


cat("\n============================================================\n")
cat("YANGAMBI PGLMM DATA\n")
cat("============================================================\n")

cat(
  "Rows:",
  nrow(
    yangambi_pglmm_data
  ),
  "\n"
)

cat(
  "Species:",
  dplyr::n_distinct(
    yangambi_pglmm_data$species_tree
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
  "Covariance dimensions:",
  nrow(
    yangambi_phy_cov_model
  ),
  "x",
  ncol(
    yangambi_phy_cov_model
  ),
  "\n"
)


##MODELS TESTING IN YANGAMBI

# Yangambi – Fruiting onset


yangambi_onset_temp_precip_mode <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_pglmm_data,
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(yangambi_onset_temp_precip_mode)
nobs(yangambi_onset_temp_precip_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -24669  49351  49388 
#
# Random effects:
#              Variance  Std.Dev
# 1|species   1.201e+03   34.653
# 1|species__ 7.059e+01    8.402
# 1|year      4.454e+07 6673.688
# residual    4.056e+03   63.688
#
# Fixed effects:
#                 Value  Std.Error  Zscore Pvalue
# (Intercept)   98.09336 1572.11863  0.0624 0.9502
# temp_z        -8.49033 1449.26010 -0.0059 0.9953
# precip_z       0.53672 1561.93818  0.0003 0.9997


yangambi_onset_temp_precip_interaction_mode <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_pglmm_data,
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(yangambi_onset_temp_precip_interaction_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -24670  49356  49398 
#
# Random effects:
#              Variance  Std.Dev
# 1|species   1.202e+03   34.673
# 1|species__ 7.045e+01    8.393
# 1|year      5.183e+07 7199.334
# residual    4.056e+03   63.685
#
# Fixed effects:
#                    Value Std.Error  Zscore Pvalue
# (Intercept)       98.0634 1696.0032  0.0578 0.9539
# temp_z           -11.5264 1924.7032 -0.0060 0.9952
# precip_z           1.0408 1695.2273  0.0006 0.9995
# temp_z:precip_z    4.8541 1794.9369  0.0027 0.9978



#Yangambi – Fruiting termination


yangambi_end_temp_precip_mode<- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_pglmm_data,
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)


summary(yangambi_end_temp_precip_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -24772  49558  49595 
#
# Random effects:
#             Variance Std.Dev
# 1|species   1269.322  35.628
# 1|species__    8.395   2.897
# 1|year        81.339   9.019
# residual    4584.682  67.710
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 277.74186   3.80561 72.9823 <2e-16 ***
# temp_z       -0.35483   2.25225 -0.1575 0.8748    
# precip_z     -1.92690   2.38779 -0.8070 0.4197    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

yangambi_end_temp_precip_interaction_mode <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_pglmm_data,
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)


summary(yangambi_end_temp_precip_interaction_mode)


# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -24856  49729  49770 
#
# Random effects:
#              Variance  Std.Dev
# 1|species   1.269e+03   35.620
# 1|species__ 1.316e+01    3.628
# 1|year      2.441e+06 1562.471
# residual    4.555e+03   67.488
#
# Fixed effects:
#                   Value Std.Error  Zscore Pvalue
# (Intercept)     277.9020  368.0985  0.7550 0.4503
# temp_z           -2.0227  417.7200 -0.0048 0.9961
# precip_z         -2.2084  367.9167 -0.0060 0.9952
# temp_z:precip_z   3.1972  389.5570  0.0082 0.9935


#Yangambi – Fruiting duration


yangambi_duration_temp_precip_mode <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_pglmm_data,
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(yangambi_duration_temp_precip_mode)


# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -25406  50826  50863 
#
# Random effects:
#              Variance Std.Dev
# 1|species      2983.0   54.62
# 1|species__     126.4   11.24
# 1|year      3832338.8 1957.64
# residual       5460.8   73.90
#
# Fixed effects:
#               Value Std.Error  Zscore Pvalue
# (Intercept) 178.3704  461.2463  0.3867 0.6990
# temp_z        8.7025  425.1226  0.0205 0.9837
# precip_z     -3.4322  458.1750 -0.0075 0.9940


yangambi_duration_temp_precip_interaction_mode <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_pglmm_data,
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  family = "gaussian",
  REML = FALSE,
  optimizer = "bobyqa",
  maxit = 10000,
  reltol = 1e-8
)

summary(yangambi_duration_temp_precip_interaction_mode)

# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -25328  50672  50714 
#
# Random effects:
#             Variance Std.Dev
# 1|species     2984.7   54.63
# 1|species__    116.8   10.81
# 1|year         330.1   18.17
# residual      5491.5   74.10
#
# Fixed effects:
#                   Value Std.Error  Zscore  Pvalue    
# (Intercept)     178.4012    9.8486 18.1143 < 2e-16 ***
# temp_z            9.1949    5.0526  1.8198 0.06879 .
# precip_z         -3.4213    4.4502 -0.7688 0.44201
# temp_z:precip_z  -1.4761    4.7366 -0.3116 0.75531
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


##-------------------------------------------------------------------
# YANGAMBI SENSITIVITY ANALYSIS (#Without species__)

#Yangambi – Fruiting onset


yangambi_onset_additive <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_onset_additive)

# summary(yangambi_onset_additive)
# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -24583  49179  49210 
#
# Random effects:
#           Variance Std.Dev
# 1|species   1467.3   38.30
# 1|year       604.3   24.58
# residual    4087.4   63.93
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 103.85533   6.12177 16.9649 <2e-16 ***
# temp_z       -8.37948   5.44659 -1.5385 0.1239    
# precip_z      0.60131   5.85437  0.1027 0.9182    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

yangambi_onset_interaction <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_onset_interaction)

# summary(yangambi_onset_interaction)
# Linear mixed model fit by maximum likelihood
#
# Call:
# onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -24583  49180  49217 
#
# Random effects:
#           Variance Std.Dev
# 1|species   1481.8   38.49
# 1|year       577.8   24.04
# residual    4083.7   63.90
#
# Fixed effects:
#                    Value Std.Error  Zscore  Pvalue    
# (Intercept)     103.8325    6.0031 17.2964 < 2e-16 ***
# temp_z          -11.2581    6.5369 -1.7222 0.08503 .  
# precip_z          1.0473    5.7580  0.1819 0.85567    
# temp_z:precip_z   4.6526    6.1110  0.7614 0.44644    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# 2.2 Yangambi – Fruiting termination


yangambi_end_additive <- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_end_additive)

# summary(yangambi_end_additive)
# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -24772  49557  49588 
#
# Random effects:
#           Variance Std.Dev
# 1|species  1315.82  36.274
# 1|year       83.12   9.117
# residual   4582.43  67.694
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 276.16876   2.89708 95.3266 <2e-16 ***
# temp_z       -0.35863   2.27095 -0.1579 0.8745    
# precip_z     -1.94297   2.40826 -0.8068 0.4198    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

yangambi_end_interaction <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_end_interaction)

# summary(yangambi_end_interaction)
# Linear mixed model fit by maximum likelihood
#
# Call:
# end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -24772  49558  49594 
#
# Random effects:
#           Variance Std.Dev
# 1|species  1304.70  36.121
# 1|year       74.72   8.644
# residual   4586.70  67.725
#
# Fixed effects:
#                    Value Std.Error  Zscore Pvalue    
# (Intercept)     276.1688    2.8120 98.2099 <2e-16 ***
# temp_z           -1.7421    2.6273 -0.6631 0.5073    
# precip_z         -1.7958    2.3129 -0.7764  0.4375    
# temp_z:precip_z   2.3166    2.4827  0.9331  0.3508    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# 2.3 Yangambi – Fruiting duration


yangambi_duration_additive <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_duration_additive)

# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -25335  50682  50714 
#
# Random effects:
#          Variance Std.Dev
# 1|species   3484.5   59.03
# 1|year       302.7   17.40
# residual    5494.5   74.12
#
# Fixed effects:
#               Value Std.Error  Zscore  Pvalue    
# (Intercept) 168.4135    4.9784 33.8291 < 2e-16 ***
# temp_z        8.2352    3.9792  2.0696 0.03849 *  
# precip_z     -3.3190    4.2601 -0.7791 0.43593    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

yangambi_duration_interaction <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_pglmm_data,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_duration_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:
# duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -25335  50684  50721 
#
# Random effects:
#          Variance Std.Dev
# 1|species   3482.9   59.02
# 1|year       302.6   17.39
# residual    5494.6   74.13
#
# Fixed effects:
#                   Value Std.Error  Zscore  Pvalue    
# (Intercept)     168.4361    4.9778 33.8378 < 2e-16 ***
# temp_z            9.0686    4.8539  1.8683 0.06172 .  
# precip_z         -3.4294    4.2752 -0.8022 0.42245    
# temp_z:precip_z  -1.3648    4.5521 -0.2998 0.76431    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
