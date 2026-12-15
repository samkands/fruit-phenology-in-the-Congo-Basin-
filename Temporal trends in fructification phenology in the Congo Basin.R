

##Load the data directly, without applying the filtering procedures or joining climate (Ready for analysis)
luki_fruiting <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruiting phenology\\yangambi_pglmm_data.csv")
yanagmbi_fruiting <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruiting phenology\\luki_pglmm_data.csv")


# LUKI FOREST FRUITING PHENOLOGY ANALYSIS

#
# Study period: 1947–1957

#WORKING DIRECTORY


setwd("E:/PAPER 1")



#REQUIRED PACKAGES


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



#LOAD RAW PHENOLOGY DATA


luki_full_data <- readRDS(
  "PhenoDRC.rds"
)

cat(
  "Total rows in raw dataset:",
  nrow(luki_full_data),
  "\n"
)



#RAW FRUITING DATA FILTERING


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



#TAXONOMIC AND SPATIAL CLEANING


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



#CHECK CLEANED RAW DATA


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



#RENAME SPECIES AND MAKE TREE-SAFE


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



#KEEP SITE-LEVEL RECORDS


luki_fruiting_raw <- luki_fruiting_raw %>%
  
  dplyr::filter(
    coord_type == "site"
  ) %>%
  
  dplyr::select(
    -coord_type
  )



#SAVE CLEANED FRUITING DATA


write.csv(
  luki_fruiting_raw,
  file =
    "fruiting_data_cleaned.csv",
  row.names = FALSE
)



#  EXTRACT LUKI

luki_fruiting_1947_1957 <- luki_fruiting_raw %>%
  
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



#  SAVE RAW LUKI STUDY-PERIOD DATA


write.csv(
  luki_fruiting_1947_1957,
  file =
    "Luki_fruiting_1947_1957_raw.csv",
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



#  CREATE CRU TS TIME INDEX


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



#  SELECT LUKI CLIMATE MONTHS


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



#  EXTRACT MONTHLY CLIMATE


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



#  ANNUAL CLIMATE SUMMARY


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



#  RETURN TO PAPER 1


setwd("E:/PAPER 1")



#  CHECK SPECIES-YEAR OBSERVATIONS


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



# SPECIES TEMPORAL COVERAGE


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



#  KEEP ALL SPECIES


cat(
  "\nIMPORTANT: NO MINIMUM NUMBER OF YEARS IS APPLIED.\n"
)

cat(
  "All species remain in the analysis.\n"
)


#  CALCULATE ANNUAL PHENOLOGY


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



#  CHECK FINAL LUKI PHENOLOGY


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



#  SAVE FINAL PHENOLOGY DATA


write.csv(
  luki_phenology_all_species,
  file =
    "Luki_fruiting_phenology_ALL_species.csv",
  row.names = FALSE
)



#  PHENOLOGY SANITY CHECKS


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



#  CREATE SPECIES LIST FOR PHYLOGENY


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



#  LOAD V.PHYLOMAKER DATA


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



#  CHECK LUKI PHYLOGENY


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



#  REMOVE ONLY SPECIES ABSENT FROM PHYLOGENY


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



# FINAL LUKI SPECIES COUNT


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



#  SAVE FINAL TREE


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



#  CREATE PHYLOGENETIC COVARIANCE MATRIX


luki_phy_cov <-
  ape::vcv(
    luki_phy,
    corr = TRUE
  )



#  CHECK COVARIANCE MATRIX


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



#  BLOMBERG'S K — ONSET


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



#  BLOMBERG'S K — END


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



#  BLOMBERG'S K — DURATION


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



#  ALIGN TRAITS TO PHYLOGENY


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



# PREPARE LUKI PGLMM DATA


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



#  MODEL-SPECIFIC COVARIANCE MATRIX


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



#  CHECK PGLMM DATA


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


# LUKI ONSET PGLMM — REML


luki_trend_onset_REML <-
  phyr::pglmm(
    
    onset_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      luki_pglmm_data,
    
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

# Linear mixed model fit by restricted maximum likelihood
#
# Call:
# onset_doy ~ year_c
#
# logLik    AIC    BIC
# -6540    13095  13122
#
# Random effects:
#                       Variance Std.Dev
# 1|species              898.8843 29.9814
# 1|species__             55.8255  7.4716
# 0 + year_c|species       2.5990  1.6121
# 0 + year_c|species__     0.5453  0.7385
# residual               5024.5857 70.8843
#
# Fixed effects:
#                 Value Std.Error  Zscore    Pvalue
# (Intercept) 101.23495   6.55107 15.4532 < 2.2e-16 ***
# year_c       -4.66379   0.82569 -5.6483  1.62e-08 ***
#
# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


#  LUKI END PGLMM — REML


luki_trend_end_REML <-
  phyr::pglmm(
    
    end_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      luki_pglmm_data,
    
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

# Linear mixed model fit by restricted maximum likelihood
#
# Call:
# end_doy ~ year_c
#
# logLik    AIC    BIC
# -6950    13915  13942
#
# Random effects:
#                       Variance  Std.Dev
# 1|species            1.398e+06 1182.268
# 1|species__          7.154e+04  267.462
# 0 + year_c|species   5.221e+00    2.285
# 0 + year_c|species__ 5.968e+00    2.443
# residual             4.665e+03   68.298
#
# Fixed effects:
#                Value Std.Error  Zscore    Pvalue
# (Intercept) 312.6427  190.5881  1.6404    0.1009
# year_c       -6.8389    1.5773 -4.3359 1.452e-05 ***
#
# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


#  LUKI DURATION PGLMM — REML


luki_trend_duration_REML <-
  phyr::pglmm(
    
    duration_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      luki_pglmm_data,
    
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


# Linear mixed model fit by restricted maximum likelihood
#
# Call:
# duration_doy ~ year_c
#
# logLik    AIC    BIC
# -6753    13519  13547
#
# Random effects:
#                     Variance Std.Dev
# 1|species            2693.723  51.901
# 1|species__           110.893  10.531
# 0 + year_c|species      7.005   2.647
# 0 + year_c|species__    2.175   1.475
# residual             6816.437  82.562
#
# Fixed effects:
#                Value Std.Error  Zscore  Pvalue
# (Intercept) 214.4981    9.1355 23.4796 < 2e-16 ***
# year_c       -2.0913    1.2118 -1.7258 0.08438 .
#
# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# SAVE LUKI MODELS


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



#  SAVE FINAL LUKI PGLMM DATA


write.csv(
  luki_pglmm_data,
  file =
    "Luki_PGLMM_data_ALL_species.csv",
  row.names = FALSE
)


###YANGAMBI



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



# REMOVE KNOWN UNMATCHED TAXA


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



#  BUILD INITIAL YANGAMBI PHYLOGENY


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



# REMOVE FINAL UNMATCHED TAXA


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



# REBUILD FINAL PHYLOGENY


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



# FINAL PHYLOGENY CHECK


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



# MATCH PHENOLOGY TO PHYLOGENY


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



# FINAL YANGAMBI SPECIES COUNT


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



# SAVE YANGAMBI TREE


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



# PHYLOGENETIC COVARIANCE MATRIX


yangambi_phy_cov <-
  ape::vcv(
    yangambi_phy,
    corr = TRUE
  )



# CHECK COVARIANCE MATRIX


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



# BLOMBERG'S K — ONSET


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



# BLOMBERG'S K — END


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



#BLOMBERG'S K — DURATION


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



# CHECK TRAIT ALIGNMENT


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



# BLOMBERG'S K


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



# BLOMBERG'S K RESULTS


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



# PREPARE YANGAMBI PGLMM DATA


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



# MODEL-SPECIFIC COVARIANCE MATRIX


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



# CHECK PGLMM DATA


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




write.csv(
  yangambi_pglmm_data,
  file =
    "yangambi_pglmm_data.csv",
  row.names = FALSE
)


# YANGAMBI ONSET PGLMM — REML


yangambi_trend_onset_REML <-
  phyr::pglmm(
    
    onset_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      yangambi_pglmm_data,
    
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


# Linear mixed model fit by restricted maximum likelihood
#
# Call:
# onset_doy ~ year_c
#
# logLik    AIC    BIC
# -26269   52551  52588
#
# Random effects:
#                       Variance   Std.Dev
# 1|species            3.513e+04  187.4370
# 1|species__          1.212e+06 1100.9717
# 0 + year_c|species   1.076e+01    3.2797
# 0 + year_c|species__ 8.405e-01    0.9168
# residual             3.607e+03   60.0567
#
# Fixed effects:
#                 Value Std.Error  Zscore    Pvalue
# (Intercept) 128.98360 724.65372  0.1780    0.8587
# year_c       -3.44351   0.81583 -4.2209 2.433e-05 ***
#
# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# YANGAMBI END PGLMM — REML


yangambi_trend_end_REML <-
  phyr::pglmm(
    
    end_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      yangambi_pglmm_data,
    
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


# Linear mixed model fit by restricted maximum likelihood
#
# Call:
# end_doy ~ year_c
#
# logLik    AIC    BIC
# -25484   50982  51019
#
# Random effects:
#                     Variance Std.Dev
# 1|species             1007.95  31.748
# 1|species__            181.54  13.474
# 0 + year_c|species      49.03   7.002
# 0 + year_c|species__   555.85  23.576
# residual              3893.84  62.401
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue
# (Intercept) 302.7363   11.0308 27.4446 <2e-16 ***
# year_c       -4.6001   15.5657 -0.2955 0.7676
#
# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# YANGAMBI DURATION PGLMM — REML


yangambi_trend_duration_REML <-
  phyr::pglmm(
    
    duration_doy ~
      year_c +
      (1 | species__) +
      (0 + year_c | species__),
    
    data =
      yangambi_pglmm_data,
    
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



# Linear mixed model fit by restricted maximum likelihood
#
# Call:
# duration_doy ~ year_c
#
# logLik    AIC    BIC
# -25403   50820  50856
#
# Random effects:
#                      Variance Std.Dev
# 1|species             775.460  27.847
# 1|species__          1031.560  32.118
# 0 + year_c|species     23.878   4.887
# 0 + year_c|species__    5.504   2.346
# residual             5231.861  72.332
#
# Fixed effects:
#                Value Std.Error Zscore    Pvalue
# (Intercept) 173.7539   23.2732 7.4658 8.278e-14 ***
# year_c        1.1591    1.7925 0.6467    0.5178
#
# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# SAVE YANGAMBI MODELS


saveRDS(
  yangambi_trend_onset_REML,
  file =
    "Yangambi_onset_PGLMM_REML_ALL_species.rds"
)

saveRDS(
  yangambi_trend_end_REML,
  file =
    "Yangambi_end_PGLMM_REML_ALL_species.rds"
)

saveRDS(
  yangambi_trend_duration_REML,
  file =
    "Yangambi_duration_PGLMM_REML_ALL_species.rds"
)

