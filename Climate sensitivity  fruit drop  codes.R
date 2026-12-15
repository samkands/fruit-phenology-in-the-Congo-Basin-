

##Load the data directly, without applying the filtering procedures or joining climate (Ready for analysis)
luki_fruit_drop <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruit drop phenology\\luki_drop.csv")
yanagmbi_fruit_drop <- read.csv ("E:\\PAPER 1\\Paper 2. Fruiting phenology in the Congo Basin\\Fruit drop phenology\\yangambi_drop.csv")


# LUKI FOREST FRUITING PHENOLOGY ANALYSIS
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

# CLIMATE SENSITIVITY LUKI

luki_drop <- luki_drop %>%
  mutate(
    temp_z   = as.numeric(scale(mean_temp)),
    precip_z = as.numeric(scale(total_precip))
  )


#Best models Luki

summary(luki_onset_additive)
summary(luki_end_additive)
summary(luki_duration_additive)


summary(yangambi_onset_temp_precip_mode)
summary(yangambi_end_additive)
summary(yangambi_duration_temp_precip_mode)


nobs(luki_duration_additive,luki_end_additive,luki_onset_additive)

# Luki – fruit drop onset


luki_onset_temp_precip_mode <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_drop,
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
# Call:onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -5453  10921  10946 
#
# Random effects:
#              Variance Std.Dev
# 1|species    1.945e+03   44.10
# 1|species__  2.629e+02   16.21
# 1|year       4.346e+07 6592.61
# residual     5.344e+03   73.10
#
# Fixed effects:
#                 Value Std.Error  Zscore Pvalue
# (Intercept)  103.9156 1988.1697  0.0523 0.9583
# temp_z        20.3486 2023.5524  0.0101 0.9920
# precip_z      -3.6293 2056.0198 -0.0018 0.9986



luki_onset_temp_precip_interaction_mode <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_drop,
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

# Call:
# onset_doy ~ temp_z * precip_z

# logLik    AIC    BIC
# -5400   10815  10845

# Random effects:
#             Variance Std.Dev
# 1|species     1987.0   44.58
# 1|species__    225.4   15.01
# 1|year         851.5   29.18
# residual      5417.2   73.60

# Fixed effects:
#                   Value Std.Error  Zscore    Pvalue
# (Intercept)     99.3657   14.3737  6.9130 4.745e-12 ***
# temp_z          21.2003    9.4012  2.2551   0.02413 *
# precip_z        -3.2823    9.4598 -0.3470   0.72861
# temp_z:precip_z 15.3752   18.5711  0.8279   0.40772

# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Luki – drop termination


luki_end_temp_precip_mode <- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_drop,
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
# Call:end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -5518  11049  11075 
#
# Random effects:
#              Variance  Std.Dev
# 1|species    3.925e+03    62.65
# 1|species__  8.347e+02    28.89
# 1|year      1.495e+08 12227.65
# residual    5.607e+03    74.88
#
# Fixed effects:
#                 Value Std.Error  Zscore Pvalue
# (Intercept)   249.1784 3687.5537  0.0676  0.9461
# temp_z          7.5649 3753.1878  0.0020  0.9984
# precip_z       -6.2015 3813.4069 -0.0016  0.9987

luki_end_temp_precip_interaction_mode <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_drop,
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

# Call:
# end_doy ~ temp_z * precip_z

# logLik    AIC    BIC
# -5518   11052  11082

# Random effects:
#              Variance  Std.Dev
# 1|species    3.937e+03    62.75
# 1|species__  8.717e+02    29.53
# 1|year       1.626e+08 12752.49
# residual     5.599e+03    74.82

# Fixed effects:
#                      Value  Std.Error  Zscore Pvalue
# (Intercept)      248.97662 4490.93225  0.0554 0.9558
# temp_z             7.58897 3947.32869  0.0019 0.9985
# precip_z          -6.18646 3981.47408 -0.0016 0.9988
# temp_z:precip_z    0.45475 7810.43396  0.0001 1.0000


# Luki – drop duration


luki_duration_temp_precip_mode <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_drop,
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

# Call:
# duration_doy ~ temp_z + precip_z

# logLik    AIC    BIC
# -5551   11116  11142

# Random effects:
#             Variance Std.Dev
# 1|species     2927.1   54.10
# 1|species__    225.7   15.02
# 1|year         501.0   22.38
# residual      7578.1   87.05

# Fixed effects:
#                Value Std.Error  Zscore Pvalue
# (Intercept) 147.8395   12.5493 11.7807 <2e-16 ***
# temp_z      -12.1975    7.5135 -1.6234 0.1045
# precip_z     -2.7720    7.6023 -0.3646 0.7154

# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

luki_duration_temp_precip_interaction_mode <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = luki_drop,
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

# Call:
# duration_doy ~ temp_z * precip_z

# logLik    AIC    BIC
# -5551   11117  11147

# Random effects:
#             Variance Std.Dev
# 1|species     2888.9   53.75
# 1|species__    231.2   15.21
# 1|year         437.2   20.91
# residual      7587.4   87.11

# Fixed effects:
#                    Value Std.Error  Zscore  Pvalue
# (Intercept)     151.8093   13.0331 11.6480 < 2e-16 ***
# temp_z          -13.1003    7.1690 -1.8274 0.06765 .
# precip_z         -3.0763    7.1900 -0.4279 0.66876
# temp_z:precip_z -13.5008   14.1302 -0.9555 0.33935

# Signif. codes:
# 0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



#LUKI SENSITIVITY ANALYSIS


# Luki – fruit drop onset


luki_onset_additive <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = luki_drop,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_onset_additive)

# Linear mixed model fit by maximum likelihood
#
# Call:onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -5401  10815  10837 
#
# Random effects:
#           Variance Std.Dev
# 1|species   2528.8   50.29
# 1|year       863.5   29.39
# residual    5414.8   73.59
#
# Fixed effects:
#                Value Std.Error  Zscore  Pvalue    
# (Intercept) 104.6393   10.3397 10.1202 < 2e-16 ***
# temp_z       20.1654    9.3796  2.1499 0.03156 *  
# precip_z     -3.6877    9.5116 -0.3877  0.69823    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1



luki_onset_interaction <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = luki_drop,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_onset_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -5401  10816  10842 
#
# Random effects:
#           Variance Std.Dev
# 1|species   2538.1   50.38
# 1|year       840.5   28.99
# residual    5409.9   73.55
#
# Fixed effects:
#                    Value Std.Error  Zscore  Pvalue    
# (Intercept)     100.1078   11.5888  8.6383 < 2e-16 ***
# temp_z           21.1914    9.3445  2.2678 0.02334 *  
# precip_z         -3.3289    9.4025 -0.3540 0.72330    
# temp_z:precip_z  15.4394   18.4587  0.8364 0.40291    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1


# 1.2 Luki – fruit drop termination


luki_end_additive <- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = luki_drop,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_end_additive)

# Linear mixed model fit by maximum likelihood
#
# Call:end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -5456  10923  10946 
#
# Random effects:
#           Variance Std.Dev
# 1|species   6063.1   77.87
# 1|year       200.1   14.15
# residual    5665.4   75.27
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 249.8592    8.7418 28.5821 <2e-16 ***
# temp_z        7.2422    5.0805  1.4255 0.1540    
# precip_z     -6.3721    5.1262 -1.2430  0.2139    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1


luki_end_interaction <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = luki_drop,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_end_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -5456  10925  10951 
#
# Random effects:
#           Variance Std.Dev
# 1|species   6055.2   77.81
# 1|year       199.8   14.14
# residual    5666.4   75.28
#
# Fixed effects:
#                     Value Std.Error  Zscore Pvalue    
# (Intercept)     249.70817   9.19820 27.1475 <2e-16 ***
# temp_z            7.28082   5.12846  1.4197 0.1557    
# precip_z         -6.36089   5.12839 -1.2403 0.2149    
# temp_z:precip_z   0.53969  10.08983  0.0535 0.9573    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1


# 1.3 Luki – drop duration


luki_duration_additive <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = luki_drop,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_duration_additive)
# Linear mixed model fit by maximum likelihood
#
# Call:duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -5552  11116  11138 
#
# Random effects:
#          Variance Std.Dev
# 1|species   3425.1   58.52
# 1|year       450.9   21.23
# residual    7594.6   87.15
#
# Fixed effects:
#               Value Std.Error  Zscore  Pvalue    
# (Intercept) 147.2999    8.9302 16.4946 < 2e-16 ***
# temp_z      -12.1189    7.1935 -1.6847 0.09205 .
# precip_z     -2.8378    7.2759 -0.3900 0.69651    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



luki_duration_interaction <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = luki_drop,
  family = "gaussian",
  cov_ranef = list(
    species = luki_phy_cov_model
  ),
  REML = FALSE
)

summary(luki_duration_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -5551  11117  11143 
#
# Random effects:
#          Variance Std.Dev
# 1|species   3356.4   57.93
# 1|year       408.2   20.20
# residual    7610.9   87.24
#
# Fixed effects:
#                   Value Std.Error  Zscore  Pvalue    
# (Intercept)     151.2408    9.5442 15.8464 < 2e-16 ***
# temp_z          -13.0020    6.9745 -1.8642 0.06229 .  
# precip_z         -3.1394    6.9928 -0.4489 0.65347    
# temp_z:precip_z -13.1971   13.7438 -0.9602 0.33694    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



##YANGAMBI


# YANGAMBI MODELS

yangambi_drop <- yangambi_drop %>%
  mutate(
    temp_z   = as.numeric(scale(mean_temp)),
    precip_z = as.numeric(scale(total_precip))
  )

#Yangambi best models

summary(yangambi_onset_temp_precip_mode)
summary(yangambi_end_additive)
summary(yangambi_duration_temp_precip_mode)

nobs (yangambi_onset_temp_precip_mode,yangambi_end_additive,yangambi_duration_temp_precip_mode)

# Yangambi – fruit drop onset


yangambi_onset_temp_precip_mode <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_drop,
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


# Linear mixed model fit by maximum likelihood
#
# Call:onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -10305  20625  20655 
#
# Random effects:
#             Variance Std.Dev
# 1|species     2043.2   45.20
# 1|species__    179.6   13.40
# 1|year         234.1   15.30
# residual      5191.6   72.05
#
# Fixed effects:
#                 Value Std.Error  Zscore Pvalue    
# (Intercept) 139.67937  10.81677 12.9132 <2e-16 ***
# temp_z       -1.64624   3.64049 -0.4522 0.6511    
# precip_z      0.30015   4.17709  0.0719 0.9427    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1


yangambi_onset_temp_precip_interaction_mode <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_drop,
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
# Call:onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -10305  20626  20661 
#
# Random effects:
#             Variance Std.Dev
# 1|species     2036.5   45.13
# 1|species__    160.1   12.65
# 1|year         195.9   14.00
# residual      5215.4   72.22
#
# Fixed effects:
#                     Value Std.Error  Zscore Pvalue    
# (Intercept)     139.55214  10.28099 13.5738 <2e-16 ***
# temp_z           -2.47585   4.16571 -0.5943 0.5523    
# precip_z          0.20231   3.90578  0.0518 0.9587    
# temp_z:precip_z   1.43881   3.93401  0.3657 0.7146    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1



# Yangambi – fruit drop termination


yangambi_end_temp_precip_mode<- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_drop,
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
# Call:end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -10225  20465  20495 
#
# Random effects:
#              Variance  Std.Dev
# 1|species    2.043e+03 45.19462
# 1|species__ 6.259e-03  0.07911
# 1|year      8.920e+01  9.44476
# residual    4.877e+03 69.83295
#
# Fixed effects:
#                Value Std.Error  Zscore    Pvalue    
# (Intercept) 257.0562    3.8201 67.2909 < 2.2e-16 ***
# temp_z       -7.9449    2.6323 -3.0182  0.002543 ** 
# precip_z     -2.8387    2.9240 -0.9709  0.331622    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

yangambi_end_temp_precip_interaction_mode <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_drop,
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
# Call:end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -10225  20465  20500 
#
# Random effects:
#              Variance Std.Dev
# 1|species    2.041e+03  45.182
# 1|species__  1.691e-04   0.013
# 1|year      8.194e+01   9.052
# residual    4.875e+03  69.824
#
# Fixed effects:
#                    Value Std.Error  Zscore    Pvalue    
# (Intercept)     257.2130    3.7654 68.3105 < 2.2e-16 ***
# temp_z           -9.9186    3.0659 -3.2351  0.001216 ** 
# precip_z         -3.0755    2.8555 -1.0770  0.281462    
# temp_z:precip_z   3.4372    2.8911  1.1889  0.234488    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# Yangambi – fruit drop duration


yangambi_duration_temp_precip_mode <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_drop,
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
# Call:duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -10412  20839  20869 
#
# Random effects:
#             Variance Std.Dev
# 1|species     2609.6   51.08
# 1|species__    120.8   10.99
# 1|year         108.8   10.43
# residual      5868.0   76.60
#
# Fixed effects:
#                Value Std.Error  Zscore  Pvalue    
# (Intercept) 117.7108    9.2334 12.7484 < 2e-16 ***
# temp_z       -6.5430    2.9023 -2.2544 0.02417 *  
# precip_z     -3.1525    3.2263 -0.9771 0.32850    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1

yangambi_duration_temp_precip_interaction_mode <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species__) +
    (1 | year),
  data = yangambi_drop,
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
# Call:duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -10412  20840  20875 
#
# Random effects:
#             Variance Std.Dev
# 1|species     2612.4   51.11
# 1|species__    121.8   11.03
# 1|year         103.4   10.17
# residual      5866.6   76.59
#
# Fixed effects:
#                    Value Std.Error  Zscore  Pvalue    
# (Intercept)     117.8407    9.2432 12.7489 < 2e-16 ***
# temp_z           -7.8021    3.4165 -2.2836 0.02239 *  
# precip_z         -3.3095    3.1838 -1.0395 0.29858    
# temp_z:precip_z   2.1546    3.2217  0.6688 0.50365    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.1 ‘.’ 0.1 ‘ ’ 1



# SENSITIVITY ANALYSIS
# Species-level random effect without species__

#YANGAMBI SENSITIVITY ANALYSIS

# Yangambi – drop onset


yangambi_onset_additive <- pglmm(
  onset_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_drop,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_onset_additive)

# Linear mixed model fit by maximum likelihood
#
# Call:onset_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -10310  20632  20658 
#
# Random effects:
#          Variance Std.Dev
# 1|species   2650.0   51.48
# 1|year       193.6   13.91
# residual    5206.6   72.16
#
# Fixed effects:
#                Value Std.Error  Zscore Pvalue    
# (Intercept) 143.51358   4.74489 30.2459 <2e-16 ***
# temp_z       -1.59409   3.40182 -0.4686 0.6394    
# precip_z      0.15153   3.87946  0.0391 0.9688    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

yangambi_onset_interaction <- pglmm(
  onset_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_drop,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_onset_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:onset_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -10310  20634  20664 
#
# Random effects:
#          Variance Std.Dev
# 1|species   2649.4   51.47
# 1|year       193.5   13.91
# residual    5206.5   72.16
#
# Fixed effects:
#                    Value Std.Error  Zscore Pvalue    
# (Intercept)     143.58862   4.74981 30.2304 <2e-16 ***
# temp_z           -2.38759   4.14633 -0.5758 0.5647    
# precip_z          0.06459   3.88774  0.0166  0.9867    
# temp_z:precip_z   1.31080   3.91631  0.3347  0.7378    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



# Yangambi – drop termination


yangambi_end_additive <- pglmm(
  end_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_drop,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_end_additive)
# Linear mixed model fit by maximum likelihood
#
# Call:end_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -10225  20463  20489 
#
# Random effects:
#          Variance Std.Dev
# 1|species  2025.68  45.008
# 1|year       94.65   9.729
# residual   4880.49  69.861
#
# Fixed effects:
#               Value Std.Error  Zscore  Pvalue    
# (Intercept) 257.0670    3.8549 66.6865 < 2e-16 ***
# temp_z       -7.9509    2.6763 -2.9708 0.00297 ** 
# precip_z     -2.8475    2.9798  -0.9556  0.33928    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1



yangambi_end_interaction <- pglmm(
  end_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_drop,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_end_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:end_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -10225  20463  20494 
#
# Random effects:
#          Variance Std.Dev
# 1|species  2055.17  45.334
# 1|year       80.84   8.991
# residual   4871.16  69.794
#
# Fixed effects:
#                   Value Std.Error  Zscore    Pvalue    
# (Intercept)     257.1994    3.7614 68.3780 < 2.2e-16 ***
# temp_z           -9.9119    3.0533 -3.2463  0.001169 ** 
# precip_z         -3.0739    2.8434 -1.0811  0.279669    
# temp_z:precip_z   3.4310    2.8790  1.1917  0.233370    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


# Yangambi – drop duration


yangambi_duration_additive <- pglmm(
  duration_doy ~ temp_z + precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_drop,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_duration_additive)

# Linear mixed model fit by maximum likelihood
#
# Call:duration_doy ~ temp_z + precip_z
#
# logLik    AIC    BIC 
# -10415  20841  20867 
#
# Random effects:
#          Variance Std.Dev
# 1|species   3057.8    55.3
# 1|year       108.1    10.4
# residual    5867.5    76.6
#
# Fixed effects:
#               Value Std.Error  Zscore Pvalue    
# (Intercept) 113.5891    4.3885 25.8834 <2e-16 ***
# temp_z       -6.5582    2.8973 -2.2636 0.0236 *  
# precip_z     -3.1298    3.2195 -0.9721 0.3310    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


yangambi_duration_interaction <- pglmm(
  duration_doy ~ temp_z * precip_z +
    (1 | species) +
    (1 | year),
  data = yangambi_drop,
  family = "gaussian",
  cov_ranef = list(
    species = yangambi_phy_cov_model
  ),
  REML = FALSE
)

summary(yangambi_duration_interaction)

# Linear mixed model fit by maximum likelihood
#
# Call:duration_doy ~ temp_z * precip_z
#
# logLik    AIC    BIC 
# -10414  20843  20873 
#
# Random effects:
#          Variance Std.Dev
# 1|species  3017.82  54.935
# 1|year       95.38   9.767
# residual   5882.90  76.700
#
# Fixed effects:
#                   Value Std.Error  Zscore  Pvalue    
# (Intercept)     113.8522    4.2942 26.5132 < 2e-16 ***
# temp_z           -7.8832    3.3371 -2.3623 0.01816 *  
# precip_z         -3.2786    3.1079 -1.0549 0.29146    
# temp_z:precip_z   2.2446    3.1467  0.7133 0.47565    
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1