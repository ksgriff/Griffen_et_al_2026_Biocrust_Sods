02_SRP_ANALYSIS_PLAN_V3
================
Keven Griffen
2026-06-23

# Statistical Analysis Plan: SRP Burn Severity Experiment

This is a living document designed to serve as a guide for planned
statistical analysis of the **SRP Burn Severity Project.**

## Data Overview

These data include the following:

1.  **LPI Data from Sods & Controls** (Winter and Spring Data from
    2023-2025)
    - sods have 3 transects of LPI, which includes a “CT” (Crust
      Transfer) transect off-sod
    - controls have 2 transects of LPI
    - **compare only on-sod (2 transects) and control (2 transects) for
      comparative analyses of treatments**
      - compare CT to a randomly selected control transect for that site
2.  **Chlorophyll-a data** (Dec. 2023, Dec. 2024, Spring 2025)
    - First collection of chlorophyll from SODS is Dec. 2024
    - Dec. 2023 is controls and CT (Crust Transfer Transects) only
      - thought behind this was that we weren’t sure how to sample from
        sods without puncturing the weedcloth

## Main Analysis Goals

We want to understand three main questions:

1.  How did our treatments (sod vs no sod) affect biocrust cover across
    burn severity levels and over time?

    - compare COVER
    - compare CHLA

2.  How did our treatments (sod vs no sod) affect annual invasive fuel
    cover across burn severity levels and over time?

3.  Did our sods lead to increased biocrust cover and/or decreased
    invasive annual grass cover in the downslope crust transfer zone by
    the final timepoint?

    - compare COVER
    - compare CHLA

4.  What was the effect of reburning on affected sods and controls?

    - 318/319 High severity burned again in Fall 2024 –\> Wood Fire
    - 318/319 Medium severity (right across the road) did not
    - Compare bsc cover, chlorophyll, and AG cover before and after

## Analysis Outline

1.  Data Exploration
    - Follow the protocol from Zuur et al. (2010) for each data set
2.  **Analysis goal \#1: Did sods increase biocrust cover?**:

Use ordbeta family for beta regression in glmmTMB.

Want to do BOTH total and late successional bsc.

3.  **Analysis Goal \#2: Did sods suppress annual invasive grasses?**

Use ordbeta family for beta regression in glmmTMB.

4.  **Goals 1&2 – visualize with ordinations**

Use NMDS or dbRDA to examine whole-community changes of the ground
surface and vegetative communities. NMDS is my slight preference because
I feel better about adding specific species vectors, but dbRDA offers an
analysis of the impact of specific constraints, which I think is a good
idea.

5.  **Analysis Goal \#3: Did sod effects transfer to the CT?**
    - randomly select one of the two transects on each sod and control
      plot for comparison to the CT
    - THEN:
      - zero-augmented beta or hurdle model with “plot_type” as a
        predictor.
      - run an ANOVA on our selected model
    - three sets of responses:
      - AG percent cover
      - LSBC percent cover
      - chlorophyll data
    - all CT analysis is just for Spring 2025
6.  **Analysis Goal \#4: Analyze the Reburn**
    - Model using a zero-aug beta or hurdle but curtail dataset to just
      the two sites of interest
      - predictors: treatment, reburned (Y/N), time since burn
    - Look at AG, LSBC, Chlorophyll

# 00. Load Packages & Set Directories

``` r
#### Load packages ####
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.2.0     ✔ readr     2.1.5
    ## ✔ forcats   1.0.0     ✔ stringr   1.6.0
    ## ✔ ggplot2   4.0.2     ✔ tibble    3.3.0
    ## ✔ lubridate 1.9.3     ✔ tidyr     1.3.1
    ## ✔ purrr     1.2.0     
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(lubridate)
library(emmeans)
library(terradactyl)
library(vegan)
```

    ## Loading required package: permute
    ## Loading required package: lattice
    ## This is vegan 2.6-6.1

``` r
library(GGally)
```

    ## Registered S3 method overwritten by 'GGally':
    ##   method from   
    ##   +.gg   ggplot2
    ## 
    ## Attaching package: 'GGally'
    ## 
    ## The following object is masked from 'package:emmeans':
    ## 
    ##     pigs

``` r
library(glmmTMB)
library(DHARMa)
```

    ## This is DHARMa 0.4.7. For overview type '?DHARMa'. For recent changes, type news(package = 'DHARMa')

``` r
library(ggord)
library(ggvegan)
library(ggrepel)
library(ggpp)
```

    ## Registered S3 methods overwritten by 'ggpp':
    ##   method                  from   
    ##   heightDetails.titleGrob ggplot2
    ##   widthDetails.titleGrob  ggplot2
    ## 
    ## Attaching package: 'ggpp'
    ## 
    ## The following object is masked from 'package:ggplot2':
    ## 
    ##     annotate

``` r
library(car)
```

    ## Loading required package: carData
    ## 
    ## Attaching package: 'car'
    ## 
    ## The following object is masked from 'package:dplyr':
    ## 
    ##     recode
    ## 
    ## The following object is masked from 'package:purrr':
    ## 
    ##     some

``` r
library(lme4)
```

    ## Loading required package: Matrix
    ## 
    ## Attaching package: 'Matrix'
    ## 
    ## The following objects are masked from 'package:tidyr':
    ## 
    ##     expand, pack, unpack

``` r
library(lmerTest)
```

    ## 
    ## Attaching package: 'lmerTest'
    ## 
    ## The following object is masked from 'package:lme4':
    ## 
    ##     lmer
    ## 
    ## The following object is masked from 'package:stats':
    ## 
    ##     step

``` r
library(cowplot)
```

    ## 
    ## Attaching package: 'cowplot'
    ## 
    ## The following object is masked from 'package:lubridate':
    ## 
    ##     stamp

``` r
library(multcomp)
```

    ## Loading required package: mvtnorm
    ## Loading required package: survival
    ## Loading required package: TH.data
    ## Loading required package: MASS
    ## 
    ## Attaching package: 'MASS'
    ## 
    ## The following object is masked from 'package:dplyr':
    ## 
    ##     select
    ## 
    ## 
    ## Attaching package: 'TH.data'
    ## 
    ## The following object is masked from 'package:MASS':
    ## 
    ##     geyser

# 01. Load Data

``` r
#### Load Data ####
data <- read.csv(here("00_DATA", "SRP_LPI_Data_2025.08.13_2.csv"), header = TRUE)

chla <- read.csv(here("00_DATA", "SRP_Chla_COMPILED_DATA_2026.03.29.csv"))

treatments <- read.csv(here("00_Data", "SRP_TREATMENTS.csv"))
```

# 02. Data Cleaning

Get rid of any entry errors or formatting/structure issues, as well as
prep for terradactyl analysis.

``` r
#### General Cleaning ####

## check & assign attribute types ##
str(data)
```

    ## 'data.frame':    30020 obs. of  20 variables:
    ##  $ Date             : chr  "2023-12-20" "2023-12-20" "2023-12-20" "2023-12-20" ...
    ##  $ Observer         : chr  "KSG" "KSG" "KSG" "KSG" ...
    ##  $ Recorder         : chr  "MSM" "MSM" "MSM" "MSM" ...
    ##  $ Plot             : int  49 49 49 49 49 49 49 49 49 49 ...
    ##  $ Transect         : chr  "CT" "CT" "CT" "CT" ...
    ##  $ Site             : chr  "177 Spur" "177 Spur" "177 Spur" "177 Spur" ...
    ##  $ Burn_Severity    : chr  "Medium " "Medium " "Medium " "Medium " ...
    ##  $ Plot_Type        : chr  "Sod" "Sod" "Sod" "Sod" ...
    ##  $ Point..m.        : num  0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1 ...
    ##  $ Top_Hit          : chr  "ERCI6" "N" "N" "N" ...
    ##  $ Top_Hit_Full     : chr  "Erodium cicutarium" "None" "None" "None" ...
    ##  $ Code_1           : chr  "N" "LEPID" "LEPID" "N" ...
    ##  $ Code_1_Full      : chr  "None" "Lepidium spp. " "Lepidium spp. " "None" ...
    ##  $ Code_2           : chr  "N" "N" "N" "N" ...
    ##  $ Code_2_Full      : chr  "None" "None" "None" "None" ...
    ##  $ Code_3           : chr  "N" "N" "N" "N" ...
    ##  $ Code_3_Full      : chr  "None" "None" "None" "None" ...
    ##  $ Soil_Surface     : chr  "B" "GR" "B" "B" ...
    ##  $ Soil_Surface_Full: chr  "Bare Soil" "Gravel" "Bare Soil" "Bare Soil" ...
    ##  $ Notes            : chr  "" "" "" "" ...

``` r
## lots of NAs at bottom where blank rows were imported --> delete
data <- data %>% filter(!is.na(Plot))

## convert site, severity, and plot type to factors ##
data$Site <- factor(data$Site)

data$Burn_Severity <- factor(data$Burn_Severity)

data <- data %>%
  mutate(
    Burn_Severity = str_trim(Burn_Severity), ## get rid of accidental trailing spaces
    Burn_Severity = fct_relevel(Burn_Severity, "Low", "Medium", "High"))
  
levels(data$Burn_Severity)
```

    ## [1] "Low"    "Medium" "High"

``` r
data$Plot_Type <- factor(data$Plot_Type)

## Add a column for "visit" (ie, Winter 2023, Spring 2024) ##

data <- data %>% 
  mutate(Season_Year = case_when(Date == '2023-12-20' ~ "Winter_2023",
                                 Date == '2023-12-21' ~ "Winter_2023",
                                 Date == '2024-01-08' ~ "Winter_2023",
                                 Date == '2024-01-09' ~ "Winter_2023",
                                 Date == '2024-01-10' ~ "Winter_2023",
                                 Date == '2024-03-25' ~ "Spring_2024",
                                 Date == '2024-03-26' ~ "Spring_2024",
                                 Date == '2024-03-27' ~ "Spring_2024",
                                 Date == '2024-03-28' ~ "Spring_2024",
                                 Date == '2024-12-14' ~ "Winter_2024",
                                 Date == '2024-12-15' ~ "Winter_2024",
                                 Date == '2024-12-16' ~ "Winter_2024",
                                 Date == '2024-12-17' ~ "Winter_2024",
                                 Date == '2025-03-20' ~ "Spring_2025",
                                 Date == '2025-03-21' ~ "Spring_2025",
                                 Date == '2025-03-22' ~ "Spring_2025",
                                 Date == '2025-03-23' ~ "Spring_2025",
                                 Date == '2025-03-24' ~ "Spring_2025"))

data$Season_Year <- factor(data$Season_Year)

levels(data$Season_Year)
```

    ## [1] "Spring_2024" "Spring_2025" "Winter_2023" "Winter_2024"

``` r
data <- data %>% 
  mutate(Season_Year = fct_relevel(Season_Year,
                                   "Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))
```

Format specifics so that terradactyl will run

``` r
#### Teradactyl Formatting ####

## create a PrimaryKey such that each plot has a unique identifier of Plot_Season_Year 

data <- data %>% unite(col = PrimaryKey, Plot, Season_Year, sep = "_", remove = FALSE)

## Establish a "LineKey" column with unique identifier of Primary Key plus transect #

data <- data %>% unite(col = LineKey, PrimaryKey, Transect, sep = "_", remove = FALSE)

## Further, we should create a LineID key, as the program needs this info as well.  
## LineID 1 = T1, LineID 2 = T@, LineID 3 = CT

data <- data %>% mutate(LineID = case_when(Transect == "T1" ~ 1,
                                           Transect == "T2" ~ 2,
                                           Transect == "CT" ~ 3))

## create "PointLoc" column from Point (m) ##
## then create "PointNum" column based on sequential number in line

data <- data %>% rename(PointLoc = Point..m.)

data <- data %>% mutate(PointNbr = case_when(PointLoc == 0.1 ~ 1,
                                             PointLoc == 0.2 ~ 2,
                                             PointLoc == 0.3 ~ 3,
                                             PointLoc == 0.4 ~ 4,
                                             PointLoc == 0.5 ~ 5,
                                             PointLoc == 0.6 ~ 6,
                                             PointLoc == 0.7 ~ 7,
                                             PointLoc == 0.8 ~ 8,
                                             PointLoc == 0.9 ~ 9,
                                             PointLoc == 1.0 ~ 10,
                                             PointLoc == 1.1 ~ 11,
                                             PointLoc == 1.2 ~ 12,
                                             PointLoc == 1.3 ~ 13,
                                             PointLoc == 1.4 ~ 14,
                                             PointLoc == 1.5 ~ 15,
                                             PointLoc == 1.6 ~ 16,
                                             PointLoc == 1.7 ~ 17,
                                             PointLoc == 1.8 ~ 18,
                                             PointLoc == 1.9 ~ 19,
                                             PointLoc == 2.0 ~ 20,
                                             PointLoc == 2.1 ~ 21,
                                             PointLoc == 2.2 ~ 22,
                                             PointLoc == 2.3 ~ 23,
                                             PointLoc == 2.4 ~ 24,
                                             PointLoc == 2.5 ~ 25,
                                             PointLoc == 2.6 ~ 26,
                                             PointLoc == 2.7 ~ 27,
                                             PointLoc == 2.8 ~ 28,
                                             PointLoc == 2.9 ~ 29,
                                             PointLoc == 3.0 ~ 30))

#### Prep a "long-format" data frame ####

# get rid of unnecessary columns
dat_long <- data %>% dplyr::select(!c(Top_Hit_Full, Code_1_Full, Code_2_Full, Code_3_Full, Soil_Surface_Full, Notes))

# pivot longer:
dat_long <- dat_long %>% pivot_longer(Top_Hit:Soil_Surface, names_to = "layer", values_to = "code")

#### Prep a "no CT transect" data frame ####
noCT <- data %>% filter(Transect != "CT")

#### Prep a "no CT" tall data frame ####

# this step gets rid of unnecessary columns
noCT_tall <- noCT %>% dplyr::select(!c(Top_Hit_Full, Code_1_Full, Code_2_Full, Code_3_Full, Soil_Surface_Full, Notes))

# now pivot longer
noCT_tall <- noCT_tall %>% pivot_longer(Top_Hit:Soil_Surface, names_to = "layer", values_to = "code")

#### Prep a CT and Randomized Control Transect DF ####

set.seed(1995)  # make randomization reproducible

CT_w_Rand <- data %>%
  group_by(PrimaryKey) %>%
  mutate(
    keep_transect = case_when(
      first(Plot_Type) == "Sod" & Transect == "CT" ~ TRUE,
      first(Plot_Type) == "Sod" & Transect == sample(c("T1", "T2"), 1) ~ TRUE,
      first(Plot_Type) == "Control" & Transect == sample(c("T1", "T2"), 1) ~ TRUE,
      TRUE ~ FALSE
    )
  ) %>%
  filter(keep_transect) %>%
  dplyr::select(-keep_transect) %>%
  ungroup()


## pivot_longer
CT_long <- CT_w_Rand %>% dplyr::select(!c(Top_Hit_Full, Code_1_Full, Code_2_Full, Code_3_Full, Soil_Surface_Full, Notes))

CT_long <- CT_w_Rand %>% pivot_longer(Top_Hit:Soil_Surface, names_to = "layer", values_to = "code")

## make an ID column for CT, Sod, or Control: 

CT_long <- CT_long %>%
  mutate(t_type = case_when(Plot_Type == "Sod" & Transect == "T1" ~ "SOD", 
                            Plot_Type == "Sod" & Transect == "T2" ~ "SOD",
                            Plot_Type == "Sod" & Transect == "CT" ~ "CT", 
                            Plot_Type == "Control" & Transect == "T1" ~ "CONTROL", 
                            Plot_Type == "Control" & Transect == "T2" ~ "CONTROL"))

CT_long$t_type <- factor(CT_long$t_type)

## add t_type to PrimaryKey

CT_long <- CT_long %>% unite(col = PrimaryKey, PrimaryKey, t_type, sep = "_", remove = FALSE)

#### Extract a "treatments" df with Primary Keys ####

tx <- data %>% group_by(PrimaryKey, Season_Year, Burn_Severity, Site, Plot_Type) %>%
  count(Plot)

tx <- tx %>% dplyr::select(!n)

tx <- data.frame(tx)

rownames(tx) <- tx$PrimaryKey

## now tx contains all of the metadata we'll want for constraining things later on
```

# 03. Teradactyl for Percent Cover Data

We’re going to use the Teradactyl package to obtain estimates of percent
cover for annual invasive grasses (Bromus rubens \[BRRU2\] and Schismus
sp. \[SCHIS\] in ANY hit order) as well as biocrust organisms (Lichen
\[LN\], Moss \[M\], Dark Cyano \[DC\] and Light Cyano \[LC\] – surface
hits only).

## 03.a ALL SPECIES % COVER

First things first, let’s get a matrix dataframe in which we have
percent cover calculated for EVERY species.

``` r
#### All Observations ####

all_cover_nCT <- pct_cover(lpi_tall = noCT_tall,
    tall = FALSE,
    hit = "any",
    by_line = FALSE,
    code)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
#### Cleanup ####

## D and dung are both "dung"
all_cover_nCT <- all_cover_nCT %>% 
  mutate(D = D + DUNG) %>%
  dplyr::select(-DUNG)

## ARPU9 and RAPU are the same 
all_cover_nCT <- all_cover_nCT %>% 
  mutate(ARPU9 = ARPU9 + RAPU) %>%
  dplyr::select(-RAPU)

## APIAC* and DAPU. are both DAPU3 
all_cover_nCT <- all_cover_nCT %>% 
  mutate(DAPU3 = DAPU3 + `DAPU*` + `APIAC*`) %>%
  dplyr::select(-`DAPU*`) %>%
  dplyr::select(-`APIAC*`)

## ARTEM* is actually AMBRO
all_cover_nCT <- all_cover_nCT %>% 
  mutate(AMBRO = AMBRO + `ARTEM*`) %>%
  dplyr::select(-`ARTEM*`)

#### All Soil Surface DB ####

soil.surf <- c("DC", "B", "M", "WC", "LC", "LN", "WL", "FG", "GR", "R", "BR", "WC", "D") 

all_soil_nCT <- all_cover_nCT %>%
  dplyr::select(PrimaryKey, all_of(soil.surf))

## Cleanup 

# Make PrimaryKey the rownames 

rownames(all_soil_nCT) <- all_soil_nCT$PrimaryKey
all_soil_nCT <- all_soil_nCT[, -1] ## gets rid of primaryKey column 

# check how many rows have NO cover 
sum(rowSums(all_soil_nCT, na.rm = TRUE) == 0) # <-- 0 rows with NO hits of anything
```

    ## [1] 0

``` r
## rename with proper labels (soils)
all_soil_nCT <- all_soil_nCT %>%
  rename(
    Dark_Cyanobacteria = DC,
    Bare = B,
    Moss = M,
    Weed_Cloth = WC,
    Light_Cyanobacteria = LC,
    Lichen = LN,
    Woody_Litter = WL,
    Fine_Gravel = FG,
    Gravel = GR,
    Rock = R,
    Burlap = BR,
    Dung = D
  )

#### All Veg Database ####

all_veg_nCT <- all_cover_nCT %>%
  dplyr::select(-all_of(soil.surf))

## Cleanup and exploration 

# Make PrimaryKey the rownames 

rownames(all_veg_nCT) <- all_veg_nCT$PrimaryKey
all_veg_nCT <- all_veg_nCT[, -1] ## gets rid of primaryKey column 

# check how many rows have NO cover 
sum(rowSums(all_veg_nCT, na.rm = TRUE) == 0) # <-- 11 rows with NO hits of anything
```

    ## [1] 11

``` r
## Add a minimum counts column to deal with zero rows? (*** NB -- ended up not using this***)

all_veg_nCT <- all_veg_nCT %>%
  mutate(dummy_col = 1)
```

## 03.b Calculate Annual Invasive Grass (AIG) % Cover

``` r
## Create Invasive Annual Grass Group ##
noCT_tall[noCT_tall$code %in% c("BRRU2", "SCHIS"), 
          "AnnualGrass"] <- "AnnGrass"

nCT_cover_anngrass <-
  pct_cover(lpi_tall = noCT_tall,
            tall = F,
            hit = "any",
            by_line = F,
            AnnualGrass)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
# in resultant table, get plot number and season_year separate again 
nCT_cover_anngrass <- nCT_cover_anngrass %>% separate_wider_delim(cols = PrimaryKey, delim = "_", names = c("Plot", "Season", "Year"))

# then reunite season and year
nCT_cover_anngrass <- nCT_cover_anngrass %>% unite(col = Season_Year, Season, Year, sep = "_", remove = FALSE)

## order the season year factor sequentially 
nCT_cover_anngrass$Season_Year <- factor(nCT_cover_anngrass$Season_Year, 
                                         levels = c("Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))

nCT_cover_anngrass$Plot <- as.numeric(nCT_cover_anngrass$Plot)

## Join resultant table with informative metadata again

nCT_cover_anngrass <- full_join(nCT_cover_anngrass, treatments, by = "Plot")

## make burn severity a factor

nCT_cover_anngrass$Burn_Sev <- factor(nCT_cover_anngrass$Burn_Sev, 
                                      levels = c('Low', "Medium", "High"))
```

Now we need to do the calculations for the CT vs Control vs Sod data

``` r
## Create Invasive Annual Grass Group ##
CT_long[CT_long$code %in% c("BRRU2", "SCHIS"), 
          "AnnualGrass"] <- "AnnGrass"

CT_cover_anngrass <-
  pct_cover(lpi_tall = CT_long,
            tall = F,
            hit = "any",
            by_line = F,
            AnnualGrass)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
# in resultant table, get plot number and season_year separate again 
CT_cover_anngrass <- CT_cover_anngrass %>% separate_wider_delim(cols = PrimaryKey, delim = "_", names = c("Plot", "Season", "Year", "t_type"))

# then reunite season and year
CT_cover_anngrass <- CT_cover_anngrass %>% unite(col = Season_Year, Season, Year, sep = "_", remove = FALSE)

## order the season year factor sequentially 
CT_cover_anngrass$Season_Year <- factor(CT_cover_anngrass$Season_Year, 
                                         levels = c("Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))

CT_cover_anngrass$Plot <- as.numeric(CT_cover_anngrass$Plot)

## Join resultant table with informative metadata again

CT_cover_anngrass <- full_join(CT_cover_anngrass, treatments, by = "Plot")

## make burn severity a factor

CT_cover_anngrass$Burn_Sev <- factor(CT_cover_anngrass$Burn_Sev, 
                                      levels = c('Low', "Medium", "High"))
```

## 03.c Calculate LBSC (excluding LC) % Cover

``` r
## Create LSBC Group ##

noCT_tall[noCT_tall$code %in% c("LN", "DC", "M"), # includes Lichen, Dark Cyano, Moss
          "LateCrust"] <- "LSBC" # LSBC = Late Successional Biocrust 

## Calculate % Cover ##

nCT_cover_LSBC <- 
  pct_cover(lpi_tall = noCT_tall,
            tall = F,
            hit = "any",
            by_line = F,
            LateCrust)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
# in resultant table, get plot number and season_year separate again 
nCT_cover_LSBC <- nCT_cover_LSBC %>% separate_wider_delim(cols = PrimaryKey, delim = "_", names = c("Plot", "Season", "Year"))

# then reunite season and year
nCT_cover_LSBC <- nCT_cover_LSBC %>% unite(col = Season_Year, Season, Year, sep = "_", remove = FALSE)

## order the season year factor sequentially 

nCT_cover_LSBC$Season_Year <- factor(nCT_cover_LSBC$Season_Year, 
                                     levels = c("Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))

nCT_cover_LSBC$Plot <- as.numeric(nCT_cover_LSBC$Plot)

## join with treatments sheet to regain useful metadata ##

nCT_cover_LSBC <- full_join(nCT_cover_LSBC, treatments, by = "Plot")

## make burn severity a factor

nCT_cover_LSBC$Burn_Sev <- factor(nCT_cover_LSBC$Burn_Sev, 
                                      levels = c('Low', "Medium", "High"))
```

Now repeat for Sod vs CT vs Control

``` r
## Create LSBC Group ##

CT_long[CT_long$code %in% c("LN", "DC", "M"), # includes Lichen, Dark Cyano, Moss
          "LateCrust"] <- "LSBC" # LSBC = Late Successional Biocrust 

## Calculate % Cover ##

CT_cover_LSBC <- 
  pct_cover(lpi_tall = CT_long,
            tall = F,
            hit = "any",
            by_line = F,
            LateCrust)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
# in resultant table, get plot number and season_year separate again 
CT_cover_LSBC <- CT_cover_LSBC %>% separate_wider_delim(cols = PrimaryKey, delim = "_", names = c("Plot", "Season", "Year", "t_type"))

# then reunite season and year
CT_cover_LSBC <- CT_cover_LSBC %>% unite(col = Season_Year, Season, Year, sep = "_", remove = FALSE)

## order the season year factor sequentially 

CT_cover_LSBC$Season_Year <- factor(CT_cover_LSBC$Season_Year, 
                                     levels = c("Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))

CT_cover_LSBC$Plot <- as.numeric(CT_cover_LSBC$Plot)

## join with treatments sheet to regain useful metadata ##

CT_cover_LSBC <- full_join(CT_cover_LSBC, treatments, by = "Plot")

## make burn severity a factor

CT_cover_LSBC$Burn_Sev <- factor(CT_cover_LSBC$Burn_Sev, 
                                      levels = c('Low', "Medium", "High"))
```

## 03.d Total Biocrust % Cover (including LC)

``` r
## Create all BSC Group ##

noCT_tall[noCT_tall$code %in% c("LN", "DC", "M", "LC"), 
          "AllCrust"] <- "aBSC" # LSBC = Late Successional Biocrust 

## Calculate % Cover ##

nCT_cover_aBSC <- 
  pct_cover(lpi_tall = noCT_tall,
            tall = F,
            hit = "any",
            by_line = F,
            AllCrust)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
# in resultant table, get plot number and season_year separate again 
nCT_cover_aBSC <- nCT_cover_aBSC %>% separate_wider_delim(cols = PrimaryKey, delim = "_", names = c("Plot", "Season", "Year"))

# then reunite season and year
nCT_cover_aBSC <- nCT_cover_aBSC %>% unite(col = Season_Year, Season, Year, sep = "_", remove = FALSE)

## order the season year factor sequentially 

nCT_cover_aBSC$Season_Year <- factor(nCT_cover_aBSC$Season_Year, 
                                     levels = c("Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))

nCT_cover_aBSC$Plot <- as.numeric(nCT_cover_aBSC$Plot)

## join with treatments sheet to regain useful metadata ##

nCT_cover_aBSC <- full_join(nCT_cover_aBSC, treatments, by = "Plot")

## Make burn severity a factor

nCT_cover_aBSC$Burn_Sev <- factor(nCT_cover_aBSC$Burn_Sev, 
                                      levels = c('Low', "Medium", "High"))
```

Calculate total BSC for CT vs Sod vs Control

``` r
## Create all BSC Group ##

CT_long[CT_long$code %in% c("LN", "DC", "M", "LC"), 
          "AllCrust"] <- "aBSC" # LSBC = Late Successional Biocrust 

## Calculate % Cover ##

CT_cover_aBSC <- 
  pct_cover(lpi_tall = CT_long,
            tall = F,
            hit = "any",
            by_line = F,
            AllCrust)
```

    ## Joining with `by = join_by(PrimaryKey)`
    ## Joining with `by = join_by(PrimaryKey, indicator)`

``` r
# in resultant table, get plot number and season_year separate again 
CT_cover_aBSC <- CT_cover_aBSC %>% separate_wider_delim(cols = PrimaryKey, delim = "_", names = c("Plot", "Season", "Year", "t_type"))

# then reunite season and year
CT_cover_aBSC <- CT_cover_aBSC %>% unite(col = Season_Year, Season, Year, sep = "_", remove = FALSE)

## order the season year factor sequentially 

CT_cover_aBSC$Season_Year <- factor(CT_cover_aBSC$Season_Year, 
                                     levels = c("Winter_2023", "Spring_2024", "Winter_2024", "Spring_2025"))

CT_cover_aBSC$Plot <- as.numeric(CT_cover_aBSC$Plot)

## join with treatments sheet to regain useful metadata ##

CT_cover_aBSC <- full_join(CT_cover_aBSC, treatments, by = "Plot")

## Make burn severity a factor

CT_cover_aBSC$Burn_Sev <- factor(CT_cover_aBSC$Burn_Sev, 
                                      levels = c('Low', "Medium", "High"))
```

# 04. Exploratory Plots

We want to look at how AIG, LBSC, and aBSC cover vary by Burn Severity
and Time.

## 04.a AIG Cover

``` r
## create color palette ##
AG_Pal <- c("#addd8e", "#41ab5d", "#238443")

## Faceted with Site Plot ##
noCT_AG_fac <- ggplot(nCT_cover_anngrass, aes(x = Treatment, y = ANNGRASS, fill = Burn_Sev)) +
  geom_boxplot() +
  scale_fill_manual(values = AG_Pal) +
  facet_grid(Site~Season_Year) +
  theme_light() +
  ylab("Invasive Annual Grasses (% Cover)")+
  xlab("Treatment") +
  labs(fill = "Burn Severity") +
  theme( 
    axis.text = element_text(color = "black", size = 14),
    axis.title.x = element_text(color = "black", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))

noCT_AG_fac
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/AIG%20Plot-1.png)<!-- -->

``` r
#### Not Faceted by Site -- Season Only ####

noCT_AG <- ggplot(nCT_cover_anngrass, aes(x = Treatment, y = ANNGRASS, fill = Burn_Sev)) +
  geom_boxplot() +
  scale_fill_manual(values = AG_Pal) +
  facet_wrap(~Season_Year, ncol=4) +
  theme_light() +
  ylab("Invasive Annual Grasses (% Cover)")+
  xlab("Treatment") +
  labs(fill = "Burn Severity") +
  theme( 
    axis.text = element_text(color = "black", size = 14),
    axis.title.x = element_text(color = "black", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))


noCT_AG
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/AIG%20Plot-2.png)<!-- -->

Now, late-successional biocrust cover:

## 04.b LBSC Cover Plot

``` r
## Create Color Palette ##
c_Pal <- c("#FAD200", "#FA5100", "#FA1A00")


# Plot
noCT_LSBC <- ggplot(nCT_cover_LSBC, aes(x = Treatment, y = LSBC, fill = Burn_Sev)) +
  geom_boxplot() +
  scale_fill_manual(values = c_Pal) +
  facet_wrap(~Season_Year, ncol=4) +
  theme_light() +
  ylab("Late-Successional Biocrust (% Cover)")+
  xlab("Treatment") +
  labs(fill = "Burn Severity") +
  theme( 
    axis.text = element_text(color = "black", size = 14),
    axis.title.x = element_text(color = "black", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))

noCT_LSBC
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LBSC%20Plot-1.png)<!-- -->

Final plot is total biocrust cover (which includes light cyano).

## 04.c Total Biocrust Cover Plot

``` r
## Color palette 

aPal = c( "#9e9ac8", "#756bb1", "#54278f")

# Plot
noCT_aBSC <- ggplot(nCT_cover_aBSC, aes(x = Treatment, y = ABSC, fill = Burn_Sev)) +
  geom_boxplot() +
  scale_fill_manual(values = aPal) +
  facet_wrap(~Season_Year, ncol=4) +
  theme_light() +
  ylab("Total Biocrust (% Cover)")+
  xlab("Treatment") +
  labs(fill = "Burn Severity") +
  theme( 
    axis.text = element_text(color = "black", size = 14),
    axis.title.x = element_text(color = "black", size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))

noCT_aBSC
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/Total%20BSC%20plot-1.png)<!-- -->

## 04.d Compare CT total AIG to Control and Sod (ignore burn severity)

``` r
## color palette
ct_pal <- c("#d8b365", "grey90", "#5ab4ac")

## plot

CT_AG <- ggplot(CT_cover_anngrass, aes(x = t_type, y = ANNGRASS, fill = t_type)) +
  geom_boxplot() +
  scale_fill_manual(values = ct_pal) +
  facet_wrap(~Season_Year, ncol = 4) +
  theme_light() +
  ylab("Invasive Annual Grasses (% Cover)")+
  labs(fill = "Treatment Type") +
  ggtitle("Annual Invasive Grass Cover -- Crust Transfer Zone Inclusive") +
  theme( 
    plot.title = element_text(color = "black", size = 14, face = "bold", margin = margin(b = 10)),
    axis.text.y = element_text(color = "black", size = 14),
    axis.text.x = element_text(color = "black", size = 14, angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))


CT_AG
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/CT%20AIG%20plot-1.png)<!-- -->

Initial appearance is that there isn’t noticeable grass suppression
happenining in the crust transfer zone. \## 04.e Compare CT LSBC to
Control and Sod (ignore burn severity)

``` r
## color palette
ct_pal <- c("#d8b365", "grey90", "#5ab4ac")

## plot

CT_LSBC <- ggplot(CT_cover_LSBC, aes(x = t_type, y = LSBC, fill = t_type)) +
  geom_boxplot() +
  scale_fill_manual(values = ct_pal) +
  facet_wrap(~Season_Year, ncol = 4) +
  theme_light() +
  ylab("Late-Successional Biocrust (% Cover)")+
  labs(fill = "Treatment Type") +
  ggtitle("Late-Successional Biocrust Cover -- Crust Transfer Zone Inclusive") +
  theme( 
    plot.title = element_text(color = "black", size = 14, face = "bold", margin = margin(b = 10)),
    axis.text.y = element_text(color = "black", size = 14),
    axis.text.x = element_text(color = "black", size = 14, angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))


CT_LSBC
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/CT%20LSBC%20plot-1.png)<!-- -->

No significant spread from sod to CT.

## 04.f Compare CT total BSC to Control and Sod (ignore burn severity)

``` r
## color palette
ct_pal <- c("#d8b365", "grey90", "#5ab4ac")

## plot

CT_aBSC <- ggplot(CT_cover_aBSC, aes(x = t_type, y = ABSC, fill = t_type)) +
  geom_boxplot() +
  scale_fill_manual(values = ct_pal) +
  facet_wrap(~Season_Year, ncol = 4) +
  theme_light() +
  ylab("Total Biocrust (% Cover)")+
  labs(fill = "Treatment Type") +
  ggtitle("Total Biocrust Cover -- Crust Transfer Zone Inclusive") +
  theme( 
    plot.title = element_text(color = "black", size = 14, face = "bold", margin = margin(b = 10)),
    axis.text.y = element_text(color = "black", size = 14),
    axis.text.x = element_text(color = "black", size = 14, angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = 14, margin = margin(r = 10)),
    strip.background = element_rect(fill = "black", color = "black"),
    strip.text.x = element_text(size = 14, color = "white"),
    legend.text = element_text(color = "black", size = 14),
    legend.title = element_text(color = "black", size = 14))


CT_aBSC
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/CT%20aBSC%20plot-1.png)<!-- -->

## 04.g Examine Data Distributions and Trends

``` r
#### Annual Grass ON SOD differences ####

nCT_AG_SOD <- nCT_cover_anngrass %>%
  filter(Treatment == "Sod")

ggplot(nCT_AG_SOD, aes(x = ANNGRASS)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~Burn_Sev)
```

    ## Warning: <ggplot> %+% x was deprecated in ggplot2 4.0.0.
    ## ℹ Please use <ggplot> + x instead.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-1.png)<!-- -->

``` r
## Effect of Site 

ggplot(nCT_AG_SOD, aes(x = Site, y = ANNGRASS, fill = Burn_Sev)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-2.png)<!-- -->

``` r
#### Annual Grass CONTROL differences ####

nCT_AG_CTRL <- nCT_cover_anngrass %>%
  filter(Treatment == "Control")

ggplot(nCT_AG_CTRL, aes(x = ANNGRASS)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~Burn_Sev)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-3.png)<!-- -->

``` r
## Effect of Site 

ggplot(nCT_AG_CTRL, aes(x = Site, y = ANNGRASS, fill = Burn_Sev)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-4.png)<!-- -->

``` r
#### LSBC SOD differences ####

nCT_LSBC_Sod <- nCT_cover_LSBC %>%
  filter(Treatment == "Sod")

ggplot(nCT_LSBC_Sod, aes(x = LSBC)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~Burn_Sev)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-5.png)<!-- -->

``` r
## Effect of Site 

ggplot(nCT_LSBC_Sod, aes(x = Site, y = LSBC, fill = Burn_Sev)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-6.png)<!-- -->

``` r
#### LSBC CONTROL differences ####

nCT_LSBC_CTRL <- nCT_cover_LSBC %>%
  filter(Treatment == "Control")

ggplot(nCT_LSBC_CTRL, aes(x = LSBC)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~Burn_Sev)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-7.png)<!-- -->

``` r
## Effect of Site 

ggplot(nCT_LSBC_CTRL, aes(x = Site, y = LSBC, fill = Burn_Sev)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-8.png)<!-- -->

``` r
#### aBSC SOD differences ####

nCT_aBSC_SOD <- nCT_cover_aBSC %>%
  filter(Treatment == "Sod")

ggplot(nCT_aBSC_SOD, aes(x = ABSC)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~Burn_Sev)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-9.png)<!-- -->

``` r
## Effect of Site 

ggplot(nCT_aBSC_SOD, aes(x = Site, y = ABSC, fill = Burn_Sev)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-10.png)<!-- -->

``` r
#### aBSC CONTROL differences ####

nCT_aBSC_CTRL <- nCT_cover_aBSC %>%
  filter(Treatment == "Control")

ggplot(nCT_aBSC_CTRL, aes(x = ABSC)) +
  geom_histogram(binwidth = 5) +
  facet_wrap(~Burn_Sev)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-11.png)<!-- -->

``` r
## Effect of Site 

ggplot(nCT_aBSC_CTRL, aes(x = Site, y = ABSC, fill = Burn_Sev)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/WITHIN-GROUP%20distributions-12.png)<!-- -->

Within the groups, the variances and distributions are much more
comparable. One solution to quasi-complete separation could be to test
differences between sods and controls directly, then model more subtle
differences within each group.

# 05. RDA

For both soil surface and vegetation, we want to use a hellinger
transformation on the percent cover matrices and then use euclidean
distance to caluclatate the distance matrix. After that, run a partial
RDA conditioned on Site to examine the variance explained by Burn Sev
and Treatment once Site is accounted for. This analysis is for 2025
only.

``` r
#### Extract 2025 tx database ####

tx.2025 <- tx[endsWith(rownames(tx), "_2025"), ]
```

## 05.a RDA SOILS

``` r
#### Extract an all 2025 soils database ####

all.soil.2025 <- all_soil_nCT[endsWith(rownames(all_soil_nCT), "_2025"), ]

#### Set permutation structure ####

p <- with(tx.2025,
  how(blocks = Site, nperm = 999))
```

Now run the hellinger transformation, compute distances, and run the
RDA.

``` r
#### Ensure species are numeric and non-negative
summary(all.soil.2025)
```

    ##  Dark_Cyanobacteria      Bare            Moss         Weed_Cloth    
    ##  Min.   : 0.000     Min.   : 0.00   Min.   :0.000   Min.   : 0.000  
    ##  1st Qu.: 0.000     1st Qu.:16.67   1st Qu.:0.000   1st Qu.: 0.000  
    ##  Median : 1.667     Median :28.33   Median :0.000   Median : 0.000  
    ##  Mean   : 5.541     Mean   :28.46   Mean   :0.204   Mean   : 1.834  
    ##  3rd Qu.:10.000     3rd Qu.:41.25   3rd Qu.:0.000   3rd Qu.: 3.333  
    ##  Max.   :28.333     Max.   :68.33   Max.   :3.333   Max.   :15.000  
    ##  Light_Cyanobacteria     Lichen        Woody_Litter     Fine_Gravel    
    ##  Min.   : 0.00       Min.   : 0.000   Min.   :0.0000   Min.   : 0.000  
    ##  1st Qu.:10.42       1st Qu.: 0.000   1st Qu.:0.0000   1st Qu.: 0.000  
    ##  Median :21.67       Median : 0.000   Median :0.0000   Median : 6.667  
    ##  Mean   :23.04       Mean   : 1.556   Mean   :0.4451   Mean   :14.247  
    ##  3rd Qu.:34.58       3rd Qu.: 1.667   3rd Qu.:0.0000   3rd Qu.:17.917  
    ##  Max.   :58.33       Max.   :13.333   Max.   :6.6667   Max.   :78.333  
    ##      Gravel           Rock            Burlap            Dung        
    ##  Min.   : 0.00   Min.   : 0.000   Min.   : 0.000   Min.   :0.00000  
    ##  1st Qu.: 5.00   1st Qu.: 0.000   1st Qu.: 0.000   1st Qu.:0.00000  
    ##  Median :10.00   Median : 0.000   Median : 0.000   Median :0.00000  
    ##  Mean   :15.04   Mean   : 1.390   Mean   : 2.464   Mean   :0.07407  
    ##  3rd Qu.:20.00   3rd Qu.: 1.667   3rd Qu.: 4.597   3rd Qu.:0.00000  
    ##  Max.   :60.00   Max.   :13.333   Max.   :15.000   Max.   :1.66667

``` r
## apply the transformation 
soil_hel <- decostand(all.soil.2025, method = "hellinger")

#### Run the RDA ####

rda.soil <- rda(
  soil_hel ~ Plot_Type + Burn_Severity + Plot_Type*Burn_Severity + Condition(Site),
  data = tx.2025)

print(rda.soil)
```

    ## Call: rda(formula = soil_hel ~ Plot_Type + Burn_Severity + Plot_Type *
    ## Burn_Severity + Condition(Site), data = tx.2025)
    ## 
    ##                Inertia Proportion Rank
    ## Total         0.274692   1.000000     
    ## Conditional   0.009422   0.034300    2
    ## Constrained   0.078500   0.285775    5
    ## Unconstrained 0.186770   0.679925   12
    ## Inertia is variance 
    ## 
    ## Eigenvalues for constrained axes:
    ##    RDA1    RDA2    RDA3    RDA4    RDA5 
    ## 0.06954 0.00754 0.00084 0.00046 0.00012 
    ## 
    ## Eigenvalues for unconstrained axes:
    ##     PC1     PC2     PC3     PC4     PC5     PC6     PC7     PC8     PC9    PC10 
    ## 0.07733 0.03599 0.02513 0.01633 0.00764 0.00599 0.00492 0.00444 0.00406 0.00307 
    ##    PC11    PC12 
    ## 0.00131 0.00056

``` r
summary(rda.soil)
```

    ## 
    ## Call:
    ## rda(formula = soil_hel ~ Plot_Type + Burn_Severity + Plot_Type *      Burn_Severity + Condition(Site), data = tx.2025) 
    ## 
    ## Partitioning of variance:
    ##                Inertia Proportion
    ## Total         0.274692     1.0000
    ## Conditioned   0.009422     0.0343
    ## Constrained   0.078500     0.2858
    ## Unconstrained 0.186770     0.6799
    ## 
    ## Eigenvalues, and their contribution to the variance 
    ## after removing the contribution of conditiniong variables
    ## 
    ## Importance of components:
    ##                          RDA1     RDA2      RDA3      RDA4      RDA5     PC1
    ## Eigenvalue            0.06954 0.007535 0.0008422 0.0004584 0.0001232 0.07733
    ## Proportion Explained  0.26215 0.028406 0.0031748 0.0017281 0.0004643 0.29150
    ## Cumulative Proportion 0.26215 0.290558 0.2937328 0.2954609 0.2959252 0.58743
    ##                           PC2     PC3     PC4      PC5      PC6      PC7
    ## Eigenvalue            0.03599 0.02513 0.01633 0.007643 0.005994 0.004923
    ## Proportion Explained  0.13566 0.09475 0.06156 0.028812 0.022595 0.018559
    ## Cumulative Proportion 0.72309 0.81784 0.87940 0.908211 0.930805 0.949364
    ##                            PC8      PC9    PC10     PC11      PC12
    ## Eigenvalue            0.004435 0.004061 0.00307 0.001310 0.0005561
    ## Proportion Explained  0.016719 0.015307 0.01157 0.004938 0.0020962
    ## Cumulative Proportion 0.966083 0.981391 0.99297 0.997904 1.0000000
    ## 
    ## Accumulated constrained eigenvalues
    ## Importance of components:
    ##                          RDA1     RDA2      RDA3      RDA4      RDA5
    ## Eigenvalue            0.06954 0.007535 0.0008422 0.0004584 0.0001232
    ## Proportion Explained  0.88587 0.095991 0.0107285 0.0058395 0.0015690
    ## Cumulative Proportion 0.88587 0.981863 0.9925915 0.9984310 1.0000000

``` r
#### test term significance ####

anova(rda.soil, permutations = p)
```

    ## Permutation test for rda under reduced model
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = soil_hel ~ Plot_Type + Burn_Severity + Plot_Type * Burn_Severity + Condition(Site), data = tx.2025)
    ##          Df Variance     F Pr(>F)    
    ## Model     5  0.07850 6.893  0.001 ***
    ## Residual 82  0.18677                 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
anova(rda.soil, by = "term", permutations = p)
```

    ## Permutation test for rda under reduced model
    ## Terms added sequentially (first to last)
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = soil_hel ~ Plot_Type + Burn_Severity + Plot_Type * Burn_Severity + Condition(Site), data = tx.2025)
    ##                         Df Variance       F Pr(>F)    
    ## Plot_Type                1 0.059914 26.3049  0.001 ***
    ## Burn_Severity            2 0.003509  0.7704  0.596    
    ## Plot_Type:Burn_Severity  2 0.015077  3.3096  0.008 ** 
    ## Residual                82 0.186770                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
anova(rda.soil, by = "margin", permutations = p)
```

    ## Permutation test for rda under reduced model
    ## Marginal effects of terms
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = soil_hel ~ Plot_Type + Burn_Severity + Plot_Type * Burn_Severity + Condition(Site), data = tx.2025)
    ##                         Df Variance      F Pr(>F)  
    ## Plot_Type:Burn_Severity  2 0.015077 3.3096  0.011 *
    ## Residual                82 0.186770                
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## ---- see if order matters by testing an inverted soil rda ##

rda.soil_inv <- rda(
  soil_hel ~ Burn_Severity + Plot_Type + Burn_Severity*Plot_Type + Condition(Site),
  data = tx.2025)

anova(rda.soil_inv, by = "term", permutations = p) ## still significant
```

    ## Permutation test for rda under reduced model
    ## Terms added sequentially (first to last)
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = soil_hel ~ Burn_Severity + Plot_Type + Burn_Severity * Plot_Type + Condition(Site), data = tx.2025)
    ##                         Df Variance       F Pr(>F)    
    ## Burn_Severity            2 0.003509  0.7704  0.590    
    ## Plot_Type                1 0.059914 26.3049  0.001 ***
    ## Burn_Severity:Plot_Type  2 0.015077  3.3096  0.003 ** 
    ## Residual                82 0.186770                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### test axis significance ####
anova(rda.soil, by = "axis", permutations = p)
```

    ## Permutation test for rda under reduced model
    ## Forward tests for axes
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = soil_hel ~ Plot_Type + Burn_Severity + Plot_Type * Burn_Severity + Condition(Site), data = tx.2025)
    ##          Df Variance       F Pr(>F)    
    ## RDA1      1 0.069541 30.5315  0.001 ***
    ## RDA2      1 0.007535  3.3083  0.199    
    ## RDA3      1 0.000842  0.3698  0.999    
    ## RDA4      1 0.000458  0.2013  1.000    
    ## RDA5      1 0.000123  0.0541           
    ## Residual 82 0.186770                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Examine vairance explained ####

summary(eigenvals(rda.soil))
```

    ## Importance of components:
    ##                          RDA1     RDA2      RDA3      RDA4      RDA5     PC1
    ## Eigenvalue            0.06954 0.007535 0.0008422 0.0004584 0.0001232 0.07733
    ## Proportion Explained  0.26215 0.028406 0.0031748 0.0017281 0.0004643 0.29150
    ## Cumulative Proportion 0.26215 0.290558 0.2937328 0.2954609 0.2959252 0.58743
    ##                           PC2     PC3     PC4      PC5      PC6      PC7
    ## Eigenvalue            0.03599 0.02513 0.01633 0.007643 0.005994 0.004923
    ## Proportion Explained  0.13566 0.09475 0.06156 0.028812 0.022595 0.018559
    ## Cumulative Proportion 0.72309 0.81784 0.87940 0.908211 0.930805 0.949364
    ##                            PC8      PC9    PC10     PC11      PC12
    ## Eigenvalue            0.004435 0.004061 0.00307 0.001310 0.0005561
    ## Proportion Explained  0.016719 0.015307 0.01157 0.004938 0.0020962
    ## Cumulative Proportion 0.966083 0.981391 0.99297 0.997904 1.0000000

``` r
goodness(rda.soil, display = "species", choices = c(1,2), model = "CCA", addprevious = "TRUE")
```

    ##                           RDA1       RDA2
    ## Dark_Cyanobacteria  0.48000819 0.50577675
    ## Bare                0.13512197 0.18239394
    ## Moss                0.02910346 0.11787791
    ## Weed_Cloth          0.44120270 0.44542218
    ## Light_Cyanobacteria 0.20850531 0.20894862
    ## Lichen              0.27096487 0.38588581
    ## Woody_Litter        0.05835371 0.06202702
    ## Fine_Gravel         0.32951081 0.35569691
    ## Gravel              0.27669124 0.29736848
    ## Rock                0.26583422 0.27505562
    ## Burlap              0.44765752 0.45566012
    ## Dung                0.04352802 0.04880518

``` r
RsquareAdj(rda.soil)
```

    ## $r.squared
    ## [1] 0.2857749
    ## 
    ## $adj.r.squared
    ## [1] 0.2499326

``` r
scores(rda.soil, choices=c(1,2), display="bp")
```

    ##                                         RDA1       RDA2
    ## Plot_TypeSod                      0.92313832 -0.2851787
    ## Burn_SeverityMedium               0.09336187 -0.2665269
    ## Burn_SeverityHigh                -0.04535600 -0.2308367
    ## Plot_TypeSod:Burn_SeverityMedium  0.61865697  0.1408320
    ## Plot_TypeSod:Burn_SeverityHigh    0.47068523 -0.2509995
    ## attr(,"const")
    ## [1] 2.223612

``` r
scores(rda.soil, choices=c(1,2), display = "species")
```

    ##                            RDA1        RDA2
    ## Dark_Cyanobacteria  -0.50037385  0.11721664
    ## Bare                 0.30139826  0.21296217
    ## Moss                -0.01748842  0.05584929
    ## Weed_Cloth          -0.30634401  0.03025114
    ## Light_Cyanobacteria  0.27842927  0.01545295
    ## Lichen              -0.21686143  0.14546642
    ## Woody_Litter         0.06229829 -0.01631042
    ## Fine_Gravel         -0.59152189 -0.18165820
    ## Gravel               0.42890049 -0.11765616
    ## Rock                 0.19863204 -0.04220527
    ## Burlap              -0.33851224  0.04635392
    ## Dung                -0.00620954 -0.00836943
    ## attr(,"const")
    ## [1] 2.223612

Now we can plot this.

``` r
#### Pre-plot Prep ####

## Extract Site scores
site_df <- as.data.frame(scores(rda.soil, display = "sites", scaling = 2))
site_df$SiteID <- rownames(site_df)

## Join Plot_Type by rownames
site_df$Plot_Type <- tx.2025[site_df$SiteID, "Plot_Type"]

## Extract species scores
sp_df <- as.data.frame(scores(rda.soil, display = "species", scaling = 2))
sp_df$species <- rownames(sp_df)

## Compute vector lengths for species
sp_df <- sp_df %>%
  mutate(vec_len = sqrt(RDA1^2 + RDA2^2))

## get axis labels with proportion explained
  ## NB: I think this is proportion explained AFTER taking account the contstrained variance? Look into this. 

eig <- summary(rda.soil)$cont$importance["Proportion Explained", ]

xlab <- paste0("RDA1 (", round(100 * eig[1], 1), "%)")
ylab <- paste0("RDA2 (", round(100 * eig[2], 1), "%)")

## get R-squared adjusted value
r2_adj <- RsquareAdj(rda.soil)$adj.r.squared

r2_lab <- paste0("Adj. R² = ", round(r2_adj, 3)) ## round to 3 decimals for the plot

#### Plot ####

RDA_soil_plot <- ggplot() +
  ylim(-1.75, 1.75) +
  xlim(-1, 1) +
  geom_point(
    data = site_df,
    aes(RDA1, RDA2, color = Plot_Type),
    size = 2.6,
    alpha = 0.85) +
  geom_segment(
    data = sp_df,
    aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
    arrow = arrow(length = unit(0.18, "cm")),
    color = "grey30") +
geom_text_repel(
    data = sp_df,
    aes(RDA1, RDA2, label = species),
    size = 4,
    color = "black",
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size = 0.3) +
  scale_color_manual(
    values = c(
      Sod    = "#d8b365",
      Control = "#5ab4ac"),
    name = "Plot type") +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = r2_lab,
    hjust = 1.1, vjust = 1.5,
    size = 5) +
  theme_bw() +
  labs(
    x = xlab,
    y = ylab) +
 theme(
    axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 12, margin = margin(r = 10)),
    axis.text = element_text(color = "black", size = 12),
    legend.text = element_text(color = "black", size = 12),
    legend.title = element_text(color = "black", size = 12),
    legend.position = "bottom")

RDA_soil_plot
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/RDA%20Soil%20Plot-1.png)<!-- -->

## 05.b RDA veg

``` r
#### Extract an all veg 2025 database ####

all.veg.2025 <- all_veg_nCT[endsWith(rownames(all_veg_nCT), "_2025"), ]
```

Now run the hellinger transformation, compute distances, and run the
RDA. We’ll use the same permutation restriction structure from above.

``` r
#### Ensure species are numeric and non-negative
summary(all.veg.2025)
```

    ##       AF00              AF01        AF02        AF04        AF06        AF09  
    ##  Min.   :0.00000   Min.   :0   Min.   :0   Min.   :0   Min.   :0   Min.   :0  
    ##  1st Qu.:0.00000   1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0  
    ##  Median :0.00000   Median :0   Median :0   Median :0   Median :0   Median :0  
    ##  Mean   :0.01852   Mean   :0   Mean   :0   Mean   :0   Mean   :0   Mean   :0  
    ##  3rd Qu.:0.00000   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0  
    ##  Max.   :1.66667   Max.   :0   Max.   :0   Max.   :0   Max.   :0   Max.   :0  
    ##       AF10        AF13        AF15        AG00        AG02        AIDK       
    ##  Min.   :0   Min.   :0   Min.   :0   Min.   :0   Min.   :0   Min.   :0.0000  
    ##  1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0.0000  
    ##  Median :0   Median :0   Median :0   Median :0   Median :0   Median :0.0000  
    ##  Mean   :0   Mean   :0   Mean   :0   Mean   :0   Mean   :0   Mean   :0.1667  
    ##  3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0.0000  
    ##  Max.   :0   Max.   :0   Max.   :0   Max.   :0   Max.   :0   Max.   :5.0000  
    ##        AL              AMBRO             AMSIN       ARPU9             ASTRA  
    ##  Min.   :0.00000   Min.   : 0.0000   Min.   :0   Min.   :0.00000   Min.   :0  
    ##  1st Qu.:0.00000   1st Qu.: 0.0000   1st Qu.:0   1st Qu.:0.00000   1st Qu.:0  
    ##  Median :0.00000   Median : 0.0000   Median :0   Median :0.00000   Median :0  
    ##  Mean   :0.01852   Mean   : 0.3148   Mean   :0   Mean   :0.01852   Mean   :0  
    ##  3rd Qu.:0.00000   3rd Qu.: 0.0000   3rd Qu.:0   3rd Qu.:0.00000   3rd Qu.:0  
    ##  Max.   :1.66667   Max.   :10.0000   Max.   :0   Max.   :1.66667   Max.   :0  
    ##       BAMU       BRASS       BRRU2           CHAMA15            CHBR  
    ##  Min.   :0   Min.   :0   Min.   : 0.000   Min.   : 0.000   Min.   :0  
    ##  1st Qu.:0   1st Qu.:0   1st Qu.: 1.667   1st Qu.: 0.000   1st Qu.:0  
    ##  Median :0   Median :0   Median : 5.000   Median : 0.000   Median :0  
    ##  Mean   :0   Mean   :0   Mean   : 8.910   Mean   : 1.019   Mean   :0  
    ##  3rd Qu.:0   3rd Qu.:0   3rd Qu.:12.917   3rd Qu.: 0.000   3rd Qu.:0  
    ##  Max.   :0   Max.   :0   Max.   :46.667   Max.   :16.667   Max.   :0  
    ##      CRYPT             DAPU3       DAPU7             DESCU       DICA14       
    ##  Min.   : 0.0000   Min.   :0   Min.   : 0.0000   Min.   :0   Min.   :0.00000  
    ##  1st Qu.: 0.0000   1st Qu.:0   1st Qu.: 0.0000   1st Qu.:0   1st Qu.:0.00000  
    ##  Median : 0.0000   Median :0   Median : 0.0000   Median :0   Median :0.00000  
    ##  Mean   : 0.6855   Mean   :0   Mean   : 0.4259   Mean   :0   Mean   :0.01852  
    ##  3rd Qu.: 0.0000   3rd Qu.:0   3rd Qu.: 0.0000   3rd Qu.:0   3rd Qu.:0.00000  
    ##  Max.   :11.6667   Max.   :0   Max.   :11.6667   Max.   :0   Max.   :1.66667  
    ##       ENFA             ERCI6             ERDI2       GUSA2            HEHIC  
    ##  Min.   :0.00000   Min.   : 0.0000   Min.   :0   Min.   :0.0000   Min.   :0  
    ##  1st Qu.:0.00000   1st Qu.: 0.0000   1st Qu.:0   1st Qu.:0.0000   1st Qu.:0  
    ##  Median :0.00000   Median : 0.0000   Median :0   Median :0.0000   Median :0  
    ##  Mean   :0.03704   Mean   : 0.9633   Mean   :0   Mean   :0.1111   Mean   :0  
    ##  3rd Qu.:0.00000   3rd Qu.: 1.6667   3rd Qu.:0   3rd Qu.:0.0000   3rd Qu.:0  
    ##  Max.   :3.33333   Max.   :21.6667   Max.   :0   Max.   :6.6667   Max.   :0  
    ##        HT          L               LASE       LEPID       LOHU2       
    ##  Min.   :0   Min.   : 0.000   Min.   :0   Min.   :0   Min.   :0.0000  
    ##  1st Qu.:0   1st Qu.: 3.333   1st Qu.:0   1st Qu.:0   1st Qu.:0.0000  
    ##  Median :0   Median :21.667   Median :0   Median :0   Median :0.0000  
    ##  Mean   :0   Mean   :26.693   Mean   :0   Mean   :0   Mean   :0.2778  
    ##  3rd Qu.:0   3rd Qu.:46.250   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0.0000  
    ##  Max.   :0   Max.   :86.667   Max.   :0   Max.   :0   Max.   :6.6667  
    ##      LOSTT       LUPIN       LUSP2         N          ONAC        ONPI  
    ##  Min.   :0   Min.   :0   Min.   :0   Min.   :0   Min.   :0   Min.   :0  
    ##  1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0  
    ##  Median :0   Median :0   Median :0   Median :0   Median :0   Median :0  
    ##  Mean   :0   Mean   :0   Mean   :0   Mean   :0   Mean   :0   Mean   :0  
    ##  3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0  
    ##  Max.   :0   Max.   :0   Max.   :0   Max.   :0   Max.   :0   Max.   :0  
    ##       OS*            PECTO              PF00              PG00        
    ##  Min.   :0.000   Min.   :0.00000   Min.   :0.00000   Min.   :0.00000  
    ##  1st Qu.:0.000   1st Qu.:0.00000   1st Qu.:0.00000   1st Qu.:0.00000  
    ##  Median :0.000   Median :0.00000   Median :0.00000   Median :0.00000  
    ##  Mean   :1.407   Mean   :0.03704   Mean   :0.01852   Mean   :0.03704  
    ##  3rd Qu.:3.333   3rd Qu.:0.00000   3rd Qu.:0.00000   3rd Qu.:0.00000  
    ##  Max.   :8.333   Max.   :1.66667   Max.   :1.66667   Max.   :1.66667  
    ##      PLAGI       PLANT       SCHIS        SH00             SH01  
    ##  Min.   :0   Min.   :0   Min.   :0   Min.   :0.0000   Min.   :0  
    ##  1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:0.0000   1st Qu.:0  
    ##  Median :0   Median :0   Median :0   Median :0.0000   Median :0  
    ##  Mean   :0   Mean   :0   Mean   :0   Mean   :0.1667   Mean   :0  
    ##  3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:0.0000   3rd Qu.:0  
    ##  Max.   :0   Max.   :0   Max.   :0   Max.   :8.3333   Max.   :0  
    ##       SH02              SH03       SISYM         SL             SPHAE  
    ##  Min.   :0.00000   Min.   :0   Min.   :0   Min.   : 0.000   Min.   :0  
    ##  1st Qu.:0.00000   1st Qu.:0   1st Qu.:0   1st Qu.: 0.000   1st Qu.:0  
    ##  Median :0.00000   Median :0   Median :0   Median : 4.167   Median :0  
    ##  Mean   :0.07407   Mean   :0   Mean   :0   Mean   :17.835   Mean   :0  
    ##  3rd Qu.:0.00000   3rd Qu.:0   3rd Qu.:0   3rd Qu.:24.583   3rd Qu.:0  
    ##  Max.   :6.66667   Max.   :0   Max.   :0   Max.   :95.000   Max.   :0  
    ##      STEPH        STGN        VUOC     dummy_col
    ##  Min.   :0   Min.   :0   Min.   :0   Min.   :1  
    ##  1st Qu.:0   1st Qu.:0   1st Qu.:0   1st Qu.:1  
    ##  Median :0   Median :0   Median :0   Median :1  
    ##  Mean   :0   Mean   :0   Mean   :0   Mean   :1  
    ##  3rd Qu.:0   3rd Qu.:0   3rd Qu.:0   3rd Qu.:1  
    ##  Max.   :0   Max.   :0   Max.   :0   Max.   :1

``` r
## remove dummy col 

all.veg.2025_RDA <- all.veg.2025 %>%
  dplyr::select(-dummy_col)

## apply the transformation 
veg_hel <- decostand(all.veg.2025_RDA, method = "hellinger")

#### Run the RDA ####

rda.veg <- rda(
  veg_hel ~ Plot_Type + Burn_Severity + Plot_Type*Burn_Severity + Condition(Site),
  data = tx.2025)

print(rda.veg)
```

    ## Call: rda(formula = veg_hel ~ Plot_Type + Burn_Severity + Plot_Type *
    ## Burn_Severity + Condition(Site), data = tx.2025)
    ## 
    ##               Inertia Proportion Rank
    ## Total         0.35045    1.00000     
    ## Conditional   0.01748    0.04988    2
    ## Constrained   0.07942    0.22661    5
    ## Unconstrained 0.25356    0.72351   22
    ## Inertia is variance 
    ## 
    ## Eigenvalues for constrained axes:
    ##    RDA1    RDA2    RDA3    RDA4    RDA5 
    ## 0.06638 0.00777 0.00342 0.00117 0.00067 
    ## 
    ## Eigenvalues for unconstrained axes:
    ##     PC1     PC2     PC3     PC4     PC5     PC6     PC7     PC8 
    ## 0.10004 0.04959 0.04365 0.01860 0.00886 0.00822 0.00684 0.00413 
    ## (Showing 8 of 22 unconstrained eigenvalues)

``` r
summary(rda.veg)
```

    ## 
    ## Call:
    ## rda(formula = veg_hel ~ Plot_Type + Burn_Severity + Plot_Type *      Burn_Severity + Condition(Site), data = tx.2025) 
    ## 
    ## Partitioning of variance:
    ##               Inertia Proportion
    ## Total         0.35045    1.00000
    ## Conditioned   0.01748    0.04988
    ## Constrained   0.07942    0.22661
    ## Unconstrained 0.25356    0.72351
    ## 
    ## Eigenvalues, and their contribution to the variance 
    ## after removing the contribution of conditiniong variables
    ## 
    ## Importance of components:
    ##                          RDA1     RDA2     RDA3     RDA4      RDA5    PC1
    ## Eigenvalue            0.06638 0.007775 0.003415 0.001172 0.0006715 0.1000
    ## Proportion Explained  0.19936 0.023350 0.010256 0.003519 0.0020166 0.3004
    ## Cumulative Proportion 0.19936 0.222714 0.232970 0.236489 0.2385058 0.5389
    ##                           PC2     PC3     PC4      PC5      PC6      PC7
    ## Eigenvalue            0.04959 0.04365 0.01860 0.008861 0.008223 0.006842
    ## Proportion Explained  0.14893 0.13108 0.05587 0.026612 0.024697 0.020549
    ## Cumulative Proportion 0.68787 0.81895 0.87482 0.901433 0.926129 0.946679
    ##                            PC8      PC9     PC10     PC11     PC12     PC13
    ## Eigenvalue            0.004131 0.003208 0.002778 0.001886 0.001256 0.000871
    ## Proportion Explained  0.012405 0.009635 0.008343 0.005664 0.003773 0.002616
    ## Cumulative Proportion 0.959084 0.968719 0.977062 0.982726 0.986499 0.989115
    ##                            PC14      PC15      PC16      PC17      PC18
    ## Eigenvalue            0.0007008 0.0006579 0.0005787 0.0005173 0.0004239
    ## Proportion Explained  0.0021048 0.0019759 0.0017379 0.0015537 0.0012730
    ## Cumulative Proportion 0.9912199 0.9931958 0.9949337 0.9964874 0.9977603
    ##                            PC19      PC20      PC21      PC22
    ## Eigenvalue            0.0003877 0.0001510 0.0001172 8.983e-05
    ## Proportion Explained  0.0011643 0.0004536 0.0003521 2.698e-04
    ## Cumulative Proportion 0.9989246 0.9993781 0.9997302 1.000e+00
    ## 
    ## Accumulated constrained eigenvalues
    ## Importance of components:
    ##                          RDA1     RDA2     RDA3     RDA4      RDA5
    ## Eigenvalue            0.06638 0.007775 0.003415 0.001172 0.0006715
    ## Proportion Explained  0.83589 0.097901 0.043002 0.014754 0.0084550
    ## Cumulative Proportion 0.83589 0.933789 0.976791 0.991545 1.0000000

``` r
## test term significance

anova(rda.veg, by = "term", permutations = p)
```

    ## Permutation test for rda under reduced model
    ## Terms added sequentially (first to last)
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = veg_hel ~ Plot_Type + Burn_Severity + Plot_Type * Burn_Severity + Condition(Site), data = tx.2025)
    ##                         Df Variance       F Pr(>F)    
    ## Plot_Type                1 0.053067 17.1619  0.001 ***
    ## Burn_Severity            2 0.017661  2.8558  0.012 *  
    ## Plot_Type:Burn_Severity  2 0.008688  1.4048  0.191    
    ## Residual                82 0.253556                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## test inverse ##

rda.veg_inv <- rda(
  veg_hel ~ Burn_Severity + Plot_Type + Burn_Severity*Plot_Type + Condition(Site),
  data = tx.2025)

anova(rda.veg_inv, by = "term", permutations = p) ## passes the test 
```

    ## Permutation test for rda under reduced model
    ## Terms added sequentially (first to last)
    ## Blocks:  Site 
    ## Permutation: free
    ## Number of permutations: 999
    ## 
    ## Model: rda(formula = veg_hel ~ Burn_Severity + Plot_Type + Burn_Severity * Plot_Type + Condition(Site), data = tx.2025)
    ##                         Df Variance       F Pr(>F)    
    ## Burn_Severity            2 0.017661  2.8558  0.012 *  
    ## Plot_Type                1 0.053067 17.1619  0.001 ***
    ## Burn_Severity:Plot_Type  2 0.008688  1.4048  0.189    
    ## Residual                82 0.253556                   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Examine vairance explained ####

summary(eigenvals(rda.veg))
```

    ## Importance of components:
    ##                          RDA1     RDA2     RDA3     RDA4      RDA5    PC1
    ## Eigenvalue            0.06638 0.007775 0.003415 0.001172 0.0006715 0.1000
    ## Proportion Explained  0.19936 0.023350 0.010256 0.003519 0.0020166 0.3004
    ## Cumulative Proportion 0.19936 0.222714 0.232970 0.236489 0.2385058 0.5389
    ##                           PC2     PC3     PC4      PC5      PC6      PC7
    ## Eigenvalue            0.04959 0.04365 0.01860 0.008861 0.008223 0.006842
    ## Proportion Explained  0.14893 0.13108 0.05587 0.026612 0.024697 0.020549
    ## Cumulative Proportion 0.68787 0.81895 0.87482 0.901433 0.926129 0.946679
    ##                            PC8      PC9     PC10     PC11     PC12     PC13
    ## Eigenvalue            0.004131 0.003208 0.002778 0.001886 0.001256 0.000871
    ## Proportion Explained  0.012405 0.009635 0.008343 0.005664 0.003773 0.002616
    ## Cumulative Proportion 0.959084 0.968719 0.977062 0.982726 0.986499 0.989115
    ##                            PC14      PC15      PC16      PC17      PC18
    ## Eigenvalue            0.0007008 0.0006579 0.0005787 0.0005173 0.0004239
    ## Proportion Explained  0.0021048 0.0019759 0.0017379 0.0015537 0.0012730
    ## Cumulative Proportion 0.9912199 0.9931958 0.9949337 0.9964874 0.9977603
    ##                            PC19      PC20      PC21      PC22
    ## Eigenvalue            0.0003877 0.0001510 0.0001172 8.983e-05
    ## Proportion Explained  0.0011643 0.0004536 0.0003521 2.698e-04
    ## Cumulative Proportion 0.9989246 0.9993781 0.9997302 1.000e+00

``` r
goodness(rda.veg, display = "species", choices = c(1,2), model = "CCA", addprevious = "TRUE")
```

    ##               RDA1       RDA2
    ## AF00    0.03548430 0.05128312
    ## AF01           NaN        NaN
    ## AF02           NaN        Inf
    ## AF04           NaN        NaN
    ## AF06           NaN        NaN
    ## AF09           NaN        NaN
    ## AF10           NaN        NaN
    ## AF13           NaN        NaN
    ## AF15           NaN        NaN
    ## AG00           NaN        NaN
    ## AG02           NaN        NaN
    ## AIDK    0.08468012 0.08935516
    ## AL      0.03565159 0.06090542
    ## AMBRO   0.06071126 0.07179909
    ## AMSIN          NaN        NaN
    ## ARPU9   0.03548430 0.05128312
    ## ASTRA          NaN        NaN
    ## BAMU           NaN        NaN
    ## BRASS          NaN        NaN
    ## BRRU2   0.01759693 0.06231440
    ## CHAMA15 0.06278210 0.07111670
    ## CHBR           NaN        NaN
    ## CRYPT   0.06873365 0.13262163
    ## DAPU3          NaN        NaN
    ## DAPU7   0.09712800 0.12080578
    ## DESCU          NaN        NaN
    ## DICA14  0.03565159 0.06090542
    ## ENFA    0.04228433 0.05892754
    ## ERCI6   0.06913185 0.07061627
    ## ERDI2          NaN        NaN
    ## GUSA2   0.06903454 0.09977108
    ## HEHIC          NaN        NaN
    ## HT             NaN        NaN
    ## L       0.16688217 0.21776787
    ## LASE           NaN        NaN
    ## LEPID          NaN        NaN
    ## LOHU2   0.03518224 0.03879560
    ## LOSTT          NaN        NaN
    ## LUPIN          NaN        NaN
    ## LUSP2          NaN        NaN
    ## N              NaN        NaN
    ## ONAC           NaN        NaN
    ## ONPI           NaN        NaN
    ## OS*     0.42749658 0.42787032
    ## PECTO   0.01542280 0.01583592
    ## PF00    0.04225493 0.05133835
    ## PG00    0.02853964 0.04072116
    ## PLAGI          NaN        NaN
    ## PLANT          NaN        NaN
    ## SCHIS          NaN        NaN
    ## SH00    0.09221134 0.11654868
    ## SH01           NaN        NaN
    ## SH02    0.02330985 0.02363665
    ## SH03           NaN        NaN
    ## SISYM          NaN        NaN
    ## SL      0.31399309 0.33325295
    ## SPHAE          NaN        NaN
    ## STEPH          NaN        NaN
    ## STGN           NaN        NaN
    ## VUOC           NaN        NaN

``` r
RsquareAdj(rda.veg)
```

    ## $r.squared
    ## [1] 0.2266088
    ## 
    ## $adj.r.squared
    ## [1] 0.1866876

``` r
scores(rda.veg, choices=c(1,2), display="bp")
```

    ##                                          RDA1        RDA2
    ## Plot_TypeSod                      0.892049682  0.03870759
    ## Burn_SeverityMedium               0.375368690 -0.25919503
    ## Burn_SeverityHigh                -0.002437956 -0.11080644
    ## Plot_TypeSod:Burn_SeverityMedium  0.593412029 -0.40210038
    ## Plot_TypeSod:Burn_SeverityHigh    0.481269683  0.53030091
    ## attr(,"const")
    ## [1] 2.363223

``` r
scores(rda.veg, choices=c(1,2), display = "species")
```

    ##                 RDA1          RDA2
    ## AF00     0.005506057  6.067009e-03
    ## AF01     0.000000000  0.000000e+00
    ## AF02     0.000000000  3.907924e-17
    ## AF04     0.000000000  0.000000e+00
    ## AF06     0.000000000  0.000000e+00
    ## AF09     0.000000000  0.000000e+00
    ## AF10     0.000000000  0.000000e+00
    ## AF13     0.000000000  0.000000e+00
    ## AF15     0.000000000  0.000000e+00
    ## AG00     0.000000000  0.000000e+00
    ## AG02     0.000000000  0.000000e+00
    ## AIDK     0.032103250 -1.104008e-02
    ## AL      -0.006635651 -9.185330e-03
    ## AMBRO    0.037259595 -2.151809e-02
    ## AMSIN    0.000000000  0.000000e+00
    ## ARPU9    0.010233783  1.127639e-02
    ## ASTRA    0.000000000  0.000000e+00
    ## BAMU     0.000000000  0.000000e+00
    ## BRASS    0.000000000  0.000000e+00
    ## BRRU2    0.099401085 -1.808319e-01
    ## CHAMA15  0.040283138 -4.603674e-02
    ## CHBR     0.000000000  0.000000e+00
    ## CRYPT    0.049268931 -9.119949e-02
    ## DAPU3    0.000000000  0.000000e+00
    ## DAPU7    0.066290434  4.285177e-02
    ## DESCU    0.000000000  0.000000e+00
    ## DICA14  -0.010299357 -1.425678e-02
    ## ENFA    -0.034196146  3.134202e-02
    ## ERCI6    0.084260473 -1.792670e-02
    ## ERDI2    0.000000000  0.000000e+00
    ## GUSA2    0.030869203  3.401412e-02
    ## HEHIC    0.000000000  0.000000e+00
    ## HT       0.000000000  0.000000e+00
    ## L        0.314315752  2.291910e-01
    ## LASE     0.000000000  0.000000e+00
    ## LEPID    0.000000000  0.000000e+00
    ## LOHU2    0.024012479  1.361516e-02
    ## LOSTT    0.000000000  0.000000e+00
    ## LUPIN    0.000000000  0.000000e+00
    ## LUSP2    0.000000000  0.000000e+00
    ## N        0.000000000  0.000000e+00
    ## ONAC     0.000000000  0.000000e+00
    ## ONPI     0.000000000  0.000000e+00
    ## OS*     -0.834344822 -2.543009e-02
    ## PECTO    0.003831525 -2.780468e-03
    ## PF00     0.007074021 -4.793409e-03
    ## PG00     0.012464851  1.174774e-02
    ## PLAGI    0.000000000  0.000000e+00
    ## PLANT    0.000000000  0.000000e+00
    ## SCHIS    0.000000000  0.000000e+00
    ## SH00     0.022848364  2.220223e-02
    ## SH01     0.000000000  0.000000e+00
    ## SH02     0.002998708 -1.872683e-03
    ## SH03     0.000000000  0.000000e+00
    ## SISYM    0.000000000  0.000000e+00
    ## SL       0.481010213 -1.463012e-01
    ## SPHAE    0.000000000  0.000000e+00
    ## STEPH    0.000000000  0.000000e+00
    ## STGN     0.000000000  0.000000e+00
    ## VUOC     0.000000000  0.000000e+00
    ## attr(,"const")
    ## [1] 2.363223

Now plot the whole thing.

``` r
#### pre-plot prep ####

## Site scores
site_df <- as.data.frame(scores(rda.veg, display = "sites", scaling = 2))
site_df$SiteID <- rownames(site_df)

## Join Plot_Type by rownames
site_df$Plot_Type <- tx.2025[site_df$SiteID, "Plot_Type"]

## Get pecies scores 
sp_df <- as.data.frame(scores(rda.veg, display = "species", scaling = 2))
sp_df$species <- rownames(sp_df)

## Compute vector lengths for species
sp_df <- sp_df %>%
  mutate(vec_len = sqrt(RDA1^2 + RDA2^2))

## remove "off-sod" 

sp_df <- sp_df %>%
  filter(species != "OS*")

## get axis labels with proportion explained
eig <- summary(rda.veg)$cont$importance["Proportion Explained", ]

xlab <- paste0("RDA1 (", round(100 * eig[1], 1), "%)")
ylab <- paste0("RDA2 (", round(100 * eig[2], 1), "%)")

## get R-squared adjusted value
r2_adj <- RsquareAdj(rda.veg)$adj.r.squared
r2_lab <- paste0("Adj. R² = ", round(r2_adj, 3))

#### Reduce label clutter --> keep only top 10% of species to show most influential ones ####

## Keep top 10% longest vectors
len_cut <- quantile(sp_df$vec_len, 0.90, na.rm = TRUE)

sp_df_filt <- sp_df %>%
  filter(vec_len >= len_cut)

#### Plot ####

RDA_veg_Plot <- ggplot() +
  ylim(-1.5, 1.5) +
  xlim(-1.5, 1) +
  geom_point(
    data = site_df,
    aes(RDA1, RDA2, color = Plot_Type),
    size = 2.6,
    alpha = 0.85) +
  geom_segment(
    data = sp_df_filt,
    aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
    arrow = arrow(length = unit(0.18, "cm")),
    color = "grey30") +
geom_text_repel(
    data = sp_df_filt,
    aes(RDA1, RDA2, label = species),
    size = 4,
    color = "black",
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size = 0.3) +
  scale_color_manual(
    values = c(
      Sod    = "#d8b365",
      Control = "#5ab4ac"),
    name = "Plot type") +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = r2_lab,
    hjust = 1.1, vjust = 1.5,
    size = 5) +
  theme_bw() +
  labs(
    x = xlab,
    y = ylab) +
  theme(
    axis.title.x = element_text(color = "black", size = 12, margin = margin(t = 10)),
    axis.title.y = element_text(color = "black", size = 12, margin = margin(r = 10)),
    axis.text = element_text(color = "black", size = 12),
    legend.text = element_text(color = "black", size = 12),
    legend.title = element_text(color = "black", size = 12),
    legend.position = "bottom")

RDA_veg_Plot
```

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_point()`).

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/veg%20plot%20RDA-1.png)<!-- -->

## 05.c Knit plot together

``` r
library(cowplot)

RDA_grid <- plot_grid(
  RDA_soil_plot,
  RDA_veg_Plot,
  align = "hv",
  labels = "AUTO"
)
```

    ## Warning: Removed 1 row containing missing values or values outside the scale range
    ## (`geom_point()`).

``` r
ggsave(filename = "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/RDA_grid.pdf", plot = RDA_grid, width = 9, height = 7, units = "in")
```

# 06. GlmmTMB with OrdBeta

Bolker suggested trying ordered Beta in my dataset because it’s tough to
separate into a perfect binomial model (1 versus zero) without
squinting.

First step is to just try ordered Beta to begin with; THEN, if it’s
still problematic due to quasi-complete separation, we can add a
regularizing prior or perform Firth’s Penalized Regression to try and
deal with this.

## 06.a LSBC Cover

``` r
## convert to beta model proportions (0-1, not 0-100)

sum(nCT_cover_LSBC$LSBC == 100, na.rm = TRUE) ## no values of 100 (unsurprising)
```

    ## [1] 0

``` r
sum(nCT_cover_LSBC$LSBC == 0, na.rm = TRUE) ## 173
```

    ## [1] 173

``` r
nCT_cover_LSBC <- nCT_cover_LSBC %>%
  mutate(LSBC_prop = LSBC/100)

#### Start with maximal hypothetical model ####

## data exploration (visual)
ggplot(data = nCT_cover_LSBC, aes(x = Treatment, y = LSBC, fill = Burn_Sev)) +
  geom_boxplot() +
  facet_wrap(Site~Season_Year)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LSBC%20with%20Ordbeta-1.png)<!-- -->

``` r
  ## seems like there is an interaction between Season*Treatment*Burn_Sev, but Site is additive

#### Maximal Model, OrdBeta ####

OB.1 <- glmmTMB(LSBC_prop ~ Treatment*Season_Year*Burn_Sev + Site + (1|Plot),
                data = nCT_cover_LSBC,
                family = ordbeta())
```

    ## Warning in finalizeTMB(TMBStruc, obj, fit, h, data.tmb.old): Model convergence
    ## problem; singular convergence (7). See vignette('troubleshooting'),
    ## help('diagnose')

``` r
## try simplifying interactions

OB.2 <- glmmTMB(LSBC_prop ~ Treatment*Season_Year + Treatment*Burn_Sev + Site + (1|Plot),
                data = nCT_cover_LSBC,
                family = ordbeta())

summary(OB.2)
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          LSBC_prop ~ Treatment * Season_Year + Treatment * Burn_Sev +  
    ##     Site + (1 | Plot)
    ## Data: nCT_cover_LSBC
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -188.3    -118.4     112.2    -224.3       342 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.0815   0.2855  
    ## Number of obs: 360, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 25.5 
    ## 
    ## Conditional model:
    ##                                       Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                           -5.34136    0.57257  -9.329  < 2e-16 ***
    ## TreatmentSod                           5.67899    0.57533   9.871  < 2e-16 ***
    ## Season_YearSpring_2024                 0.95388    0.52149   1.829  0.06738 .  
    ## Season_YearWinter_2024               -20.21690 9410.86758  -0.002  0.99829    
    ## Season_YearSpring_2025                 0.87442    0.52231   1.674  0.09410 .  
    ## Burn_SevMedium                         0.32056    0.47187   0.679  0.49692    
    ## Burn_SevHigh                           0.32801    0.47383   0.692  0.48877    
    ## Site315_road                           0.12348    0.12962   0.953  0.34075    
    ## Site318/318                           -0.06967    0.12895  -0.540  0.58903    
    ## TreatmentSod:Season_YearSpring_2024   -1.67066    0.52827  -3.163  0.00156 ** 
    ## TreatmentSod:Season_YearWinter_2024   17.84317 9410.86758   0.002  0.99849    
    ## TreatmentSod:Season_YearSpring_2025   -3.11750    0.53202  -5.860 4.64e-09 ***
    ## TreatmentSod:Burn_SevMedium           -0.10403    0.49057  -0.212  0.83206    
    ## TreatmentSod:Burn_SevHigh             -0.19445    0.49228  -0.395  0.69285    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Let's exclude the Season immediately after the reburn just for curiosity's sake since it seems to be causing problems

no_reburn_LSBC <- nCT_cover_LSBC %>%
  filter(Season_Year != "Winter_2024")

## try max mod again 

OB.3 <- glmmTMB(LSBC_prop ~ Treatment*Season_Year*Burn_Sev + Site + (1|Plot),
                data = no_reburn_LSBC,
                family = ordbeta())
```

    ## Warning in finalizeTMB(TMBStruc, obj, fit, h, data.tmb.old): Model convergence
    ## problem; singular convergence (7). See vignette('troubleshooting'),
    ## help('diagnose')

``` r
## simplify

OB.4 <- glmmTMB(LSBC_prop ~ Treatment*Season_Year + Treatment*Burn_Sev + Site + (1|Plot),
                data = no_reburn_LSBC,
                family = ordbeta())

summary(OB.4) ## AIC = -181.3
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          LSBC_prop ~ Treatment * Season_Year + Treatment * Burn_Sev +  
    ##     Site + (1 | Plot)
    ## Data: no_reburn_LSBC
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -181.3    -123.7     106.6    -213.3       254 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.08394  0.2897  
    ## Number of obs: 270, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 34.5 
    ## 
    ## Conditional model:
    ##                                     Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                          -5.3540     0.5782  -9.260  < 2e-16 ***
    ## TreatmentSod                          5.7530     0.5802   9.915  < 2e-16 ***
    ## Season_YearSpring_2024                0.9424     0.5133   1.836  0.06635 .  
    ## Season_YearSpring_2025                0.8339     0.5155   1.618  0.10574    
    ## Burn_SevMedium                        0.3576     0.4596   0.778  0.43651    
    ## Burn_SevHigh                          0.3542     0.4622   0.766  0.44345    
    ## Site315_road                          0.1724     0.1276   1.351  0.17664    
    ## Site318/318                          -0.0616     0.1273  -0.484  0.62846    
    ## TreatmentSod:Season_YearSpring_2024  -1.6639     0.5184  -3.210  0.00133 ** 
    ## TreatmentSod:Season_YearSpring_2025  -3.1089     0.5232  -5.942 2.82e-09 ***
    ## TreatmentSod:Burn_SevMedium          -0.3172     0.4782  -0.663  0.50703    
    ## TreatmentSod:Burn_SevHigh            -0.2863     0.4805  -0.596  0.55134    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## model diagnostics

sim_res <- simulateResiduals(OB.4, n = 1000)
plot(sim_res)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LSBC%20with%20Ordbeta-2.png)<!-- -->

``` r
testDispersion(sim_res) ## disp = 0.5433
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LSBC%20with%20Ordbeta-3.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.54334, p-value = 0.01
    ## alternative hypothesis: two.sided

``` r
    ## moderate underdispersion

## get rid of treatment/Burn_sev interaction 

OB.5 <- glmmTMB(LSBC_prop ~ Treatment*Season_Year + Burn_Sev + Site + (1|Plot),
                data = no_reburn_LSBC,
                family = ordbeta())

summary(OB.5) ## AIC = -184.8
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          LSBC_prop ~ Treatment * Season_Year + Burn_Sev + Site + (1 |  
    ##     Plot)
    ## Data: no_reburn_LSBC
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -184.8    -134.4     106.4    -212.8       256 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.0834   0.2888  
    ## Number of obs: 270, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 34.4 
    ## 
    ## Conditional model:
    ##                                     Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                         -5.15770    0.50374 -10.239  < 2e-16 ***
    ## TreatmentSod                         5.54326    0.49578  11.181  < 2e-16 ***
    ## Season_YearSpring_2024               0.92927    0.51411   1.808  0.07068 .  
    ## Season_YearSpring_2025               0.82473    0.51588   1.599  0.10989    
    ## Burn_SevMedium                       0.06469    0.12655   0.511  0.60923    
    ## Burn_SevHigh                         0.08965    0.12638   0.709  0.47807    
    ## Site315_road                         0.16739    0.12713   1.317  0.18793    
    ## Site318/318                         -0.06240    0.12722  -0.490  0.62379    
    ## TreatmentSod:Season_YearSpring_2024 -1.65070    0.51926  -3.179  0.00148 ** 
    ## TreatmentSod:Season_YearSpring_2025 -3.09962    0.52364  -5.919 3.23e-09 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
sim_res <- simulateResiduals(OB.5, n = 1000)
plot(sim_res)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LSBC%20with%20Ordbeta-4.png)<!-- -->

``` r
testDispersion(sim_res) ## disp = 0.549
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LSBC%20with%20Ordbeta-5.png)<!-- -->

    ## 
    ##  DHARMa nonparametric dispersion test via sd of residuals fitted vs.
    ##  simulated
    ## 
    ## data:  simulationOutput
    ## dispersion = 0.54924, p-value = 0.004
    ## alternative hypothesis: two.sided

``` r
Anova(OB.5)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: LSBC_prop
    ##                          Chisq Df Pr(>Chisq)    
    ## Treatment             170.5116  1  < 2.2e-16 ***
    ## Season_Year           643.7751  2  < 2.2e-16 ***
    ## Burn_Sev                0.5354  2     0.7651    
    ## Site                    3.4680  2     0.1766    
    ## Treatment:Season_Year  36.9268  2  9.582e-09 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Get a neat Anova table

``` r
library(flextable)
```

    ## 
    ## Attaching package: 'flextable'

    ## The following object is masked from 'package:purrr':
    ## 
    ##     compose

``` r
aov_tab_lsbc <- Anova(OB.5, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

``` r
write.csv(aov_tab_lsbc, "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/anova_table_lsbc.csv")
```

Try to understand estimates in terms of probability or log odds:

``` r
intercept <- -5.15770
plogis(intercept) ## 0.006%
```

    ## [1] 0.005721991

Emmeans for lsbc model:

``` r
## treatment * SY
emm_trt_szn <- emmeans(OB.5, ~ Treatment*Season_Year)
pairs(emm_trt_szn)
```

    ##  contrast                                  estimate     SE  df z.ratio p.value
    ##  Control Winter_2023 - Sod Winter_2023       -5.543 0.4958 Inf -11.181  <.0001
    ##  Control Winter_2023 - Control Spring_2024   -0.929 0.5141 Inf  -1.808  0.4608
    ##  Control Winter_2023 - Sod Spring_2024       -4.822 0.4952 Inf  -9.736  <.0001
    ##  Control Winter_2023 - Control Spring_2025   -0.825 0.5159 Inf  -1.599  0.5994
    ##  Control Winter_2023 - Sod Spring_2025       -3.268 0.4941 Inf  -6.615  <.0001
    ##  Sod Winter_2023 - Control Spring_2024        4.614 0.3414 Inf  13.514  <.0001
    ##  Sod Winter_2023 - Sod Spring_2024            0.721 0.0727 Inf   9.921  <.0001
    ##  Sod Winter_2023 - Control Spring_2025        4.719 0.3376 Inf  13.978  <.0001
    ##  Sod Winter_2023 - Sod Spring_2025            2.275 0.0875 Inf  25.999  <.0001
    ##  Control Spring_2024 - Sod Spring_2024       -3.893 0.3407 Inf -11.425  <.0001
    ##  Control Spring_2024 - Control Spring_2025    0.105 0.3932 Inf   0.266  0.9998
    ##  Control Spring_2024 - Sod Spring_2025       -2.339 0.3399 Inf  -6.881  <.0001
    ##  Sod Spring_2024 - Control Spring_2025        3.997 0.3368 Inf  11.869  <.0001
    ##  Sod Spring_2024 - Sod Spring_2025            1.553 0.0864 Inf  17.969  <.0001
    ##  Control Spring_2025 - Sod Spring_2025       -2.444 0.3357 Inf  -7.278  <.0001
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 6 estimates

``` r
cld(emm_trt_szn)
```

    ##  Treatment Season_Year emmean     SE  df asymp.LCL asymp.UCL .group
    ##  Control   Winter_2023 -5.071 0.4915 Inf     -6.03    -4.108  1    
    ##  Control   Spring_2025 -4.247 0.3310 Inf     -4.90    -3.598  1    
    ##  Control   Spring_2024 -4.142 0.3350 Inf     -4.80    -3.485  1    
    ##  Sod       Spring_2025 -1.803 0.0826 Inf     -1.96    -1.641   2   
    ##  Sod       Spring_2024 -0.249 0.0668 Inf     -0.38    -0.118    3  
    ##  Sod       Winter_2023  0.472 0.0673 Inf      0.34     0.604     4 
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the logit (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 6 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
#### Rename Cols ####

# lsbc_sy_trt_bs <- lsbc_sy_trt_bs %>%
#   rename(Treatment = group) %>%
#   rename(Burn_Sev= facet) %>%
#   rename(Season_Year = x)
# 
# levels(no_reburn_LSBC$Season_Year)
# levels(lsbc_sy_trt_bs$Season_Year)

#### Calculate Raw Means and SEs ####

lsbc_sum_noRB <- no_reburn_LSBC %>%
  group_by(Treatment, Burn_Sev, Season_Year) %>%
  summarize(
    n = n(),
    mean_lsbc = mean(LSBC_prop, na.rm = TRUE),
    sd_lsbc   = sd(LSBC_prop, na.rm = TRUE),
    se_lsbc   = sd_lsbc / sqrt(n),
    .groups = "drop"
  )

str(lsbc_sum_noRB)
```

    ## tibble [18 × 7] (S3: tbl_df/tbl/data.frame)
    ##  $ Treatment  : chr [1:18] "Control" "Control" "Control" "Control" ...
    ##  $ Burn_Sev   : Factor w/ 3 levels "Low","Medium",..: 1 1 1 2 2 2 3 3 3 1 ...
    ##  $ Season_Year: Factor w/ 4 levels "Winter_2023",..: 1 2 4 1 2 4 1 2 4 1 ...
    ##  $ n          : int [1:18] 15 15 15 15 15 15 15 15 15 15 ...
    ##  $ mean_lsbc  : num [1:18] 0 0.00222 0.00444 0.00333 0.00889 ...
    ##  $ sd_lsbc    : num [1:18] 0 0.00586 0.00989 0.01291 0.02587 ...
    ##  $ se_lsbc    : num [1:18] 0 0.00151 0.00255 0.00333 0.00668 ...

``` r
#### Plot ####

raw_means_LSBC <- ggplot(data = no_reburn_LSBC) +
  ylim(0,1) +
  geom_jitter(
    aes(
      x = Treatment,
      y = LSBC_prop,
      color = Burn_Sev),
    position = position_jitterdodge(
      jitter.width  = 0.25,
      jitter.height = 0,   
      dodge.width   = 0.8),
    alpha = 0.6,
    size = 2.5) +
  ### RAW means and SEs ####
  geom_point(
    data = lsbc_sum_noRB,
    aes(
      x = Treatment,
      y = mean_lsbc,
      group = Burn_Sev),
    position = position_dodge(width = 0.8),
    color = "black",
    size = 4,
    shape = 17) +
  geom_errorbar(
    data = lsbc_sum_noRB,
    aes(
      x = Treatment,
      ymin = mean_lsbc - se_lsbc,
      ymax = mean_lsbc + se_lsbc,
      group = Burn_Sev),
    position = position_dodge(width = 0.8),
    color = "black",
    width = 0.3) +
  scale_color_manual(values = c_Pal) +
  scale_fill_manual(values = c_Pal) +
  facet_wrap(~Season_Year) +
  ylab("Proportion of Late-Successional Biocrust Cover") +
  theme_light() +
  theme(
    axis.title = element_text()
  ) +
  theme(
    axis.text = element_text(color = 'black', size = 12),
    #axis.title.x = element_text(color = 'black', size = 12, margin = margin(t = 10)),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 10)),
    strip.background = element_rect(fill = 'black'),
    strip.text = element_text(color = 'white', size = 12),
    legend.position = "bottom",
    legend.text = element_text(color = 'black', size = 12),
    legend.title = element_text(color = 'black', size = 12))

raw_means_LSBC
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/raw_means_LSBC.pdf", plot = raw_means_LSBC, height = 5, width = 6)
```

## 06.b ANNGRASS Cover

``` r
## convert to beta model proportions (0-1, not 0-100)

sum(nCT_cover_anngrass$ANNGRASS == 100, na.rm = TRUE) ## 2 values of 100
```

    ## [1] 2

``` r
sum(nCT_cover_anngrass$ANNGRASS == 0, na.rm = TRUE) ## 93 zero values
```

    ## [1] 93

``` r
nCT_cover_anngrass <- nCT_cover_anngrass %>%
  mutate(anngrass_prop = ANNGRASS/100)

#### Run Model ####

#### Start with maximal hypothetical model ####

## data exploration (visual)
ggplot(data = nCT_cover_anngrass, aes(x = Treatment, y = ANNGRASS, fill = Burn_Sev)) +
  geom_boxplot() +
  facet_wrap(Site~Season_Year)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/ANNGRASS%20ordbeta-1.png)<!-- -->

``` r
  ## seems like there is an interaction between Burn_Sev*Treatment*Season_Year, but Site can start as additive

#### Model w OrdBeta ####

vOB.1 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment*Burn_Sev + Site + (1|Plot),
                 data = nCT_cover_anngrass,
                 family = ordbeta())

summary(vOB.1)
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          
    ## anngrass_prop ~ Season_Year * Treatment * Burn_Sev + Site + (1 |      Plot)
    ## Data: nCT_cover_anngrass
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -274.0    -157.5     167.0    -334.0       330 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.6286   0.7928  
    ## Number of obs: 360, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 23.5 
    ## 
    ## Conditional model:
    ##                                                      Estimate Std. Error
    ## (Intercept)                                        -1.437e+00  2.845e-01
    ## Season_YearSpring_2024                              1.787e+00  1.840e-01
    ## Season_YearWinter_2024                              1.070e+00  1.852e-01
    ## Season_YearSpring_2025                              1.753e-02  2.029e-01
    ## TreatmentSod                                       -2.311e+01  7.339e+03
    ## Burn_SevMedium                                      1.889e-01  3.553e-01
    ## Burn_SevHigh                                        5.390e-01  3.494e-01
    ## Site315_road                                       -9.096e-01  2.332e-01
    ## Site318/318                                        -4.511e-01  2.272e-01
    ## Season_YearSpring_2024:TreatmentSod                 2.043e+01  7.339e+03
    ## Season_YearWinter_2024:TreatmentSod                 2.080e+01  7.339e+03
    ## Season_YearSpring_2025:TreatmentSod                 2.159e+01  7.339e+03
    ## Season_YearSpring_2024:Burn_SevMedium               1.340e-01  2.626e-01
    ## Season_YearWinter_2024:Burn_SevMedium               3.625e-01  2.571e-01
    ## Season_YearSpring_2025:Burn_SevMedium              -1.816e-01  2.940e-01
    ## Season_YearSpring_2024:Burn_SevHigh                -2.750e-01  2.488e-01
    ## Season_YearWinter_2024:Burn_SevHigh                -4.680e-01  2.690e-01
    ## Season_YearSpring_2025:Burn_SevHigh                -1.017e+00  2.883e-01
    ## TreatmentSod:Burn_SevMedium                         1.950e+01  7.339e+03
    ## TreatmentSod:Burn_SevHigh                          -1.194e+01  1.051e+06
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevMedium -1.968e+01  7.339e+03
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevMedium -1.981e+01  7.339e+03
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevMedium -1.966e+01  7.339e+03
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevHigh    1.155e+01  1.051e+06
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevHigh    1.135e+01  1.051e+06
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevHigh    1.250e+01  1.051e+06
    ##                                                    z value Pr(>|z|)    
    ## (Intercept)                                         -5.049 4.44e-07 ***
    ## Season_YearSpring_2024                               9.711  < 2e-16 ***
    ## Season_YearWinter_2024                               5.778 7.57e-09 ***
    ## Season_YearSpring_2025                               0.086 0.931149    
    ## TreatmentSod                                        -0.003 0.997487    
    ## Burn_SevMedium                                       0.532 0.595047    
    ## Burn_SevHigh                                         1.542 0.122984    
    ## Site315_road                                        -3.900 9.62e-05 ***
    ## Site318/318                                         -1.986 0.047066 *  
    ## Season_YearSpring_2024:TreatmentSod                  0.003 0.997779    
    ## Season_YearWinter_2024:TreatmentSod                  0.003 0.997739    
    ## Season_YearSpring_2025:TreatmentSod                  0.003 0.997652    
    ## Season_YearSpring_2024:Burn_SevMedium                0.510 0.609787    
    ## Season_YearWinter_2024:Burn_SevMedium                1.410 0.158564    
    ## Season_YearSpring_2025:Burn_SevMedium               -0.618 0.536746    
    ## Season_YearSpring_2024:Burn_SevHigh                 -1.105 0.269145    
    ## Season_YearWinter_2024:Burn_SevHigh                 -1.740 0.081868 .  
    ## Season_YearSpring_2025:Burn_SevHigh                 -3.528 0.000419 ***
    ## TreatmentSod:Burn_SevMedium                          0.003 0.997880    
    ## TreatmentSod:Burn_SevHigh                            0.000 0.999991    
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevMedium  -0.003 0.997860    
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevMedium  -0.003 0.997847    
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevMedium  -0.003 0.997863    
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevHigh     0.000 0.999991    
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevHigh     0.000 0.999991    
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevHigh     0.000 0.999991    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
  ## model converges but many of the interax are not significant --> Get rid of 3x interax first

## Decompose 3x interax

vOB.2 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment+ Season_Year*Burn_Sev + Treatment*Burn_Sev + Site + (1|Plot),
                 data = nCT_cover_anngrass,
                 family = ordbeta())

summary(vOB.2) ## AIC = -269.9
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          
    ## anngrass_prop ~ Season_Year * Treatment + Season_Year * Burn_Sev +  
    ##     Treatment * Burn_Sev + Site + (1 | Plot)
    ## Data: nCT_cover_anngrass
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -269.9    -176.7     159.0    -317.9       336 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.6238   0.7898  
    ## Number of obs: 360, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 22.9 
    ## 
    ## Conditional model:
    ##                                       Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                           -1.45497    0.28466  -5.111 3.20e-07 ***
    ## Season_YearSpring_2024                 1.82937    0.18247  10.026  < 2e-16 ***
    ## Season_YearWinter_2024                 1.12594    0.18342   6.139 8.33e-10 ***
    ## Season_YearSpring_2025                -0.02156    0.20082  -0.107  0.91450    
    ## TreatmentSod                          -4.95943    0.65712  -7.547 4.44e-14 ***
    ## Burn_SevMedium                         0.26764    0.35375   0.757  0.44931    
    ## Burn_SevHigh                           0.54108    0.34946   1.548  0.12154    
    ## Site315_road                          -0.90930    0.23254  -3.910 9.22e-05 ***
    ## Site318/318                           -0.46119    0.22661  -2.035  0.04183 *  
    ## Season_YearSpring_2024:TreatmentSod    2.19352    0.57861   3.791  0.00015 ***
    ## Season_YearWinter_2024:TreatmentSod    2.48376    0.58143   4.272 1.94e-05 ***
    ## Season_YearSpring_2025:TreatmentSod    3.69464    0.58758   6.288 3.22e-10 ***
    ## Season_YearSpring_2024:Burn_SevMedium  0.04001    0.25288   0.158  0.87430    
    ## Season_YearWinter_2024:Burn_SevMedium  0.24466    0.24974   0.980  0.32725    
    ## Season_YearSpring_2025:Burn_SevMedium -0.26008    0.28026  -0.928  0.35342    
    ## Season_YearSpring_2024:Burn_SevHigh   -0.32128    0.24289  -1.323  0.18591    
    ## Season_YearWinter_2024:Burn_SevHigh   -0.55535    0.26000  -2.136  0.03268 *  
    ## Season_YearSpring_2025:Burn_SevHigh   -0.81362    0.27115  -3.001  0.00269 ** 
    ## TreatmentSod:Burn_SevMedium           -0.10871    0.46624  -0.233  0.81563    
    ## TreatmentSod:Burn_SevHigh             -0.21097    0.46891  -0.450  0.65278    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Get rid of Tx*Burn_Sev Interax ####

vOB.3 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment+ Season_Year*Burn_Sev + Site + (1|Plot),
                 data = nCT_cover_anngrass,
                 family = ordbeta())

summary(vOB.3) ## AIC = -273.7
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          
    ## anngrass_prop ~ Season_Year * Treatment + Season_Year * Burn_Sev +  
    ##     Site + (1 | Plot)
    ## Data: nCT_cover_anngrass
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -273.7    -188.2     158.9    -317.7       338 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.6255   0.7909  
    ## Number of obs: 360, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 22.9 
    ## 
    ## Conditional model:
    ##                                       Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                           -1.41373    0.26476  -5.340 9.31e-08 ***
    ## Season_YearSpring_2024                 1.83344    0.18220  10.063  < 2e-16 ***
    ## Season_YearWinter_2024                 1.12902    0.18319   6.163 7.14e-10 ***
    ## Season_YearSpring_2025                -0.01655    0.20032  -0.083 0.934173    
    ## TreatmentSod                          -5.06817    0.59684  -8.492  < 2e-16 ***
    ## Burn_SevMedium                         0.22563    0.30347   0.744 0.457179    
    ## Burn_SevHigh                           0.45962    0.29904   1.537 0.124296    
    ## Site315_road                          -0.91078    0.23280  -3.912 9.14e-05 ***
    ## Site318/318                           -0.45955    0.22684  -2.026 0.042781 *  
    ## Season_YearSpring_2024:TreatmentSod    2.19303    0.57869   3.790 0.000151 ***
    ## Season_YearWinter_2024:TreatmentSod    2.48777    0.58147   4.278 1.88e-05 ***
    ## Season_YearSpring_2025:TreatmentSod    3.69830    0.58758   6.294 3.09e-10 ***
    ## Season_YearSpring_2024:Burn_SevMedium  0.03652    0.25242   0.145 0.884977    
    ## Season_YearWinter_2024:Burn_SevMedium  0.24101    0.24939   0.966 0.333839    
    ## Season_YearSpring_2025:Burn_SevMedium -0.26566    0.27946  -0.951 0.341782    
    ## Season_YearSpring_2024:Burn_SevHigh   -0.33010    0.24215  -1.363 0.172827    
    ## Season_YearWinter_2024:Burn_SevHigh   -0.56294    0.25963  -2.168 0.030139 *  
    ## Season_YearSpring_2025:Burn_SevHigh   -0.82290    0.27037  -3.044 0.002337 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## model diagnostics 

sim_res <- simulateResiduals(vOB.3, n = 1000)
plot(sim_res)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/ANNGRASS%20ordbeta-2.png)<!-- -->

``` r
Anova(vOB.3)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: anngrass_prop
    ##                          Chisq Df Pr(>Chisq)    
    ## Season_Year           374.8258  3  < 2.2e-16 ***
    ## Treatment             155.7610  1  < 2.2e-16 ***
    ## Burn_Sev                1.6401  2  0.4404099    
    ## Site                   15.3308  2  0.0004688 ***
    ## Season_Year:Treatment  69.6421  3  5.092e-15 ***
    ## Season_Year:Burn_Sev   17.8082  6  0.0067297 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Maybe try dropping Season/BS interaction?

vOB.4 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment+ Burn_Sev + Site + (1|Plot),
                 data = nCT_cover_anngrass,
                 family = ordbeta())

summary(vOB.4) ## AIC = -268.8 --> worse fit 
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          
    ## anngrass_prop ~ Season_Year * Treatment + Burn_Sev + Site + (1 |      Plot)
    ## Data: nCT_cover_anngrass
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -268.8    -206.6     150.4    -300.8       344 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.6073   0.7793  
    ## Number of obs: 360, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 21.1 
    ## 
    ## Conditional model:
    ##                                     Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                         -1.27743    0.23494  -5.437 5.41e-08 ***
    ## Season_YearSpring_2024               1.71743    0.11158  15.392  < 2e-16 ***
    ## Season_YearWinter_2024               1.03557    0.11261   9.196  < 2e-16 ***
    ## Season_YearSpring_2025              -0.38277    0.12531  -3.055 0.002254 ** 
    ## TreatmentSod                        -5.02810    0.59566  -8.441  < 2e-16 ***
    ## Burn_SevMedium                       0.26709    0.22796   1.172 0.241333    
    ## Burn_SevHigh                         0.01887    0.22874   0.083 0.934240    
    ## Site315_road                        -0.87983    0.23073  -3.813 0.000137 ***
    ## Site318/318                         -0.44313    0.22473  -1.972 0.048625 *  
    ## Season_YearSpring_2024:TreatmentSod  2.18779    0.57882   3.780 0.000157 ***
    ## Season_YearWinter_2024:TreatmentSod  2.47534    0.58116   4.259 2.05e-05 ***
    ## Season_YearSpring_2025:TreatmentSod  3.69888    0.58819   6.289 3.20e-10 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
sim_res <- simulateResiduals(vOB.4, n = 1000)
plot(sim_res)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/ANNGRASS%20ordbeta-3.png)<!-- -->

``` r
Anova(vOB.4)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: anngrass_prop
    ##                          Chisq Df Pr(>Chisq)    
    ## Season_Year           350.6192  3  < 2.2e-16 ***
    ## Treatment             152.5093  1  < 2.2e-16 ***
    ## Burn_Sev                1.7173  2  0.4237244    
    ## Site                   14.5642  2  0.0006877 ***
    ## Season_Year:Treatment  68.3770  3    9.5e-15 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

With the Winter 2024 observations included, vOB.3 is our best-fitting
model, despite some funkiness in the residuals. But, I think we should
try removing that season since it fits with how we treated the crust
data *and* was affected by the reburn.

### 06.b1 Remove Winter 2024 for Anngrass

``` r
no_reburn_AG <- nCT_cover_anngrass %>%
  filter(Season_Year != "Winter_2024")

no_reburn_AG$Burn_Sev <- factor(no_reburn_AG$Burn_Sev, levels = c("Low", "Medium", "High"))
no_reburn_AG$Treatment <- factor(no_reburn_AG$Treatment)
no_reburn_AG$Site <- factor(no_reburn_AG$Site)

vOB.5 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment*Burn_Sev + Site + (1|Plot),
                 data = no_reburn_AG,
                 family = ordbeta())
```

    ## Warning in finalizeTMB(TMBStruc, obj, fit, h, data.tmb.old): Model convergence
    ## problem; non-positive-definite Hessian matrix. See vignette('troubleshooting')

``` r
## no convergence

vOB.6 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment + Season_Year*Burn_Sev + Treatment*Burn_Sev + Site + (1|Plot),
                 data = no_reburn_AG,
                 family = ordbeta())

summary(vOB.6) ## AIC = -206
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          
    ## anngrass_prop ~ Season_Year * Treatment + Season_Year * Burn_Sev +  
    ##     Treatment * Burn_Sev + Site + (1 | Plot)
    ## Data: no_reburn_AG
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##      -206      -134       123      -246       250 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.508    0.7128  
    ## Number of obs: 270, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 21.1 
    ## 
    ## Conditional model:
    ##                                        Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                           -1.538877   0.270757  -5.684 1.32e-08 ***
    ## Season_YearSpring_2024                 1.802923   0.187054   9.639  < 2e-16 ***
    ## Season_YearSpring_2025                 0.044850   0.204054   0.220  0.82603    
    ## TreatmentSod                          -5.330958   0.672860  -7.923 2.32e-15 ***
    ## Burn_SevMedium                         0.335374   0.331092   1.013  0.31109    
    ## Burn_SevHigh                           0.531684   0.328646   1.618  0.10570    
    ## Site315_road                          -0.706036   0.227063  -3.109  0.00187 ** 
    ## Site318/318                           -0.298902   0.219244  -1.363  0.17278    
    ## Season_YearSpring_2024:TreatmentSod    2.480024   0.593046   4.182 2.89e-05 ***
    ## Season_YearSpring_2025:TreatmentSod    3.852419   0.599674   6.424 1.33e-10 ***
    ## Season_YearSpring_2024:Burn_SevMedium -0.096031   0.256881  -0.374  0.70853    
    ## Season_YearSpring_2025:Burn_SevMedium -0.257079   0.282483  -0.910  0.36279    
    ## Season_YearSpring_2024:Burn_SevHigh   -0.355493   0.249067  -1.427  0.15349    
    ## Season_YearSpring_2025:Burn_SevHigh   -0.864371   0.278809  -3.100  0.00193 ** 
    ## TreatmentSod:Burn_SevMedium           -0.028697   0.469301  -0.061  0.95124    
    ## TreatmentSod:Burn_SevHigh             -0.007988   0.461209  -0.017  0.98618    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
Anova(vOB.6)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: anngrass_prop
    ##                          Chisq Df Pr(>Chisq)    
    ## Season_Year           317.3938  2  < 2.2e-16 ***
    ## Treatment             151.6846  1  < 2.2e-16 ***
    ## Burn_Sev                0.6951  2    0.70643    
    ## Site                    9.7021  2    0.00782 ** 
    ## Season_Year:Treatment  61.5768  2  4.254e-14 ***
    ## Season_Year:Burn_Sev   10.5168  4    0.03257 *  
    ## Treatment:Burn_Sev      0.0040  2    0.99800    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## remove the treatment*BS 

vOB.7 <- glmmTMB(anngrass_prop ~ Season_Year*Treatment + Season_Year*Burn_Sev + Site + (1|Plot),
                 data = no_reburn_AG,
                 family = ordbeta())

summary(vOB.7) ## AIC = -210.0
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          
    ## anngrass_prop ~ Season_Year * Treatment + Season_Year * Burn_Sev +  
    ##     Site + (1 | Plot)
    ## Data: no_reburn_AG
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -210.0    -145.2     123.0    -246.0       252 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.5082   0.7129  
    ## Number of obs: 270, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 21.1 
    ## 
    ## Conditional model:
    ##                                       Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)                           -1.53513    0.25701  -5.973 2.33e-09 ***
    ## Season_YearSpring_2024                 1.80363    0.18636   9.678  < 2e-16 ***
    ## Season_YearSpring_2025                 0.04568    0.20320   0.225  0.82213    
    ## TreatmentSod                          -5.34359    0.60965  -8.765  < 2e-16 ***
    ## Burn_SevMedium                         0.32623    0.29556   1.104  0.26969    
    ## Burn_SevHigh                           0.52933    0.29173   1.814  0.06961 .  
    ## Site315_road                          -0.70610    0.22704  -3.110  0.00187 ** 
    ## Site318/318                           -0.29867    0.21914  -1.363  0.17290    
    ## Season_YearSpring_2024:TreatmentSod    2.48034    0.59303   4.183 2.88e-05 ***
    ## Season_YearSpring_2025:TreatmentSod    3.85309    0.59938   6.428 1.29e-10 ***
    ## Season_YearSpring_2024:Burn_SevMedium -0.09784    0.25523  -0.383  0.70148    
    ## Season_YearSpring_2025:Burn_SevMedium -0.25909    0.28049  -0.924  0.35564    
    ## Season_YearSpring_2024:Burn_SevHigh   -0.35584    0.24735  -1.439  0.15025    
    ## Season_YearSpring_2025:Burn_SevHigh   -0.86506    0.27715  -3.121  0.00180 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
Anova(vOB.7)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: anngrass_prop
    ##                          Chisq Df Pr(>Chisq)    
    ## Season_Year           316.8876  2  < 2.2e-16 ***
    ## Treatment             151.6632  1  < 2.2e-16 ***
    ## Burn_Sev                0.6949  2   0.706481    
    ## Site                    9.7079  2   0.007797 ** 
    ## Season_Year:Treatment  61.8144  2  3.777e-14 ***
    ## Season_Year:Burn_Sev   10.6105  4   0.031309 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## model diagnostics 

sim_res <- simulateResiduals(vOB.7, n = 1000)
plot(sim_res) ## residuals look much better 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

``` r
str(no_reburn_AG)
```

    ## tibble [270 × 9] (S3: tbl_df/tbl/data.frame)
    ##  $ Plot         : num [1:270] 1 1 1 10 10 10 11 11 11 12 ...
    ##  $ Season_Year  : Factor w/ 4 levels "Winter_2023",..: 2 4 1 2 4 1 2 4 1 2 ...
    ##  $ Season       : chr [1:270] "Spring" "Spring" "Winter" "Spring" ...
    ##  $ Year         : chr [1:270] "2024" "2025" "2023" "2024" ...
    ##  $ ANNGRASS     : num [1:270] 1.67 1.67 0 28.33 20 ...
    ##  $ Site         : Factor w/ 3 levels "177_Spur","315_road",..: 3 3 3 3 3 3 3 3 3 3 ...
    ##  $ Burn_Sev     : Factor w/ 3 levels "Low","Medium",..: 1 1 1 1 1 1 2 2 2 2 ...
    ##  $ Treatment    : Factor w/ 2 levels "Control","Sod": 2 2 2 1 1 1 2 2 2 1 ...
    ##  $ anngrass_prop: num [1:270] 0.0167 0.0167 0 0.2833 0.2 ...

Get a neat Anova table

``` r
library(flextable)

aov_tab_ag <- Anova(vOB.7, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

``` r
write.csv(aov_tab_ag, "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/anova_table_ag.csv")
```

Explore pairwise differences using Emmeans.

``` r
library(emmeans)

## season/treatment interaction
emm_trt_szn <- emmeans(vOB.7, ~ Treatment*Season_Year)
pairs(emm_trt_szn)
```

    ##  contrast                                  estimate    SE  df z.ratio p.value
    ##  Control Winter_2023 - Sod Winter_2023        5.344 0.610 Inf   8.765  <.0001
    ##  Control Winter_2023 - Control Spring_2024   -1.652 0.110 Inf -15.080  <.0001
    ##  Control Winter_2023 - Sod Spring_2024        1.211 0.214 Inf   5.657  <.0001
    ##  Control Winter_2023 - Control Spring_2025    0.329 0.121 Inf   2.724  0.0705
    ##  Control Winter_2023 - Sod Spring_2025        1.820 0.249 Inf   7.304  <.0001
    ##  Sod Winter_2023 - Control Spring_2024       -6.996 0.613 Inf -11.415  <.0001
    ##  Sod Winter_2023 - Sod Spring_2024           -4.133 0.586 Inf  -7.048  <.0001
    ##  Sod Winter_2023 - Control Spring_2025       -5.015 0.609 Inf  -8.233  <.0001
    ##  Sod Winter_2023 - Sod Spring_2025           -3.524 0.586 Inf  -6.013  <.0001
    ##  Control Spring_2024 - Sod Spring_2024        2.863 0.213 Inf  13.413  <.0001
    ##  Control Spring_2024 - Control Spring_2025    1.981 0.121 Inf  16.395  <.0001
    ##  Control Spring_2024 - Sod Spring_2025        3.472 0.251 Inf  13.829  <.0001
    ##  Sod Spring_2024 - Control Spring_2025       -0.882 0.217 Inf  -4.072  0.0007
    ##  Sod Spring_2024 - Sod Spring_2025            0.609 0.206 Inf   2.957  0.0367
    ##  Control Spring_2025 - Sod Spring_2025        1.491 0.250 Inf   5.961  <.0001
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 6 estimates

``` r
cld(emm_trt_szn)
```

    ##  Treatment Season_Year  emmean    SE  df asymp.LCL asymp.UCL .group
    ##  Sod       Winter_2023 -6.9285 0.600 Inf    -8.104    -5.753  1    
    ##  Sod       Spring_2025 -3.4044 0.217 Inf    -3.830    -2.979   2   
    ##  Sod       Spring_2024 -2.7957 0.172 Inf    -3.134    -2.458    3  
    ##  Control   Spring_2025 -1.9139 0.146 Inf    -2.199    -1.629     4 
    ##  Control   Winter_2023 -1.5849 0.137 Inf    -1.853    -1.317     4 
    ##  Control   Spring_2024  0.0675 0.125 Inf    -0.178     0.313      5
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the logit (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 6 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
## season/burn sev interaction
emm_sy_bs <- emmeans(vOB.7, ~ Burn_Sev|Season_Year)
pairs(emm_sy_bs)
```

    ## Season_Year = Winter_2023:
    ##  contrast      estimate    SE  df z.ratio p.value
    ##  Low - Medium   -0.3262 0.296 Inf  -1.104  0.5117
    ##  Low - High     -0.5293 0.292 Inf  -1.814  0.1648
    ##  Medium - High  -0.2031 0.286 Inf  -0.710  0.7578
    ## 
    ## Season_Year = Spring_2024:
    ##  contrast      estimate    SE  df z.ratio p.value
    ##  Low - Medium   -0.2284 0.246 Inf  -0.929  0.6222
    ##  Low - High     -0.1735 0.240 Inf  -0.721  0.7508
    ##  Medium - High   0.0549 0.240 Inf   0.229  0.9716
    ## 
    ## Season_Year = Spring_2025:
    ##  contrast      estimate    SE  df z.ratio p.value
    ##  Low - Medium   -0.0671 0.277 Inf  -0.242  0.9682
    ##  Low - High      0.3357 0.274 Inf   1.226  0.4379
    ##  Medium - High   0.4029 0.281 Inf   1.432  0.3242
    ## 
    ## Results are averaged over the levels of: Treatment, Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 3 estimates

``` r
## site
emm_site <- emmeans(vOB.7, ~ Site)
pairs(emm_site)
```

    ##  contrast             estimate    SE  df z.ratio p.value
    ##  177_Spur - 315_road     0.706 0.227 Inf   3.110  0.0053
    ##  177_Spur - (318/318)    0.299 0.219 Inf   1.363  0.3605
    ##  315_road - (318/318)   -0.407 0.225 Inf  -1.809  0.1665
    ## 
    ## Results are averaged over the levels of: Season_Year, Treatment, Burn_Sev 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 3 estimates

``` r
  ## significant difference is driven by higher log-odds at 177_Spur than 315_Road
exp(0.706) #--> LSBC 2.026% likelier at 177 Spur
```

    ## [1] 2.025872

``` r
ggplot(data = nCT_cover_anngrass, aes(x = Site, y = ANNGRASS, color = Site)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-12-1.png)<!-- -->

Plot raw data with raw means and SEs.

``` r
#### Calculate Raw Means ####

ag_sum_noRB <- no_reburn_AG %>%
  group_by(Treatment, Burn_Sev, Season_Year) %>%
  summarize(
    n = n(),
    mean_ag = mean(anngrass_prop, na.rm = TRUE),
    sd_ag   = sd(anngrass_prop, na.rm = TRUE),
    se_ag   = sd_ag / sqrt(n),
    .groups = "drop"
  )

ag_sum_noRB$Season_Year <- factor(ag_sum_noRB$Season_Year, levels = c("Winter_2023", "Spring_2024", "Spring_2025"))
levels(ag_sum_noRB$Season_Year)
```

    ## [1] "Winter_2023" "Spring_2024" "Spring_2025"

``` r
#### Plot ####

raw_means_ag <- ggplot(data = no_reburn_AG) +
  ylim(0,1) +
  geom_jitter(
    aes(
      x = Treatment,
      y = anngrass_prop,
      color = Burn_Sev),
    position = position_jitterdodge(
      jitter.width  = 0.25,
      jitter.height = 0,   
      dodge.width   = 0.8),
    alpha = 0.7,
    size = 2.5) +
  ### RAW means and SEs ####
  geom_point(
    data = ag_sum_noRB,
    aes(
      x = Treatment,
      y = mean_ag,
      group = Burn_Sev),
    position = position_dodge(width = 0.8),
    color = "black",
    size = 4,
    shape = 17) +
  geom_errorbar(
    data = ag_sum_noRB,
    aes(
      x = Treatment,
      ymin = mean_ag - se_ag,
      ymax = mean_ag + se_ag,
      group = Burn_Sev),
    position = position_dodge(width = 0.8),
    color = "black",
    width = 0.3) +
  scale_color_manual(values = AG_Pal) +
  scale_fill_manual(values = AG_Pal) +
  facet_wrap(~Season_Year) +
  ylab("Proportion of Annual Grass Cover") +
  theme_light() +
  theme(
    axis.title = element_text()
  ) +
  theme(
    axis.text = element_text(color = 'black', size = 12),
    #axis.title.x = element_text(color = 'black', size = 12, margin = margin(t = 10)),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 10)),
    strip.background = element_rect(fill = 'black'),
    strip.text = element_text(color = 'white', size = 12),
    legend.position = "bottom",
    legend.text = element_text(color = 'black', size = 12),
    legend.title = element_text(color = 'black', size = 12))

raw_means_ag
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-13-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/raw_means_ag.pdf", plot = raw_means_ag, height = 5, width = 6)
```

## 06.c Total BSC Model

``` r
#### Look at distributions ####

hist(nCT_cover_aBSC$ABSC) ## actually looks really normal 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/Total%20BSC%20ordbeta-1.png)<!-- -->

``` r
## convert to beta model proportions (0-1, not 0-100)

sum(nCT_cover_aBSC$ABSC == 100, na.rm = TRUE) ## 0 values of 100
```

    ## [1] 0

``` r
sum(nCT_cover_aBSC$ABSC == 0, na.rm = TRUE) ## 5 zero values
```

    ## [1] 5

``` r
nCT_cover_aBSC <- nCT_cover_aBSC %>%
  mutate(aBSC_prop = ABSC/100)

#### Run Model ####

#### Start with maximal hypothetical model ####

## data exploration (visual)
ggplot(data = nCT_cover_aBSC, aes(x = Treatment, y = ABSC, fill = Burn_Sev)) +
  geom_boxplot() +
  facet_wrap(Site~Season_Year)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/Total%20BSC%20ordbeta-2.png)<!-- -->

``` r
  ## Maybe a burn severity effect in the controls? Treatment also has an effect. Season year maybe?

#### Model w OrdBeta ####

tOB.1 <- glmmTMB(aBSC_prop ~ Season_Year*Treatment*Burn_Sev + Site + (1|Plot),
                 data = nCT_cover_aBSC,
                 family = ordbeta())

summary(tOB.1)
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          aBSC_prop ~ Season_Year * Treatment * Burn_Sev + Site + (1 |  
    ##     Plot)
    ## Data: nCT_cover_aBSC
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -384.4    -267.9     222.2    -444.4       330 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.1035   0.3217  
    ## Number of obs: 360, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 16.6 
    ## 
    ## Conditional model:
    ##                                                    Estimate Std. Error z value
    ## (Intercept)                                        -0.50539    0.16537  -3.056
    ## Season_YearSpring_2024                             -0.27897    0.18504  -1.508
    ## Season_YearWinter_2024                             -0.61270    0.19120  -3.205
    ## Season_YearSpring_2025                             -0.66750    0.19293  -3.460
    ## TreatmentSod                                        1.48090    0.22136   6.690
    ## Burn_SevMedium                                     -0.18043    0.21726  -0.830
    ## Burn_SevHigh                                       -0.14538    0.21644  -0.672
    ## Site315_road                                       -0.16560    0.10623  -1.559
    ## Site318/318                                        -0.03032    0.10661  -0.284
    ## Season_YearSpring_2024:TreatmentSod                -0.84145    0.26164  -3.216
    ## Season_YearWinter_2024:TreatmentSod                -0.23405    0.26586  -0.880
    ## Season_YearSpring_2025:TreatmentSod                -0.95906    0.26931  -3.561
    ## Season_YearSpring_2024:Burn_SevMedium              -0.09846    0.26838  -0.367
    ## Season_YearWinter_2024:Burn_SevMedium               0.91477    0.26392   3.466
    ## Season_YearSpring_2025:Burn_SevMedium               0.51417    0.26796   1.919
    ## Season_YearSpring_2024:Burn_SevHigh                 0.23170    0.26330   0.880
    ## Season_YearWinter_2024:Burn_SevHigh                 0.21418    0.29012   0.738
    ## Season_YearSpring_2025:Burn_SevHigh                 0.33981    0.27017   1.258
    ## TreatmentSod:Burn_SevMedium                         0.32322    0.31414   1.029
    ## TreatmentSod:Burn_SevHigh                           0.29282    0.31380   0.933
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevMedium  0.21279    0.37567   0.566
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevMedium -1.35947    0.37250  -3.650
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevMedium -0.72210    0.37909  -1.905
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevHigh   -0.28066    0.37227  -0.754
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevHigh   -0.49583    0.39195  -1.265
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevHigh   -0.31402    0.37905  -0.828
    ##                                                    Pr(>|z|)    
    ## (Intercept)                                        0.002242 ** 
    ## Season_YearSpring_2024                             0.131648    
    ## Season_YearWinter_2024                             0.001353 ** 
    ## Season_YearSpring_2025                             0.000540 ***
    ## TreatmentSod                                       2.23e-11 ***
    ## Burn_SevMedium                                     0.406276    
    ## Burn_SevHigh                                       0.501769    
    ## Site315_road                                       0.119035    
    ## Site318/318                                        0.776100    
    ## Season_YearSpring_2024:TreatmentSod                0.001300 ** 
    ## Season_YearWinter_2024:TreatmentSod                0.378664    
    ## Season_YearSpring_2025:TreatmentSod                0.000369 ***
    ## Season_YearSpring_2024:Burn_SevMedium              0.713727    
    ## Season_YearWinter_2024:Burn_SevMedium              0.000528 ***
    ## Season_YearSpring_2025:Burn_SevMedium              0.055007 .  
    ## Season_YearSpring_2024:Burn_SevHigh                0.378879    
    ## Season_YearWinter_2024:Burn_SevHigh                0.460352    
    ## Season_YearSpring_2025:Burn_SevHigh                0.208485    
    ## TreatmentSod:Burn_SevMedium                        0.303520    
    ## TreatmentSod:Burn_SevHigh                          0.350742    
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevMedium 0.571102    
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevMedium 0.000263 ***
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevMedium 0.056801 .  
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevHigh   0.450902    
    ## Season_YearWinter_2024:TreatmentSod:Burn_SevHigh   0.205853    
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevHigh   0.407421    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
AIC(tOB.1) ## AIC = -384.4393
```

    ## [1] -384.4393

``` r
## model diagnostics

sim_res <- simulateResiduals(tOB.1, n = 1000)
plot(sim_res) ## slight pattern in the residuals but otherwise fit looks good. 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/Total%20BSC%20ordbeta-3.png)<!-- -->

``` r
Anova(tOB.1)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: aBSC_prop
    ##                                   Chisq Df Pr(>Chisq)    
    ## Season_Year                    178.7072  3  < 2.2e-16 ***
    ## Treatment                      110.4952  1  < 2.2e-16 ***
    ## Burn_Sev                         0.6275  2  0.7307105    
    ## Site                             2.7346  2  0.2547988    
    ## Season_Year:Treatment           75.4003  3  2.974e-16 ***
    ## Season_Year:Burn_Sev             3.9370  6  0.6852025    
    ## Treatment:Burn_Sev               0.7672  2  0.6813980    
    ## Season_Year:Treatment:Burn_Sev  25.6127  6  0.0002628 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Remove reburn for consistency ####

aBSC_noRB <- nCT_cover_aBSC %>%
  filter(Season_Year != "Winter_2024")

tOB.2 <- glmmTMB(aBSC_prop ~ Season_Year*Treatment*Burn_Sev + Site + (1|Plot),
                 data = aBSC_noRB,
                 family = ordbeta())

summary(tOB.2)
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          aBSC_prop ~ Season_Year * Treatment * Burn_Sev + Site + (1 |  
    ##     Plot)
    ## Data: aBSC_noRB
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##    -331.0    -244.6     189.5    -379.0       246 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.1093   0.3306  
    ## Number of obs: 270, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 17.3 
    ## 
    ## Conditional model:
    ##                                                     Estimate Std. Error z value
    ## (Intercept)                                        -0.538206   0.166074  -3.241
    ## Season_YearSpring_2024                             -0.279974   0.181998  -1.538
    ## Season_YearSpring_2025                             -0.667229   0.189109  -3.528
    ## TreatmentSod                                        1.489342   0.220465   6.755
    ## Burn_SevMedium                                     -0.186239   0.216647  -0.860
    ## Burn_SevHigh                                       -0.156426   0.215771  -0.725
    ## Site315_road                                       -0.100874   0.113902  -0.886
    ## Site318/318                                        -0.007448   0.113725  -0.065
    ## Season_YearSpring_2024:TreatmentSod                -0.848573   0.257519  -3.295
    ## Season_YearSpring_2025:TreatmentSod                -0.971290   0.264741  -3.669
    ## Season_YearSpring_2024:Burn_SevMedium              -0.094525   0.264867  -0.357
    ## Season_YearSpring_2025:Burn_SevMedium               0.515647   0.263588   1.956
    ## Season_YearSpring_2024:Burn_SevHigh                 0.256357   0.258397   0.992
    ## Season_YearSpring_2025:Burn_SevHigh                 0.347778   0.265494   1.310
    ## TreatmentSod:Burn_SevMedium                         0.329402   0.313034   1.052
    ## TreatmentSod:Burn_SevHigh                           0.305957   0.312805   0.978
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevMedium  0.210275   0.370209   0.568
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevMedium -0.725252   0.373176  -1.943
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevHigh   -0.308233   0.366094  -0.842
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevHigh   -0.315614   0.372813  -0.847
    ##                                                    Pr(>|z|)    
    ## (Intercept)                                        0.001192 ** 
    ## Season_YearSpring_2024                             0.123965    
    ## Season_YearSpring_2025                             0.000418 ***
    ## TreatmentSod                                       1.42e-11 ***
    ## Burn_SevMedium                                     0.389987    
    ## Burn_SevHigh                                       0.468475    
    ## Site315_road                                       0.375826    
    ## Site318/318                                        0.947781    
    ## Season_YearSpring_2024:TreatmentSod                0.000984 ***
    ## Season_YearSpring_2025:TreatmentSod                0.000244 ***
    ## Season_YearSpring_2024:Burn_SevMedium              0.721185    
    ## Season_YearSpring_2025:Burn_SevMedium              0.050434 .  
    ## Season_YearSpring_2024:Burn_SevHigh                0.321147    
    ## Season_YearSpring_2025:Burn_SevHigh                0.190220    
    ## TreatmentSod:Burn_SevMedium                        0.292668    
    ## TreatmentSod:Burn_SevHigh                          0.328020    
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevMedium 0.570041    
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevMedium 0.051961 .  
    ## Season_YearSpring_2024:TreatmentSod:Burn_SevHigh   0.399815    
    ## Season_YearSpring_2025:TreatmentSod:Burn_SevHigh   0.397232    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
AIC(tOB.2) ## AIC = -384.4393
```

    ## [1] -330.9557

``` r
## model diagnostics

sim_res <- simulateResiduals(tOB.2, n = 1000)
plot(sim_res) ## residuals now look great 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/Total%20BSC%20ordbeta-4.png)<!-- -->

``` r
Anova(tOB.2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: aBSC_prop
    ##                                   Chisq Df Pr(>Chisq)    
    ## Season_Year                    183.5392  2    < 2e-16 ***
    ## Treatment                      105.4409  1    < 2e-16 ***
    ## Burn_Sev                         0.6179  2    0.73421    
    ## Site                             0.9695  2    0.61585    
    ## Season_Year:Treatment           78.1888  2    < 2e-16 ***
    ## Season_Year:Burn_Sev             1.2222  4    0.87443    
    ## Treatment:Burn_Sev               0.5044  2    0.77708    
    ## Season_Year:Treatment:Burn_Sev   9.4226  4    0.05136 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Proceed with tOB.2 as model. Get a neat Anova table

``` r
aov_tab_aBSC <- Anova(tOB.2, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

``` r
write.csv(aov_tab_aBSC, "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/anova_table_aBSC.csv")
```

Explore pairwise differences using Emmeans.

``` r
## Examine the triple interaction

emm_all <- emmeans(tOB.2, ~ Treatment*Season_Year*Burn_Sev)
pairs(emm_all)
```

    ##  contrast                                                estimate    SE  df
    ##  Control Winter_2023 Low - Sod Winter_2023 Low           -1.48934 0.220 Inf
    ##  Control Winter_2023 Low - Control Spring_2024 Low        0.27997 0.182 Inf
    ##  Control Winter_2023 Low - Sod Spring_2024 Low           -0.36080 0.214 Inf
    ##  Control Winter_2023 Low - Control Spring_2025 Low        0.66723 0.189 Inf
    ##  Control Winter_2023 Low - Sod Spring_2025 Low            0.14918 0.217 Inf
    ##  Control Winter_2023 Low - Control Winter_2023 Medium     0.18624 0.217 Inf
    ##  Control Winter_2023 Low - Sod Winter_2023 Medium        -1.63251 0.222 Inf
    ##  Control Winter_2023 Low - Control Spring_2024 Medium     0.56074 0.226 Inf
    ##  Control Winter_2023 Low - Sod Spring_2024 Medium        -0.61971 0.214 Inf
    ##  Control Winter_2023 Low - Control Spring_2025 Medium     0.33782 0.219 Inf
    ##  Control Winter_2023 Low - Sod Spring_2025 Medium         0.21562 0.218 Inf
    ##  Control Winter_2023 Low - Control Winter_2023 High       0.15643 0.216 Inf
    ##  Control Winter_2023 Low - Sod Winter_2023 High          -1.63887 0.223 Inf
    ##  Control Winter_2023 Low - Control Spring_2024 High       0.18004 0.219 Inf
    ##  Control Winter_2023 Low - Sod Spring_2024 High          -0.45845 0.214 Inf
    ##  Control Winter_2023 Low - Control Spring_2025 High       0.47588 0.222 Inf
    ##  Control Winter_2023 Low - Sod Spring_2025 High          -0.03252 0.215 Inf
    ##  Sod Winter_2023 Low - Control Spring_2024 Low            1.76932 0.223 Inf
    ##  Sod Winter_2023 Low - Sod Spring_2024 Low                1.12855 0.182 Inf
    ##  Sod Winter_2023 Low - Control Spring_2025 Low            2.15657 0.229 Inf
    ##  Sod Winter_2023 Low - Sod Spring_2025 Low                1.63852 0.185 Inf
    ##  Sod Winter_2023 Low - Control Winter_2023 Medium         1.67558 0.221 Inf
    ##  Sod Winter_2023 Low - Sod Winter_2023 Medium            -0.14316 0.226 Inf
    ##  Sod Winter_2023 Low - Control Spring_2024 Medium         2.05008 0.231 Inf
    ##  Sod Winter_2023 Low - Sod Spring_2024 Medium             0.86963 0.218 Inf
    ##  Sod Winter_2023 Low - Control Spring_2025 Medium         1.82716 0.224 Inf
    ##  Sod Winter_2023 Low - Sod Spring_2025 Medium             1.70496 0.222 Inf
    ##  Sod Winter_2023 Low - Control Winter_2023 High           1.64577 0.220 Inf
    ##  Sod Winter_2023 Low - Sod Winter_2023 High              -0.14953 0.226 Inf
    ##  Sod Winter_2023 Low - Control Spring_2024 High           1.66938 0.224 Inf
    ##  Sod Winter_2023 Low - Sod Spring_2024 High               1.03089 0.219 Inf
    ##  Sod Winter_2023 Low - Control Spring_2025 High           1.96522 0.227 Inf
    ##  Sod Winter_2023 Low - Sod Spring_2025 High               1.45682 0.219 Inf
    ##  Control Spring_2024 Low - Sod Spring_2024 Low           -0.64077 0.217 Inf
    ##  Control Spring_2024 Low - Control Spring_2025 Low        0.38726 0.192 Inf
    ##  Control Spring_2024 Low - Sod Spring_2025 Low           -0.13080 0.219 Inf
    ##  Control Spring_2024 Low - Control Winter_2023 Medium    -0.09374 0.219 Inf
    ##  Control Spring_2024 Low - Sod Winter_2023 Medium        -1.91248 0.225 Inf
    ##  Control Spring_2024 Low - Control Spring_2024 Medium     0.28076 0.228 Inf
    ##  Control Spring_2024 Low - Sod Spring_2024 Medium        -0.89968 0.216 Inf
    ##  Control Spring_2024 Low - Control Spring_2025 Medium     0.05785 0.222 Inf
    ##  Control Spring_2024 Low - Sod Spring_2025 Medium        -0.06435 0.220 Inf
    ##  Control Spring_2024 Low - Control Winter_2023 High      -0.12355 0.218 Inf
    ##  Control Spring_2024 Low - Sod Winter_2023 High          -1.91885 0.225 Inf
    ##  Control Spring_2024 Low - Control Spring_2024 High      -0.09993 0.222 Inf
    ##  Control Spring_2024 Low - Sod Spring_2024 High          -0.73842 0.217 Inf
    ##  Control Spring_2024 Low - Control Spring_2025 High       0.19590 0.225 Inf
    ##  Control Spring_2024 Low - Sod Spring_2025 High          -0.31249 0.217 Inf
    ##  Sod Spring_2024 Low - Control Spring_2025 Low            1.02802 0.223 Inf
    ##  Sod Spring_2024 Low - Sod Spring_2025 Low                0.50997 0.178 Inf
    ##  Sod Spring_2024 Low - Control Winter_2023 Medium         0.54703 0.215 Inf
    ##  Sod Spring_2024 Low - Sod Winter_2023 Medium            -1.27171 0.220 Inf
    ##  Sod Spring_2024 Low - Control Spring_2024 Medium         0.92153 0.224 Inf
    ##  Sod Spring_2024 Low - Sod Spring_2024 Medium            -0.25891 0.212 Inf
    ##  Sod Spring_2024 Low - Control Spring_2025 Medium         0.69862 0.217 Inf
    ##  Sod Spring_2024 Low - Sod Spring_2025 Medium             0.57642 0.216 Inf
    ##  Sod Spring_2024 Low - Control Winter_2023 High           0.51722 0.214 Inf
    ##  Sod Spring_2024 Low - Sod Winter_2023 High              -1.27808 0.221 Inf
    ##  Sod Spring_2024 Low - Control Spring_2024 High           0.54084 0.217 Inf
    ##  Sod Spring_2024 Low - Sod Spring_2024 High              -0.09766 0.212 Inf
    ##  Sod Spring_2024 Low - Control Spring_2025 High           0.83667 0.220 Inf
    ##  Sod Spring_2024 Low - Sod Spring_2025 High               0.32828 0.213 Inf
    ##  Control Spring_2025 Low - Sod Spring_2025 Low           -0.51805 0.225 Inf
    ##  Control Spring_2025 Low - Control Winter_2023 Medium    -0.48099 0.225 Inf
    ##  Control Spring_2025 Low - Sod Winter_2023 Medium        -2.29973 0.231 Inf
    ##  Control Spring_2025 Low - Control Spring_2024 Medium    -0.10649 0.234 Inf
    ##  Control Spring_2025 Low - Sod Spring_2024 Medium        -1.28694 0.222 Inf
    ##  Control Spring_2025 Low - Control Spring_2025 Medium    -0.32941 0.227 Inf
    ##  Control Spring_2025 Low - Sod Spring_2025 Medium        -0.45161 0.226 Inf
    ##  Control Spring_2025 Low - Control Winter_2023 High      -0.51080 0.224 Inf
    ##  Control Spring_2025 Low - Sod Winter_2023 High          -2.30610 0.231 Inf
    ##  Control Spring_2025 Low - Control Spring_2024 High      -0.48719 0.227 Inf
    ##  Control Spring_2025 Low - Sod Spring_2024 High          -1.12568 0.223 Inf
    ##  Control Spring_2025 Low - Control Spring_2025 High      -0.19135 0.230 Inf
    ##  Control Spring_2025 Low - Sod Spring_2025 High          -0.69975 0.223 Inf
    ##  Sod Spring_2025 Low - Control Winter_2023 Medium         0.03706 0.217 Inf
    ##  Sod Spring_2025 Low - Sod Winter_2023 Medium            -1.78168 0.223 Inf
    ##  Sod Spring_2025 Low - Control Spring_2024 Medium         0.41156 0.227 Inf
    ##  Sod Spring_2025 Low - Sod Spring_2024 Medium            -0.76889 0.215 Inf
    ##  Sod Spring_2025 Low - Control Spring_2025 Medium         0.18864 0.220 Inf
    ##  Sod Spring_2025 Low - Sod Spring_2025 Medium             0.06644 0.219 Inf
    ##  Sod Spring_2025 Low - Control Winter_2023 High           0.00725 0.217 Inf
    ##  Sod Spring_2025 Low - Sod Winter_2023 High              -1.78805 0.224 Inf
    ##  Sod Spring_2025 Low - Control Spring_2024 High           0.03087 0.220 Inf
    ##  Sod Spring_2025 Low - Sod Spring_2024 High              -0.60763 0.215 Inf
    ##  Sod Spring_2025 Low - Control Spring_2025 High           0.32670 0.223 Inf
    ##  Sod Spring_2025 Low - Sod Spring_2025 High              -0.18170 0.215 Inf
    ##  Control Winter_2023 Medium - Sod Winter_2023 Medium     -1.81874 0.223 Inf
    ##  Control Winter_2023 Medium - Control Spring_2024 Medium  0.37450 0.192 Inf
    ##  Control Winter_2023 Medium - Sod Spring_2024 Medium     -0.80595 0.215 Inf
    ##  Control Winter_2023 Medium - Control Spring_2025 Medium  0.15158 0.184 Inf
    ##  Control Winter_2023 Medium - Sod Spring_2025 Medium      0.02938 0.219 Inf
    ##  Control Winter_2023 Medium - Control Winter_2023 High   -0.02981 0.216 Inf
    ##  Control Winter_2023 Medium - Sod Winter_2023 High       -1.82511 0.224 Inf
    ##  Control Winter_2023 Medium - Control Spring_2024 High   -0.00620 0.220 Inf
    ##  Control Winter_2023 Medium - Sod Spring_2024 High       -0.64469 0.215 Inf
    ##  Control Winter_2023 Medium - Control Spring_2025 High    0.28964 0.223 Inf
    ##  Control Winter_2023 Medium - Sod Spring_2025 High       -0.21876 0.215 Inf
    ##  Sod Winter_2023 Medium - Control Spring_2024 Medium      2.19324 0.233 Inf
    ##  Sod Winter_2023 Medium - Sod Spring_2024 Medium          1.01280 0.184 Inf
    ##  Sod Winter_2023 Medium - Control Spring_2025 Medium      1.97033 0.225 Inf
    ##  Sod Winter_2023 Medium - Sod Spring_2025 Medium          1.84813 0.189 Inf
    ##  Sod Winter_2023 Medium - Control Winter_2023 High        1.78893 0.222 Inf
    ##  Sod Winter_2023 Medium - Sod Winter_2023 High           -0.00637 0.228 Inf
    ##  Sod Winter_2023 Medium - Control Spring_2024 High        1.81255 0.226 Inf
    ##  Sod Winter_2023 Medium - Sod Spring_2024 High            1.17405 0.220 Inf
    ##  Sod Winter_2023 Medium - Control Spring_2025 High        2.10838 0.228 Inf
    ##  Sod Winter_2023 Medium - Sod Spring_2025 High            1.59999 0.221 Inf
    ##  Control Spring_2024 Medium - Sod Spring_2024 Medium     -1.18045 0.224 Inf
    ##  Control Spring_2024 Medium - Control Spring_2025 Medium -0.22292 0.195 Inf
    ##  Control Spring_2024 Medium - Sod Spring_2025 Medium     -0.34512 0.228 Inf
    ##  Control Spring_2024 Medium - Control Winter_2023 High   -0.40431 0.226 Inf
    ##  Control Spring_2024 Medium - Sod Winter_2023 High       -2.19961 0.233 Inf
    ##  Control Spring_2024 Medium - Control Spring_2024 High   -0.38069 0.229 Inf
    ##  Control Spring_2024 Medium - Sod Spring_2024 High       -1.01919 0.224 Inf
    ##  Control Spring_2024 Medium - Control Spring_2025 High   -0.08486 0.232 Inf
    ##  Control Spring_2024 Medium - Sod Spring_2025 High       -0.59326 0.225 Inf
    ##  Sod Spring_2024 Medium - Control Spring_2025 Medium      0.95753 0.217 Inf
    ##  Sod Spring_2024 Medium - Sod Spring_2025 Medium          0.83533 0.179 Inf
    ##  Sod Spring_2024 Medium - Control Winter_2023 High        0.77613 0.214 Inf
    ##  Sod Spring_2024 Medium - Sod Winter_2023 High           -1.01916 0.221 Inf
    ##  Sod Spring_2024 Medium - Control Spring_2024 High        0.79975 0.217 Inf
    ##  Sod Spring_2024 Medium - Sod Spring_2024 High            0.16126 0.212 Inf
    ##  Sod Spring_2024 Medium - Control Spring_2025 High        1.09559 0.220 Inf
    ##  Sod Spring_2024 Medium - Sod Spring_2025 High            0.58719 0.212 Inf
    ##  Control Spring_2025 Medium - Sod Spring_2025 Medium     -0.12220 0.221 Inf
    ##  Control Spring_2025 Medium - Control Winter_2023 High   -0.18140 0.219 Inf
    ##  Control Spring_2025 Medium - Sod Winter_2023 High       -1.97669 0.226 Inf
    ##  Control Spring_2025 Medium - Control Spring_2024 High   -0.15778 0.222 Inf
    ##  Control Spring_2025 Medium - Sod Spring_2024 High       -0.79627 0.217 Inf
    ##  Control Spring_2025 Medium - Control Spring_2025 High    0.13806 0.225 Inf
    ##  Control Spring_2025 Medium - Sod Spring_2025 High       -0.37034 0.218 Inf
    ##  Sod Spring_2025 Medium - Control Winter_2023 High       -0.05919 0.218 Inf
    ##  Sod Spring_2025 Medium - Sod Winter_2023 High           -1.85449 0.225 Inf
    ##  Sod Spring_2025 Medium - Control Spring_2024 High       -0.03558 0.221 Inf
    ##  Sod Spring_2025 Medium - Sod Spring_2024 High           -0.67407 0.216 Inf
    ##  Sod Spring_2025 Medium - Control Spring_2025 High        0.26026 0.224 Inf
    ##  Sod Spring_2025 Medium - Sod Spring_2025 High           -0.24814 0.217 Inf
    ##  Control Winter_2023 High - Sod Winter_2023 High         -1.79530 0.223 Inf
    ##  Control Winter_2023 High - Control Spring_2024 High      0.02362 0.183 Inf
    ##  Control Winter_2023 High - Sod Spring_2024 High         -0.61488 0.214 Inf
    ##  Control Winter_2023 High - Control Spring_2025 High      0.31945 0.186 Inf
    ##  Control Winter_2023 High - Sod Spring_2025 High         -0.18894 0.214 Inf
    ##  Sod Winter_2023 High - Control Spring_2024 High          1.81892 0.226 Inf
    ##  Sod Winter_2023 High - Sod Spring_2024 High              1.18042 0.185 Inf
    ##  Sod Winter_2023 High - Control Spring_2025 High          2.11475 0.229 Inf
    ##  Sod Winter_2023 High - Sod Spring_2025 High              1.60636 0.185 Inf
    ##  Control Spring_2024 High - Sod Spring_2024 High         -0.63849 0.217 Inf
    ##  Control Spring_2024 High - Control Spring_2025 High      0.29583 0.190 Inf
    ##  Control Spring_2024 High - Sod Spring_2025 High         -0.21256 0.218 Inf
    ##  Sod Spring_2024 High - Control Spring_2025 High          0.93433 0.220 Inf
    ##  Sod Spring_2024 High - Sod Spring_2025 High              0.42593 0.175 Inf
    ##  Control Spring_2025 High - Sod Spring_2025 High         -0.50839 0.221 Inf
    ##  z.ratio p.value
    ##   -6.755  <.0001
    ##    1.538  0.9879
    ##   -1.685  0.9696
    ##    3.528  0.0440
    ##    0.688  1.0000
    ##    0.860  1.0000
    ##   -7.345  <.0001
    ##    2.483  0.5436
    ##   -2.898  0.2532
    ##    1.542  0.9876
    ##    0.990  1.0000
    ##    0.725  1.0000
    ##   -7.351  <.0001
    ##    0.822  1.0000
    ##   -2.141  0.7922
    ##    2.144  0.7905
    ##   -0.152  1.0000
    ##    7.936  <.0001
    ##    6.195  <.0001
    ##    9.422  <.0001
    ##    8.839  <.0001
    ##    7.579  <.0001
    ##   -0.634  1.0000
    ##    8.882  <.0001
    ##    3.988  0.0084
    ##    8.171  <.0001
    ##    7.667  <.0001
    ##    7.476  <.0001
    ##   -0.660  1.0000
    ##    7.457  <.0001
    ##    4.718  0.0003
    ##    8.669  <.0001
    ##    6.656  <.0001
    ##   -2.957  0.2211
    ##    2.016  0.8622
    ##   -0.597  1.0000
    ##   -0.428  1.0000
    ##   -8.509  <.0001
    ##    1.230  0.9991
    ##   -4.158  0.0042
    ##    0.261  1.0000
    ##   -0.292  1.0000
    ##   -0.566  1.0000
    ##   -8.512  <.0001
    ##   -0.451  1.0000
    ##   -3.407  0.0647
    ##    0.873  1.0000
    ##   -1.439  0.9942
    ##    4.617  0.0006
    ##    2.869  0.2700
    ##    2.546  0.4943
    ##   -5.773  <.0001
    ##    4.108  0.0051
    ##   -1.222  0.9992
    ##    3.215  0.1142
    ##    2.668  0.4034
    ##    2.418  0.5942
    ##   -5.785  <.0001
    ##    2.488  0.5396
    ##   -0.460  1.0000
    ##    3.797  0.0172
    ##    1.543  0.9875
    ##   -2.301  0.6829
    ##   -2.136  0.7950
    ##   -9.972  <.0001
    ##   -0.455  1.0000
    ##   -5.786  <.0001
    ##   -1.448  0.9938
    ##   -1.996  0.8719
    ##   -2.277  0.7003
    ##   -9.972  <.0001
    ##   -2.142  0.7913
    ##   -5.054  0.0001
    ##   -0.831  1.0000
    ##   -3.136  0.1414
    ##    0.170  1.0000
    ##   -7.991  <.0001
    ##    1.815  0.9401
    ##   -3.583  0.0366
    ##    0.858  1.0000
    ##    0.304  1.0000
    ##    0.033  1.0000
    ##   -7.997  <.0001
    ##    0.140  1.0000
    ##   -2.827  0.2955
    ##    1.466  0.9928
    ##   -0.844  1.0000
    ##   -8.160  <.0001
    ##    1.946  0.8940
    ##   -3.757  0.0200
    ##    0.825  1.0000
    ##    0.134  1.0000
    ##   -0.138  1.0000
    ##   -8.165  <.0001
    ##   -0.028  1.0000
    ##   -3.000  0.1998
    ##    1.300  0.9982
    ##   -1.016  0.9999
    ##    9.433  <.0001
    ##    5.510  <.0001
    ##    8.741  <.0001
    ##    9.779  <.0001
    ##    8.059  <.0001
    ##   -0.028  1.0000
    ##    8.033  <.0001
    ##    5.328  <.0001
    ##    9.229  <.0001
    ##    7.250  <.0001
    ##   -5.267  <.0001
    ##   -1.145  0.9997
    ##   -1.515  0.9897
    ##   -1.789  0.9473
    ##   -9.431  <.0001
    ##   -1.665  0.9730
    ##   -4.542  0.0008
    ##   -0.366  1.0000
    ##   -2.639  0.4245
    ##    4.411  0.0014
    ##    4.668  0.0004
    ##    3.633  0.0309
    ##   -4.621  0.0005
    ##    3.683  0.0260
    ##    0.761  1.0000
    ##    4.978  0.0001
    ##    2.765  0.3355
    ##   -0.553  1.0000
    ##   -0.828  1.0000
    ##   -8.743  <.0001
    ##   -0.710  1.0000
    ##   -3.663  0.0278
    ##    0.613  1.0000
    ##   -1.700  0.9670
    ##   -0.272  1.0000
    ##   -8.249  <.0001
    ##   -0.161  1.0000
    ##   -3.119  0.1481
    ##    1.162  0.9996
    ##   -1.146  0.9996
    ##   -8.065  <.0001
    ##    0.129  1.0000
    ##   -2.873  0.2675
    ##    1.713  0.9644
    ##   -0.881  1.0000
    ##    8.037  <.0001
    ##    6.374  <.0001
    ##    9.229  <.0001
    ##    8.668  <.0001
    ##   -2.936  0.2323
    ##    1.561  0.9859
    ##   -0.975  1.0000
    ##    4.239  0.0030
    ##    2.430  0.5849
    ##   -2.302  0.6821
    ## 
    ## Results are averaged over the levels of: Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 18 estimates

``` r
cld(emm_all)
```

    ##  Treatment Season_Year Burn_Sev  emmean    SE  df asymp.LCL asymp.UCL .group 
    ##  Control   Spring_2025 Low      -1.2415 0.165 Inf    -1.564   -0.9190  1     
    ##  Control   Spring_2024 Medium   -1.1351 0.167 Inf    -1.462   -0.8080  12    
    ##  Control   Spring_2025 High     -1.0502 0.161 Inf    -1.367   -0.7338  12    
    ##  Control   Spring_2025 Medium   -0.9121 0.157 Inf    -1.220   -0.6039  123   
    ##  Control   Spring_2024 Low      -0.8543 0.156 Inf    -1.161   -0.5479  1234  
    ##  Sod       Spring_2025 Medium   -0.7899 0.156 Inf    -1.095   -0.4851  1234  
    ##  Control   Winter_2023 Medium   -0.7606 0.154 Inf    -1.062   -0.4592  1234  
    ##  Control   Spring_2024 High     -0.7544 0.157 Inf    -1.063   -0.4459  1234  
    ##  Control   Winter_2023 High     -0.7307 0.152 Inf    -1.030   -0.4319  1234  
    ##  Sod       Spring_2025 Low      -0.7235 0.154 Inf    -1.025   -0.4220  1234  
    ##  Control   Winter_2023 Low      -0.5743 0.153 Inf    -0.874   -0.2749   2345 
    ##  Sod       Spring_2025 High     -0.5418 0.151 Inf    -0.837   -0.2464  12345 
    ##  Sod       Spring_2024 Low      -0.2135 0.150 Inf    -0.508    0.0806    345 
    ##  Sod       Spring_2024 High     -0.1159 0.150 Inf    -0.410    0.1784     45 
    ##  Sod       Spring_2024 Medium    0.0454 0.150 Inf    -0.248    0.3386      5 
    ##  Sod       Winter_2023 Low       0.9150 0.159 Inf     0.604    1.2261       6
    ##  Sod       Winter_2023 Medium    1.0582 0.161 Inf     0.742    1.3741       6
    ##  Sod       Winter_2023 High      1.0646 0.162 Inf     0.747    1.3822       6
    ## 
    ## Results are averaged over the levels of: Site 
    ## Results are given on the logit (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 18 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
## season/treatment interaction
emm_trt_szn <- emmeans(tOB.2, ~ Treatment*Season_Year)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pairs(emm_trt_szn)
```

    ##  contrast                                  estimate    SE  df z.ratio p.value
    ##  Control Winter_2023 - Sod Winter_2023     -1.70113 0.129 Inf -13.234  <.0001
    ##  Control Winter_2023 - Control Spring_2024  0.22603 0.108 Inf   2.102  0.2863
    ##  Control Winter_2023 - Sod Spring_2024     -0.59387 0.124 Inf  -4.801  <.0001
    ##  Control Winter_2023 - Control Spring_2025  0.37942 0.108 Inf   3.524  0.0057
    ##  Control Winter_2023 - Sod Spring_2025     -0.00346 0.125 Inf  -0.028  1.0000
    ##  Sod Winter_2023 - Control Spring_2024      1.92716 0.132 Inf  14.590  <.0001
    ##  Sod Winter_2023 - Sod Spring_2024          1.10726 0.106 Inf  10.411  <.0001
    ##  Sod Winter_2023 - Control Spring_2025      2.08055 0.132 Inf  15.743  <.0001
    ##  Sod Winter_2023 - Sod Spring_2025          1.69767 0.108 Inf  15.702  <.0001
    ##  Control Spring_2024 - Sod Spring_2024     -0.81990 0.127 Inf  -6.462  <.0001
    ##  Control Spring_2024 - Control Spring_2025  0.15339 0.111 Inf   1.383  0.7374
    ##  Control Spring_2024 - Sod Spring_2025     -0.22949 0.128 Inf  -1.791  0.4716
    ##  Sod Spring_2024 - Control Spring_2025      0.97329 0.127 Inf   7.655  <.0001
    ##  Sod Spring_2024 - Sod Spring_2025          0.59041 0.102 Inf   5.766  <.0001
    ##  Control Spring_2025 - Sod Spring_2025     -0.38288 0.128 Inf  -2.982  0.0341
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 6 estimates

``` r
cld(emm_trt_szn)
```

    ##  Treatment Season_Year  emmean     SE  df asymp.LCL asymp.UCL .group
    ##  Control   Spring_2025 -1.0680 0.0932 Inf    -1.251    -0.885  1    
    ##  Control   Spring_2024 -0.9146 0.0929 Inf    -1.097    -0.733  12   
    ##  Control   Winter_2023 -0.6885 0.0884 Inf    -0.862    -0.515   2   
    ##  Sod       Spring_2025 -0.6851 0.0886 Inf    -0.859    -0.511   2   
    ##  Sod       Spring_2024 -0.0947 0.0866 Inf    -0.264     0.075    3  
    ##  Sod       Winter_2023  1.0126 0.0930 Inf     0.830     1.195     4 
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the logit (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 6 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

Plot raw data with raw means and SEs.

``` r
#### Calculate Raw Means ####

aBSC_sum_noRB <- aBSC_noRB %>%
  group_by(Treatment, Burn_Sev, Season_Year) %>%
  summarize(
    n = n(),
    mean_aBSC = mean(aBSC_prop, na.rm = TRUE),
    sd_aBSC   = sd(aBSC_prop, na.rm = TRUE),
    se_aBSC   = sd_aBSC / sqrt(n),
    .groups = "drop"
  )

aBSC_sum_noRB$Season_Year <- factor(aBSC_sum_noRB$Season_Year, levels = c("Winter_2023", "Spring_2024", "Spring_2025"))
levels(aBSC_sum_noRB$Season_Year)
```

    ## [1] "Winter_2023" "Spring_2024" "Spring_2025"

``` r
#### Plot ####

raw_means_aBSC <- ggplot(data = aBSC_noRB) +
  ylim(0,1) +
  geom_jitter(
    aes(
      x = Treatment,
      y = aBSC_prop,
      color = Burn_Sev),
    position = position_jitterdodge(
      jitter.width  = 0.25,
      jitter.height = 0,   
      dodge.width   = 0.8),
    alpha = 0.6,
    size = 2.5) +
  ### RAW means and SEs ####
  geom_point(
    data = aBSC_sum_noRB,
    aes(
      x = Treatment,
      y = mean_aBSC,
      group = Burn_Sev),
    position = position_dodge(width = 0.8),
    color = "black",
    size = 4,
    shape = 17) +
  geom_errorbar(
    data = aBSC_sum_noRB,
    aes(
      x = Treatment,
      ymin = mean_aBSC - se_aBSC,
      ymax = mean_aBSC + se_aBSC,
      group = Burn_Sev),
    position = position_dodge(width = 0.8),
    color = "black",
    width = 0.3) +
  scale_color_manual(values = aPal) +
  scale_fill_manual(values = aPal) +
  facet_wrap(~Season_Year) +
  ylab("Proportional Total Biocrust Cover") +
  theme_light() +
  theme(
    axis.title = element_text()
  ) +
  theme(
    axis.text = element_text(color = 'black', size = 12),
    #axis.title.x = element_text(color = 'black', size = 12, margin = margin(t = 10)),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 10)),
    strip.background = element_rect(fill = 'black'),
    strip.text = element_text(color = 'white', size = 12),
    legend.position = "bottom",
    legend.text = element_text(color = 'black', size = 12),
    legend.title = element_text(color = 'black', size = 12))

raw_means_aBSC
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/raw_means_aBSC.pdf", plot = raw_means_aBSC, height = 5, width = 6)
```

## 06.d knit plots together

``` r
cover_grid <- plot_grid(
  raw_means_LSBC,
  raw_means_aBSC,
  raw_means_ag,
  NULL,
  labels = c("A", "B", "C"),
  align = "hv",
  ncol = 2,
  nrow = 2
)

cover_grid
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-17-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/cover_grid.pdf", plot = cover_grid, height = 8, width = 9)
```

# XX. Overall Summary Calculations

``` r
## unconditional treatment means ##
lsbc_tx <- nCT_cover_LSBC %>%
  group_by(Treatment) %>%
  summarize(
    n= n(), 
    mean_lsbc_2025 = round(mean(LSBC), 2),
    sd_2025 = sd(LSBC),
    se_2025 = round(sd_2025 / sqrt(n), 2)
    )

## By season and treatment ##

lsbc_sztx <- nCT_cover_LSBC %>%
  group_by(Treatment, Season_Year) %>%
  summarize(
    n= n(), 
    mean = round(mean(LSBC), 2),
    sd = sd(LSBC),
    se = round(sd / sqrt(n), 2)
    )
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment and Season_Year.
    ## ℹ Output is grouped by Treatment.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, Season_Year))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

``` r
ag_sztx <- nCT_cover_anngrass %>%
  group_by(Treatment, Season_Year) %>%
  summarize(
    n= n(), 
    mean = round(mean(ANNGRASS), 2),
    sd = sd(ANNGRASS),
    se = round(sd / sqrt(n), 2)
    )
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment and Season_Year.
    ## ℹ Output is grouped by Treatment.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, Season_Year))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

Total Biocrust summaries:

``` r
## By season and treatment ##

aBSC_sztx <- nCT_cover_aBSC %>%
  group_by(Treatment, Season_Year) %>%
  summarize(
    n= n(), 
    mean = round(mean(ABSC), 2),
    sd = sd(ABSC),
    se = round(sd / sqrt(n), 2)
    )
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment and Season_Year.
    ## ℹ Output is grouped by Treatment.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, Season_Year))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

# 07. Transferrance Off-Sod

We want to examine whether or not there’s a difference in proportional
cover between Sod, Control, or CT. Since response is still a proportion,
we want to use a glmmTMB with ordbeta model, and we probably also want
to use a random effect for Plot since some are shared! I think we also
can just look at “by the end of the study” level

## 08.a LSBC

``` r
#### Calculate a prop_column ####

CT_cover_LSBC_end <- CT_cover_LSBC %>%
  mutate(LSBC_prop = LSBC/100) %>%
  filter(Season_Year == "Spring_2025")

#### Model ####

CT.1 <- glmmTMB(LSBC_prop ~ t_type*Burn_Sev + Site + (1|Plot),
                data = CT_cover_LSBC_end,
                family = ordbeta())

summary(CT.1)
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          LSBC_prop ~ t_type * Burn_Sev + Site + (1 | Plot)
    ## Data: CT_cover_LSBC_end
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##      -2.3      41.3      16.2     -32.3       120 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.1937   0.4401  
    ## Number of obs: 135, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 44.4 
    ## 
    ## Conditional model:
    ##                          Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)               -4.2314     0.7765  -5.449 5.06e-08 ***
    ## t_typeCT                   0.6993     0.8638   0.810  0.41820    
    ## t_typeSOD                  2.5782     0.7910   3.259  0.00112 ** 
    ## Burn_SevMedium             0.3693     0.8950   0.413  0.67990    
    ## Burn_SevHigh              -0.2571     1.0115  -0.254  0.79935    
    ## Site315_road              -0.1763     0.2147  -0.821  0.41171    
    ## Site318/318               -0.1372     0.2147  -0.639  0.52269    
    ## t_typeCT:Burn_SevMedium   -0.5597     1.0744  -0.521  0.60242    
    ## t_typeSOD:Burn_SevMedium  -0.5000     0.9210  -0.543  0.58719    
    ## t_typeCT:Burn_SevHigh      1.0210     1.1629   0.878  0.37996    
    ## t_typeSOD:Burn_SevHigh     0.3258     1.0360   0.315  0.75313    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## Simplify interactions

CT.2 <- glmmTMB(LSBC_prop ~ t_type + Burn_Sev + Site + (1|Plot),
                data = CT_cover_LSBC_end,
                family = ordbeta())

summary(CT.2)
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          LSBC_prop ~ t_type + Burn_Sev + Site + (1 | Plot)
    ## Data: CT_cover_LSBC_end
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##      -6.8      25.2      14.4     -28.8       124 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.1465   0.3828  
    ## Number of obs: 135, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family ():   36 
    ## 
    ## Conditional model:
    ##                Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)    -4.09089    0.46722  -8.756  < 2e-16 ***
    ## t_typeCT        0.85309    0.43999   1.939   0.0525 .  
    ## t_typeSOD       2.43635    0.43623   5.585 2.34e-08 ***
    ## Burn_SevMedium -0.09388    0.21165  -0.444   0.6574    
    ## Burn_SevHigh    0.11109    0.20798   0.534   0.5932    
    ## Site315_road   -0.19328    0.20725  -0.933   0.3510    
    ## Site318/318    -0.12142    0.20831  -0.583   0.5600    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## diagnostics

sim_res <- simulateResiduals(CT.2, n = 1000)
plot(sim_res) ## looks good
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/LSBC%20with%20CT-1.png)<!-- -->

``` r
Anova(CT.2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: LSBC_prop
    ##            Chisq Df Pr(>Chisq)    
    ## t_type   52.7542  2  3.504e-12 ***
    ## Burn_Sev  0.9858  2     0.6109    
    ## Site      0.8958  2     0.6390    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

write a nice anova table:

``` r
aov_tab_CT_lsbc <- Anova(CT.2, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

``` r
write.csv(aov_tab_CT_lsbc, "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/anova_table_CTlsbc.csv")
```

Look at emmeans for model comparisons:

``` r
## t_type

emm_type <- emmeans(CT.2, ~t_type)
pairs(emm_type)
```

    ##  contrast      estimate    SE  df z.ratio p.value
    ##  CONTROL - CT    -0.853 0.440 Inf  -1.939  0.1279
    ##  CONTROL - SOD   -2.436 0.436 Inf  -5.585  <.0001
    ##  CT - SOD        -1.583 0.262 Inf  -6.046  <.0001
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 3 estimates

Control and CT are not significantly different from one another, and
none of the other factors were significant.

## 08.b AnnGrass

``` r
#### Calculate a prop_column ####

CT_cover_ag_end <- CT_cover_anngrass %>%
  mutate(ANNGRASS_prop = ANNGRASS/100) %>%
  filter(Season_Year == "Spring_2025")

#### Model ####

CT.ag1 <- glmmTMB(ANNGRASS_prop ~ t_type*Burn_Sev + Site + (1|Plot),
                data = CT_cover_ag_end,
                family = ordbeta())

summary(CT.ag1) ## AIC = -56.7
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          ANNGRASS_prop ~ t_type * Burn_Sev + Site + (1 | Plot)
    ## Data: CT_cover_ag_end
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     -56.7     -13.1      43.3     -86.7       120 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.4277   0.654   
    ## Number of obs: 135, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 36.4 
    ## 
    ## Conditional model:
    ##                          Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)              -1.60956    0.24196  -6.652 2.89e-11 ***
    ## t_typeCT                  0.86185    0.29134   2.958 0.003094 ** 
    ## t_typeSOD                -1.41619    0.38099  -3.717 0.000202 ***
    ## Burn_SevMedium            0.06473    0.29356   0.221 0.825468    
    ## Burn_SevHigh             -0.33639    0.31441  -1.070 0.284662    
    ## Site315_road             -0.41436    0.20890  -1.983 0.047312 *  
    ## Site318/318              -0.02031    0.20428  -0.099 0.920805    
    ## t_typeCT:Burn_SevMedium  -0.39796    0.40868  -0.974 0.330174    
    ## t_typeSOD:Burn_SevMedium -0.36096    0.56267  -0.642 0.521183    
    ## t_typeCT:Burn_SevHigh    -0.31514    0.42626  -0.739 0.459719    
    ## t_typeSOD:Burn_SevHigh    0.42249    0.53231   0.794 0.427374    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## Simplify the interaction

CT.ag2 <- glmmTMB(ANNGRASS_prop ~ t_type + Burn_Sev + Site + (1|Plot),
                data = CT_cover_ag_end,
                family = ordbeta())

summary(CT.ag2) ## AIC = -58.9
```

    ##  Family: ordbeta  ( logit )
    ## Formula:          ANNGRASS_prop ~ t_type + Burn_Sev + Site + (1 | Plot)
    ## Data: CT_cover_ag_end
    ## 
    ##       AIC       BIC    logLik -2*log(L)  df.resid 
    ##     -58.9     -27.0      40.5     -80.9       124 
    ## 
    ## Random effects:
    ## 
    ## Conditional model:
    ##  Groups Name        Variance Std.Dev.
    ##  Plot   (Intercept) 0.4296   0.6554  
    ## Number of obs: 135, groups:  Plot, 90
    ## 
    ## Dispersion parameter for ordbeta family (): 36.3 
    ## 
    ## Conditional model:
    ##                Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)    -1.49926    0.20678  -7.251 4.15e-13 ***
    ## t_typeCT        0.62394    0.17159   3.636 0.000277 ***
    ## t_typeSOD      -1.36127    0.22686  -6.000 1.97e-09 ***
    ## Burn_SevMedium -0.13926    0.20321  -0.685 0.493130    
    ## Burn_SevHigh   -0.44368    0.21046  -2.108 0.035021 *  
    ## Site315_road   -0.41401    0.20913  -1.980 0.047742 *  
    ## Site318/318    -0.03279    0.20418  -0.161 0.872409    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## model diagnostics

sim_res <- simulateResiduals(CT.ag2, n = 1000)
plot(sim_res) ## looks good
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/Anngrass%20with%20CT-1.png)<!-- -->

``` r
Anova(CT.ag2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: ANNGRASS_prop
    ##             Chisq Df Pr(>Chisq)    
    ## t_type   131.0323  2    < 2e-16 ***
    ## Burn_Sev   4.5921  2    0.10066    
    ## Site       4.7320  2    0.09385 .  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Write table:

``` r
aov_tab_CT_ag <- Anova(CT.ag2, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

``` r
write.csv(aov_tab_CT_ag, "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/anova_table_CTag.csv")
```

Look at emmeans

``` r
## t_type

emm_ag <- emmeans(CT.ag2, ~ t_type)
pairs(emm_ag)
```

    ##  contrast      estimate    SE  df z.ratio p.value
    ##  CONTROL - CT    -0.624 0.172 Inf  -3.636  0.0008
    ##  CONTROL - SOD    1.361 0.227 Inf   6.000  <.0001
    ##  CT - SOD         1.985 0.176 Inf  11.274  <.0001
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 3 estimates

``` r
cld(emm_ag)
```

    ##  t_type  emmean    SE  df asymp.LCL asymp.UCL .group
    ##  SOD      -3.20 0.202 Inf     -3.60    -2.808  1    
    ##  CONTROL  -1.84 0.131 Inf     -2.10    -1.587   2   
    ##  CT       -1.22 0.120 Inf     -1.45    -0.984    3  
    ## 
    ## Results are averaged over the levels of: Burn_Sev, Site 
    ## Results are given on the logit (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 3 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
## site 

emm_site_ag <- emmeans(CT.ag2, ~ Site)
pairs(emm_site_ag)
```

    ##  contrast             estimate    SE  df z.ratio p.value
    ##  177_Spur - 315_road    0.4140 0.209 Inf   1.980  0.1172
    ##  177_Spur - (318/318)   0.0328 0.204 Inf   0.161  0.9859
    ##  315_road - (318/318)  -0.3812 0.211 Inf  -1.809  0.1664
    ## 
    ## Results are averaged over the levels of: t_type, Burn_Sev 
    ## Results are given on the log odds ratio (not the response) scale. 
    ## P value adjustment: tukey method for comparing a family of 3 estimates

``` r
  ## no significant differences
```

Plot to visualize

``` r
ggplot(data = CT_cover_ag_end, aes(x = t_type, y = ANNGRASS, color = t_type)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-23-1.png)<!-- -->

``` r
## get letters 

ag_letters_CT <- cld(
  emm_ag,
  adjust = "tukey",
  Letters = letters) %>%
  mutate(.group = gsub(" ", "", .group)) 
```

    ## Note: adjust = "tukey" was changed to "sidak"
    ## because "tukey" is only appropriate for one set of pairwise comparisons

``` r
## recode labels for clarity and aesthetics

 CT_cover_ag_end <-  CT_cover_ag_end %>%
  mutate(
    t_type = dplyr::recode(
      t_type,
      CONTROL = "Control",
      CT      = "Transfer Zone",
      SOD     = "Sod"))
 
 ag_letters_CT <-  ag_letters_CT %>%
  mutate(
    t_type = dplyr::recode(
      t_type,
      CONTROL = "Control",
      CT      = "Transfer Zone",
      SOD     = "Sod"))
 
 ## explicitly map the heights for the letters
 
 ag_letters_CT <- ag_letters_CT %>%
   mutate(y = case_when(t_type == "Control" ~ 48,
                        t_type == "Transfer Zone" ~ 59,
                        t_type == "Sod" ~ 25))

#### Plot ####

CT_ag_pal <- c(
  "#0072B2",  # Blue
  "#E69F00",  # Orange
  "#009E73"   # Green
)


ag_CT_plot <- ggplot(data = CT_cover_ag_end) +
  geom_jitter(aes(x = t_type,
                  y = ANNGRASS,
                  color = t_type),
              width = 0.2,
              height = 0,
              alpha = 0.9,
              size = 3) +
  geom_boxplot(aes(x = t_type,
                   y = ANNGRASS,
                   fill = t_type),
               alpha = 0.4) +
  geom_text(
    data = ag_letters_CT,
    inherit.aes = FALSE,
    aes(x = t_type, 
        y = y, 
        label = .group),
    size = 6) +
  ylab("Annual Invasive Grass Cover (%)") +
  labs(color = "Position", fill = "Position") +
  scale_color_manual(values = CT_ag_pal) +
  scale_fill_manual(values = CT_ag_pal) +
  theme_light() +
  theme(
    axis.text.y = element_text(color = 'black', size = 12, margin = margin(r = 5)),
    axis.text.x = element_text(color = 'black', size = 12, margin = margin(t = 10)),
    #axis.title.x = element_text(color = 'black', size = 12, margin = margin(t = 10)),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 15)),
    legend.position = "none",
    legend.text = element_text(color = 'black', size = 12),
    legend.title = element_text(color = 'black', size = 12))

ag_CT_plot
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-23-2.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/ag_ct_plot.png", plot = ag_CT_plot, height = 4, width = 4, units = "in")
```

Okay, so while they are different…anngrass is actually slightly *higher*
on CTs than on controls or sods.

## 08.c Chlorophyll

``` r
chla_2025 <- chla %>%
  filter(Season_Collected == "Spring_2025")

## also want to extract JUST positions: Sod_Interior, Control_Interior, Sod_Crust_Transfer

chla_2025 <- chla_2025 %>%
  filter(Position != "Sod_Edge")

#### Make Factors ####

chla_2025$Position <- as.factor(chla_2025$Position)
chla_2025$Burn_Severity <- as.factor(chla_2025$Burn_Severity)

levels(chla_2025$Burn_Severity)
```

    ## [1] "High"    "Low"     "Medium "

``` r
# Remove leading/trailing whitespace from the factor levels
chla_2025$Burn_Severity <- trimws(chla_2025$Burn_Severity)

# Reorder the factor levels
chla_2025$Burn_Severity <- factor(
  chla_2025$Burn_Severity,
  levels = c("Low", "Medium", "High"))

## final one is site

chla_2025$Site <- as.factor(chla_2025$Site)

ggplot(data = chla_2025, aes(x = Position, y = tot_chl_a_no_acid, color = Position)) +
  geom_boxplot()
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-24-1.png)<!-- -->

``` r
hist(chla_2025$tot_chl_a_no_acid) ## probably okay to use a gaussian model 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-24-2.png)<!-- -->

``` r
#### Run model ####

chla1 <- lmer(tot_chl_a_no_acid ~ Position*Burn_Severity + Site + (1|Plot),
                 data = chla_2025)

summary(chla1) 
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: tot_chl_a_no_acid ~ Position * Burn_Severity + Site + (1 | Plot)
    ##    Data: chla_2025
    ## 
    ## REML criterion at convergence: 706.9
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -2.1659 -0.6062  0.0018  0.5627  3.7353 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept)  0.6833  0.8266  
    ##  Residual             12.9870  3.6037  
    ## Number of obs: 135, groups:  Plot, 90
    ## 
    ## Fixed effects:
    ##                                                 Estimate Std. Error        df
    ## (Intercept)                                     11.89246    1.05854 115.12283
    ## PositionSod_Crust_Transfer                      -1.38828    1.35007 123.28583
    ## PositionSod_Interior                            -1.15954    1.35007 123.28583
    ## Burn_SeverityMedium                             -2.25961    1.35007 123.28583
    ## Burn_SeverityHigh                               -2.57018    1.35007 123.28583
    ## Site315                                          0.03925    0.79214  53.07468
    ## Site318/319                                     -1.13691    0.79214  53.07468
    ## PositionSod_Crust_Transfer:Burn_SeverityMedium   1.17617    1.90929 123.28583
    ## PositionSod_Interior:Burn_SeverityMedium         2.75046    1.90929 123.28583
    ## PositionSod_Crust_Transfer:Burn_SeverityHigh     0.62631    1.90929 123.28583
    ## PositionSod_Interior:Burn_SeverityHigh           3.12798    1.90929 123.28583
    ##                                                t value Pr(>|t|)    
    ## (Intercept)                                     11.235   <2e-16 ***
    ## PositionSod_Crust_Transfer                      -1.028   0.3058    
    ## PositionSod_Interior                            -0.859   0.3921    
    ## Burn_SeverityMedium                             -1.674   0.0967 .  
    ## Burn_SeverityHigh                               -1.904   0.0593 .  
    ## Site315                                          0.050   0.9607    
    ## Site318/319                                     -1.435   0.1571    
    ## PositionSod_Crust_Transfer:Burn_SeverityMedium   0.616   0.5390    
    ## PositionSod_Interior:Burn_SeverityMedium         1.441   0.1522    
    ## PositionSod_Crust_Transfer:Burn_SeverityHigh     0.328   0.7434    
    ## PositionSod_Interior:Burn_SeverityHigh           1.638   0.1039    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##             (Intr) PsS_C_T PstS_I Brn_SM Brn_SH Sit315 S318/3 PS_C_T:B_SM
    ## PstnSd_Cr_T -0.638                                                       
    ## PstnSd_Intr -0.638  0.525                                                
    ## Brn_SvrtyMd -0.638  0.500   0.500                                        
    ## Brn_SvrtyHg -0.638  0.500   0.500  0.500                                 
    ## Site315     -0.374  0.000   0.000  0.000  0.000                          
    ## Site318/319 -0.374  0.000   0.000  0.000  0.000  0.500                   
    ## PS_C_T:B_SM  0.451 -0.707  -0.371 -0.707 -0.354  0.000  0.000            
    ## PstS_I:B_SM  0.451 -0.371  -0.707 -0.707 -0.354  0.000  0.000  0.525     
    ## PS_C_T:B_SH  0.451 -0.707  -0.371 -0.354 -0.707  0.000  0.000  0.500     
    ## PstS_I:B_SH  0.451 -0.371  -0.707 -0.354 -0.707  0.000  0.000  0.262     
    ##             PS_I:B_SM PS_C_T:B_SH
    ## PstnSd_Cr_T                      
    ## PstnSd_Intr                      
    ## Brn_SvrtyMd                      
    ## Brn_SvrtyHg                      
    ## Site315                          
    ## Site318/319                      
    ## PS_C_T:B_SM                      
    ## PstS_I:B_SM                      
    ## PS_C_T:B_SH  0.262               
    ## PstS_I:B_SH  0.500     0.525

``` r
AIC(chla1) ## 732.9021
```

    ## [1] 732.9021

``` r
## model diagnostics

sim_res <- simulateResiduals(chla1, n = 1000)
plot(sim_res)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-24-3.png)<!-- -->

``` r
## remove interaction 

chla2 <- lmer(tot_chl_a_no_acid ~ Position + Burn_Severity + Site + (1|Plot),
                 data = chla_2025)

summary(chla2)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: tot_chl_a_no_acid ~ Position + Burn_Severity + Site + (1 | Plot)
    ##    Data: chla_2025
    ## 
    ## REML criterion at convergence: 721.8
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -1.9460 -0.6224 -0.0556  0.5560  3.9591 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept)  0.7016  0.8376  
    ##  Residual             12.9290  3.5957  
    ## Number of obs: 135, groups:  Plot, 90
    ## 
    ## Fixed effects:
    ##                             Estimate Std. Error        df t value Pr(>|t|)    
    ## (Intercept)                 11.05322    0.84876  84.99496  13.023   <2e-16 ***
    ## PositionSod_Crust_Transfer  -0.78746    0.77834 126.88052  -1.012   0.3136    
    ## PositionSod_Interior         0.79994    0.77834 126.88052   1.028   0.3060    
    ## Burn_SeverityMedium         -0.97282    0.79136  54.61107  -1.229   0.2242    
    ## Burn_SeverityHigh           -1.33986    0.79136  54.61107  -1.693   0.0961 .  
    ## Site315                      0.03947    0.79136  54.61107   0.050   0.9604    
    ## Site318/319                 -1.13652    0.79136  54.61107  -1.436   0.1567    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##             (Intr) PS_C_T PstS_I Brn_SM Brn_SH Sit315
    ## PstnSd_Cr_T -0.459                                   
    ## PstnSd_Intr -0.459  0.526                            
    ## Brn_SvrtyMd -0.466  0.000  0.000                     
    ## Brn_SvrtyHg -0.466  0.000  0.000  0.500              
    ## Site315     -0.466  0.000  0.000  0.000  0.000       
    ## Site318/319 -0.466  0.000  0.000  0.000  0.000  0.500

``` r
AIC(chla2) ## AIC = 739.8254
```

    ## [1] 739.8254

``` r
## model diagnostics

sim_res <- simulateResiduals(chla2, n = 1000)
plot(sim_res) ## some amount of weirdness in the resids and AIC is worse
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-24-4.png)<!-- -->

``` r
## keep chla1 as best model 
Anova(chla1, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: tot_chl_a_no_acid
    ##                         Chisq Df Pr(>Chisq)
    ## Position               4.3657  2     0.1127
    ## Burn_Severity          3.0530  2     0.2173
    ## Site                   2.8447  2     0.2412
    ## Position:Burn_Severity 3.6188  4     0.4600

``` r
anova(chla1)
```

    ## Type III Analysis of Variance Table with Satterthwaite's method
    ##                        Sum Sq Mean Sq NumDF  DenDF F value Pr(>F)
    ## Position               56.697  28.349     2 44.982  2.1828 0.1245
    ## Burn_Severity          38.317  19.158     2 51.237  1.4752 0.2383
    ## Site                   36.944  18.472     2 53.075  1.4223 0.2502
    ## Position:Burn_Severity 46.997  11.749     4 44.982  0.9047 0.4693

get Anova table

``` r
aov_tab_CT_chla <- Anova(chla1, type = 2)
```

    ## Warning in printHypothesis(L, rhs, names(b)): one or more coefficients in the hypothesis include
    ##      arithmetic operators in their names;
    ##   the printed representation of the hypothesis will be omitted

``` r
write.csv(aov_tab_CT_chla, "/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/anova_table_CTchla.csv")
```

# 09. Reburn Effects

For chlorophyll, we don’t have on-sod chla data from pre-burn, so we can
really only look at recovery and differences over time. For biocrust and
annual grass, we also just want to look at changes after the fire.

## 09.a chla

``` r
#### Isolate the wood fire reburn data: Plots 11-30, we want Winter_2023 (baseline), Fall 2024, Spring 2025, Winter 2026

chla_reburn <- chla %>%
  filter(Plot >= 11,Plot <= 30) %>%
  filter(Season_Collected %in% c(
      "Fall_2024",
      "Winter_2024",
      "Spring_2025",
      "Winter_2025")) %>%
  filter(Position %in% c(
    "Sod_Interior",
    "Control_Interior"
  ))

## now we want to make a column for "reburned" or "not_reburned"

chla_reburn <- chla_reburn %>%
  mutate(reburn = case_when(Plot > 20 ~ "Yes",
                            TRUE ~ "No"))

#### Quick Visualization ####

ggplot(data = chla_reburn, aes(x = Position, y = tot_chl_a_no_acid, color = reburn)) +
  geom_boxplot() +
  facet_wrap(~Season_Collected, ncol = 4)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-26-1.png)<!-- -->

``` r
hist(chla_reburn$tot_chl_a_no_acid) ## slightly skewed but not too bad
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-26-2.png)<!-- -->

``` r
  ## could consider a sqrt transformation if the model diagnostics are bad
```

Visually, it does look like there is a meaningful interaction of reburn
x Season, and mayyyyybe treatment x season. Treatment looks less
important than reburned or not.

``` r
chla.rb1 <- lmer(tot_chl_a_no_acid ~ Season_Collected*Position*reburn + (1|Plot),
                    data = chla_reburn)

summary(chla.rb1) 
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: tot_chl_a_no_acid ~ Season_Collected * Position * reburn + (1 |  
    ##     Plot)
    ##    Data: chla_reburn
    ## 
    ## REML criterion at convergence: 381.7
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.60005 -0.48518  0.05344  0.57178  1.81478 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept)  3.001   1.732   
    ##  Residual             12.931   3.596   
    ## Number of obs: 80, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                            Estimate Std. Error
    ## (Intercept)                                                   6.642      1.785
    ## Season_CollectedSpring_2025                                   2.473      2.274
    ## Season_CollectedWinter_2024                                   1.417      2.274
    ## Season_CollectedWinter_2025                                   3.022      2.274
    ## PositionSod_Interior                                          4.745      2.524
    ## reburnYes                                                     6.329      2.524
    ## Season_CollectedSpring_2025:PositionSod_Interior             -3.409      3.216
    ## Season_CollectedWinter_2024:PositionSod_Interior             -2.627      3.216
    ## Season_CollectedWinter_2025:PositionSod_Interior             -6.220      3.216
    ## Season_CollectedSpring_2025:reburnYes                        -2.192      3.216
    ## Season_CollectedWinter_2024:reburnYes                        -3.923      3.216
    ## Season_CollectedWinter_2025:reburnYes                         1.133      3.216
    ## PositionSod_Interior:reburnYes                               -6.375      3.570
    ## Season_CollectedSpring_2025:PositionSod_Interior:reburnYes    1.963      4.549
    ## Season_CollectedWinter_2024:PositionSod_Interior:reburnYes    7.131      4.549
    ## Season_CollectedWinter_2025:PositionSod_Interior:reburnYes    1.091      4.549
    ##                                                                df t value
    ## (Intercept)                                                57.843   3.721
    ## Season_CollectedSpring_2025                                48.000   1.088
    ## Season_CollectedWinter_2024                                48.000   0.623
    ## Season_CollectedWinter_2025                                48.000   1.329
    ## PositionSod_Interior                                       57.843   1.880
    ## reburnYes                                                  57.843   2.507
    ## Season_CollectedSpring_2025:PositionSod_Interior           48.000  -1.060
    ## Season_CollectedWinter_2024:PositionSod_Interior           48.000  -0.817
    ## Season_CollectedWinter_2025:PositionSod_Interior           48.000  -1.934
    ## Season_CollectedSpring_2025:reburnYes                      48.000  -0.681
    ## Season_CollectedWinter_2024:reburnYes                      48.000  -1.220
    ## Season_CollectedWinter_2025:reburnYes                      48.000   0.352
    ## PositionSod_Interior:reburnYes                             57.843  -1.786
    ## Season_CollectedSpring_2025:PositionSod_Interior:reburnYes 48.000   0.432
    ## Season_CollectedWinter_2024:PositionSod_Interior:reburnYes 48.000   1.568
    ## Season_CollectedWinter_2025:PositionSod_Interior:reburnYes 48.000   0.240
    ##                                                            Pr(>|t|)    
    ## (Intercept)                                                0.000451 ***
    ## Season_CollectedSpring_2025                                0.282234    
    ## Season_CollectedWinter_2024                                0.536212    
    ## Season_CollectedWinter_2025                                0.190150    
    ## PositionSod_Interior                                       0.065186 .  
    ## reburnYes                                                  0.015005 *  
    ## Season_CollectedSpring_2025:PositionSod_Interior           0.294490    
    ## Season_CollectedWinter_2024:PositionSod_Interior           0.418097    
    ## Season_CollectedWinter_2025:PositionSod_Interior           0.059025 .  
    ## Season_CollectedSpring_2025:reburnYes                      0.498878    
    ## Season_CollectedWinter_2024:reburnYes                      0.228576    
    ## Season_CollectedWinter_2025:reburnYes                      0.726194    
    ## PositionSod_Interior:reburnYes                             0.079392 .  
    ## Season_CollectedSpring_2025:PositionSod_Interior:reburnYes 0.667998    
    ## Season_CollectedWinter_2024:PositionSod_Interior:reburnYes 0.123507    
    ## Season_CollectedWinter_2025:PositionSod_Interior:reburnYes 0.811447    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 16 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

``` r
AIC(chla.rb1) ## AIC = 417.6959
```

    ## [1] 417.6959

``` r
Anova(chla.rb1)
```

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: tot_chl_a_no_acid
    ##                                    Chisq Df Pr(>Chisq)   
    ## Season_Collected                  0.6508  3   0.884720   
    ## Position                          0.0436  1   0.834547   
    ## reburn                            8.0562  1   0.004535 **
    ## Season_Collected:Position        10.1101  3   0.017653 * 
    ## Season_Collected:reburn           1.7038  3   0.636088   
    ## Position:reburn                   2.9396  1   0.086433 . 
    ## Season_Collected:Position:reburn  2.8963  3   0.407889   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
anova(chla.rb1)
```

    ## Type III Analysis of Variance Table with Satterthwaite's method
    ##                                   Sum Sq Mean Sq NumDF DenDF F value  Pr(>F)  
    ## Season_Collected                   8.415   2.805     3    48  0.2169 0.88419  
    ## Position                           0.564   0.564     1    16  0.0436 0.83718  
    ## reburn                           104.173 104.173     1    16  8.0562 0.01186 *
    ## Season_Collected:Position        130.730  43.577     3    48  3.3700 0.02593 *
    ## Season_Collected:reburn           22.031   7.344     3    48  0.5679 0.63882  
    ## Position:reburn                   38.011  38.011     1    16  2.9396 0.10573  
    ## Season_Collected:Position:reburn  37.451  12.484     3    48  0.9654 0.41676  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
sim_res <- simulateResiduals(chla.rb1, n = 1000)
plot(sim_res) ## fit looks good 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-27-1.png)<!-- -->

``` r
#### simplify the triple interaction 

chla.rb2 <- lmer(tot_chl_a_no_acid ~ Season_Collected*Position + Season_Collected*reburn + Position*reburn + (1|Plot),
                    data = chla_reburn)

summary(chla.rb2) 
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: tot_chl_a_no_acid ~ Season_Collected * Position + Season_Collected *  
    ##     reburn + Position * reburn + (1 | Plot)
    ##    Data: chla_reburn
    ## 
    ## REML criterion at convergence: 398.5
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.50021 -0.54764 -0.02447  0.57505  1.90254 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept)  3.007   1.734   
    ##  Residual             12.904   3.592   
    ## Number of obs: 80, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                  Estimate Std. Error      df
    ## (Intercept)                                        7.2789     1.6427 52.5874
    ## Season_CollectedSpring_2025                        1.9826     1.9676 51.0000
    ## Season_CollectedWinter_2024                       -0.3658     1.9676 51.0000
    ## Season_CollectedWinter_2025                        2.7496     1.9676 51.0000
    ## PositionSod_Interior                               3.4721     2.1045 42.4570
    ## reburnYes                                          5.0558     2.1045 42.4570
    ## Season_CollectedSpring_2025:PositionSod_Interior  -2.4275     2.2719 51.0000
    ## Season_CollectedWinter_2024:PositionSod_Interior   0.9385     2.2719 51.0000
    ## Season_CollectedWinter_2025:PositionSod_Interior  -5.6747     2.2719 51.0000
    ## Season_CollectedSpring_2025:reburnYes             -1.2102     2.2719 51.0000
    ## Season_CollectedWinter_2024:reburnYes             -0.3571     2.2719 51.0000
    ## Season_CollectedWinter_2025:reburnYes              1.6785     2.2719 51.0000
    ## PositionSod_Interior:reburnYes                    -3.8287     2.2331 16.0000
    ##                                                  t value Pr(>|t|)    
    ## (Intercept)                                        4.431 4.79e-05 ***
    ## Season_CollectedSpring_2025                        1.008   0.3184    
    ## Season_CollectedWinter_2024                       -0.186   0.8532    
    ## Season_CollectedWinter_2025                        1.397   0.1683    
    ## PositionSod_Interior                               1.650   0.1064    
    ## reburnYes                                          2.402   0.0207 *  
    ## Season_CollectedSpring_2025:PositionSod_Interior  -1.068   0.2903    
    ## Season_CollectedWinter_2024:PositionSod_Interior   0.413   0.6813    
    ## Season_CollectedWinter_2025:PositionSod_Interior  -2.498   0.0158 *  
    ## Season_CollectedSpring_2025:reburnYes             -0.533   0.5966    
    ## Season_CollectedWinter_2024:reburnYes             -0.157   0.8757    
    ## Season_CollectedWinter_2025:reburnYes              0.739   0.4634    
    ## PositionSod_Interior:reburnYes                    -1.715   0.1057    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    ## 
    ## Correlation matrix not shown by default, as p = 13 > 12.
    ## Use print(x, correlation=TRUE)  or
    ##     vcov(x)        if you need it

``` r
AIC(chla.rb2) ## 428.5014 <-- Higher
```

    ## [1] 428.5014

``` r
#### Get rid of season*reburn 

chla.rb3 <- lmer(tot_chl_a_no_acid ~ Season_Collected*Position + Position*reburn + (1|Plot),
                    data = chla_reburn)

summary(chla.rb3) 
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: tot_chl_a_no_acid ~ Season_Collected * Position + Position *  
    ##     reburn + (1 | Plot)
    ##    Data: chla_reburn
    ## 
    ## REML criterion at convergence: 409.9
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.28369 -0.54799 -0.09028  0.44963  2.15055 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept)  3.085   1.756   
    ##  Residual             12.595   3.549   
    ## Number of obs: 80, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                  Estimate Std. Error      df
    ## (Intercept)                                        7.2650     1.4803 42.2466
    ## Season_CollectedSpring_2025                        1.3775     1.5872 54.0000
    ## Season_CollectedWinter_2024                       -0.5444     1.5872 54.0000
    ## Season_CollectedWinter_2025                        3.5888     1.5872 54.0000
    ## PositionSod_Interior                               3.4721     2.0935 42.2466
    ## reburnYes                                          5.0836     1.5791 16.0000
    ## Season_CollectedSpring_2025:PositionSod_Interior  -2.4275     2.2446 54.0000
    ## Season_CollectedWinter_2024:PositionSod_Interior   0.9385     2.2446 54.0000
    ## Season_CollectedWinter_2025:PositionSod_Interior  -5.6747     2.2446 54.0000
    ## PositionSod_Interior:reburnYes                    -3.8287     2.2331 16.0000
    ##                                                  t value Pr(>|t|)    
    ## (Intercept)                                        4.908 1.42e-05 ***
    ## Season_CollectedSpring_2025                        0.868  0.38929    
    ## Season_CollectedWinter_2024                       -0.343  0.73295    
    ## Season_CollectedWinter_2025                        2.261  0.02780 *  
    ## PositionSod_Interior                               1.658  0.10463    
    ## reburnYes                                          3.219  0.00536 ** 
    ## Season_CollectedSpring_2025:PositionSod_Interior  -1.081  0.28428    
    ## Season_CollectedWinter_2024:PositionSod_Interior   0.418  0.67751    
    ## Season_CollectedWinter_2025:PositionSod_Interior  -2.528  0.01442 *  
    ## PositionSod_Interior:reburnYes                    -1.715  0.10573    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##             (Intr) Ss_CS_2025 Ss_CW_2024 Ss_CW_2025 PstS_I rbrnYs S_CS_2025:
    ## Ssn_CS_2025 -0.536                                                          
    ## Ssn_CW_2024 -0.536  0.500                                                   
    ## Ssn_CW_2025 -0.536  0.500      0.500                                        
    ## PstnSd_Intr -0.707  0.379      0.379      0.379                             
    ## reburnYes   -0.533  0.000      0.000      0.000      0.377                  
    ## S_CS_2025:P  0.379 -0.707     -0.354     -0.354     -0.536  0.000           
    ## S_CW_2024:P  0.379 -0.354     -0.707     -0.354     -0.536  0.000  0.500    
    ## S_CW_2025:P  0.379 -0.354     -0.354     -0.707     -0.536  0.000  0.500    
    ## PstnSd_In:Y  0.377  0.000      0.000      0.000     -0.533 -0.707  0.000    
    ##             S_CW_2024: S_CW_2025:
    ## Ssn_CS_2025                      
    ## Ssn_CW_2024                      
    ## Ssn_CW_2025                      
    ## PstnSd_Intr                      
    ## reburnYes                        
    ## S_CS_2025:P                      
    ## S_CW_2024:P                      
    ## S_CW_2025:P  0.500               
    ## PstnSd_In:Y  0.000      0.000

``` r
AIC(chla.rb3) ## AIC = 433.9373
```

    ## [1] 433.9373

``` r
## model diagnostics

sim_res <- simulateResiduals(chla.rb3, n = 1000)
plot(sim_res) ## fit looks good!
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-27-2.png)<!-- -->

``` r
Anova(chla.rb3)
```

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: tot_chl_a_no_acid
    ##                             Chisq Df Pr(>Chisq)   
    ## Season_Collected           0.6681  3   0.880685   
    ## Position                   0.0436  1   0.834547   
    ## reburn                     8.0562  1   0.004535 **
    ## Season_Collected:Position 10.3791  3   0.015604 * 
    ## Position:reburn            2.9396  1   0.086433 . 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

Keep with the maximal model (chla.rb1) because it keeps all relevant
interactions in context & still has lowest AIC.

``` r
anova(chla.rb1)
```

    ## Type III Analysis of Variance Table with Satterthwaite's method
    ##                                   Sum Sq Mean Sq NumDF DenDF F value  Pr(>F)  
    ## Season_Collected                   8.415   2.805     3    48  0.2169 0.88419  
    ## Position                           0.564   0.564     1    16  0.0436 0.83718  
    ## reburn                           104.173 104.173     1    16  8.0562 0.01186 *
    ## Season_Collected:Position        130.730  43.577     3    48  3.3700 0.02593 *
    ## Season_Collected:reburn           22.031   7.344     3    48  0.5679 0.63882  
    ## Position:reburn                   38.011  38.011     1    16  2.9396 0.10573  
    ## Season_Collected:Position:reburn  37.451  12.484     3    48  0.9654 0.41676  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
#### Season*position

emm_sy <- emmeans(chla.rb1, ~ Position|Season_Collected)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pairs(emm_sy)
```

    ## Season_Collected = Fall_2024:
    ##  contrast                        estimate   SE   df t.ratio p.value
    ##  Control_Interior - Sod_Interior    -1.56 1.79 57.8  -0.873  0.3865
    ## 
    ## Season_Collected = Spring_2025:
    ##  contrast                        estimate   SE   df t.ratio p.value
    ##  Control_Interior - Sod_Interior     0.87 1.79 57.8   0.487  0.6279
    ## 
    ## Season_Collected = Winter_2024:
    ##  contrast                        estimate   SE   df t.ratio p.value
    ##  Control_Interior - Sod_Interior    -2.50 1.79 57.8  -1.398  0.1673
    ## 
    ## Season_Collected = Winter_2025:
    ##  contrast                        estimate   SE   df t.ratio p.value
    ##  Control_Interior - Sod_Interior     4.12 1.79 57.8   2.306  0.0247
    ## 
    ## Results are averaged over the levels of: reburn 
    ## Degrees-of-freedom method: kenward-roger

``` r
cld(emm_sy)
```

    ## Season_Collected = Fall_2024:
    ##  Position         emmean   SE   df lower.CL upper.CL .group
    ##  Control_Interior   9.81 1.26 57.8     7.28     12.3  1    
    ##  Sod_Interior      11.36 1.26 57.8     8.84     13.9  1    
    ## 
    ## Season_Collected = Spring_2025:
    ##  Position         emmean   SE   df lower.CL upper.CL .group
    ##  Sod_Interior      10.31 1.26 57.8     7.79     12.8  1    
    ##  Control_Interior  11.18 1.26 57.8     8.66     13.7  1    
    ## 
    ## Season_Collected = Winter_2024:
    ##  Position         emmean   SE   df lower.CL upper.CL .group
    ##  Control_Interior   9.26 1.26 57.8     6.74     11.8  1    
    ##  Sod_Interior      11.76 1.26 57.8     9.23     14.3  1    
    ## 
    ## Season_Collected = Winter_2025:
    ##  Position         emmean   SE   df lower.CL upper.CL .group
    ##  Sod_Interior       9.28 1.26 57.8     6.75     11.8  1    
    ##  Control_Interior  13.40 1.26 57.8    10.87     15.9   2   
    ## 
    ## Results are averaged over the levels of: reburn 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
#### Position*Reburn

emm_pos <- emmeans(chla.rb1, ~ Position|reburn)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pairs(emm_pos)
```

    ## reburn = No:
    ##  contrast                        estimate   SE df t.ratio p.value
    ##  Control_Interior - Sod_Interior    -1.68 1.58 16  -1.065  0.3028
    ## 
    ## reburn = Yes:
    ##  contrast                        estimate   SE df t.ratio p.value
    ##  Control_Interior - Sod_Interior     2.15 1.58 16   1.360  0.1927
    ## 
    ## Results are averaged over the levels of: Season_Collected 
    ## Degrees-of-freedom method: kenward-roger

``` r
#### reburn only ####

emm_rb <- emmeans(chla.rb1, ~ reburn)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pairs(emm_rb)
```

    ##  contrast estimate   SE df t.ratio p.value
    ##  No - Yes    -3.17 1.12 16  -2.838  0.0119
    ## 
    ## Results are averaged over the levels of: Season_Collected, Position 
    ## Degrees-of-freedom method: kenward-roger

``` r
#### letters all ####

emm_all <- emmeans(chla.rb1, ~Position*Season_Collected*reburn)
pairs(emm_all)
```

    ##  contrast                                                             estimate
    ##  Control_Interior Fall_2024 No - Sod_Interior Fall_2024 No           -4.75e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Spring_2025 No     -2.47e+00
    ##  Control_Interior Fall_2024 No - Sod_Interior Spring_2025 No         -3.81e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Winter_2024 No     -1.42e+00
    ##  Control_Interior Fall_2024 No - Sod_Interior Winter_2024 No         -3.54e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Winter_2025 No     -3.02e+00
    ##  Control_Interior Fall_2024 No - Sod_Interior Winter_2025 No         -1.55e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Fall_2024 Yes      -6.33e+00
    ##  Control_Interior Fall_2024 No - Sod_Interior Fall_2024 Yes          -4.70e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Spring_2025 Yes    -6.61e+00
    ##  Control_Interior Fall_2024 No - Sod_Interior Spring_2025 Yes        -3.53e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Winter_2024 Yes    -3.82e+00
    ##  Control_Interior Fall_2024 No - Sod_Interior Winter_2024 Yes        -6.70e+00
    ##  Control_Interior Fall_2024 No - Control_Interior Winter_2025 Yes    -1.05e+01
    ##  Control_Interior Fall_2024 No - Sod_Interior Winter_2025 Yes        -3.73e+00
    ##  Sod_Interior Fall_2024 No - Control_Interior Spring_2025 No          2.27e+00
    ##  Sod_Interior Fall_2024 No - Sod_Interior Spring_2025 No              9.36e-01
    ##  Sod_Interior Fall_2024 No - Control_Interior Winter_2024 No          3.33e+00
    ##  Sod_Interior Fall_2024 No - Sod_Interior Winter_2024 No              1.21e+00
    ##  Sod_Interior Fall_2024 No - Control_Interior Winter_2025 No          1.72e+00
    ##  Sod_Interior Fall_2024 No - Sod_Interior Winter_2025 No              3.20e+00
    ##  Sod_Interior Fall_2024 No - Control_Interior Fall_2024 Yes          -1.58e+00
    ##  Sod_Interior Fall_2024 No - Sod_Interior Fall_2024 Yes               4.61e-02
    ##  Sod_Interior Fall_2024 No - Control_Interior Spring_2025 Yes        -1.87e+00
    ##  Sod_Interior Fall_2024 No - Sod_Interior Spring_2025 Yes             1.21e+00
    ##  Sod_Interior Fall_2024 No - Control_Interior Winter_2024 Yes         9.22e-01
    ##  Sod_Interior Fall_2024 No - Sod_Interior Winter_2024 Yes            -1.95e+00
    ##  Sod_Interior Fall_2024 No - Control_Interior Winter_2025 Yes        -5.74e+00
    ##  Sod_Interior Fall_2024 No - Sod_Interior Winter_2025 Yes             1.02e+00
    ##  Control_Interior Spring_2025 No - Sod_Interior Spring_2025 No       -1.34e+00
    ##  Control_Interior Spring_2025 No - Control_Interior Winter_2024 No    1.06e+00
    ##  Control_Interior Spring_2025 No - Sod_Interior Winter_2024 No       -1.06e+00
    ##  Control_Interior Spring_2025 No - Control_Interior Winter_2025 No   -5.49e-01
    ##  Control_Interior Spring_2025 No - Sod_Interior Winter_2025 No        9.26e-01
    ##  Control_Interior Spring_2025 No - Control_Interior Fall_2024 Yes    -3.86e+00
    ##  Control_Interior Spring_2025 No - Sod_Interior Fall_2024 Yes        -2.23e+00
    ##  Control_Interior Spring_2025 No - Control_Interior Spring_2025 Yes  -4.14e+00
    ##  Control_Interior Spring_2025 No - Sod_Interior Spring_2025 Yes      -1.06e+00
    ##  Control_Interior Spring_2025 No - Control_Interior Winter_2024 Yes  -1.35e+00
    ##  Control_Interior Spring_2025 No - Sod_Interior Winter_2024 Yes      -4.22e+00
    ##  Control_Interior Spring_2025 No - Control_Interior Winter_2025 Yes  -8.01e+00
    ##  Control_Interior Spring_2025 No - Sod_Interior Winter_2025 Yes      -1.25e+00
    ##  Sod_Interior Spring_2025 No - Control_Interior Winter_2024 No        2.39e+00
    ##  Sod_Interior Spring_2025 No - Sod_Interior Winter_2024 No            2.74e-01
    ##  Sod_Interior Spring_2025 No - Control_Interior Winter_2025 No        7.87e-01
    ##  Sod_Interior Spring_2025 No - Sod_Interior Winter_2025 No            2.26e+00
    ##  Sod_Interior Spring_2025 No - Control_Interior Fall_2024 Yes        -2.52e+00
    ##  Sod_Interior Spring_2025 No - Sod_Interior Fall_2024 Yes            -8.90e-01
    ##  Sod_Interior Spring_2025 No - Control_Interior Spring_2025 Yes      -2.80e+00
    ##  Sod_Interior Spring_2025 No - Sod_Interior Spring_2025 Yes           2.75e-01
    ##  Sod_Interior Spring_2025 No - Control_Interior Winter_2024 Yes      -1.37e-02
    ##  Sod_Interior Spring_2025 No - Sod_Interior Winter_2024 Yes          -2.89e+00
    ##  Sod_Interior Spring_2025 No - Control_Interior Winter_2025 Yes      -6.67e+00
    ##  Sod_Interior Spring_2025 No - Sod_Interior Winter_2025 Yes           8.43e-02
    ##  Control_Interior Winter_2024 No - Sod_Interior Winter_2024 No       -2.12e+00
    ##  Control_Interior Winter_2024 No - Control_Interior Winter_2025 No   -1.61e+00
    ##  Control_Interior Winter_2024 No - Sod_Interior Winter_2025 No       -1.30e-01
    ##  Control_Interior Winter_2024 No - Control_Interior Fall_2024 Yes    -4.91e+00
    ##  Control_Interior Winter_2024 No - Sod_Interior Fall_2024 Yes        -3.28e+00
    ##  Control_Interior Winter_2024 No - Control_Interior Spring_2025 Yes  -5.19e+00
    ##  Control_Interior Winter_2024 No - Sod_Interior Spring_2025 Yes      -2.12e+00
    ##  Control_Interior Winter_2024 No - Control_Interior Winter_2024 Yes  -2.41e+00
    ##  Control_Interior Winter_2024 No - Sod_Interior Winter_2024 Yes      -5.28e+00
    ##  Control_Interior Winter_2024 No - Control_Interior Winter_2025 Yes  -9.07e+00
    ##  Control_Interior Winter_2024 No - Sod_Interior Winter_2025 Yes      -2.31e+00
    ##  Sod_Interior Winter_2024 No - Control_Interior Winter_2025 No        5.13e-01
    ##  Sod_Interior Winter_2024 No - Sod_Interior Winter_2025 No            1.99e+00
    ##  Sod_Interior Winter_2024 No - Control_Interior Fall_2024 Yes        -2.79e+00
    ##  Sod_Interior Winter_2024 No - Sod_Interior Fall_2024 Yes            -1.16e+00
    ##  Sod_Interior Winter_2024 No - Control_Interior Spring_2025 Yes      -3.08e+00
    ##  Sod_Interior Winter_2024 No - Sod_Interior Spring_2025 Yes           4.58e-04
    ##  Sod_Interior Winter_2024 No - Control_Interior Winter_2024 Yes      -2.88e-01
    ##  Sod_Interior Winter_2024 No - Sod_Interior Winter_2024 Yes          -3.16e+00
    ##  Sod_Interior Winter_2024 No - Control_Interior Winter_2025 Yes      -6.95e+00
    ##  Sod_Interior Winter_2024 No - Sod_Interior Winter_2025 Yes          -1.90e-01
    ##  Control_Interior Winter_2025 No - Sod_Interior Winter_2025 No        1.48e+00
    ##  Control_Interior Winter_2025 No - Control_Interior Fall_2024 Yes    -3.31e+00
    ##  Control_Interior Winter_2025 No - Sod_Interior Fall_2024 Yes        -1.68e+00
    ##  Control_Interior Winter_2025 No - Control_Interior Spring_2025 Yes  -3.59e+00
    ##  Control_Interior Winter_2025 No - Sod_Interior Spring_2025 Yes      -5.12e-01
    ##  Control_Interior Winter_2025 No - Control_Interior Winter_2024 Yes  -8.01e-01
    ##  Control_Interior Winter_2025 No - Sod_Interior Winter_2024 Yes      -3.68e+00
    ##  Control_Interior Winter_2025 No - Control_Interior Winter_2025 Yes  -7.46e+00
    ##  Control_Interior Winter_2025 No - Sod_Interior Winter_2025 Yes      -7.03e-01
    ##  Sod_Interior Winter_2025 No - Control_Interior Fall_2024 Yes        -4.78e+00
    ##  Sod_Interior Winter_2025 No - Sod_Interior Fall_2024 Yes            -3.15e+00
    ##  Sod_Interior Winter_2025 No - Control_Interior Spring_2025 Yes      -5.06e+00
    ##  Sod_Interior Winter_2025 No - Sod_Interior Spring_2025 Yes          -1.99e+00
    ##  Sod_Interior Winter_2025 No - Control_Interior Winter_2024 Yes      -2.28e+00
    ##  Sod_Interior Winter_2025 No - Sod_Interior Winter_2024 Yes          -5.15e+00
    ##  Sod_Interior Winter_2025 No - Control_Interior Winter_2025 Yes      -8.94e+00
    ##  Sod_Interior Winter_2025 No - Sod_Interior Winter_2025 Yes          -2.18e+00
    ##  Control_Interior Fall_2024 Yes - Sod_Interior Fall_2024 Yes          1.63e+00
    ##  Control_Interior Fall_2024 Yes - Control_Interior Spring_2025 Yes   -2.82e-01
    ##  Control_Interior Fall_2024 Yes - Sod_Interior Spring_2025 Yes        2.79e+00
    ##  Control_Interior Fall_2024 Yes - Control_Interior Winter_2024 Yes    2.51e+00
    ##  Control_Interior Fall_2024 Yes - Sod_Interior Winter_2024 Yes       -3.69e-01
    ##  Control_Interior Fall_2024 Yes - Control_Interior Winter_2025 Yes   -4.16e+00
    ##  Control_Interior Fall_2024 Yes - Sod_Interior Winter_2025 Yes        2.60e+00
    ##  Sod_Interior Fall_2024 Yes - Control_Interior Spring_2025 Yes       -1.91e+00
    ##  Sod_Interior Fall_2024 Yes - Sod_Interior Spring_2025 Yes            1.16e+00
    ##  Sod_Interior Fall_2024 Yes - Control_Interior Winter_2024 Yes        8.76e-01
    ##  Sod_Interior Fall_2024 Yes - Sod_Interior Winter_2024 Yes           -2.00e+00
    ##  Sod_Interior Fall_2024 Yes - Control_Interior Winter_2025 Yes       -5.79e+00
    ##  Sod_Interior Fall_2024 Yes - Sod_Interior Winter_2025 Yes            9.74e-01
    ##  Control_Interior Spring_2025 Yes - Sod_Interior Spring_2025 Yes      3.08e+00
    ##  Control_Interior Spring_2025 Yes - Control_Interior Winter_2024 Yes  2.79e+00
    ##  Control_Interior Spring_2025 Yes - Sod_Interior Winter_2024 Yes     -8.69e-02
    ##  Control_Interior Spring_2025 Yes - Control_Interior Winter_2025 Yes -3.87e+00
    ##  Control_Interior Spring_2025 Yes - Sod_Interior Winter_2025 Yes      2.89e+00
    ##  Sod_Interior Spring_2025 Yes - Control_Interior Winter_2024 Yes     -2.89e-01
    ##  Sod_Interior Spring_2025 Yes - Sod_Interior Winter_2024 Yes         -3.16e+00
    ##  Sod_Interior Spring_2025 Yes - Control_Interior Winter_2025 Yes     -6.95e+00
    ##  Sod_Interior Spring_2025 Yes - Sod_Interior Winter_2025 Yes         -1.91e-01
    ##  Control_Interior Winter_2024 Yes - Sod_Interior Winter_2024 Yes     -2.87e+00
    ##  Control_Interior Winter_2024 Yes - Control_Interior Winter_2025 Yes -6.66e+00
    ##  Control_Interior Winter_2024 Yes - Sod_Interior Winter_2025 Yes      9.80e-02
    ##  Sod_Interior Winter_2024 Yes - Control_Interior Winter_2025 Yes     -3.79e+00
    ##  Sod_Interior Winter_2024 Yes - Sod_Interior Winter_2025 Yes          2.97e+00
    ##  Control_Interior Winter_2025 Yes - Sod_Interior Winter_2025 Yes      6.76e+00
    ##    SE   df t.ratio p.value
    ##  2.52 57.8  -1.880  0.8743
    ##  2.27 48.0  -1.088  0.9991
    ##  2.52 57.8  -1.509  0.9769
    ##  2.27 48.0  -0.623  1.0000
    ##  2.52 57.8  -1.400  0.9884
    ##  2.27 48.0  -1.329  0.9926
    ##  2.52 57.8  -0.613  1.0000
    ##  2.52 57.8  -2.507  0.4808
    ##  2.52 57.8  -1.861  0.8821
    ##  2.52 57.8  -2.619  0.4066
    ##  2.52 57.8  -1.400  0.9884
    ##  2.52 57.8  -1.515  0.9762
    ##  2.52 57.8  -2.653  0.3847
    ##  2.52 57.8  -4.153  0.0095
    ##  2.52 57.8  -1.476  0.9811
    ##  2.52 57.8   0.900  0.9999
    ##  2.27 48.0   0.411  1.0000
    ##  2.52 57.8   1.318  0.9935
    ##  2.27 48.0   0.532  1.0000
    ##  2.52 57.8   0.682  1.0000
    ##  2.27 48.0   1.406  0.9873
    ##  2.52 57.8  -0.627  1.0000
    ##  2.52 57.8   0.018  1.0000
    ##  2.52 57.8  -0.739  1.0000
    ##  2.52 57.8   0.480  1.0000
    ##  2.52 57.8   0.365  1.0000
    ##  2.52 57.8  -0.773  1.0000
    ##  2.52 57.8  -2.273  0.6436
    ##  2.52 57.8   0.404  1.0000
    ##  2.52 57.8  -0.529  1.0000
    ##  2.27 48.0   0.464  1.0000
    ##  2.52 57.8  -0.421  1.0000
    ##  2.27 48.0  -0.241  1.0000
    ##  2.52 57.8   0.367  1.0000
    ##  2.52 57.8  -1.527  0.9744
    ##  2.52 57.8  -0.882  0.9999
    ##  2.52 57.8  -1.639  0.9538
    ##  2.52 57.8  -0.420  1.0000
    ##  2.52 57.8  -0.535  1.0000
    ##  2.52 57.8  -1.673  0.9455
    ##  2.52 57.8  -3.173  0.1378
    ##  2.52 57.8  -0.496  1.0000
    ##  2.52 57.8   0.948  0.9998
    ##  2.27 48.0   0.121  1.0000
    ##  2.52 57.8   0.312  1.0000
    ##  2.27 48.0   0.995  0.9997
    ##  2.52 57.8  -0.998  0.9997
    ##  2.52 57.8  -0.352  1.0000
    ##  2.52 57.8  -1.110  0.9990
    ##  2.52 57.8   0.109  1.0000
    ##  2.52 57.8  -0.005  1.0000
    ##  2.52 57.8  -1.144  0.9986
    ##  2.52 57.8  -2.644  0.3904
    ##  2.52 57.8   0.033  1.0000
    ##  2.52 57.8  -0.839  1.0000
    ##  2.27 48.0  -0.706  1.0000
    ##  2.52 57.8  -0.052  1.0000
    ##  2.52 57.8  -1.946  0.8434
    ##  2.52 57.8  -1.300  0.9944
    ##  2.52 57.8  -2.057  0.7829
    ##  2.52 57.8  -0.839  1.0000
    ##  2.52 57.8  -0.953  0.9998
    ##  2.52 57.8  -2.092  0.7624
    ##  2.52 57.8  -3.592  0.0485
    ##  2.52 57.8  -0.914  0.9999
    ##  2.52 57.8   0.203  1.0000
    ##  2.27 48.0   0.874  0.9999
    ##  2.52 57.8  -1.107  0.9990
    ##  2.52 57.8  -0.461  1.0000
    ##  2.52 57.8  -1.218  0.9971
    ##  2.52 57.8   0.000  1.0000
    ##  2.52 57.8  -0.114  1.0000
    ##  2.52 57.8  -1.253  0.9962
    ##  2.52 57.8  -2.753  0.3246
    ##  2.52 57.8  -0.075  1.0000
    ##  2.52 57.8   0.584  1.0000
    ##  2.52 57.8  -1.310  0.9939
    ##  2.52 57.8  -0.664  1.0000
    ##  2.52 57.8  -1.421  0.9866
    ##  2.52 57.8  -0.203  1.0000
    ##  2.52 57.8  -0.317  1.0000
    ##  2.52 57.8  -1.456  0.9833
    ##  2.52 57.8  -2.956  0.2205
    ##  2.52 57.8  -0.278  1.0000
    ##  2.52 57.8  -1.894  0.8679
    ##  2.52 57.8  -1.249  0.9963
    ##  2.52 57.8  -2.006  0.8121
    ##  2.52 57.8  -0.787  1.0000
    ##  2.52 57.8  -0.902  0.9999
    ##  2.52 57.8  -2.040  0.7929
    ##  2.52 57.8  -3.540  0.0557
    ##  2.52 57.8  -0.863  0.9999
    ##  2.52 57.8   0.646  1.0000
    ##  2.27 48.0  -0.124  1.0000
    ##  2.52 57.8   1.107  0.9990
    ##  2.27 48.0   1.102  0.9990
    ##  2.52 57.8  -0.146  1.0000
    ##  2.27 48.0  -1.827  0.8941
    ##  2.52 57.8   1.031  0.9996
    ##  2.52 57.8  -0.757  1.0000
    ##  2.27 48.0   0.512  1.0000
    ##  2.52 57.8   0.347  1.0000
    ##  2.27 48.0  -0.879  0.9999
    ##  2.52 57.8  -2.292  0.6310
    ##  2.27 48.0   0.428  1.0000
    ##  2.52 57.8   1.218  0.9971
    ##  2.27 48.0   1.226  0.9967
    ##  2.52 57.8  -0.034  1.0000
    ##  2.27 48.0  -1.703  0.9358
    ##  2.52 57.8   1.143  0.9986
    ##  2.52 57.8  -0.114  1.0000
    ##  2.27 48.0  -1.391  0.9885
    ##  2.52 57.8  -2.753  0.3245
    ##  2.27 48.0  -0.084  1.0000
    ##  2.52 57.8  -1.139  0.9986
    ##  2.27 48.0  -2.929  0.2388
    ##  2.52 57.8   0.039  1.0000
    ##  2.52 57.8  -1.500  0.9781
    ##  2.27 48.0   1.307  0.9937
    ##  2.52 57.8   2.677  0.3695
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## P value adjustment: tukey method for comparing a family of 16 estimates

``` r
cld(emm_all)
```

    ##  Position         Season_Collected reburn emmean   SE   df lower.CL upper.CL
    ##  Control_Interior Fall_2024        No       6.64 1.79 57.8     3.07     10.2
    ##  Control_Interior Winter_2024      No       8.06 1.79 57.8     4.49     11.6
    ##  Sod_Interior     Winter_2025      No       8.19 1.79 57.8     4.62     11.8
    ##  Control_Interior Spring_2025      No       9.12 1.79 57.8     5.54     12.7
    ##  Control_Interior Winter_2025      No       9.66 1.79 57.8     6.09     13.2
    ##  Sod_Interior     Spring_2025      Yes     10.18 1.79 57.8     6.60     13.8
    ##  Sod_Interior     Winter_2024      No      10.18 1.79 57.8     6.60     13.8
    ##  Sod_Interior     Winter_2025      Yes     10.37 1.79 57.8     6.79     13.9
    ##  Sod_Interior     Spring_2025      No      10.45 1.79 57.8     6.88     14.0
    ##  Control_Interior Winter_2024      Yes     10.47 1.79 57.8     6.89     14.0
    ##  Sod_Interior     Fall_2024        Yes     11.34 1.79 57.8     7.77     14.9
    ##  Sod_Interior     Fall_2024        No      11.39 1.79 57.8     7.81     15.0
    ##  Control_Interior Fall_2024        Yes     12.97 1.79 57.8     9.40     16.5
    ##  Control_Interior Spring_2025      Yes     13.25 1.79 57.8     9.68     16.8
    ##  Sod_Interior     Winter_2024      Yes     13.34 1.79 57.8     9.77     16.9
    ##  Control_Interior Winter_2025      Yes     17.13 1.79 57.8    13.55     20.7
    ##  .group
    ##   1    
    ##   1    
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##   12   
    ##    2   
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Confidence level used: 0.95 
    ## P value adjustment: tukey method for comparing a family of 16 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
## get letters df

chla_letters <- cld(
  emm_all,
  adjust = "tukey",
  Letters = letters
) %>%
  mutate(.group = gsub(" ", "", .group))
```

    ## Note: adjust = "tukey" was changed to "sidak"
    ## because "tukey" is only appropriate for one set of pairwise comparisons

Overall, reburned plots had higher levels of soil chlorophyll than the
non-reburned sites (averaged over season). Controls and sods did not
significantly differ from one another over each season until Winter
2025, when controls had significantly higher values than sods regardless
of reburning.

I do want to see if distribution maybe contributes to why that initial
differences between reburned controls versus non-reburned controls
doesn’t come out.

``` r
chla_rb_sum <- chla_reburn %>%
  group_by(Season_Collected, Position, reburn) %>%
  summarize(
    n = n(),
    mean = mean(tot_chl_a_no_acid),
    sd = sd(tot_chl_a_no_acid),
    se = sd/sqrt(n))
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Season_Collected, Position, and reburn.
    ## ℹ Output is grouped by Season_Collected and Position.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Season_Collected, Position, reburn))` for
    ##   per-operation grouping (`?dplyr::dplyr_by`) instead.

``` r
str(chla_rb_sum)
```

    ## gropd_df [16 × 7] (S3: grouped_df/tbl_df/tbl/data.frame)
    ##  $ Season_Collected: chr [1:16] "Fall_2024" "Fall_2024" "Fall_2024" "Fall_2024" ...
    ##  $ Position        : chr [1:16] "Control_Interior" "Control_Interior" "Sod_Interior" "Sod_Interior" ...
    ##  $ reburn          : chr [1:16] "No" "Yes" "No" "Yes" ...
    ##  $ n               : int [1:16] 5 5 5 5 5 5 5 5 5 5 ...
    ##  $ mean            : num [1:16] 6.64 12.97 11.39 11.34 9.12 ...
    ##  $ sd              : num [1:16] 2.26 4.13 3.69 4.85 1.63 ...
    ##  $ se              : num [1:16] 1.011 1.846 1.648 2.17 0.727 ...
    ##  - attr(*, "groups")= tibble [8 × 3] (S3: tbl_df/tbl/data.frame)
    ##   ..$ Season_Collected: chr [1:8] "Fall_2024" "Fall_2024" "Spring_2025" "Spring_2025" ...
    ##   ..$ Position        : chr [1:8] "Control_Interior" "Sod_Interior" "Control_Interior" "Sod_Interior" ...
    ##   ..$ .rows           : list<int> [1:8] 
    ##   .. ..$ : int [1:2] 1 2
    ##   .. ..$ : int [1:2] 3 4
    ##   .. ..$ : int [1:2] 5 6
    ##   .. ..$ : int [1:2] 7 8
    ##   .. ..$ : int [1:2] 9 10
    ##   .. ..$ : int [1:2] 11 12
    ##   .. ..$ : int [1:2] 13 14
    ##   .. ..$ : int [1:2] 15 16
    ##   .. ..@ ptype: int(0) 
    ##   ..- attr(*, ".drop")= logi TRUE

``` r
rb_pal <- c("#d8b365", "#5ab4ac")

shape <- c(16, 17)

chla_reburn <- chla_reburn %>%
  mutate(Position = fct_recode(
    Position,
    Control = "Control_Interior",
    Sod     = "Sod_Interior"
  ))

chla_rb_sum <- chla_rb_sum %>%
  mutate(Position = fct_recode(
    Position,
    Control = "Control_Interior",
    Sod     = "Sod_Interior"
  ))
```

    ## Warning: There were 8 warnings in `mutate()`.
    ## The first warning was:
    ## ℹ In argument: `Position = fct_recode(Position, Control = "Control_Interior",
    ##   Sod = "Sod_Interior")`.
    ## ℹ In group 1: `Season_Collected = "Fall_2024"`, `Position =
    ##   "Control_Interior"`.
    ## Caused by warning:
    ## ! Unknown levels in `f`: Sod_Interior
    ## ℹ Run `dplyr::last_dplyr_warnings()` to see the 7 remaining warnings.

``` r
## join letters

chla_rb_sum <- chla_rb_sum %>%
  left_join(
    chla_letters %>% 
      dplyr::select(Position, Season_Collected, reburn, .group),
    by = c("Position", "Season_Collected", "reburn"))

#### Plot ####

chla_reburn_plot <- ggplot(data = chla_reburn) +
  geom_jitter(aes(x = Position,
                  y = tot_chl_a_no_acid,
                  color = reburn),
              position = position_jitterdodge(
                jitter.width = 0.25,
                jitter.height = 0,
                dodge.width = 0.6),
              alpha = 0.8,
              size = 3) +
  ## means
  geom_point(data = chla_rb_sum, 
             aes(x = Position, 
                 y = mean,
                 group = reburn,
                 shape = reburn),
             position = position_dodge(width = 0.6),
             color = "black",
             size = 4) +
  geom_errorbar(data = chla_rb_sum, 
                aes(x = Position, 
                    ymin = mean - se,
                    ymax = mean + se,
                    group = reburn),
                position = position_dodge(width = 0.6),
                color = "black",
                width = 0.3) +
   geom_text(
    data = chla_rb_sum,
    inherit.aes = FALSE,
    aes(x = Position, 
        y = mean + 3, 
        label = chla_rb_sum$.group, 
        group = reburn),
    position = position_dodge(width = 0.7),
    size = 6) +
  ylab("Soil Chlorophyll-a (ug)") +
  scale_color_manual(values = rb_pal) +
  scale_shape_manual(values = shape) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(order = 2)) +
  facet_wrap(~Season_Collected, ncol = 4) +
  theme_light() +
  theme(
    axis.text = element_text(color = 'black', size = 12),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 10)),
    strip.background = element_rect(fill = 'black'),
    strip.text = element_text(color = 'white', size = 12),
    legend.position = "none",
    legend.box = "vertical",
    legend.text = element_text(color = 'black', size = 12))

chla_reburn_plot
```

    ## Warning: Removed 16 rows containing missing values or values outside the scale range
    ## (`geom_text()`).

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/chla_reburn.png", plot = chla_reburn_plot, width = 6, height = 4)
```

    ## Warning: Removed 16 rows containing missing values or values outside the scale range
    ## (`geom_text()`).

## 09.b LSBC

``` r
####  Format and summarize the data ####

lsbc_reburn_all <- nCT_cover_LSBC %>%
  filter(Plot >= 11, Plot <= 30)

lsbc_reburn_all <- lsbc_reburn_all %>%
  mutate(period = case_when(Season_Year %in% c("Winter_2023", "Spring_2024") ~ "PRE-REBURN",
                            TRUE ~ "POST-REBURN"))

lsbc_reburn_all$period <- factor(lsbc_reburn_all$period, levels = c("PRE-REBURN", "POST-REBURN"))

lsbc_reburn_all <- lsbc_reburn_all %>%
  mutate(Site = case_when(Plot > 20 ~ "Reburned",
                          TRUE ~ "Not_Reburned"))

lsbc_rb_all_sum <- lsbc_reburn_all %>%
   group_by(period, Site, Treatment) %>%
   summarize(
     n = n(),
     mean = mean(LSBC),
     sd = sd(LSBC),
     se = sd/sqrt(n))
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by period, Site, and Treatment.
    ## ℹ Output is grouped by period and Site.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(period, Site, Treatment))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

``` r
#### Get a post-rb only dataset ####

lsbc_post_rb <- lsbc_reburn_all %>%
  filter(Season_Year %in% c("Winter_2024",
                            "Spring_2025"))

lsbc_post_rb <- lsbc_post_rb %>%
  rename(reburn = Site)

#### data exploration

ggplot(data = lsbc_post_rb, aes(x = Treatment, y = LSBC, color = reburn)) +
  geom_boxplot() +
  facet_wrap(~Season_Year)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-1.png)<!-- -->

``` r
lsbc_post_rb %>%
  group_by(Treatment, reburn, Season_Year) %>%
  summarize(
    n = n(),
    mean = mean(LSBC),
    sd = sd(LSBC),
    se = sd/sqrt(n)
  )
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment, reburn, and Season_Year.
    ## ℹ Output is grouped by Treatment and reburn.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, reburn, Season_Year))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

    ## # A tibble: 8 × 7
    ## # Groups:   Treatment, reburn [4]
    ##   Treatment reburn       Season_Year     n  mean    sd    se
    ##   <chr>     <chr>        <fct>       <int> <dbl> <dbl> <dbl>
    ## 1 Control   Not_Reburned Winter_2024     5  0     0     0   
    ## 2 Control   Not_Reburned Spring_2025     5  0     0     0   
    ## 3 Control   Reburned     Winter_2024     5  0     0     0   
    ## 4 Control   Reburned     Spring_2025     5  0     0     0   
    ## 5 Sod       Not_Reburned Winter_2024     5 23     5.94  2.66
    ## 6 Sod       Not_Reburned Spring_2025     5 10.4   3.63  1.62
    ## 7 Sod       Reburned     Winter_2024     5  6.01 10.6   4.76
    ## 8 Sod       Reburned     Spring_2025     5 11.7   7.00  3.13

``` r
#### Run a glmm on this data only ####

rb.ls.1 <- lmer(LSBC ~ Treatment*reburn*Season_Year + (1|Plot),
                data = lsbc_post_rb)

plot(rb.ls.1) ## actually not so bad 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-2.png)<!-- -->

``` r
qqnorm(resid(rb.ls.1), main = "normal")
qqline(resid(rb.ls.1)) ## issues at tails
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-3.png)<!-- -->

``` r
## fit with a sqrt transform

rb.ls.2 <- lmer(sqrt(LSBC) ~ Treatment*reburn*Season_Year + (1|Plot),
                data = lsbc_post_rb)

plot(rb.ls.2) ## actually not so bad 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-4.png)<!-- -->

``` r
qqnorm(resid(rb.ls.2), main = "sqrt")
qqline(resid(rb.ls.2)) ## maybe worse? 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-5.png)<!-- -->

``` r
summary(rb.ls.2)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: sqrt(LSBC) ~ Treatment * reburn * Season_Year + (1 | Plot)
    ##    Data: lsbc_post_rb
    ## 
    ## REML criterion at convergence: 89.2
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -1.88428 -0.06185  0.00000  0.03583  2.88441 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept) 0.3544   0.5953  
    ##  Residual             0.3740   0.6115  
    ## Number of obs: 40, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                      Estimate Std. Error
    ## (Intercept)                                         0.000e+00  3.817e-01
    ## TreatmentSod                                        4.764e+00  5.398e-01
    ## reburnReburned                                     -2.390e-16  5.398e-01
    ## Season_YearSpring_2025                             -2.194e-16  3.868e-01
    ## TreatmentSod:reburnReburned                        -2.985e+00  7.634e-01
    ## TreatmentSod:Season_YearSpring_2025                -1.590e+00  5.470e-01
    ## reburnReburned:Season_YearSpring_2025               0.000e+00  5.470e-01
    ## TreatmentSod:reburnReburned:Season_YearSpring_2025  3.052e+00  7.735e-01
    ##                                                            df t value Pr(>|t|)
    ## (Intercept)                                         2.587e+01   0.000 1.000000
    ## TreatmentSod                                        2.587e+01   8.826 2.79e-09
    ## reburnReburned                                      2.587e+01   0.000 1.000000
    ## Season_YearSpring_2025                              1.600e+01   0.000 1.000000
    ## TreatmentSod:reburnReburned                         2.587e+01  -3.910 0.000595
    ## TreatmentSod:Season_YearSpring_2025                 1.600e+01  -2.907 0.010300
    ## reburnReburned:Season_YearSpring_2025               1.600e+01   0.000 1.000000
    ## TreatmentSod:reburnReburned:Season_YearSpring_2025  1.600e+01   3.946 0.001156
    ##                                                       
    ## (Intercept)                                           
    ## TreatmentSod                                       ***
    ## reburnReburned                                        
    ## Season_YearSpring_2025                                
    ## TreatmentSod:reburnReburned                        ***
    ## TreatmentSod:Season_YearSpring_2025                *  
    ## reburnReburned:Season_YearSpring_2025                 
    ## TreatmentSod:reburnReburned:Season_YearSpring_2025 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##             (Intr) TrtmnS rbrnRb S_YS_2 TrtS:R TS:S_Y rR:S_Y
    ## TreatmentSd -0.707                                          
    ## reburnRbrnd -0.707  0.500                                   
    ## Ssn_YS_2025 -0.507  0.358  0.358                            
    ## TrtmntSd:rR  0.500 -0.707 -0.707 -0.253                     
    ## TS:S_YS_202  0.358 -0.507 -0.253 -0.707  0.358              
    ## rR:S_YS_202  0.358 -0.253 -0.507 -0.707  0.358  0.500       
    ## TS:R:S_YS_2 -0.253  0.358  0.358  0.500 -0.507 -0.707 -0.707

``` r
Anova(rb.ls.2)
```

    ## Analysis of Deviance Table (Type II Wald chisquare tests)
    ## 
    ## Response: sqrt(LSBC)
    ##                                Chisq Df Pr(>Chisq)    
    ## Treatment                    96.9199  1  < 2.2e-16 ***
    ## reburn                        4.9130  1    0.02666 *  
    ## Season_Year                   0.0271  1    0.86926    
    ## Treatment:reburn              4.9130  1    0.02666 *  
    ## Treatment:Season_Year         0.0271  1    0.86926    
    ## reburn:Season_Year           15.5701  1   7.95e-05 ***
    ## Treatment:reburn:Season_Year 15.5701  1   7.95e-05 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
anova(rb.ls.2)
```

    ## Type III Analysis of Variance Table with Satterthwaite's method
    ##                              Sum Sq Mean Sq NumDF DenDF F value    Pr(>F)    
    ## Treatment                    36.244  36.244     1    16 96.9199 3.413e-08 ***
    ## reburn                        1.837   1.837     1    16  4.9130  0.041493 *  
    ## Season_Year                   0.010   0.010     1    16  0.0271  0.871324    
    ## Treatment:reburn              1.837   1.837     1    16  4.9130  0.041493 *  
    ## Treatment:Season_Year         0.010   0.010     1    16  0.0271  0.871324    
    ## reburn:Season_Year            5.823   5.823     1    16 15.5701  0.001156 ** 
    ## Treatment:reburn:Season_Year  5.823   5.823     1    16 15.5701  0.001156 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
## fit with arcsine-sqrt

lsbc_post_rb <- lsbc_post_rb %>%
  mutate(LSBC_prop = LSBC/100) %>%
  mutate(asin_lsbc = asin(sqrt(LSBC_prop)))

rb.ls.3 <- lmer(asin_lsbc ~ Treatment*reburn*Season_Year + (1|Plot),
                data = lsbc_post_rb)

plot(rb.ls.3) ## actually not so bad 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-6.png)<!-- -->

``` r
qqnorm(resid(rb.ls.3), main = "asin")
qqline(resid(rb.ls.3)) ## still bad 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-30-7.png)<!-- -->

If we choose to go this route, there’s not much difference between the
sqrt and asin data –\> probably just use the sqrt because we’re gonna
have to use something and the fit isn’t perfect but we know why (it’s
the zeros).

``` r
emm_all <- emmeans(rb.ls.2, ~ Treatment*Season_Year*reburn)
pairs(emm_all)
```

    ##  contrast                                                            estimate
    ##  Control Winter_2024 Not_Reburned - Sod Winter_2024 Not_Reburned      -4.7638
    ##  Control Winter_2024 Not_Reburned - Control Spring_2025 Not_Reburned   0.0000
    ##  Control Winter_2024 Not_Reburned - Sod Spring_2025 Not_Reburned      -3.1741
    ##  Control Winter_2024 Not_Reburned - Control Winter_2024 Reburned       0.0000
    ##  Control Winter_2024 Not_Reburned - Sod Winter_2024 Reburned          -1.7790
    ##  Control Winter_2024 Not_Reburned - Control Spring_2025 Reburned       0.0000
    ##  Control Winter_2024 Not_Reburned - Sod Spring_2025 Reburned          -3.2414
    ##  Sod Winter_2024 Not_Reburned - Control Spring_2025 Not_Reburned       4.7638
    ##  Sod Winter_2024 Not_Reburned - Sod Spring_2025 Not_Reburned           1.5898
    ##  Sod Winter_2024 Not_Reburned - Control Winter_2024 Reburned           4.7638
    ##  Sod Winter_2024 Not_Reburned - Sod Winter_2024 Reburned               2.9849
    ##  Sod Winter_2024 Not_Reburned - Control Spring_2025 Reburned           4.7638
    ##  Sod Winter_2024 Not_Reburned - Sod Spring_2025 Reburned               1.5224
    ##  Control Spring_2025 Not_Reburned - Sod Spring_2025 Not_Reburned      -3.1741
    ##  Control Spring_2025 Not_Reburned - Control Winter_2024 Reburned       0.0000
    ##  Control Spring_2025 Not_Reburned - Sod Winter_2024 Reburned          -1.7790
    ##  Control Spring_2025 Not_Reburned - Control Spring_2025 Reburned       0.0000
    ##  Control Spring_2025 Not_Reburned - Sod Spring_2025 Reburned          -3.2414
    ##  Sod Spring_2025 Not_Reburned - Control Winter_2024 Reburned           3.1741
    ##  Sod Spring_2025 Not_Reburned - Sod Winter_2024 Reburned               1.3951
    ##  Sod Spring_2025 Not_Reburned - Control Spring_2025 Reburned           3.1741
    ##  Sod Spring_2025 Not_Reburned - Sod Spring_2025 Reburned              -0.0674
    ##  Control Winter_2024 Reburned - Sod Winter_2024 Reburned              -1.7790
    ##  Control Winter_2024 Reburned - Control Spring_2025 Reburned           0.0000
    ##  Control Winter_2024 Reburned - Sod Spring_2025 Reburned              -3.2414
    ##  Sod Winter_2024 Reburned - Control Spring_2025 Reburned               1.7790
    ##  Sod Winter_2024 Reburned - Sod Spring_2025 Reburned                  -1.4625
    ##  Control Spring_2025 Reburned - Sod Spring_2025 Reburned              -3.2414
    ##     SE   df t.ratio p.value
    ##  0.540 25.9  -8.826  <.0001
    ##  0.387 16.0   0.000  1.0000
    ##  0.540 25.9  -5.880  0.0001
    ##  0.540 25.9   0.000  1.0000
    ##  0.540 25.9  -3.296  0.0494
    ##  0.540 25.9   0.000  1.0000
    ##  0.540 25.9  -6.005  0.0001
    ##  0.540 25.9   8.826  <.0001
    ##  0.387 16.0   4.110  0.0144
    ##  0.540 25.9   8.826  <.0001
    ##  0.540 25.9   5.530  0.0002
    ##  0.540 25.9   8.826  <.0001
    ##  0.540 25.9   2.820  0.1331
    ##  0.540 25.9  -5.880  0.0001
    ##  0.540 25.9   0.000  1.0000
    ##  0.540 25.9  -3.296  0.0494
    ##  0.540 25.9   0.000  1.0000
    ##  0.540 25.9  -6.005  0.0001
    ##  0.540 25.9   5.880  0.0001
    ##  0.540 25.9   2.585  0.2066
    ##  0.540 25.9   5.880  0.0001
    ##  0.540 25.9  -0.125  1.0000
    ##  0.540 25.9  -3.296  0.0494
    ##  0.387 16.0   0.000  1.0000
    ##  0.540 25.9  -6.005  0.0001
    ##  0.540 25.9   3.296  0.0494
    ##  0.387 16.0  -3.781  0.0273
    ##  0.540 25.9  -6.005  0.0001
    ## 
    ## Note: contrasts are still on the sqrt scale 
    ## Degrees-of-freedom method: kenward-roger 
    ## P value adjustment: tukey method for comparing a family of 8 estimates

``` r
cld(emm_all, letters = "letters")
```

    ##  Treatment Season_Year reburn       emmean    SE   df lower.CL upper.CL .group
    ##  Control   Spring_2025 Reburned       0.00 0.382 25.9   -0.785    0.785  1    
    ##  Control   Winter_2024 Reburned       0.00 0.382 25.9   -0.785    0.785  1    
    ##  Control   Spring_2025 Not_Reburned   0.00 0.382 25.9   -0.785    0.785  1    
    ##  Control   Winter_2024 Not_Reburned   0.00 0.382 25.9   -0.785    0.785  1    
    ##  Sod       Winter_2024 Reburned       1.78 0.382 25.9    0.994    2.564   2   
    ##  Sod       Spring_2025 Not_Reburned   3.17 0.382 25.9    2.389    3.959   23  
    ##  Sod       Spring_2025 Reburned       3.24 0.382 25.9    2.457    4.026    34 
    ##  Sod       Winter_2024 Not_Reburned   4.76 0.382 25.9    3.979    5.549     4 
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Results are given on the sqrt (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Note: contrasts are still on the sqrt scale 
    ## P value adjustment: tukey method for comparing a family of 8 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
## get a letters_all df 

lsbc_rb_ALLletters <- cld(
  emm_all,
  adjust = "tukey",
  Letters = letters
) %>%
  mutate(.group = gsub(" ", "", .group))
```

    ## Note: adjust = "tukey" was changed to "sidak"
    ## because "tukey" is only appropriate for one set of pairwise comparisons

What we want now is a plot showing the post-rb comparisons, with
letters, and a dashed line for the pre-reburn mean.

``` r
## get raw means and SEs for post-rb data

lsbc_post_sum <- lsbc_post_rb %>%
  group_by(Treatment, Season_Year, reburn) %>%
  summarize(
    n = n(),
    mean = mean(LSBC),
    sd = sd(LSBC),
    se = sd/sqrt(n)
  )
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment, Season_Year, and reburn.
    ## ℹ Output is grouped by Treatment and Season_Year.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, Season_Year, reburn))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

``` r
## join letters

lsbc_post_sum <- lsbc_post_sum %>%
  left_join(
    lsbc_rb_ALLletters %>% 
      dplyr::select(Treatment, Season_Year, reburn, .group),
    by = c("Treatment", "Season_Year", "reburn")
  )

## get means for dashed lines: Spring 2024 means for control, sod, reburned and non-reburned sites

dashed_lines <- lsbc_reburn_all %>%
  filter(Season_Year == "Spring_2024") %>%
  group_by(Treatment, Site) %>%
  summarise(dash_mean = mean(LSBC)) %>%
  mutate(
    x_start = case_when(Treatment == "Control" & Site == "Not_Reburned" ~ 0.6,
                        Treatment == "Control" & Site == "Reburned" ~ 1,
                        Treatment == "Sod" & Site == "Not_Reburned" ~ 1.6,
                        Treatment == "Sod" & Site == "Reburned" ~ 2)) %>%
  mutate(
    x_end   = case_when(Treatment == "Control" & Site == "Not_Reburned" ~ 1,
                        Treatment == "Control" & Site == "Reburned" ~ 1.4,
                        Treatment == "Sod" & Site == "Not_Reburned" ~ 2,
                        Treatment == "Sod" & Site == "Reburned" ~ 2.4)) 
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment and Site.
    ## ℹ Output is grouped by Treatment.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, Site))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

``` r
#### Plot ####

lsbc_rb_post <- ggplot(data = lsbc_post_rb) +
  ylim(0,70) +
  geom_jitter(aes(x = Treatment, 
                  y = LSBC, 
                  color = reburn),
              position = position_jitterdodge(
                jitter.width = 0.25,
                jitter.height = 0,
                dodge.width = 0.7),
              alpha = 0.8,
              size = 3) +
  ## means
  geom_point(data = lsbc_post_sum, 
             aes(x = Treatment, 
                 y = mean,
                 group = reburn,
                 shape = reburn),
             position = position_dodge(width = 0.7),
             color = "black",
             size = 4) +
  geom_errorbar(data = lsbc_post_sum, 
                aes(x = Treatment, 
                    ymin = mean - se,
                    ymax = mean + se,
                    group = reburn),
                position = position_dodge(width = 0.7),
                color = "black",
                width = 0.3) +
  geom_text(
    data = lsbc_post_sum,
    inherit.aes = FALSE,
    aes(x = Treatment, 
        y = mean + 10, 
        label = lsbc_post_sum$.group, 
        group = reburn),
    position = position_dodge(width = 0.7),
    size = 6) +
  geom_segment(
    data = dashed_lines,
    inherit.aes = FALSE,
    aes(
      x = x_start,
      xend = x_end,
      y = dash_mean,
      yend = dash_mean,
      color = Site),
    linetype = "dashed",
    linewidth = 0.6) +
  ylab("Late-Successional Biocrust Cover (%)") +
  scale_color_manual(values = rb_pal) +
  facet_wrap(~Season_Year, ncol = 2) +
  theme_light() +
  theme(
    axis.text = element_text(color = 'black', size = 12),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 10)),
    strip.background = element_rect(fill = 'black'),
    strip.text = element_text(color = 'white', size = 12),
    legend.position = "none")

lsbc_rb_post 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/lsbc_rb.png", plot = lsbc_rb_post, height = 4.5, width = 6.5)
```

## 09.C Veg Change

Now we need to address veg change. First approach will be to try a
linear mixed model with everything included, then if that doesn’t work
we split it.

``` r
#### Filter out just plots of interest ####

ag_rb_all <- nCT_cover_anngrass %>%
  filter(Plot >= 11, Plot <= 30) %>%
  mutate(reburn_time = case_when(Season_Year %in% c("Winter_2023", "Spring_2024") ~ "Pre-Reburn",
                            Season_Year %in% c("Winter_2024", "Spring_2025") & Plot <21  ~ "Not_Reburned",
                            Season_Year %in% c("Winter_2024", "Spring_2025") & Plot >20  ~ "Reburned")) %>%
  mutate(reburn = case_when(Plot > 20 ~ "Reburned",
                            TRUE ~ "Not_Reburned"))


#### Filter out just post-reburn plots

ag_rb_post <- ag_rb_all %>%
  filter(Season_Year %in% c("Winter_2024", "Spring_2025"))

hist(ag_rb_all$ANNGRASS, breaks = 100)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-1.png)<!-- -->

``` r
hist(ag_rb_post$ANNGRASS, breaks = 100)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-2.png)<!-- -->

``` r
## apply an arcsine square root transformation 
ag_rb_post <- ag_rb_post %>%
  mutate(anngrass_prop = ANNGRASS/100) %>%
  mutate(asin_ag = asin(sqrt(anngrass_prop)))

hist(ag_rb_post$asin_ag)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-3.png)<!-- -->

``` r
#### Models ####

agrb.1 <- lmer(ANNGRASS ~ Treatment*Season_Year*reburn + (1|Plot),
               data = ag_rb_post)

summary(agrb.1)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: ANNGRASS ~ Treatment * Season_Year * reburn + (1 | Plot)
    ##    Data: ag_rb_post
    ## 
    ## REML criterion at convergence: 219.9
    ## 
    ## Scaled residuals: 
    ##      Min       1Q   Median       3Q      Max 
    ## -2.16350 -0.20847  0.00793  0.15777  2.12022 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept) 17.24    4.152   
    ##  Residual             24.29    4.928   
    ## Number of obs: 40, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                    Estimate Std. Error      df
    ## (Intercept)                                          36.333      2.882  27.297
    ## TreatmentSod                                        -32.667      4.075  27.297
    ## Season_YearSpring_2025                              -18.333      3.117  16.000
    ## reburnReburned                                      -36.333      4.075  27.297
    ## TreatmentSod:Season_YearSpring_2025                  15.667      4.408  16.000
    ## TreatmentSod:reburnReburned                          33.339      5.764  27.297
    ## Season_YearSpring_2025:reburnReburned                24.356      4.408  16.000
    ## TreatmentSod:Season_YearSpring_2025:reburnReburned  -19.006      6.234  16.000
    ##                                                    t value Pr(>|t|)    
    ## (Intercept)                                         12.608 6.75e-13 ***
    ## TreatmentSod                                        -8.015 1.20e-08 ***
    ## Season_YearSpring_2025                              -5.882 2.32e-05 ***
    ## reburnReburned                                      -8.915 1.43e-09 ***
    ## TreatmentSod:Season_YearSpring_2025                  3.554  0.00264 ** 
    ## TreatmentSod:reburnReburned                          5.784 3.59e-06 ***
    ## Season_YearSpring_2025:reburnReburned                5.525 4.61e-05 ***
    ## TreatmentSod:Season_YearSpring_2025:reburnReburned  -3.049  0.00766 ** 
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##               (Intr) TrtmnS Ss_YS_2025 rbrnRb TrS:S_YS_2025 TrtS:R S_YS_2025:
    ## TreatmentSd   -0.707                                                         
    ## Ssn_YS_2025   -0.541  0.382                                                  
    ## reburnRbrnd   -0.707  0.500  0.382                                           
    ## TrS:S_YS_2025  0.382 -0.541 -0.707     -0.270                                
    ## TrtmntSd:rR    0.500 -0.707 -0.270     -0.707  0.382                         
    ## S_YS_2025:R    0.382 -0.270 -0.707     -0.541  0.500         0.382           
    ## TS:S_YS_2025: -0.270  0.382  0.500      0.382 -0.707        -0.541 -0.707

``` r
plot(agrb.1)
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-4.png)<!-- -->

``` r
qqnorm(resid(agrb.1))
qqline(resid(agrb.1)) ## issues at the tails 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-5.png)<!-- -->

``` r
## try sqrt 

agrb.2 <- lmer(sqrt(ANNGRASS) ~ Treatment*Season_Year*reburn + (1|Plot),
               data = ag_rb_post)

summary(agrb.2)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: sqrt(ANNGRASS) ~ Treatment * Season_Year * reburn + (1 | Plot)
    ##    Data: ag_rb_post
    ## 
    ## REML criterion at convergence: 90.7
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -1.3866 -0.4690  0.1431  0.5475  1.4416 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept) 0.4973   0.7052  
    ##  Residual             0.3343   0.5782  
    ## Number of obs: 40, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                    Estimate Std. Error      df
    ## (Intercept)                                          5.9147     0.4078 23.5702
    ## TreatmentSod                                        -4.2668     0.5768 23.5702
    ## Season_YearSpring_2025                              -1.7709     0.3657 16.0000
    ## reburnReburned                                      -5.9147     0.5768 23.5702
    ## TreatmentSod:Season_YearSpring_2025                  0.7463     0.5171 16.0000
    ## TreatmentSod:reburnReburned                          4.7854     0.8157 23.5702
    ## Season_YearSpring_2025:reburnReburned                4.1518     0.5171 16.0000
    ## TreatmentSod:Season_YearSpring_2025:reburnReburned  -2.0545     0.7313 16.0000
    ##                                                    t value Pr(>|t|)    
    ## (Intercept)                                         14.503 3.07e-13 ***
    ## TreatmentSod                                        -7.398 1.37e-07 ***
    ## Season_YearSpring_2025                              -4.843  0.00018 ***
    ## reburnReburned                                     -10.255 3.65e-10 ***
    ## TreatmentSod:Season_YearSpring_2025                  1.443  0.16825    
    ## TreatmentSod:reburnReburned                          5.867 5.08e-06 ***
    ## Season_YearSpring_2025:reburnReburned                8.028 5.30e-07 ***
    ## TreatmentSod:Season_YearSpring_2025:reburnReburned  -2.809  0.01260 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##               (Intr) TrtmnS Ss_YS_2025 rbrnRb TrS:S_YS_2025 TrtS:R S_YS_2025:
    ## TreatmentSd   -0.707                                                         
    ## Ssn_YS_2025   -0.448  0.317                                                  
    ## reburnRbrnd   -0.707  0.500  0.317                                           
    ## TrS:S_YS_2025  0.317 -0.448 -0.707     -0.224                                
    ## TrtmntSd:rR    0.500 -0.707 -0.224     -0.707  0.317                         
    ## S_YS_2025:R    0.317 -0.224 -0.707     -0.448  0.500         0.317           
    ## TS:S_YS_2025: -0.224  0.317  0.500      0.317 -0.707        -0.448 -0.707

``` r
anova(agrb.2)
```

    ## Type III Analysis of Variance Table with Satterthwaite's method
    ##                               Sum Sq Mean Sq NumDF DenDF F value    Pr(>F)    
    ## Treatment                    10.2083 10.2083     1    16 30.5378 4.604e-05 ***
    ## Season_Year                   0.2707  0.2707     1    16  0.8098    0.3815    
    ## reburn                        9.6605  9.6605     1    16 28.8989 6.184e-05 ***
    ## Treatment:Season_Year         0.1972  0.1972     1    16  0.5901    0.4536    
    ## Treatment:reburn              8.8814  8.8814     1    16 26.5683 9.597e-05 ***
    ## Season_Year:reburn           24.4069 24.4069     1    16 73.0122 2.335e-07 ***
    ## Treatment:Season_Year:reburn  2.6380  2.6380     1    16  7.8916    0.0126 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
plot(agrb.2) ## looks better
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-6.png)<!-- -->

``` r
qqnorm(resid(agrb.2))
qqline(resid(agrb.2)) ## actually looks good!
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-7.png)<!-- -->

``` r
## try asin.sqrt

agrb.3 <- lmer(asin_ag ~ Treatment*Season_Year*reburn + (1|Plot),
               data = ag_rb_post)

summary(agrb.3)
```

    ## Linear mixed model fit by REML. t-tests use Satterthwaite's method [
    ## lmerModLmerTest]
    ## Formula: asin_ag ~ Treatment * Season_Year * reburn + (1 | Plot)
    ##    Data: ag_rb_post
    ## 
    ## REML criterion at convergence: -50.3
    ## 
    ## Scaled residuals: 
    ##     Min      1Q  Median      3Q     Max 
    ## -1.5509 -0.4217  0.1398  0.5082  1.5622 
    ## 
    ## Random effects:
    ##  Groups   Name        Variance Std.Dev.
    ##  Plot     (Intercept) 0.005625 0.07500 
    ##  Residual             0.004255 0.06523 
    ## Number of obs: 40, groups:  Plot, 20
    ## 
    ## Fixed effects:
    ##                                                    Estimate Std. Error       df
    ## (Intercept)                                         0.64059    0.04445 24.16681
    ## TreatmentSod                                       -0.47431    0.06287 24.16681
    ## Season_YearSpring_2025                             -0.21097    0.04126 16.00000
    ## reburnReburned                                     -0.64059    0.06287 24.16681
    ## TreatmentSod:Season_YearSpring_2025                 0.10730    0.05835 16.00000
    ## TreatmentSod:reburnReburned                         0.52631    0.08891 24.16681
    ## Season_YearSpring_2025:reburnReburned               0.45178    0.05835 16.00000
    ## TreatmentSod:Season_YearSpring_2025:reburnReburned -0.23972    0.08252 16.00000
    ##                                                    t value Pr(>|t|)    
    ## (Intercept)                                         14.410 2.31e-13 ***
    ## TreatmentSod                                        -7.544 8.38e-08 ***
    ## Season_YearSpring_2025                              -5.113 0.000104 ***
    ## reburnReburned                                     -10.189 3.16e-10 ***
    ## TreatmentSod:Season_YearSpring_2025                  1.839 0.084555 .  
    ## TreatmentSod:reburnReburned                          5.920 4.04e-06 ***
    ## Season_YearSpring_2025:reburnReburned                7.743 8.45e-07 ***
    ## TreatmentSod:Season_YearSpring_2025:reburnReburned  -2.905 0.010330 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Correlation of Fixed Effects:
    ##               (Intr) TrtmnS Ss_YS_2025 rbrnRb TrS:S_YS_2025 TrtS:R S_YS_2025:
    ## TreatmentSd   -0.707                                                         
    ## Ssn_YS_2025   -0.464  0.328                                                  
    ## reburnRbrnd   -0.707  0.500  0.328                                           
    ## TrS:S_YS_2025  0.328 -0.464 -0.707     -0.232                                
    ## TrtmntSd:rR    0.500 -0.707 -0.232     -0.707  0.328                         
    ## S_YS_2025:R    0.328 -0.232 -0.707     -0.464  0.500         0.328           
    ## TS:S_YS_2025: -0.232  0.328  0.500      0.328 -0.707        -0.464 -0.707

``` r
plot(agrb.3) ## looks pretty good
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-8.png)<!-- -->

``` r
qqnorm(resid(agrb.3))
qqline(resid(agrb.3))
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-32-9.png)<!-- -->

No real difference between the sqrt and asin…keep with sqrt for
interpretability’s sake.

``` r
anova(agrb.2)
```

    ## Type III Analysis of Variance Table with Satterthwaite's method
    ##                               Sum Sq Mean Sq NumDF DenDF F value    Pr(>F)    
    ## Treatment                    10.2083 10.2083     1    16 30.5378 4.604e-05 ***
    ## Season_Year                   0.2707  0.2707     1    16  0.8098    0.3815    
    ## reburn                        9.6605  9.6605     1    16 28.8989 6.184e-05 ***
    ## Treatment:Season_Year         0.1972  0.1972     1    16  0.5901    0.4536    
    ## Treatment:reburn              8.8814  8.8814     1    16 26.5683 9.597e-05 ***
    ## Season_Year:reburn           24.4069 24.4069     1    16 73.0122 2.335e-07 ***
    ## Treatment:Season_Year:reburn  2.6380  2.6380     1    16  7.8916    0.0126 *  
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
emm_all <- emmeans(agrb.2, ~Season_Year*reburn*Treatment)
pairs(emm_all)
```

    ##  contrast                                                            estimate
    ##  Winter_2024 Not_Reburned Control - Spring_2025 Not_Reburned Control   1.7709
    ##  Winter_2024 Not_Reburned Control - Winter_2024 Reburned Control       5.9147
    ##  Winter_2024 Not_Reburned Control - Spring_2025 Reburned Control       3.5338
    ##  Winter_2024 Not_Reburned Control - Winter_2024 Not_Reburned Sod       4.2668
    ##  Winter_2024 Not_Reburned Control - Spring_2025 Not_Reburned Sod       5.2913
    ##  Winter_2024 Not_Reburned Control - Winter_2024 Reburned Sod           5.3961
    ##  Winter_2024 Not_Reburned Control - Spring_2025 Reburned Sod           4.3234
    ##  Spring_2025 Not_Reburned Control - Winter_2024 Reburned Control       4.1438
    ##  Spring_2025 Not_Reburned Control - Spring_2025 Reburned Control       1.7629
    ##  Spring_2025 Not_Reburned Control - Winter_2024 Not_Reburned Sod       2.4959
    ##  Spring_2025 Not_Reburned Control - Spring_2025 Not_Reburned Sod       3.5204
    ##  Spring_2025 Not_Reburned Control - Winter_2024 Reburned Sod           3.6252
    ##  Spring_2025 Not_Reburned Control - Spring_2025 Reburned Sod           2.5525
    ##  Winter_2024 Reburned Control - Spring_2025 Reburned Control          -2.3809
    ##  Winter_2024 Reburned Control - Winter_2024 Not_Reburned Sod          -1.6479
    ##  Winter_2024 Reburned Control - Spring_2025 Not_Reburned Sod          -0.6233
    ##  Winter_2024 Reburned Control - Winter_2024 Reburned Sod              -0.5186
    ##  Winter_2024 Reburned Control - Spring_2025 Reburned Sod              -1.5913
    ##  Spring_2025 Reburned Control - Winter_2024 Not_Reburned Sod           0.7330
    ##  Spring_2025 Reburned Control - Spring_2025 Not_Reburned Sod           1.7575
    ##  Spring_2025 Reburned Control - Winter_2024 Reburned Sod               1.8623
    ##  Spring_2025 Reburned Control - Spring_2025 Reburned Sod               0.7896
    ##  Winter_2024 Not_Reburned Sod - Spring_2025 Not_Reburned Sod           1.0246
    ##  Winter_2024 Not_Reburned Sod - Winter_2024 Reburned Sod               1.1293
    ##  Winter_2024 Not_Reburned Sod - Spring_2025 Reburned Sod               0.0566
    ##  Spring_2025 Not_Reburned Sod - Winter_2024 Reburned Sod               0.1048
    ##  Spring_2025 Not_Reburned Sod - Spring_2025 Reburned Sod              -0.9680
    ##  Winter_2024 Reburned Sod - Spring_2025 Reburned Sod                  -1.0727
    ##     SE   df t.ratio p.value
    ##  0.366 16.0   4.843  0.0035
    ##  0.577 23.6  10.255  <.0001
    ##  0.577 23.6   6.127  0.0001
    ##  0.577 23.6   7.398  <.0001
    ##  0.577 23.6   9.174  <.0001
    ##  0.577 23.6   9.356  <.0001
    ##  0.577 23.6   7.496  <.0001
    ##  0.577 23.6   7.185  <.0001
    ##  0.577 23.6   3.057  0.0862
    ##  0.577 23.6   4.327  0.0049
    ##  0.577 23.6   6.104  0.0001
    ##  0.577 23.6   6.285  <.0001
    ##  0.577 23.6   4.426  0.0039
    ##  0.366 16.0  -6.511  0.0002
    ##  0.577 23.6  -2.857  0.1278
    ##  0.577 23.6  -1.081  0.9548
    ##  0.577 23.6  -0.899  0.9832
    ##  0.577 23.6  -2.759  0.1539
    ##  0.577 23.6   1.271  0.9006
    ##  0.577 23.6   3.047  0.0879
    ##  0.577 23.6   3.229  0.0603
    ##  0.577 23.6   1.369  0.8620
    ##  0.366 16.0   2.802  0.1623
    ##  0.577 23.6   1.958  0.5281
    ##  0.577 23.6   0.098  1.0000
    ##  0.577 23.6   0.182  1.0000
    ##  0.577 23.6  -1.678  0.7002
    ##  0.366 16.0  -2.934  0.1298
    ## 
    ## Note: contrasts are still on the sqrt scale 
    ## Degrees-of-freedom method: kenward-roger 
    ## P value adjustment: tukey method for comparing a family of 8 estimates

``` r
cld(emm_all)
```

    ##  Season_Year reburn       Treatment emmean    SE   df lower.CL upper.CL .group
    ##  Winter_2024 Reburned     Control    0.000 0.408 23.6   -0.843    0.843  1    
    ##  Winter_2024 Reburned     Sod        0.519 0.408 23.6   -0.324    1.361  12   
    ##  Spring_2025 Not_Reburned Sod        0.623 0.408 23.6   -0.219    1.466  12   
    ##  Spring_2025 Reburned     Sod        1.591 0.408 23.6    0.749    2.434  12   
    ##  Winter_2024 Not_Reburned Sod        1.648 0.408 23.6    0.805    2.490  12   
    ##  Spring_2025 Reburned     Control    2.381 0.408 23.6    1.538    3.223   23  
    ##  Spring_2025 Not_Reburned Control    4.144 0.408 23.6    3.301    4.986    3  
    ##  Winter_2024 Not_Reburned Control    5.915 0.408 23.6    5.072    6.757     4 
    ## 
    ## Degrees-of-freedom method: kenward-roger 
    ## Results are given on the sqrt (not the response) scale. 
    ## Confidence level used: 0.95 
    ## Note: contrasts are still on the sqrt scale 
    ## P value adjustment: tukey method for comparing a family of 8 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

``` r
ag_letters <- cld(
  emm_all,
  adjust = "tukey",
  Letters = letters
) %>%
  mutate(.group = gsub(" ", "", .group))
```

    ## Note: adjust = "tukey" was changed to "sidak"
    ## because "tukey" is only appropriate for one set of pairwise comparisons

``` r
## treatment * reburn interaction 

emm_trt_rb <- emmeans(agrb.2, ~Treatment|reburn)
```

    ## NOTE: Results may be misleading due to involvement in interactions

``` r
pairs(emm_trt_rb)
```

    ## reburn = Not_Reburned:
    ##  contrast      estimate    SE df t.ratio p.value
    ##  Control - Sod    3.894 0.516 16   7.552  <.0001
    ## 
    ## reburn = Reburned:
    ##  contrast      estimate    SE df t.ratio p.value
    ##  Control - Sod    0.135 0.516 16   0.263  0.7961
    ## 
    ## Results are averaged over the levels of: Season_Year 
    ## Note: contrasts are still on the sqrt scale 
    ## Degrees-of-freedom method: kenward-roger

``` r
#### calculate summary stats for raw data ####

ag_sum_rb <- ag_rb_post %>%
  group_by(Season_Year, Treatment, reburn) %>%
  summarize(
    n = n(),
    mean = mean(ANNGRASS),
    sd = sd(ANNGRASS),
    se = sd/sqrt(n)
  )
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Season_Year, Treatment, and reburn.
    ## ℹ Output is grouped by Season_Year and Treatment.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Season_Year, Treatment, reburn))` for per-operation
    ##   grouping (`?dplyr::dplyr_by`) instead.

``` r
## join letters where applicable

ag_sum_rb <- ag_sum_rb %>%
  left_join(
    ag_letters %>% 
      dplyr::select(Treatment, Season_Year, reburn, .group),
    by = c("Treatment", "Season_Year", "reburn")
  )

## calculate dashed lines for means 

dashed_lines_veg <- ag_rb_all %>%
  filter(Season_Year == "Spring_2024") %>%
  group_by(Treatment, reburn) %>%
  summarise(dash_mean = mean(ANNGRASS)) %>%
  mutate(
    x_start = case_when(Treatment == "Control" & reburn == "Not_Reburned" ~ 0.6,
                        Treatment == "Control" & reburn == "Reburned" ~ 1,
                        Treatment == "Sod" & reburn == "Not_Reburned" ~ 1.6,
                        Treatment == "Sod" & reburn == "Reburned" ~ 2)) %>%
  mutate(
    x_end   = case_when(Treatment == "Control" & reburn == "Not_Reburned" ~ 1,
                        Treatment == "Control" & reburn == "Reburned" ~ 1.4,
                        Treatment == "Sod" & reburn == "Not_Reburned" ~ 2,
                        Treatment == "Sod" & reburn == "Reburned" ~ 2.4)) 
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by Treatment and reburn.
    ## ℹ Output is grouped by Treatment.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(Treatment, reburn))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

``` r
#### Plot ####

ag_rb_plot <- ggplot(data = ag_rb_post) +
  ylim(0,70) +
  geom_jitter(aes(x = Treatment, 
                  y = ANNGRASS, 
                  color = reburn),
              position = position_jitterdodge(
                jitter.width = 0.25,
                jitter.height = 0,
                dodge.width = 0.7),
              alpha = 0.8,
              size = 3) +
  ## means
  geom_point(data = ag_sum_rb, 
             aes(x = Treatment, 
                 y = mean,
                 group = reburn,
                 shape = reburn),
             position = position_dodge(width = 0.7),
             color = "black",
             size = 4) +
  geom_errorbar(data = ag_sum_rb, 
                aes(x = Treatment, 
                    ymin = mean - se,
                    ymax = mean + se,
                    group = reburn),
                position = position_dodge(width = 0.7),
                color = "black",
                width = 0.3) +
  geom_text(
    data = ag_sum_rb,
    inherit.aes = FALSE,
    aes(x = Treatment, 
        y = mean + 10, 
        label = ag_sum_rb$.group, 
        group = reburn),
    position = position_dodge(width = 0.7),
    size = 6) +
  geom_segment(
    data = dashed_lines_veg,
    inherit.aes = FALSE,
    aes(
      x = x_start,
      xend = x_end,
      y = dash_mean,
      yend = dash_mean,
      color = reburn),
    linetype = "dashed",
    linewidth = 0.6) +
  ylab("Annual Grass Cover (%)") +
  scale_color_manual(values = rb_pal) +
  facet_wrap(~Season_Year, ncol = 2) +
  theme_light() +
  theme(
    axis.text = element_text(color = 'black', size = 12),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = 'black', size = 12, margin = margin(r = 10)),
    strip.background = element_rect(fill = 'black'),
    strip.text = element_text(color = 'white', size = 12),
    legend.position = "none")

ag_rb_plot 
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-34-1.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/ag_rb_plot.pdf", plot = ag_rb_plot, width = 6.5, height = 6.5)
```

## 09.d Knit all the reburn plots together

``` r
library(cowplot)

reburn <- plot_grid(
  chla_reburn_plot,
  lsbc_rb_post,
  ag_rb_plot,
  labels = c("A", "B", "C"),
  align = "hv",
  ncol = 1
)
```

    ## Warning: Removed 16 rows containing missing values or values outside the scale range
    ## (`geom_text()`).

    ## Warning: Graphs cannot be vertically aligned unless the axis parameter is set.
    ## Placing graphs unaligned.

``` r
reburn
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-35-1.png)<!-- -->

``` r
top_row <- plot_grid(
  lsbc_rb_post, 
  ag_rb_plot,
  ncol = 2,
  align = "hv"
)

# Final layout: top row + bottom plot spanning full width
final_plot <- plot_grid(
  top_row,
  chla_reburn_plot,
  ncol = 1,
  rel_heights = c(1, 1)  # same height for top row and bottom plot
)
```

    ## Warning: Removed 16 rows containing missing values or values outside the scale range
    ## (`geom_text()`).

``` r
final_plot
```

![](03_SRP_ANALYSIS_PLAN_v4_files/figure-gfm/unnamed-chunk-35-2.png)<!-- -->

``` r
ggsave("/Users/kgriffen/Documents/GRAD_SCHOOL/Grad_School/Projects/SRP_Burn_Severity/Graphics/GitHub_Outputs/reburn_grid.pdf", plot = final_plot, width = 8.5, height = 8)
```

\`\`\`
