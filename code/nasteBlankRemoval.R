# Loading -- Libraries ----------------------------------------------------
# Data management packages
library(tidyverse)
library(data.table)
library(DescTools)
library(scales)

# bray-curtis and PCOA
library(vegan)
library(ape)

#Stats packages
library(lme4)

select <- dplyr::select
tidy <- broom::tidy

# Loading -- Dataframes ---------------------------------------------------
#Metadata run list
nasteMetaData <- read_csv('~/Documents/GitHub/naste/data/raw/Full sample list NASTE MS run - Sheet1.csv')%>%
  rename(filename = `Sample ID`)

pcomMeta <- read_csv('~/Documents/GitHub/naste/data/raw/pcomTissueMetadata.csv')%>%
  select(-c(FragmentID, `Sample Label`, `T-T`, `Processed?`))%>%
  rename(sampleID = `Sample Name`,
         himbCode = `Sample ID`)%>%
  mutate(source = "tissue")

mcapMeta <- read_csv('~/Documents/GitHub/naste/data/raw/mcapTissueMetadata.csv')%>%
  select(-c(FragmentID, `Sample Label`, `T-T`, `Processed?`))%>%
  rename(sampleID = `Sample Name`,
         himbCode = `Sample ID`)%>%
  mutate(source = "tissue")

#Need to rename the columns to match the columns in pplHIMB code
pplMeta <- read_csv('~/Documents/GitHub/naste/data/raw/PPLMetadata.csv')%>%
  rename(aquariaID = 3,
         sampleID = 4)%>%
  mutate(sampleID = gsub(' ', '_', sampleID),
         sampleID = gsub('-', '_', sampleID))

pplHIMBCode <- read_csv('~/Documents/GitHub/naste/data/raw/pplHIMBCode.csv')

#Quantification table
nasteRaw <- read_csv('~/Documents/GitHub/naste/data/raw/naste_beforeIIN_quant.csv')

#Subnetworks
networks <- read_tsv('~/Documents/GitHub/naste/data/raw/clustersummary_with_network.tsv')%>%
  rename(featureNumber = `cluster index`,
         network = component)

#Classification and elemental content
canopusRaw <- read_tsv('~/Documents/GitHub/naste/data/raw/canopus_structure_summary.tsv')

concise <- read_csv('~/Documents/GitHub/naste/data/raw/conciseConsensus.csv')%>%
  select(-1)%>%
  rename(featureNumber = scan)%>%
  filter(!is.na(matchSource))%>%
  separate(conciseConsensus, c('superclass', 'class', 'subclass'), sep = ';')

molecularFormula <- read_tsv('~/Documents/GitHub/naste/data/raw/formula_identifications.tsv')%>%
  rename(featureNumber = mappingFeatureId)%>%
  select(featureNumber, molecularFormula)%>%
  group_by(featureNumber)%>%
  nest()%>%
  mutate(elementalComposition = map(data, ~CHNOSZ::count.elements(.x$molecularFormula)%>%
                                      as.data.frame()%>%
                                      rename(`number` = 1)%>%
                                      rownames_to_column(var = 'element')%>%
                                      pivot_wider(names_from = 'element', values_from = 'number')))%>%
  unnest(c(data, elementalComposition))%>%
  mutate(C = replace_na(C,0),
         H = replace_na(H,0),
         O = replace_na(O,0),
         S = replace_na(S,0),
         N = replace_na(N,0),
         P = replace_na(P,0),
         B = replace_na(B,0),
         Cl = replace_na(Cl,0),
         Br = replace_na(Br,0),
         Se = replace_na(Se,0))

#photosynthetic efficiency data
peData <- read_csv('~/Downloads/PAM_formatted.csv')

# Writing functions ------------------------------------------------------
# This function is used while cleaning the data so that we can identify molecular subnetworks that are dominated by background features
# The inputs are:
# 1) dataframe
# 2) the column name of the subnetwork number, 
# 3) the background column that will say either 'background' or 'real' for each feature
# 4) Percent of the subnetwork that has to be real (e.g. minConsensus = 0.5 means greater than 50% of the subnetwork must be real)
flagBackgroundNetworks <- function(data, networkColumn, backgroundColumn, minConsensus = 0.5) {
  require("tidyverse")
  
  flagNetworks <- data%>%
    mutate(count = 1)%>%
    group_by({{networkColumn}}, {{backgroundColumn}})%>%
    summarize(count = sum(count))%>%
    ungroup()%>%
    group_by({{networkColumn}})%>%
    mutate(subnetworkPercentReal = count/sum(count),
           backgroundNetworks = case_when(subnetworkPercentReal > minConsensus ~ 'real',
                                          TRUE ~ 'background'))%>%
    filter({{backgroundColumn}} == 'real')%>%
    select({{networkColumn}}, subnetworkPercentReal, backgroundNetworks)
  
  join <- enquo(networkColumn)
  
  flagExport <- data%>%
    left_join(flagNetworks, by = quo_name(join))%>%
    mutate(backgroundNetworks = case_when(is.na(backgroundNetworks) ~ 'background',
                                          TRUE ~ backgroundNetworks))
  
}

zscore <- function(x) {
  (x-mean(x, na.rm = TRUE))/sd(x, na.rm = TRUE)
}

# This is the generic theme I use for plotting so that I dont have to copy and paste it continually throughout the script
genTheme <- function(x) {
  theme(
    legend.position = "top",
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 25),
    legend.key = element_rect(fill = "transparent"),
    legend.key.size = unit(3, 'line'),
    legend.box= "vertical",
    plot.margin = unit(c(1,1,1.5,1.2), 'cm'),
    # plot.margin = margin(2,.8,2,.8, "cm"),
    axis.text.x = element_text(size = 30),
    axis.text.y = element_text(size = 30),
    axis.title = element_text(size = 30),
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.border = element_rect(color = 'black', fill = "transparent"))
  # panel.border.y = element_rect(color = 'black', fill = "transparent"))
  # panel.grid.major = element_blank(), # get rid of major grid
  # panel.grid.minor = element_blank()) # get rid of minor grid
}


# Initial cleaning -- metadata --------------------------------------------
sampleMetadata <- pplHIMBCode%>%
  select(-1)%>%
  rename(himbCode = 1,
         sampleID = 2)%>%
  left_join(pplMeta, by = 'sampleID')%>%
  mutate(source = ifelse(sampleID %like% '%DOS%', 'Dosing', 'Aquaria'))%>%
  bind_rows(mcapMeta,
            pcomMeta)%>%
  mutate(Treatment = case_when(Treatment == "G" ~ "Guano",
                               Treatment == "I" ~ "Inorganic",
                               Treatment == "E" ~ "Effluent",
                               Treatment == "C" ~ "Control",
                               TRUE ~ Treatment))


# Intial cleaning -- reformatting dataframe -------------------------------
# I am puting the data in 'long tidy' format which is how I typically prefer to code
# It allows for each row to be a single observation, e.g. ion feature in a single sample
# This enables all metadata for both the feature and sample to be stored in the same dataset 
# and applying functions and models over all the features separately, relatively painless
nasteClean <- nasteRaw%>%
  select(-c(2:13, 899))%>%
  pivot_longer(2:ncol(.), names_to = 'sample', values_to = 'xic')%>%
  mutate(sample = gsub('.mzML Peak area', '', sample))%>%
  left_join(nasteMetaData%>%
              unite(sample, c(filename, `Sample Name`), sep = '_', remove = FALSE), by = 'sample')%>%
  filter(!filename %in% c('HIMB_2024_309_P_3_6_T0_MIC_20241120111858',
                 'HIMB_2024_468_P_9_16_T2_MIC_20241120103005',
                 'HIMB_2024_469_P_1_15_T2_MIC_20241120122413',
                 'HIMB_2024_448_P_7_1_T2_MIC_20241120110241',
                 'HIMB_2024_457_P_7_6_T2_MIC_20241120162809',
                 'HIMB_2024_526_P_4_6_T3_MIC_20241120104622',
                 'HIMB_2024_454_P_4_6_T2_MIC_20241120124030',
                 'HIMB_2024_564_P_6_10_T3_MIC_20241120120751',
                 'HIMB_2024_506_P_2_11_T3_MIC_20241120113515',
                 'HIMB_2024_350_P_8_10_T0_MIC_20241120115132'))%>%
  mutate(filename = case_when(filename == 'HIMB_2024_309_P_3_6_T0_MIC_20241120111858' ~ 'HIMB_2024_309_P_3_6_T0_MIC_20241120111858',
                             filename == 'HIMB_2024_468_P_9_16_T2_MIC_20241120103005' ~ 'HIMB_2024_468_P_9_16_T2_MIC_20241120103005',
                             filename == 'HIMB_2024_469_P_1_15_T2_MIC_20241120122413' ~ 'HIMB_2024_469_P_1_15_T2_MIC_20241120122413',
                             filename == 'HIMB_2024_448_P_7_1_T2_MIC_20241120110241' ~ 'HIMB_2024_448_P_7_1_T2_MIC_20241120110241',
                             filename == 'HIMB_2024_457_P_7_6_T2_MIC_20241120162809' ~ 'HIMB_2024_457_P_7_6_T2_MIC_20241120162809',
                             filename == 'HIMB_2024_526_P_4_6_T3_MIC_20241120104622' ~ 'HIMB_2024_526_P_4_6_T3_MIC_20241120104622',
                             filename == 'HIMB_2024_454_P_4_6_T2_MIC_20241120124030' ~ 'HIMB_2024_454_P_4_6_T2_MIC_20241120124030',
                             filename == 'HIMB_2024_564_P_6_10_T3_MIC_20241120120751' ~ 'HIMB_2024_564_P_6_10_T3_MIC_20241120120751',
                             filename == 'HIMB_2024_506_P_2_11_T3_MIC_20241120113515' ~ 'HIMB_2024_506_P_2_11_T3_MIC_20241120113515',
                             filename == 'HIMB_2024_350_P_8_10_T0_MIC_20241120115132' ~ 'HIMB_2024_350_P_8_10_T0_MIC_20241120115132',
                             TRUE ~ filename))

nasteClean%>%
  pull(`row ID`)%>%
  unique()%>%
  length()

networks%>%
  pull(component)%>%
  unique()%>%
  length()

networks%>%
  filter(component == -1)%>%
  pull(`cluster index`)%>%
  unique()%>%
  length()

# Cleaning -- CANOPUS annotations -----------------------------------------
cleaningCanopus <- canopusRaw%>%
  filter(`ClassyFire#superclass probability` > 0.8)%>%
  mutate(`ClassyFire#class` = ifelse(`ClassyFire#class Probability` > 0.8, `ClassyFire#class`, NA_real_),
         `ClassyFire#subclass` = ifelse(`ClassyFire#subclass Probability` > 0.8, `ClassyFire#subclass`, NA_real_))

#12898 features were annotated with CANOPUS to at least the superclass level
canopusRaw%>%
  filter(!is.na(`ClassyFire#superclass probability`))%>%
  pull(mappingFeatureId)%>%
  unique()%>%
  length()

#11928 features were annotated with CANOPUS to at least the superclass level with > 60% probability
# 9996 if > 80% probability
cleaningCanopus%>%
  filter(!is.na(`ClassyFire#superclass probability`))%>%
  pull(mappingFeatureId)%>%
  unique()%>%
  length()

write_tsv(cleaningCanopus, '~/Documents/GitHub/naste/data/raw/canopusFiltered.tsv')

# Quality Checks -- QC mix variability ------------------------------------
# We need to look at whether the QC mix changes in terms of total ion intensity (sum XIC) over the extent of the mass spec run
# To do this, I summed all ion feature peak intensity within each QCmix sample and then transformed to log10 TIC
nasteQC <- nasteClean%>%
  filter(sample %like% '%QC%')%>%
  group_by(sample)%>%
  summarize_if(is.numeric, sum)%>%
  ungroup()%>%
  mutate(xic = log10(xic +1))

pdf('~/Documents/GitHub/naste/data/plots/qcCheck.pdf', width = 6, height = 5)
nasteQC%>%
  ggplot(aes(sample, xic)) +
  geom_bar(stat = 'identity') +
  geom_hline(yintercept = 8.738842, color = 'red', size = 26.5, alpha = 0.3) + #This line is the thickness of the standard deviation which was calculated below.
  geom_hline(yintercept = 8.738842, color = 'red', size = 0.5) +
  # geom_hline(yintercept = 8.856808, color = 'red', size = 0.5) +
  # geom_hline(yintercept = 8.620876, color = 'red', size = 0.5) +
  genTheme() +
  scale_y_continuous(limits = c(8.5, 9), oob = rescale_none) +
  theme(axis.text.x = element_text(size = 3, angle = 30, hjust = 1),
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12)) +
  labs(y = "Total Ion Intensity (log10 TIC)")
dev.off()

#Calculating the standard deviation of TIC
nasteQC%>%
  pull(xic)%>%
  sd()




# Blank and sample selection ----------------------------------------------\
# Next I wanted to make sure that the blanks look like blanks and not samples
# To do this I am using a bray-curtis PCoA calculated using packages Vegan and Ape 
blankVisual <- nasteClean%>%
  filter(!sample %like% '%QC%',
         !sample %like% '%lank%')%>%
  mutate(xic = log10(xic +1),
         sampleType = ifelse(sample %like% '%LANK%', 'blank','sample'))%>%
  select(`row ID`, sample, sampleType, xic)%>%
  unite(sample, c(sample, sampleType), sep = ';')%>%
  pivot_wider(names_from = 'row ID', values_from = 'xic')%>%
  column_to_rownames(var = 'sample')

blankPcoa <- blankVisual%>%
  vegdist()%>%
  pcoa()

pdf('~/Documents/GitHub/naste/data/plots/blankPCoA.pdf', width = 15, height = 10)
blankPcoa$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('sample', 'sampleType'), sep = ';')%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, color = sampleType)) +
  geom_point(size = 8) +
  # geom_text(aes(label = sample), size = 12) +
  # scale_color_manual(values = healthColors) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(blankPcoa$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(blankPcoa$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()

# BlankRemoval ------------------------------------------------------------
# We are going to remove all background networks. However, to do that we need to make sure that it doesn't think all single loop nodes are in the same network
# Currently single loop nodes have the network == -1. To get around this I create 'netVals' which in the case of single loop nodes
# Rename the single loop node network as the negative value of its featureNumber
blanksFlagged <- nasteClean%>%
  filter(!sample %like% '%QC%',
         !sample %like% '%lank%')%>%
  rename(featureNumber = `row ID`)%>%
  left_join(networks%>%
              select(network, featureNumber), by = 'featureNumber')%>%
  group_by(featureNumber)%>%
  mutate(netVals  = case_when(network == -1 ~ as.numeric(featureNumber)*-1, # Creates unique network #'s for single-loop nodes
                                      TRUE ~ network), 
         sampleXic = case_when(!sample %like% '%BLANK%' ~ xic, # Finds all sample xic's
                               TRUE ~ NA_real_),
         meanSample = mean(sampleXic, na.rm = TRUE), # Calculates the mean xic values of ONLY samples for each feature
         blankXic = case_when(sample %like% '%BLANK%' ~ xic, # Finds all blank xic's
                              TRUE ~ NA_real_),
         maxBlank = max(blankXic, na.rm = TRUE), # Calculates the mean xic values of ONLY blanks for each feature
         # Real columns
         background = case_when(meanSample*0.5 > maxBlank ~ 'real', # Defines features as real or background 
                                TRUE ~ 'background'))%>%
  ungroup()%>%
  flagBackgroundNetworks(netVals, background, minConsensus = 0.3) # Any networks that is 50% or more background features will also be marked as background.

#Filtering everything so that we are only looking at how many features are real 
noBlanks <- blanksFlagged%>%
  filter(background == 'real',
         backgroundNetworks == 'real')


#Counting how many features we defined as background features
# 17739 features in 9019 subnetworks/single-loop nodes before background removal
# 8721 features in 4849 subnetworks/single-loop nodes after background removal
blanksFlagged$featureNumber%>%
  unique()%>%
  length()

blanksFlagged%>%
  mutate(netVals = case_when(network == -1 ~ as.numeric(featureNumber)*-1,
                             TRUE ~ network))%>%
  pull(netVals)%>%
  unique()%>%
  length()

noBlanks$featureNumber%>%
  unique()%>%
  length()

noBlanks%>%
  mutate(netVals = case_when(network == -1 ~ as.numeric(featureNumber)*-1,
                             TRUE ~ network))%>%
  pull(netVals)%>%
  unique()%>%
  length()




# Visual -- Color codes ---------------------------------------------------
treatmentColors <- c("Control" = "#004F7A",
                     "Effluent" = "#C03922",
                     "Guano" = "#6DAE90",
                     "Inorganic" = "#F2C458")

# Visual --  sample separation after blank removal ------------------------
blankRemovalVisual <- noBlanks%>%
  filter(!sample %like% '%QC%',
         !sample %like% '%lank%',
         !sample %like% '%std%',
         !sample %like% '%LANK%')%>%
  mutate(xic = log10(xic +1),
         sampleType = case_when(`Sample Name` %like% '%DOS%' ~ 'Dosing',
                                `Sample Name` %like% '%MIC%' & `Sample Name` %like% 'P%' ~ 'Porites Tissue',
                                `Sample Name` %like% '%MIC%' & `Sample Name` %like% 'M%' ~ 'Montipora Tissue',
                                !`Sample Name` %like% '%MIC%' & !`Sample Name` %like% '%DOS%' & `Sample Name` %like% 'P%' ~ 'Porites DOM',
                                !`Sample Name` %like% '%MIC%' & !`Sample Name` %like% '%DOS%' & `Sample Name` %like% 'M%' ~ 'Montipora DOM',
                                sample %like% '%2024112%' ~ 'Porites Tissue'))%>%
  select(featureNumber, sample, sampleType, xic)%>%
  unite(sample, c(sample, sampleType), sep = ';')%>%
  pivot_wider(names_from = 'featureNumber', values_from = 'xic')%>%
  column_to_rownames(var = 'sample')

blankRemovalPcoa <- blankRemovalVisual%>%
  vegdist()%>%
  pcoa()

pdf('~/Documents/GitHub/naste/data/plots/sampleDifferencesPCoA.pdf', width = 15, height = 10)
blankRemovalPcoa$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('sample', 'sampleType'), sep = ';')%>%
  mutate(label = ifelse(sampleType == 'Porites DOM', sample, NA_real_))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, color = sampleType)) +
  geom_point(size = 8, alpha = 0.7) +
  # geom_text(aes(label = label), size = 12) +
  # scale_color_manual(values = healthColors) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(blankRemovalPcoa$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(blankRemovalPcoa$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()
 

# Cleaning -- Working data frame ------------------------------------------
# Renaming two samples that the labels got mixed up during MS sample prep 713~712
# 634 is an inorganic dosing sample that the MS sample either did not ionize correctly or part of the elution was lost during MS prep
statsWdf <- noBlanks%>%
  filter(!sample %like% '%QC%',
         !sample %like% '%lank%',
         !sample %like% '%std%',
         !sample %like% '%LANK%')%>%
  select(-c(`PPL LOT Number`:`Comments on MS`, sampleXic:backgroundNetworks))%>%
  rename(himbCode = filename)%>%
  left_join(sampleMetadata%>%
              mutate(himbCode = ifelse(himbCode == 'HIMB_2024_712', 'eff', himbCode), # These lines are because there seems to be a mislabeled sample
                     himbCode = case_when(himbCode == 'HIMB_2024_713' ~ 'HIMB_2024_712',
                                          himbCode == 'eff' ~ 'HIMB_2024_713',
                                          TRUE ~ himbCode)),
            by = "himbCode")%>%
  filter(himbCode != 'HIMB_2024_634')%>%
  rename(sampleType = source)
  


# Visual -- PCoA DOM and Dosing -------------------------------------------
domDos <- statsWdf%>%
  group_by(sample, Treatment, sampleType, Timepoint)%>%
  mutate(ra = xic/sum(xic),
         asin = asin(sqrt(ra)))%>%
  filter(sampleType == 'Dosing')%>%
  ungroup()%>%
         # sampleType == 'Dosing' | sampleType %like% 'Aquaria')%>%
  select(featureNumber, sample, Treatment, sampleType, Timepoint, asin)%>%
  unite(sample, c(sample, sampleType, Treatment, Timepoint), sep = ';')%>%
  pivot_wider(names_from = 'featureNumber', values_from = 'asin')%>%
  column_to_rownames(var = 'sample')

domDosPcoa <- domDos%>%
  vegdist()%>%
  pcoa()

pdf('~/Documents/GitHub/naste/data/plots/dosingPcOA.pdf', width = 15, height = 10)
domDosPcoa$vectors%>%
  as.data.frame()%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('sample', 'sampleType', 'Treatment', 'Timepoint'), sep = ';')%>%
  # mutate(label = ifelse(sampleType == 'Dosing', sample, NA_real_))%>%
  ggplot(., aes(x = Axis.1, y = Axis.2, color = Treatment)) +
  geom_point(aes(shape = Timepoint), size = 8, alpha = 0.7) +
  ggforce::geom_mark_ellipse(aes(fill = Treatment)) +
  # geom_text(aes(label = label), size = 12) +
  scale_color_manual(values = treatmentColors) +
  scale_fill_manual(values = treatmentColors) +
  theme(
    panel.background = element_rect(fill = "transparent"), # bg of the panel
    plot.background = element_rect(fill = "transparent", color = NA), # bg of the plot
    panel.grid.major.y = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of major grid
    panel.grid.major.x = element_line(size = 0.2, linetype = 'solid',colour = "gray"), # get rid of minor grid
    legend.background = element_rect(fill = "transparent"), # get rid of legend bg
    legend.box.background = element_rect(fill = "transparent"), # get rid of legend panel bg
    legend.text = element_text(face = "italic"),
    axis.text = element_text(size = 25),
    axis.title = element_text(size = 25)) +
  xlab(str_c("Axis 1", " (", round(domDosPcoa$values$Relative_eig[1], digits = 4)*100, "%)", sep = "")) +
  ylab(str_c("Axis 2", " (", round(domDosPcoa$values$Relative_eig[2], digits = 4)*100, "%)", sep = ""))
dev.off()


# Stats -- permanova ------------------------------------------------------
domDos%>%
  rownames_to_column(var = "sample")%>%
  separate(sample, c('sample', 'sampleType', 'Treatment', 'Timepoint'), sep = ';')%>%
  adonis2(.[5:ncol(.)] ~ Treatment, data = .)


# stats -- randomForest -- Treatment predictive features ---------------
randomForest <- statsWdf%>%
  filter(sampleType == 'Dosing')%>%
  ungroup()%>%
  mutate(feat = case_when(network == -1 ~ 'f',
                          TRUE ~ 'n'))%>%
  unite(netVals, c(feat, netVals), sep = '_')%>%
  select(netVals, himbCode, Treatment, Timepoint, xic)%>%
  group_by(netVals, himbCode, Treatment, Timepoint)%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  mutate(xic = log10(xic + 1))%>%
  ungroup()%>%
  pivot_wider(names_from = 'netVals', values_from = 'xic')%>%
  mutate(Treatment = as.factor(Treatment))%>%
  select(-c(himbCode, Timepoint))

names(randomForest) <- make.names(names(randomForest))  

rfModel <- randomForest::randomForest(Treatment ~ ., randomForest, 
                                importance = TRUE, proximity = TRUE, nPerm = 10000,
                                ntree = 10000)

rfMda <- rfModel$importance%>%
  as.data.frame()%>%
  rownames_to_column("feature")

# rfFeatures <- (rfMda%>%
#                  mutate(feature = gsub("X", "", feature),
#                         feature = gsub("\\.", "-", feature))%>%
#                  filter(MeanDecreaseAccuracy >= mean(MeanDecreaseAccuracy)))$feature%>%
#   as.vector()

rfFeatures <- rfMda%>%
  separate(feature, c('feat', 'netVals'), sep = '_')%>%
  mutate(netVals = gsub("\\.", "-", netVals),
         netVals = as.numeric(netVals))%>%
  # mutate(feature = gsub("X", "", feature),
  #        feature = gsub("\\.", "-", feature))%>%
  filter(MeanDecreaseAccuracy >= mean(MeanDecreaseAccuracy))%>%
  pull(netVals)%>%
  as.vector()


pdf('~/Documents/GitHub/naste/data/plots/rFmda.pdf', width = 10, height = 10)
rfMda%>%
  ggplot(aes(x= reorder(feature, -MeanDecreaseAccuracy), y = MeanDecreaseAccuracy)) +
  geom_point(stat = "identity") +
  geom_hline(aes(yintercept = mean(MeanDecreaseAccuracy)))
dev.off()

length(rfFeatures)

# stats -- ANOVA -- Treatment specific features ------------------------------------
featureStats <- statsWdf%>%
  filter(netVals %in% rfFeatures,
         sampleType == 'Dosing')%>%
         # netVals > 0)%>%
  mutate(log10 = log10(xic + 1))%>%
  group_by(netVals)%>%
  nest()%>%
  mutate(data = map(data, ~ lmer(log10 ~ Treatment + (1|featureNumber), data = .x,
                                       control =  lmerControl(check.nlev.gtr.1 = "ignore",
                                                              check.conv.singular = 'ignore',
                                                              check.nobs.vs.nRE = 'ignore'))%>%
                      car::Anova()%>%
                      .[['Pr(>Chisq)']]))%>%
  unnest(data)%>%
  ungroup()
  
  

sigFeatures <- featureStats%>%
  mutate(FDR = p.adjust(data, method = 'BH'))%>%
  filter(FDR < 0.05)%>%
  pull(netVals)

length(sigFeatures)

# Visualization -- TIC ----------------------------------------------------
pdf('~/Documents/GitHub/naste/data/plots/dosingTIC.pdf', width = 15, height = 10)
statsWdf%>%
  filter(sampleType == 'Dosing')%>%
  group_by(himbCode, Treatment, Timepoint, Temperature)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(log10 = log10(xic + 1))%>%
  unite(sample, c(Treatment, Timepoint), sep = ' ')%>%
  ggplot(aes(sample, log10)) +
  geom_bar(stat = 'identity', position = 'dodge2') +
  scale_y_continuous(limits = c(8.2, 8.8), oob = rescale_none) +
  genTheme() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
  labs(y = 'Sum chromatogram ion intensity (TIC)', x = 'Dosing container/Timepoint')
dev.off()


# Visualization -- Nitrogen content ---------------------------------------
nutrientContent <- statsWdf%>%
  filter(netVals %in% rfFeatures)%>%
  left_join(molecularFormula, by = 'featureNumber')%>%
  group_by(himbCode)%>%
  mutate(ra = xic/sum(xic),
         nc = N/C*ra,
         pc = P/C*ra,
         oc = O/C*ra,
         hc = H/C*ra,
         x = xic*C,
         weight = x/sum(x, na.rm = TRUE),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         gCOX = (60.3) - 28.5*NOSC,
         weightNOSC = NOSC*weight,
         weightGcox = gCOX*weight)%>%
  ungroup()
  

pdf('~/Documents/GitHub/naste/data/plots/nutrients.pdf', width = 12, height = 11)
nutrientContent%>%
  filter(sampleType == 'Dosing')%>%
  mutate(sigGroup = ifelse(Treatment %in% c('Effluent', 'Guano'), 'A', 'B'))%>%
  select(himbCode, Treatment, Timepoint, Temperature, sigGroup, nc, pc, weightGcox)%>%
  # pivot_longer(nc:weightGcox, names_to = 'response', values_to = 'values')%>%
  group_by(himbCode, Treatment, Timepoint, Temperature, sigGroup)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ggplot(aes(pc, nc)) +
  geom_point(aes(color = Treatment, shape = Timepoint), alpha = 0.7, size = 10) +
  ggforce::geom_mark_ellipse(aes(fill = sigGroup)) +
  genTheme() +
  scale_color_manual(values = treatmentColors) + 
  scale_fill_manual(values = c('grey87', 'grey1')) +
  labs(y = 'N:C per molecule', x = 'P:C per molecule')

nutrientContent%>%
  filter(sampleType == 'Dosing')%>%
  # mutate(sigGroup = case_when(Treatment %in% c('Effluent', 'Guano'), 'A', 'B'))%>%
  select(himbCode, Treatment, Timepoint, Temperature, oc, hc, weightGcox)%>%
  # pivot_longer(nc:weightGcox, names_to = 'response', values_to = 'values')%>%
  group_by(himbCode, Treatment, Timepoint, Temperature)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ggplot(aes(oc, hc)) +
  geom_point(aes(color = Treatment, shape = Timepoint), alpha = 0.7, size = 10) +
  ggforce::geom_mark_ellipse(aes(fill = Treatment)) +
  genTheme() +
  scale_color_manual(values = treatmentColors) + 
  scale_fill_manual(values = treatmentColors) +
  labs(y = 'H:C per molecule', x = 'O:C per molecule')

nutrientContent%>%
  filter(sampleType == 'Dosing')%>%
  # mutate(sigGroup = case_when(Treatment %in% c('Effluent', 'Guano'), 'A', 'B'))%>%
  select(himbCode, Treatment, Timepoint, Temperature, nc, pc, oc, hc)%>%
  # pivot_longer(nc:weightGcox, names_to = 'response', values_to = 'values')%>%
  group_by(himbCode, Treatment, Timepoint, Temperature)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  pivot_longer(nc:hc, names_to = 'responseVar', values_to = 'values')%>%
  ggplot(aes(Treatment, values)) +
  geom_violin(aes(fill = Treatment), color = 'white') +
  geom_point(stat = 'identity', alpha= 0.3, size = 3) +
  genTheme() +
  facet_wrap(~responseVar, scales = 'free_y', nrow = 2) +
  labs(y = 'Elemental content') +
  scale_fill_manual(values = treatmentColors) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))


dev.off()
# nutrientContent%>%
#   filter(sampleType == 'Dosing')%>%
#   select(himbCode, Treatment, Timepoint, Temperature, nc, pc, weightGcox)%>%
#   pivot_longer(nc:weightGcox, names_to = 'response', values_to = 'values')%>%
#   group_by(himbCode, Treatment, Timepoint, Temperature, response)%>%
#   summarize_if(is.numeric, sum, na.rm = TRUE)%>%
#   ggplot(aes(Treatment, values)) +
#   facet_wrap(~response, scales = 'free_y', nrow = 1) +
#   geom_violin(fill = 'grey', color = 'white') +
#   geom_point(alpha = 0.7) +
#   genTheme()
  
# nutrientContent%>%
#   filter(sampleType == 'Dosing')%>%
#   group_by(himbCode, Treatment, Timepoint, Temperature)%>%
#   summarize_if(is.numeric, sum, na.rm = TRUE)%>%
#   ggplot(aes(Treatment, pc)) +
#   geom_violin() +
#   geom_point(alpha = 0.7) +
#   genTheme()
# 
# nutrientContent%>%
#   filter(sampleType == 'Dosing')%>%
#   group_by(himbCode, Treatment, Timepoint, Temperature)%>%
#   summarize_if(is.numeric, sum, na.rm = TRUE)%>%
#   ggplot(aes(Treatment, weightNOSC)) +
#   geom_violin() +
#   geom_point(alpha = 0.7) +
#   genTheme()
# 
pdf('~/Documents/GitHub/naste/data/plots/potentialEnergy.pdf', width = 8, height = 10)
nutrientContent%>%
  filter(sampleType == 'Dosing')%>%
  group_by(himbCode, Treatment, Timepoint, Temperature)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ggplot(aes(Treatment, weightGcox)) +
  geom_violin() +
  geom_point(alpha = 0.7) +
  genTheme()
  
dev.off()


# Stats -- Nutrient content and NOSC --------------------------------------
nutrientStats <- nutrientContent%>%
  filter(sampleType == 'Dosing')%>%
  group_by(himbCode, Treatment, Timepoint, Temperature)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  select(himbCode, Treatment, Timepoint, nc, pc, oc, hc, weightNOSC, weightGcox)%>%
  pivot_longer(nc:weightGcox, names_to = 'response', values_to = 'values')%>%
  group_by(response)%>%
  nest()%>%
  mutate(aov = map(data, ~aov(values~Treatment, data = .x)%>%
                      tidy()),
         tukey = map(data, ~aov(values~Treatment, data = .x)%>%
                        TukeyHSD()%>%
                        tidy()))
  # unnest(aov, tukey)

nutrientStats$aov

tukeyvalues <- nutrientStats%>%
  # filter(response != c('nc', 'weightNOSC'))%>%
  unnest(tukey)%>%
  filter(adj.p.value < 0.05)

# stats -- superclass variability ----------------------------------------
superclassVariability <- statsWdf%>%
  filter(netVals %in% sigFeatures,
         sampleType == 'Dosing')%>%
  separate(sampleID, 'Species', sep = '_')%>%
  left_join(concise, by = c('featureNumber', 'network'))%>%
  group_by(himbCode, Species, Treatment, Timepoint, superclass)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(log = log10(xic + 1))
  
superclassStats <- superclassVariability%>%
  group_by(superclass)%>%
  nest()%>%
  mutate(data = map(data, ~aov(log ~ Treatment, data = .x)%>%
                      tidy()%>%
                      filter(term != 'Residuals')))%>%
  unnest(data)%>%
  mutate(FDR = p.adjust(p.value, method = 'BH'))%>%
  filter(FDR < 0.05)
  

sigSuperclasses <- superclassStats%>%
  pull(superclass)

# Visualization -- superclass variability ---------------------------------
pdf('~/Documents/GitHub/naste/data/plots/superclassVariability.pdf', width = 15, height = 10)
superclassVariability%>%
  filter(superclass %in% sigSuperclasses)%>%
  select(Treatment, Species, Timepoint, superclass, log)%>%
  group_by(superclass)%>%
  mutate(log = zscore(log))%>%
  ungroup()%>%
  pivot_wider(names_from = 'superclass', values_from = 'log')%>%
  unite(samples, c(Species, Treatment, Timepoint), sep = ' ')%>%
  column_to_rownames(var = 'samples') %>%
  pheatmap::pheatmap()
  # ggplot(aes(Treatment, log)) +
  # facet_wrap(~superclass, scales = 'free_y') +
  # geom_violin() +
  # geom_point(alpha = 0.7) +
  # genTheme() +
  # labs(y = 'Sum Ion Chromatogram Intensity', x = 'Treatment')
dev.off()






# stats -- t0 random forest -----------------------------------------------
t0randomForest <-statsWdf%>%
  filter(Timepoint == 'T0',
         Temperature == 'HEAT',
         sampleType == 'tissue',
         Treatment == 'Control')%>%
  mutate(feat = case_when(network == -1 ~ 'f',
                          TRUE ~ 'n'))%>%
  unite(netVals, c(feat, netVals), sep = '_')%>%
  select(netVals, sampleID, himbCode, Treatment, xic)%>%
  group_by(netVals, sampleID, himbCode, Treatment)%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  mutate(xic = log10(xic + 1))%>%
  ungroup()%>%
  pivot_wider(names_from = 'netVals', values_from = 'xic')%>%
  mutate(sampleID = gsub('_T0_MIC', '', sampleID),
         sampleID = gsub('_', '-', sampleID))%>%
  separate(sampleID, c('SpeciesCode', 'Colony', 'Fragment'), sep = '-')%>%
  mutate(Colony = as.factor(Colony))%>%
  select(-c(himbCode, SpeciesCode, Fragment, Treatment))

names(t0randomForest) <- make.names(names(t0randomForest))  

t0rfModel <- randomForest::randomForest(Colony ~ ., t0randomForest, 
                                      importance = TRUE, proximity = TRUE, nPerm = 10000,
                                      ntree = 10000)

t0rfMda <- t0rfModel$importance%>%
  as.data.frame()%>%
  rownames_to_column("feature")

t0rfFeatures <- t0rfMda%>%
  separate(feature, c('feat', 'netVals'), sep = '_')%>%
  mutate(netVals = gsub("\\.", "-", netVals),
         netVals = as.numeric(netVals))%>%
  # mutate(feature = gsub("X", "", feature),
  #        feature = gsub("\\.", "-", feature))%>%
  filter(MeanDecreaseAccuracy >= mean(MeanDecreaseAccuracy) + sd(MeanDecreaseAccuracy))%>%
  pull(netVals)%>%
  as.vector()

# pdf('~/Downloads/t0mda.pdf')
# t0rfMda%>%
#   ggplot(aes(x= reorder(feature, -MeanDecreaseAccuracy), y = MeanDecreaseAccuracy)) +
#   geom_point(stat = "identity") +
#   geom_hline(aes(yintercept = mean(MeanDecreaseAccuracy) + sd(MeanDecreaseAccuracy)))
# dev.off()

# Cleaning -- PE vs. T0 Metabolomes ---------------------------------------
t0Metabs <- statsWdf%>%
  filter(Timepoint == 'T0',
         Temperature == 'HEAT',
         sampleType == 'tissue',
         netVals %in% t0rfFeatures)%>%
  left_join(molecularFormula, by = 'featureNumber')%>%
  filter(!is.na(molecularFormula),
         C > 0)%>%
  group_by(himbCode, sampleID)%>%
  mutate(ra = xic/sum(xic, na.rm = TRUE),
         nc = N/C*ra,
         pc = P/C*ra,
         oc = O/C*ra,
         hc = H/C*ra,
         x = xic*C,
         weight = x/sum(x, na.rm = TRUE),
         NOSC = (-((4*C + H - 3*N - 2*O + 5*P - 2*S)/C)+4),
         NOSC = ifelse(NOSC <= -4 | NOSC >= 4 , NA_real_, NOSC),
         gCOX = (60.3) - 28.5*NOSC,
         weightNOSC = NOSC*weight,
         weightGcox = gCOX*weight)%>%
  group_by(himbCode, sampleID, Treatment, Timepoint, Temperature)%>%
  summarize_if(is.numeric, sum, na.rm = TRUE)%>%
  ungroup()%>%
  mutate(ID = gsub('_T0_MIC', '', sampleID),
         ID = gsub('_', '-', ID))%>%
  separate(ID, c('SpeciesCode', 'Colony', 'Fragment'), sep = '-')%>%
  group_by(Colony, Treatment)%>%
  summarize_if(is.numeric, mean)%>%
  ungroup()%>%
  left_join(peData%>%
              separate(ID, c('SpeciesCode', 'Colony', 'Fragment'), sep = '-'), by = 'Colony')


# stats -- linear regressions ---------------------------------------------
lmTestData <- t0Metabs%>%
  filter(day %in%  c(52, 7),
         Treatment == 'Control')%>%
  pivot_wider(names_from = 'day', values_from = 'FvFm')%>%
  group_by(SpeciesCode, Treatment, Colony, Fragment)%>%
  summarize_if(is.numeric, mean, na.rm = TRUE)%>%
  mutate(diff = `7`-`52`,
         pDiff = diff/`7`)%>%
  filter(!is.na(diff))


lmTest <- lm(`52` ~ nc + pc + oc + hc + weightNOSC, data = lmTestData)

summary(lmTest)

dredge(lmTest)



