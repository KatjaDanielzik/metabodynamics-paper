# Published longitudinal metabolites abundances of HepG2 under different treatments
# Sk Ramiz Islam, Soumen Kanti Manna,
# Dataset for analysis of metabolic pathways and their reversibility associated with anti-proliferative effect of metformin in liver cancer cells,
# Data in Brief,
# Volume 55,
# 2024,
# 110562,
# ISSN 2352-3409,
# https://doi.org/10.1016/j.dib.2024.110562.
# (https://www.sciencedirect.com/science/article/pii/S2352340924005298)

# raw_data/public/Supplementary data tables for the article titled Dataset for analysis of metabolic pathways and their reversibility associated with anti-proliferative effect of metformin in liver cancer cells (Data in Brief)/: https://data.mendeley.com/datasets/2nvz3jb8pm/1

# raw_data/public/s_MTBLS7760.txt: https://www.ebi.ac.uk/metabolights/editor/MTBLS7760/assays



# read in meta data 
meta <- read_delim("raw_data/public/s_MTBLS7760.txt", 
                   delim = "\t", escape_double = FALSE, 
                   trim_ws = TRUE)

# create subset with necessary information
meta_sub <- meta%>%select(`Source Name`,`Sample Name`,`Factor Value[Treatment_1]`,
                          `Characteristics[Sample type]`,`Factor Value[Timepoint_1]`,
                          Unit...20,`Factor Value[Experiment]`)
# select only one experiment and only experimental samples (already normalized to IS)
meta_sub <- meta_sub%>%
  filter(`Factor Value[Experiment]`=="Time series"&`Characteristics[Sample type]`=="experimental sample")

# rename for MetaboAnalyst
meta_sub <- meta_sub%>%
  rename("Subject"=`Source Name`,
         "Phenotype"=`Factor Value[Treatment_1]`,
         "Sample"=`Sample Name`,"Time"=`Factor Value[Timepoint_1]`)%>%
  select(Sample,Phenotype,Time,Subject)

write.csv(meta_sub,"data/public_MetaboAnalyst_meta.csv",row.names = FALSE)

# read in processed data
files <- list.files("raw_data/public/Supplementary data tables for the article titled Dataset for analysis of metabolic pathways and their reversibility associated with anti-proliferative effect of metformin in liver cancer cells (Data in Brief)/",
                    full.names = TRUE)

data <- lapply(files,read_csv)
data <- list_rbind(data)

# filter data for samples in subset of all available samples
data <- data%>%filter(Sample%in%unique(meta_sub$Sample))
# filter for complete triplicates per metabolite, condition and time point
temp <- left_join(data,meta_sub,by="Sample")
temp <- temp%>%pivot_longer(cols = `1-Monopalmitin`:X_24.436,names_to = "metabolite",values_to = "peak intensity")

filtered_metabolites <- temp%>%drop_na()%>%
  select(-`peak intensity`)%>%
  distinct()%>%
  complete(metabolite,Time,Phenotype)%>%
  # Now, for each (metabolite, Time, Phenotype), count how many subjects have positive intensity
  group_by(metabolite, Time, Phenotype) %>%
  mutate(
    n_subjects_with_positive = n()
  ) %>%
  # #Step 2: For each metabolite, check if ALL Time-Phenotype combinations have ≥3 such subjects
  group_by(metabolite) %>%
  filter(all(n_subjects_with_positive >= 3))%>%
  ungroup()%>%
  select(metabolite)%>%
  distinct()


data <- data%>%pivot_longer(cols = -c(Sample)
                            ,names_to = "metabolite",values_to = "abundance")%>%
  filter(metabolite%in%filtered_metabolites$metabolite)%>%
  pivot_wider(names_from = metabolite,values_from = abundance)

write.csv(data[,1:51],"data/public_MetaboAnalyst.csv",row.names = FALSE)

write.csv(data[,1:51], "~/Documents/manuscripts/metabodynamics_manuscript_code/data/public_MetaboAnalyst.csv",row.names = FALSE)