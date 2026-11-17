# In project radiated_metabolism_analysis
# primary data set ####
# Data read in
## read in cell counts
# read in cell numbers
file.list <- paste0("raw_data/raw_cell_numbers/",
                    list.files(path="raw_data/raw_cell_numbers",
                               pattern='*3Gy.csv'))
df.list <- lapply(file.list, read_csv)
names(df.list) <- list.files(path="raw_data/raw_cell_numbers",
                             pattern='*3Gy.csv')
names(df.list) <- gsub("_3Gy.csv","",names(df.list))
cell.counts <- as.data.frame(bind_rows(df.list, .id = "cell.line"))
rm(df.list,file.list)
cell.counts <- cell.counts%>% pivot_longer(-c("cell.line","t in h"),
                                           names_to = "condition",
                                           values_to = "counts")
x <- do.call(rbind, strsplit(x = cell.counts$condition, split = "_"))
cell.counts$condition <- x[,1]
cell.counts$replicate <- as.numeric(x[,2])
rm(x)
colnames(cell.counts)<- c("cell.line","time",colnames(cell.counts)[-c(1,2)])


# detect all files
files <- list.files("raw_data/one_radiation_dose_different_cell_lines",
                    full.names = TRUE)
# only cell line files
cell.lines <- files[!str_detect(files,"Cell Numbers")]
# read in
cell.lines <- lapply(cell.lines,read_excel)
names(cell.lines) <-  c("A549","Du-145","HCT-116","HepG2","MDA-MB-231",
                        "NCI-H460","PC-3","T98G","U87-MG")

# rename Sample -> "metabolite",turn into long format, split column names 
# into variables, time as numeric
cell.lines <- lapply(cell.lines,function(x){
  x <- x%>%rename(metabolite = Samples)
  x <- x%>%pivot_longer(cols = -metabolite,names_to = "ID",
                        values_to = "abundance")
  x <- x%>%separate(col = ID,
                    into = c("experiment","condition","time","origin",
                             "replicate"),
                    sep="_")
  x <- x%>%mutate(time = as.numeric(gsub(pattern = "h",replacement = "",time)))
  return(x)
})

#source("scripts/get_ORA_dataframes.R")
annotations <- rbind(read_csv("annotations/KEGG_annotation.A549.csv"),
                     read_csv("annotations/KEGG_annotation.Du-145.csv"),
                     read_csv("annotations/KEGG_annotation.HCT-116.csv"),
                     read_csv("annotations/KEGG_annotation.HepG2.csv"),
                     read_csv("annotations/KEGG_annotation.MDA-MB-231.csv"),
                     read_csv("annotations/KEGG_annotation.NCI-H460.csv"),
                     read_csv("annotations/KEGG_annotation.PC-3.csv"),
                     read_csv("annotations/KEGG_annotation.T98G.csv"),
                     read_csv("annotations/KEGG_annotation.U87-MG.csv"))

annotations <- unique(annotations)

saveRDS(annotations,"data/primary_annotations.RData")

# prepare for fitting with MetaboDynamics
# with less than two replicates
abundances <- lapply(cell.lines,function(x){
  x <- x%>%
    filter(abundance >0) %>%
    group_by(metabolite, time, condition) %>%
    filter(n_distinct(replicate) >= 2) %>%
    ungroup()
})
saveRDS(abundances,"data/primary_abundances.RData")

# prepare cell.numbers for fitting, arrange by cell line and split into list
cell_counts <-  cell.counts%>%
  filter(time>0)%>%
  arrange(cell.line)%>%
  group_by(cell.line) %>%
  group_split()
names(cell.counts) <- names(cell.lines)
saveRDS(cell_counts,"data/primary_cell_counts.RData")

# public data set ####


# yH2.AX foci
DSB <- read_csv("raw_data/data_DSB_repair_Krysztofiak2021_iScience/Data/21_09/all3.csv")

# change cell line names for consistent naming
DSB <- DSB%>%mutate(
  cell_line=ifelse(cell_line=="DU145","Du-145",
                   ifelse(cell_line=="HCTwt","HCT-116",
                          ifelse(cell_line=="MDA","MDA-MB-231",
                                 ifelse(cell_line=="NCIH","NCI-H460",
                                        ifelse(cell_line=="PC3","PC-3",
                                               ifelse(cell_line=="U87","U87-MG",cell_line)))))))
DSB <- DSB%>% rename("cell.line"="cell_line")

saveRDS(DSB,"data/primary_yH2AXfoci.RData")

