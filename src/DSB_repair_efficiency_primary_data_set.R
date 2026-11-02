DSB <- read_csv("data_DSB_repair_Krysztofiak2021_iScience/Data/21_09/all3.csv")

# change cell line names for consistent naming
DSB <- DSB%>%mutate(
  cell_line=ifelse(cell_line=="DU145","Du-145",
                   ifelse(cell_line=="HCTwt","HCT-116",
                          ifelse(cell_line=="MDA","MDA-MB-231",
                                 ifelse(cell_line=="NCIH","NCI-H460",
                                        ifelse(cell_line=="PC3","PC-3",
                                               ifelse(cell_line=="U87","U87-MG",cell_line)))))))
DSB <- DSB%>% rename("cell.line"="cell_line")

# replace 0 with 0.00000
data <- DSB%>%filter(time>0)%>%
  mutate(DSBperA=ifelse(DSBperA==0,1e-6,DSBperA)) # 0.001 is minimum value>0

compiled_model <- rstan::stan_model("modeling/m_DSB_repair.stan")

fit <- rstan::sampling(object = compiled_model,
                       data = list(
                         N = nrow(data),
                         C = length(unique(data$cell.line)),
                         t = length(unique(data$time)),
                         Ci = as.numeric(as.factor(data$cell.line)),
                         Ti = as.numeric(as.factor(data$time)),
                         y = data$DSBperA),
                       chains = 4,
                       iter = 1000,
                       warmup = 200,
                       algorithm = "NUTS",
                       control=list(adapt_delta=.9,max_treedepth=10),
                       cores = 4)

save(fit,file = "results/fit_DSBperArea.RData")