require(tidyverse)
require(MetaboDynamics)

dir.create("results")
data <- read_csv("data/public_MetaboAnalyst.csv")
meta <- read_csv("data/public_MetaboAnalyst_meta.csv")

data <- left_join(data,meta,by="Sample")
data <- data%>%pivot_longer(cols = -c(Sample,Phenotype:Subject),names_to = "metabolite",values_to = "abundance")%>%
  rename("condition"=Phenotype,"time"=Time)%>%drop_na()

data <- data%>%
  filter(abundance>0&condition!="QC")%>%
  group_by(metabolite,condition)%>%
  mutate(scaled_log=as.numeric(scale(log(abundance))))

# run MetaboDynamics
temp <- data%>%filter(metabolite%in%unique(data$metabolite)[1:50])

fit <- MetaboDynamics::fit_dynamics_model(model = "scaled_log",
                                          data = temp,
                                          scaled_measurement = "scaled_log",
                                          cores = 4)

save(fit,file="results/MetaboDynamics_fit_public.RData")

estimates <- # estimates have to be stored in a separate object when using data frames
  estimates_dynamics(
    data = temp,
    fit = fit)

save(estimates,file="results/MetaboDynamics_estimates_public.RData")