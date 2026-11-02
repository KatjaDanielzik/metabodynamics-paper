abundances <- readRDS("data/primary_abundances.RData")
cell_counts <- readRDS("data/primary_cell_counts.RData")
annotations <- readRDS("data/primary_annotations.RData")

modules <- c("Nucleotide metabolism","Amino acid metabolism", "Energy metabolism","Carbohydrate metabolism")

# number of posterior samples
s <- 1000

for (m in modules){
  dir <- paste0("results/MetaboDynamics_primary_",m)
  dir.create(dir)
  # drop abundance = 0 (indicates metabolite not detectable) and drop everything 
  # with less than two replicates
  
  for(i in names(abundances)){
    data <- abundances[[i]]
    data <- data%>%arrange(time,condition)
    counts <- cell_counts[[i]]
    
    data <- data%>%
      filter(metabolite%in%unique(annotations[annotations$middle_hierarchy==m,]$metabolite))
    
    file <- paste0(dir,"/",i,".RData")
    
    if(!file.exists(file)){
      fit <- MetaboDynamics ::fit_dynamics_model(model = "raw_plus_counts",
                                                 model_option =  "sd_per_condition",
                                                 data = data,
                                                 counts = counts,
                                                 scaled_measurement = "abundance", adapt_delta = 0.99, 
                                                 max_treedepth = 14,
                                                 prior_mean_abundance = c(10,5),
                                                 prior_sd_abundance = 2, 
                                                 prior_counts = 1e6
      )
      
      saveRDS(fit,
              file = paste0(dir,"/",i,".RData"))
      
      posterior <- as.data.frame(rstan::extract(fit, pars = "euclidean_distance"))
      # omit every null
      posterior <- posterior[str_ends(colnames(posterior),"1.2")]
      
      # add draw ID
      posterior$draw <- seq_len(nrow(posterior))
      
      # sample rows (= different draws)
      samples <- sample(nrow(posterior),size = s, replace = TRUE)
      
      
      sample_draws <- list()
      
      for (j in seq_len(length(samples))){
        sample_draws[[j]] <- posterior[which(posterior$draw == samples[j]),]
      }
      sample_draws <- list_rbind(sample_draws)
      sample_draws$sample <- seq_len(s)
      
      
      # regenerate metabolite names
      colnames(sample_draws) <- c(levels(as.factor(data$metabolite)),"draw","sample")
      
      write.csv(sample_draws, 
                file = paste0(dir,"/","posterior_samples_",i,".csv"),
                row.names=FALSE)
      
      diagnostics <- MetaboDynamics::diagnostics_dynamics(data = data,
                                                          fit = fit)
      
      # only save diagnostics
      saveRDS(diagnostics, 
              file = paste0(dir,"/","model_diagnostics_",i,".RData"))
      
      rm(diagnostics)
      
      # save estimates
      estimates <- MetaboDynamics::estimates_dynamics(data = data, 
                                                      fit = fit, 
                                                      model_option = "sd_per_condition")
      rm(fit)
      saveRDS(estimates, 
              file = paste0(dir,"/","model_estimates_",i,".RData"))
      rm(estimates,sample_draws)
      gc()
    }
  }
}