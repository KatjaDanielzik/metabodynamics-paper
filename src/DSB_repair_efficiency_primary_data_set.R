# replace 0 with 0.00000
data <- readRDS("data/primary_yH2AXfoci.RData")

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