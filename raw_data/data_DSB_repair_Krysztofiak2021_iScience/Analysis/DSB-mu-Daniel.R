
model_dbs <- readRDS("DSB_Result/DSB")
model_meta <- readRDS("DSB_Result/DSB_Meta")

#cell names
dall <- read.csv("21_09/all3.csv")
cell_lines <- levels(dall$cell_line)


# Extract mean, 5% and 95% of DSB per cell line
time <- c(0, 0.5, 2, 6, 24)
DSB_Daniel <- data.frame(
  cell_line = rep(0,45),
  time = rep(0,45),
  mean = rep(0,45),
  lower = rep(0,45),
  upper = rep(0,45)
)
index <- 1
for(i in 1:9){
  tmp <- extract(model_dbs[[i]])
  tmp_cellline <- cell_lines[i]
  
  for(t in 1:5){
    mean <- mean(tmp$mu_rep[,t])
    upper <- quantile(tmp$mu_rep[,t], .95)
    lower <- quantile(tmp$mu_rep[,t], .05)
    
    DSB_Daniel$cell_line[index] <- tmp_cellline
    DSB_Daniel$time[index] <- time[t]
    DSB_Daniel$mean[index] <- mean
    DSB_Daniel$lower[index] <- lower
    DSB_Daniel$upper[index] <- upper
    
    index <- index + 1
  }
}
DSB_Daniel
write.csv2(DSB_Daniel, file = "D:\\Dateien\\Sciebo\\IFZ\\Dritte Analyse\\DSB_mu\\DSB_mu_toplevel.csv")

