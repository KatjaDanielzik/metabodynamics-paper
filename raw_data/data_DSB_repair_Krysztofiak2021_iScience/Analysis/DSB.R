library(rstan)
library(ggplot2)
library(loo)
library(bayesplot)
# library(nlmrt)
# library(fitdistrplus)

dall <- read.csv("data_DSB_repair_Krysztofiak2021_iScience/Data/21_09/all3.csv")

# For DSB per Area
cell_lines <- unique(dall$cell_line)


postplot <- F

compiled_model <- stan_model(file = "data_DSB_repair_Krysztofiak2021_iScience/Analysis/Stan_DSB.stan")

DSB_model <- list()
for(c_line in cell_lines){

  print(c_line)

  dc1 <- dall[(dall$cell_line==c_line),]
  n_cells <- length(dc1$area)
  n_foci  <- rep(0, n_cells)
  area  <- rep(0, n_cells)
  DBSperA <- rep(0, n_cells)
  n_times <- length(unique(dc1$time))
  time <- sort(unique(dc1$time))
  n_repl <- length(unique(dc1$repl))
  repl <- sort(unique(dc1$repl))
  first_cell <- matrix(nrow = n_times, ncol = n_repl)
  last_cell <- matrix(nrow = n_times, ncol = n_repl)

  ix <- 1
  for (i in 1:n_times){
    for (j in 1:n_repl) {
      #pick data from overall data frame
      dij <- dc1[(dc1$time==time[i]) & (dc1$repl==repl[j]),]
      first_cell[i,j] <- ix
      nij <- length(dij$area)
      area[ix:(ix+nij-1)] <- dij$area
      DBSperA[ix:(ix+nij-1)] <- dij$DSBperA
      n_foci[ix:(ix+nij-1)] <- dij$foci
      ix <- ix + nij
      last_cell[i,j] <- ix - 1
    }
  }


  data_gamma_stan <- list(
    n_times = n_times,
    n_repl = n_repl,
    n_foci = n_foci,
    n_cells = n_cells,
    repl = repl,
    first_cell = first_cell,
    last_cell = last_cell,
    time = time,
    area = round(area*10),
    DSBperA = DBSperA,
    n = 10
  )

  mutation <- dc1$mutation[1]
  color <- "black"
  if(mutation == 1) color = "red"
  if(mutation == 2) color = "blue"

  init <- list(
    first = list(
      omega = matrix(2,4,3),
      kappa = matrix(2,4,3)
      )
  )


  DSB_model[[c_line]] <- sampling(compiled_model, data = data_gamma_stan, chains = 1, cores = 2, iter = 1000, control=list(adapt_delta = 0.99,max_treedepth = 10))
  print(DSB_model[[c_line]])

  if(postplot){
    mod <- DSB_model[[c_line]]
    y_mod <- data_gamma_stan$n_foci

    #off
    group_time <- c(rep(0,last_cell[1,3] - first_cell[1,1]+1) , rep(0.5,last_cell[2,3] - first_cell[2,1]+1) , rep(2,last_cell[3,3] - first_cell[3,1]+1) ,
                     rep(6,last_cell[4,3] - first_cell[4,1]+1) , rep(24,last_cell[5,3] - first_cell[5,1]+1))
    length(y_mod)
    length(group_time)

    extract <- extract(mod)
    ppc_foci <- extract$ppc_foci

    #dc1$time
    plot_violin <- ppc_violin_grouped(y_mod, ppc_foci[1:100,,1 ], group = group_time) + ggtitle(paste("PPC of",c_line)) +
      xlab("Time") + ylab("#Foci") + theme(text = element_text(size=30, family = "TT Times New Roman"), legend.text = element_text(size=30, family = "TT Times New Roman"))
    plot_violin
  }
}



#Save object
# saveRDS(DSB_model, file = "data_DSB_repair_Krysztofiak2021_iScience/Analysis/Modelle/DSB")

DSB_model <- readRDS("data_DSB_repair_Krysztofiak2021_iScience/Analysis/Modelle/DSB")


seq <- seq(from=0, to = 100, length = 101)
val <- dbinom(seq, size = 100, prob = 0.5)
plot(val ~ seq)

dc1_t <- dc1[dc1$time == "24",]
cor(dc1_t$foci , dc1_t$area, method= "spearman")

a <- (dc1_t$area*10)
plot(dc1_t$foci ~ a)
plot(dc1_t$DSBperA)
mean(dc1_t$area)

a <- (dc1_t$area*10)
mean(dc1_t$foci/a)
sd(dc1_t$foci/a)




# Shows the correlation (spearman) between area and #foci
# The correlation coef is at time 0.5 on a peak of around .8 and falls down to 0.3-0.6. 
# Some cell lines vary a bit (one fairly).
cor_data_frame <- data.frame(
  mutation = rep(0,9),
  t0 = rep(0,9),
  t0_5 = rep(0,9),
  t2 = rep(0,9),
  t6 = rep(0,9),
  t24 = rep(0,9)
)

for(i_c in seq_along(cell_lines)){
  c_line <- cell_lines[i_c]
  
  dc1 <- dall[(dall$cell_line==c_line),]
  n_cells <- length(dc1$area)
  n_foci  <- rep(0, n_cells)
  area  <- rep(0, n_cells)
  DBSperA <- rep(0, n_cells)
  n_times <- length(unique(dc1$time))
  time <- sort(unique(dc1$time))
  n_repl <- length(unique(dc1$repl))
  repl <- sort(unique(dc1$repl))
  first_cell <- matrix(nrow = n_times, ncol = n_repl)
  last_cell <- matrix(nrow = n_times, ncol = n_repl)
  
  ix <- 1
  for (i in 1:n_times){ 
    for (j in 1:n_repl) {
      #pick data from overall data frame
      dij <- dc1[(dc1$time==time[i]) & (dc1$repl==repl[j]),]
      first_cell[i,j] <- ix
      nij <- length(dij$area)
      area[ix:(ix+nij-1)] <- dij$area
      DBSperA[ix:(ix+nij-1)] <- dij$DSBperA
      n_foci[ix:(ix+nij-1)] <- dij$foci
      ix <- ix + nij
      last_cell[i,j] <- ix - 1
    }
  }
  

  cor_data_frame$t0[i_c] <- cor(dc1[dc1$time == "0",]$foci , dc1[dc1$time == "0",]$area, method= "spearman")
  cor_data_frame$t0_5[i_c] <- cor(dc1[dc1$time == "0.5",]$foci , dc1[dc1$time == "0.5",]$area, method= "spearman")
  cor_data_frame$t2[i_c] <- cor(dc1[dc1$time == "2",]$foci , dc1[dc1$time == "2",]$area, method= "spearman")
  cor_data_frame$t6[i_c] <- cor(dc1[dc1$time == "6",]$foci , dc1[dc1$time == "6",]$area, method= "spearman")
  cor_data_frame$t24[i_c] <- cor(dc1[dc1$time == "24",]$foci , dc1[dc1$time == "24",]$area, method= "spearman")
  cor_data_frame$mutation[i_c] <- dc1$mutation[1]
}
cor_data_frame


plot(t(cor_data_frame)[2:6,1] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,2] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,3] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,4] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,5] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,6] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,7] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,8] ~ c(0:4), type = "l")
plot(t(cor_data_frame)[2:6,9] ~ c(0:4), type = "l")


plot(dexp(seq(from=0,to=1,length=100),5) ~ seq(from=0,to=1,length=100))






# Plot DSB Verlaeufe - alle in einem Plot
library(dplyr)
time <- c(0,0.5,2,6,24)

cell_lines_order <- cell_lines[c(1,4,6,3,7,9,5,8,2)]

d_DSB <- data.frame(
  b_names = rep("test" , 45),
  time = factor(rep(c(0,0.5,2,6,24),9)),
  cell_line = rep(factor(cell_lines_order, levels = cell_lines_order, ordered = F), each=5),
  lower = rep(0,45),
  mean = rep(0,45),
  upper = rep(0,45)
)


for(i in 1:length(cell_lines_order)){
  cell <- cell_lines_order[i]
  d_cell <- dall[dall$cell_line == cell,]
  for(t in 1:5){
    area <- round(d_cell[d_cell$time == time[t],]$area)
    foci <- d_cell[d_cell$time == time[t],]$foci
    
    conf_int <- binom.test(sum(foci), sum(area), sum(foci)/sum(area))$conf.int
    
    d_DSB$lower[t + ((i-1) * 5)] <- conf_int[1]
    d_DSB$upper[t + ((i-1) * 5)] <- conf_int[2]
    d_DSB$mean[t + ((i-1) * 5)] <- sum(foci)/sum(area)
  }
}

ggplot(d_DSB) +
  geom_line(aes(x=time,y=mean,group=cell_line),linetype=2,color="blue") +
  geom_pointrange(aes(x=time,y=mean,ymin=lower,ymax=upper),color="blue") +
  facet_grid(cols=vars(cell_line)) +
  ylab("Foci per Area") + xlab("time (h)")





# DSB-mu
time <- c(0,0.5,2,6,24)

cell_lines_order <- cell_lines[c(1,4,6,3,7,9,5,8,2)]

d_DSB <- data.frame(
  b_names = rep("test" , 45),
  time = factor(rep(c(0,0.5,2,6,24),9)),
  cell_line = rep(factor(cell_lines_order, levels = cell_lines_order, ordered = F), each=5),
  lower = rep(0,45),
  upper = rep(0,45),
  mean = rep(0,45)
)

for(index in 1:9){
  
  i <- match(cell_lines_order[index],cell_lines)
  
  d_cell <- as.data.frame(summary(DSB_model[[i]])$summary)
  for(t in 1:5){
    d_t_cell <- d_cell[paste0("mu_rep[",t,"]"),]
    d_DSB$lower[t + ((i-1) * 5)] <- d_t_cell$`2.5%`
    d_DSB$upper[t + ((i-1) * 5)] <- d_t_cell$`97.5%`
    d_DSB$mean[t + ((i-1) * 5)] <- d_t_cell$`50%`
  }
}

ggplot(d_DSB) +
  geom_line(aes(x=time,y=mean,group=cell_line),linetype=2,color="blue") +
  geom_pointrange(aes(x=time,y=mean,ymin=lower,ymax=upper),color="blue") +
  facet_grid(cols=vars(cell_line)) +
  ylab("Foci") + xlab("time (h)")

write.csv(d_DSB,file="data_DSB_repair_Krysztofiak2021_iScience/Analysis/DSB_estimates.csv",row.names = FALSE)


