# PID of current job: 3241482
mSet<-InitDataObjects("conc", "mf", FALSE, 150)
mSet<-SetDesignType(mSet, "time")
mSet<-Read.TextDataTs(mSet, "Replacing_with_your_file_path", "rowmf");
mSet<-ReadMetaData(mSet, Replacing_with_your_file_path);
mSet<-SanityCheckData(mSet)
mSet<-PerformSanityClosure (mSet);
mSet<-SanityCheckMeta(mSet, 1)
mSet<-SetDataTypeOfMeta(mSet);
mSet<-PreparePrenormData(mSet)
mSet<-Normalization(mSet, "NULL", "LogNorm", "AutoNorm", ratio=FALSE, ratioNum=20)
mSet<-PlotNormSummary(mSet, "norm_0_", "png", 150, width=NA)
mSet<-PlotSampleNormSummary(mSet, "snorm_0_", "png", 150, width=NA)
meta.vec.hm2 <- [Phenotype, Time]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_1_", "norm", "none", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
meta.vec.hm2 <- [Phenotype, Time]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_2_", "raw", "row", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
mSet<-PreparePrenormData(mSet)
mSet<-Normalization(mSet, "NULL", "LogNorm", "NULL", ratio=FALSE, ratioNum=20)
mSet<-PlotNormSummary(mSet, "norm_1_", "png", 150, width=NA)
mSet<-PlotSampleNormSummary(mSet, "snorm_1_", "png", 150, width=NA)
meta.vec.hm2 <- [Phenotype, Time]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_3_", "raw", "row", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
mSet<-PreparePrenormData(mSet)
mSet<-Normalization(mSet, "NULL", "LogNorm", "NULL", ratio=FALSE, ratioNum=20)
mSet<-PlotNormSummary(mSet, "norm_2_", "png", 150, width=NA)
mSet<-PlotSampleNormSummary(mSet, "snorm_2_", "png", 150, width=NA)
meta.vec.hm2 <- [Phenotype, Time]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_4_", "norm", "row", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
mSet<-PreparePrenormData(mSet)
mSet<-Normalization(mSet, "NULL", "LogNorm", "AutoNorm", ratio=FALSE, ratioNum=20)
mSet<-PlotNormSummary(mSet, "norm_3_", "png", 150, width=NA)
mSet<-PlotSampleNormSummary(mSet, "snorm_3_", "png", 150, width=NA)
mSet<-Normalization(mSet, "NULL", "LogNorm", "NULL", ratio=FALSE, ratioNum=20)
mSet<-PlotNormSummary(mSet, "norm_4_", "png", 150, width=NA)
mSet<-PlotSampleNormSummary(mSet, "snorm_4_", "png", 150, width=NA)
mSet<-Normalization(mSet, "NULL", "LogNorm", "AutoNorm", ratio=FALSE, ratioNum=20)
mSet<-PlotNormSummary(mSet, "norm_5_", "png", 150, width=NA)
mSet<-PlotSampleNormSummary(mSet, "snorm_5_", "png", 150, width=NA)
meta.vec.hm2 <- [Phenotype, Time, Subject]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_5_", "norm", "none", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
meta.vec.hm2 <- [Phenotype, Time]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_6_", "norm", "none", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
meta.vec.hm2 <- [Phenotype, Time]
sort.vec.hm2 <- [Phenotype]
mSet<-PlotStaticHeatMap2(mSet, "heatmap2_7_", "norm", "row", "png", 150, width=NA, "euclidean","ward.D","bwm", 8,8, "overview", "mean",25, F,  F, T, T,F)
adj.vec <<- []
mSet<-PerformCovariateAdjustment(mSet, "Phenotype", "NA", FALSE)
adj.vec <<- []
mSet<-CovariateScatter.Anal(mSet, "covariate_plot_0_dpi150.png", "png", "Phenotype", "NG (Control)", "NA" , 0.05, "fdr", "anova")
mSet<-GetRawCovThresh(mSet)
adj.vec <<- [Time]
mSet<-PerformCovariateAdjustment(mSet, "Phenotype", "NA", FALSE)
adj.vec <<- [Time]
mSet<-CovariateScatter.Anal(mSet, "covariate_plot_1_dpi150.png", "png", "Phenotype", "NG (Control)", "NA" , 0.05, "fdr", "anova")
mSet<-GetRawCovThresh(mSet)
adj.vec <<- [Subject]
mSet<-PerformCovariateAdjustment(mSet, "Phenotype", "NA", FALSE)
adj.vec <<- []
mSet<-PerformCovariateAdjustment(mSet, "Phenotype", "NA", FALSE)
adj.vec <<- []
mSet<-CovariateScatter.Anal(mSet, "covariate_plot_2_dpi150.png", "png", "Phenotype", "NG (Control)", "NA" , 0.05, "fdr", "anova")
mSet<-GetRawCovThresh(mSet)
