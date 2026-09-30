source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser()
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')

args          <- parser$parse_args()
filestem      <- args$f

dds_list <- readRDS(glue("./data/DE_results/{filestem}_list.Rds"))
dds <- dds_list[[1]]

plot_stims <- c()
sample_list <- c("none_none","IFNb_none","IFNb_IL4","none_IL4")
plot_dds <- dds[,grepl(paste(sample_list, collapse="|"),
                       colnames(dds))]

gene_list <- c("CCL22", "CD209", "SOCS1")
p <- list()
for (i in 1:length(gene_list)) {
  pltcnts <- plotCounts(plot_dds, gene=gene_list[i], normalized=TRUE,
                        intgroup=c('Stim','Donor'),
                        returnData=TRUE)
  pltcnts$Stim <- factor(colData(plot_dds)$Stim)
  pltcnts.summary <- pltcnts %>%        
    group_by(Stim) %>%
    summarise_at(vars(count), list(min=min, max=max, count=mean))
  pltcnts.summary <- pltcnts.summary %>%
    group_by(Stim,count)
  pltcnts.summary$Stim <- factor(pltcnts.summary$Stim, levels=c("none_none","none_IL4",
                                                                "IFNb_none","IFNb_IL4"))
  
  p[[i]] <- ggplot(pltcnts.summary, aes(x=Stim, y=count)) +
    geom_col(fill = getCytoColors()["IL4"], color = "black", linewidth = 0, alpha=0.6) + 
    labs(y = glue("{gene_list[i]} norm. counts")) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 0),
          axis.text.y = element_text(size = 18),
          axis.title.y = element_text(size = 22),
          axis.title.x = element_text(size = 0))
}


pdf(file = "./fig/sfigs/IL4DEG_barplots.pdf",
    height = 4, width = 13)
do.call(grid.arrange, c(p, nrow=1))
dev.off()
