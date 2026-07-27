source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-d', '--dds_list', type='character', nargs=1, help='list of DESeq objects')
parser$add_argument('-c', '--components', type='character', nargs='*', default='1,2', help='')

args        <- parser$parse_args()
file        <- args$d

cytokines <- getCytokines()
cyto_colors <- getCytoColors()
cyto_names <- getNames()

set.seed(123)
dds_list <- readRDS(file)
dds <- dds_list[[1]]

# saving intermediates from DESeq PCA
vsd <- vst(dds, blind=FALSE, fitType = 'local')
assay(vsd) <- limma::removeBatchEffect(assay(vsd), vsd$Donor)

rv <- rowVars(assay(vsd)) # calculate the variance for each gene
select <- order(rv, decreasing=TRUE)[seq_len(min(500, length(rv)))]
pca <- prcomp(t(assay(vsd)[select,]))

percentVar <- pca$sdev^2 / sum( pca$sdev^2 )

# add the intgroup factors together to create a new grouping factor
intgroup <- c("Stim","day_1","day_2","Donor","tech_rep")
intgroup <- c("Donor")
group <- if (length(intgroup) > 1) {
  intgroup.df <- as.data.frame(colData(vsd)[, intgroup, drop=FALSE])
  factor(apply( intgroup.df, 1, paste, collapse=":"))
} else {
  colData(vsd)[[intgroup]]
}

# assemble the data for the plot
#barplot(percentVar[1:10], xlab="component", ylab="percent variance")
pcsToUse <- 1:10
pcs <- paste0("PC", pcsToUse)
pcaData <- data.frame(V1=pca$x[,pcsToUse[1]],
                      V2=pca$x[,pcsToUse[2]],
                      V3=pca$x[,pcsToUse[3]],
                      V4=pca$x[,pcsToUse[4]],
                      V5=pca$x[,pcsToUse[5]],
                      V6=pca$x[,pcsToUse[6]],
                      V7=pca$x[,pcsToUse[7]],
                      V8=pca$x[,pcsToUse[8]],
                      V9=pca$x[,pcsToUse[9]],
                      V10=pca$x[,pcsToUse[10]],
                      group=group, name=colnames(vsd), colData(vsd))
colnames(pcaData)[1:10] <- pcs
attr(pcaData, "percentVar") <- percentVar[pcsToUse]

percentVar <- round(100 * attr(pcaData, "percentVar"))

# combine day_1 and day_2 splits into one dataframe
pca_metadata <- cbind(as.character(vsd$day_1),as.character(vsd$day_2))
rownames(pca_metadata) <- colnames(vsd)
pcaData <- merge(pcaData, pca_metadata, by.x = "name", by.y = "row.names")

cols <- c()
for (i in c("none",cytokines)) {
  pcaData[[i]] <- with(pcaData, ifelse(day_2 == i, 1, 0))
  cols <- c(cols,i)
}

pcaData <- pivot_longer(pcaData,cols=all_of(cols),
                        names_to="colorby",values_to='amount')

pdf(file="./fig/cytokine_grid/grid_PCA.pdf",
    width=11, height=5)
ggplot(pcaData) +
  geom_arc_bar(aes(x0=PC1,y0=PC2,r0=0.3,r=1,amount=amount,
                   fill=colorby,col=colorby), stat='pie', linewidth=0) +
  coord_equal() +
  theme_classic() +
  scale_fill_manual(name='cytokine 2',values=cyto_colors,
                    labels=cyto_names) +
  geom_point(aes(x=PC1,y=PC2,color=day_1), size=4) +
  scale_color_manual(name='cytokine 1',values=cyto_colors,
                     labels=cyto_names) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  guides(fill = guide_legend(override.aes = list(linetype = rep(1,7)))) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  theme(legend.position = "none")
  
dev.off()

### VIOLINS OF EACH CYTOKINE ---------------------------------------------------
pcaData <- pcaData[pcaData$amount == 1,]
pcaData$day_1 <- factor(pcaData$day_1,
                        levels=c("IFNb","IFNg","IL10","IL1b","IL4","TGFb","none"))
pcaData$day_2 <- factor(pcaData$day_2,
                        levels=c("IFNb","IFNg","IL10","IL1b","IL4","TGFb","none"))

xlims <- round(range(pcaData$PC1)/5) * 5 + c(-5,5)
ylims <- round(range(pcaData$PC3)/5) * 5 + c(-5,5)

pca_plot <- ggplot(pcaData) +
  geom_arc_bar(aes(x0=PC1,y0=PC2,r0=0.3,r=1.2,amount=amount,
                   fill=colorby,col=colorby), stat='pie', linewidth=0) +
  coord_equal() +
  theme_classic() +
  scale_fill_manual(name='cytokine 2',values=cyto_colors,
                    labels=cyto_names) +
  geom_point(aes(x=PC1,y=PC2,color=day_1), size=4) +
  scale_color_manual(name='cytokine 1',values=cyto_colors,
                     labels=cyto_names) +
  guides(color = guide_legend(override.aes = list(size = 5))) +
  guides(fill = guide_legend(override.aes = list(linetype = rep(1,7)))) +
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +
  theme(legend.position = "none") +
  scale_x_continuous(limits = xlims, expand = c(0,0)) +
  scale_y_continuous(limits = ylims, expand = c(0,0))


PC1_violin <- ggplot(pcaData, aes(x=day_1, y=PC1, fill=day_1, color=day_1)) +
  geom_violin(width=1, linewidth=0, alpha=0.5) +
  geom_jitter(height=0.1, width = 0.1, size=2.5, aes(color=day_2)) +
  scale_fill_manual(values=cyto_colors) +
  scale_color_manual(values=cyto_colors) +
  theme_classic() +
  theme(legend.position="none") +
  xlab("cytokine 1") +
  coord_flip() +
  scale_y_continuous(limits = xlims, expand = c(0,0))

PC2_violin <- ggplot(pcaData, aes(x=day_1, y=PC2, fill=day_1, color=day_1)) +
  geom_violin(width=1, linewidth=0, alpha=0.5) +
  geom_jitter(height=0.1, width = 0.1, size = 2.5, aes(color=day_2)) +
  scale_fill_manual(values=cyto_colors) +
  scale_color_manual(values=cyto_colors) +
  theme_classic() +
  theme(legend.position="none") +
  xlab("cytokine 1") +
  scale_y_continuous(limits = ylims, expand = c(0,0))

pdf(file="./fig/sfigs/grid_PCA_w_violins.pdf",
    width=10, height=6.75)
plot_grid(
  plot_grid(PC2_violin, pca_plot, ncol = 2, rel_widths = c(1.5, 4)),
  plot_grid(NULL, PC1_violin, ncol = 2, rel_widths = c(1.5, 4)),
  nrow = 2,
  rel_heights = c(4, 2)
)
dev.off()

### LOADINGS -------------------------------------------------------------------
loadings <- as.data.frame(pca$rotation)
loadings <- loadings[!grepl("MT",rownames(loadings)),] #remove mito genes
loadings <- loadings[!grepl("RP",rownames(loadings)),] #remove mito genes
loadings <- loadings[!grepl("\\.",rownames(loadings)),] #remove rando genes I don't like

n <- 30 # number of genes to plot
p <- list()
for (i in 1:3) {
  #PC_data <- loadings[order(loadings[,i], decreasing=directions[i]),][1:n,]
  PC_data <- loadings[order(abs(loadings[,i]), decreasing=T),][1:n,]
  PC_data$gene <- rownames(PC_data)
  
  p[[i]] <- ggplot(PC_data, aes(x=factor(gene, levels=rev(gene)),
                                y=.data[[names(PC_data)[i]]])) +
    geom_bar(stat = "identity", fill = "grey80") +
    coord_flip() +
    theme_classic() +
    theme(axis.title.y = element_blank())

}

pdf(file = "./fig/sfigs/grid_PCA_loadings.pdf",
    width = 7.5, height = 4)
do.call(grid.arrange, c(p, nrow=1))
dev.off()
