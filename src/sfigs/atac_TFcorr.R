source("./src/utilities.R")
prepEnv()

atac_libraries <- c("chromVAR", "motifmatchr", "BSgenome.Hsapiens.UCSC.hg38",
                    "JASPAR2016", "BiocParallel", "TFBSTools")
invisible(lapply(atac_libraries, function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')

args        <- parser$parse_args()
filestem    <- args$f

# TODO: make separate .R file for generating this
fragment_counts <- readRDS(glue("./data/{filestem}/chromVar_fragment_counts.Rds"))

#revmoing extra reads that 10X gives
fragment_counts <- keepStandardChromosomes(fragment_counts, pruning.mode="coarse")
fragment_counts <- addGCBias(fragment_counts, 
                             genome = BSgenome.Hsapiens.UCSC.hg38)

counts_filtered <- filterSamples(fragment_counts, min_depth = 1500,
                                 min_in_peaks = 0.15, shiny = FALSE)

counts_filtered <- filterPeaks(counts_filtered, non_overlapping = TRUE)
motifs <- getJasparMotifs()
motif_ix <- matchMotifs(motifs, counts_filtered,
                        genome = BSgenome.Hsapiens.UCSC.hg38)

# computing deviations
dev <- computeDeviations(object = counts_filtered, 
                         annotations = motif_ix)

#variability <- computeVariability(dev)
#plotVariability(variability, use_plotly = T, n=7)

# heatmap
sample_cor <- getSampleCorrelation(dev, threshold = 5)
sample_cor <- as.matrix(as.dist(sample_cor))
diag(sample_cor) <- NA

stims <- unique(sub("\\:.*", "", rownames(sample_cor)))
simple_sample_cor <- matrix(0, nrow=length(stims), ncol=length(stims))
colnames(simple_sample_cor) <- stims
rownames(simple_sample_cor) <- stims
for (i in stims) {
  for (j in stims) {
    simple_sample_cor[i,j] <- mean(sample_cor[grepl(paste0("^",i),rownames(sample_cor)),
                                              grepl(paste0("^",j),rownames(sample_cor))])
  }
}
names <- c("IFNg_cr_output"="IFNg","IFNb_cr_output"="IFNb","IFNbIL4_cr_output"="IFNb → IL4",
           "IL4_cr_output" ="IL4","IFNgIL4_cr_output"="IFNg → IL4","unstim_cr_output"="unstim")

col_fun1 = colorRamp2(seq(-9,9,2.25)/9, brewer.pal(9, "PuBuGn"))

pdf(file = glue("./fig/sfigs/ATAC_corr.pdf"),
    width = 7, height = 6)
ht <- Heatmap(simple_sample_cor, col=col_fun1, rect_gp = gpar(col = "black", lwd=3),
              cell_fun = function(j, i, x, y, width, height, fill) {
                if (!is.na(simple_sample_cor[i,j])){
                  grid.text(sprintf("%.2f", simple_sample_cor[i, j]),
                            unit.c(x), unit.c(y),
                            gp = gpar(fontsize = 13, col="black", fontface = "bold"))
                }},
              cluster_rows = TRUE, cluster_columns = TRUE, show_heatmap_legend = TRUE,
              column_title_side = "bottom", width = unit(10, "cm"), height = unit(10, "cm"),
              row_names_side = "right", na_col = "grey20",
              row_labels = names[rownames(simple_sample_cor)],
              column_labels = names[colnames(simple_sample_cor)],
              column_names_rot = 30, column_names_centered = FALSE,
              heatmap_legend_param = list(title="Pearson\ncorrelation",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
draw(ht, background = "transparent",
     legend_gap = unit(10, "mm"),
     padding = unit(c(10, 1, 1, 1), "mm"))
dev.off()


