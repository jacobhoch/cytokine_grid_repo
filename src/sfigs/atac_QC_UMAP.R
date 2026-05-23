source("./src/utilities.R")
prepEnv()

atac_libraries <- c("BiocManager", "Signac", "Seurat","EnsDb.Hsapiens.v86")
invisible(lapply(atac_libraries, function(pkg) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}))

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')

args        <- parser$parse_args()
filestem    <- args$f

### making suerat object -------------------------------------------------------
counts <- Read10X_h5(filename = glue("./data/{filestem}/filtered_peak_bc_matrix.h5"))
metadata <- read.csv(
  file = glue("./data/{filestem}/singlecell.csv"),
  header = TRUE,
  row.names = 1
)
chrom_assay <- CreateChromatinAssay(
  counts = counts,
  sep = c(":", "-"),
  genome = 'hg19',
  fragments = glue("./data/{filestem}/fragments.tsv.gz"),
  min.cells = 10,
  min.features = 200
)
atac_obj <- CreateSeuratObject(
  counts = chrom_assay,
  assay = "peaks",
  meta.data = metadata,
  project = "240501_atac"
)

Idents(atac_obj) <- substr(colnames(atac_obj), 18, 18)
atac_obj <- RenameIdents(atac_obj, '1'='unstim','2'='IL4','3'='IFNb',
                         '4'='IFNbIL4','5'='IFNg','6'='IFNgIL4','7'='pool')

# change to UCSC style since the data was mapped to hg19
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v75)
seqlevelsStyle(annotations) <- 'UCSC'
genome(annotations) <- "hg19"
Annotation(atac_obj) <- annotations

### QC -------------------------------------------------------------------------
atac_obj <- NucleosomeSignal(object = atac_obj)
atac_obj <- TSSEnrichment(object = atac_obj, fast = FALSE)
atac_obj$pct_reads_in_peaks <-
  atac_obj$peak_region_fragments / atac_obj$passed_filters * 100
atac_obj$blacklist_ratio <-
  atac_obj$blacklist_region_fragments / atac_obj$peak_region_fragments

# DensityScatter(atac_obj, x = 'nCount_peaks', y = 'TSS.enrichment', log_x = TRUE, quantiles = TRUE)
# 
# options(repr.plot.width=14, repr.plot.height=4)
# VlnPlot(
#   object = atac_obj,
#   features = c('pct_reads_in_peaks', 'peak_region_fragments',
#                'TSS.enrichment', 'TSS_fragments', 'nucleosome_signal',
#                'nCount_peaks', 'nFeature_peaks'),
#   pt.size = 0.1,
#   ncol = 7
# )

atac_obj
atac_obj <- subset(
  x = atac_obj,
  subset = peak_region_fragments > 500 &
    peak_region_fragments < 30000 &
    pct_reads_in_peaks > 15 &
    blacklist_ratio < 0.05 &
    nucleosome_signal < 4 &
    TSS.enrichment > 1.4
)

### FEATURES AND CORRELATION ---------------------------------------------------
atac_obj <- RunTFIDF(atac_obj)
atac_obj <- FindTopFeatures(atac_obj, min.cutoff = 'q0')
atac_obj <- RunSVD(atac_obj)
#DepthCor(atac_obj)

# can exclude latent variables that correlate with read depth?
atac_obj <- RunUMAP(object = atac_obj, reduction = 'lsi', dims = 2:30)
atac_obj <- FindNeighbors(object = atac_obj, reduction = 'lsi', dims = 2:30)

colors <- c("IFNg"="#FFD966","IFNb"="#CD87F8","IFNbIL4"="#8c008f",
            "IL4"="#9bd27a","IFNgIL4"="#D88500","unstim"="#bababa")

pdf(file="./fig/sfigs/ATAC_UMAP.pdf",
    width = 7, height = 5)
DimPlot(object = subset(atac_obj, idents=c("pool"), invert=TRUE),
        label = FALSE, pt.size=2, cols=colors, label.size=7)
dev.off()

# saving Seurat object
saveRDS(atac_obj, glue("./data/{filestem}/atac_data.Rds"))