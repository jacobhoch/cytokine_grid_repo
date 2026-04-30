source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser()
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')

args          <- parser$parse_args()
filestem      <- args$f

safe_extract <- function(lst, n) {
  if (length(lst) >= n) {
    return(lst[[n]])
  } else {
    return(NA)
  }
}

concColor <- function() {col <- c("H"="#bc70ae","M"="#ce99c4","L"="#e6c7dd")}
timeColor <- function() {col <- c("24"="#bc70ae","6"="#ce99c4","1"="#e6c7dd")}

# IL4 DEG heatmap --------------------------------------------------------------
set.seed(123)
dds_list <- readRDS(file=glue("./data/DE_results/{filestem}_list.Rds"))
dds <- dds_list[[1]]

vsd <- vst(dds, blind=FALSE, fitType = 'local')
assay(vsd) <- limma::removeBatchEffect(assay(vsd), vsd$Donor)
vsd <- assay(vsd)

# IL4_DEG_list <- read.csv(file=glue("./data/DE_results/{filestem}/none_IL4_vs_none_none_DE.csv"))
# IFNb_DEGs <- readtxt(file=glue("./data/DE_results/{filestem}/none_IFNb.H.24_vs_none_none_up.txt"))
# IFNb_DEGs <- readtxt(file=glue("~/data/DE_results/{filestem}/IFNb.H.24_IL4_vs_none_IFNb.H.24_up.txt"))
# IL4_DEGs <- setdiff(IL4_DEG_list[IL4_DEG_list$log2FoldChange > 1, ]$X, IFNb_DEGs)
# 
# IL4_DEG_list <- read.csv(file=glue("~/data/DE_results/{filestem}/none_IL4_vs_none_none_DE.csv"))
# IL4_DEGs <- IL4_DEG_list[IL4_DEG_list$log2FoldChange > 1.2, ]$X
# IFNbIL4_vsIFNb_DEGs <- readtxt(file=glue("~/data/DE_results/{filestem}/IFNb.H.24_IL4_vs_none_IFNb.H.24_up.txt"))
# IFNbIL4_vsnone_DEGs <- readtxt(file=glue("~/data/DE_results/{filestem}/IFNb.H.24_IL4_vs_none_none_up.txt"))
# IFNb_DEGs <- readtxt(file=glue("~/data/DE_results/{filestem}/none_IFNb.H.24_vs_none_none_up.txt"))
# 
# repol_specific_DEGs <- setdiff(setdiff(IFNbIL4_vsnone_DEGs, IFNb_DEGs), IL4_DEGs)
# IL4_contextdep_DEGs <- setdiff(setdiff(IL4_DEGs, IFNbIL4_vsIFNb_DEGs), repol_specific_DEGs)
# 
# IL4_indep_DEGs <- intersect(IL4_DEGs, IFNbIL4_vsIFNb_DEGs)
# IL4_contextdep_DEGs <- setdiff(IL4_DEGs, IL4_indep_DEGs)

IL4_DEG_list <- read.csv(file=glue("./data/DE_results/{filestem}/none_IL4_vs_none_none_DE.csv"))
IL4_DEGs <- IL4_DEG_list[IL4_DEG_list$log2FoldChange > 1.2, ]$X
IFNbIL4_DE_df <- read.csv(file=glue("./data/DE_results/{filestem}/IFNb.H.24_IL4_vs_none_none_full.csv"))
IFNbIL4_notDE <- IFNbIL4_DE_df$X[!(IFNbIL4_DE_df$category %in% c("DE"))]
IL4_contextdep_DEGs <- intersect(IL4_DEGs, IFNbIL4_notDE)
IL4_contextdep_DEGs <- IL4_contextdep_DEGs[!(IL4_contextdep_DEGs %in% c("CCL4L2.3","RPL7A","RPL7AP50"))]

condition_list <- c("none_none","none_IL4","IFNb.H.[0-9]+_IL4",
                    "IFNb.M.[0-9]+_IL4","IFNb.L.[0-9]+_IL4")
sample_list <- colnames(vsd)[grepl(paste0(condition_list, collapse="|"),colnames(vsd))]

plot_vsd <- vsd[IL4_contextdep_DEGs, sample_list]
z <- t(scale(t(plot_vsd)))

cytokine1_info <- strsplit(sub(".*:(.*)_.*", "\\1", colnames(z)), split = "\\.")
cytokine1 <- sapply(cytokine1_info, "[[", 1)
conc1 <- unlist(lapply(cytokine1_info, safe_extract, n=2))
time1 <- unlist(lapply(cytokine1_info, safe_extract, n=3))

stim_label <- data.frame(name=substr(colnames(z),3,nchar(colnames(z))),
                         row.names=colnames(z))
stim_label$name <- factor(stim_label$name,
                          levels = c("none_none","none_IL4",
                                     "IFNb.L.1_IL4","IFNb.L.6_IL4","IFNb.L.24_IL4",
                                     "IFNb.M.1_IL4","IFNb.M.6_IL4","IFNb.M.24_IL4",
                                     "IFNb.H.1_IL4","IFNb.H.6_IL4","IFNb.H.24_IL4"))

pdf(file=glue("./fig/time_conc/IL4_DEGs_IFNb_conds.pdf"),
    width = 6, height = 6.2)
ha <- HeatmapAnnotation(cytokine1 = sapply(cytokine1_info, "[[", 1),
                        concentration = conc1, time = time1,
                        cytokine2 = sub(".*_", "\\1", colnames(z)),
                        col = list(cytokine1 = c("IFNb"="#8e3698","IL4"="#929000","none"="#CCCCCC"),
                                   concentration = concColor(),
                                   time = timeColor(),
                                   cytokine2 = getCytoColors()),
                        simple_anno_size = unit(3, "mm"))
ht <- Heatmap(z, top_annotation = ha, column_split = stim_label, column_title = NULL,
              show_row_names = T, row_km = 1, row_title = NULL,
              show_column_names = F, column_gap = unit(0.4, "mm"), row_gap = unit(1, "mm"),
              row_names_gp = gpar(fontsize = 7.5), cluster_column_slices = FALSE,
              heatmap_legend_param = list(title="z score",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(1.5,'in'),
                                          legend_width=unit(0.5,'in'),
                                          legend_direction = "horizontal"))
draw(ht, heatmap_legend_side = "bottom")
dev.off()

### FC heatmap -----------------------------------------------------------------
# condition_list <- c("IFNb.H.24_IL4_vs_none_IFNb.H.24","IFNb.M.24_IL4_vs_none_IFNb.M.24",
#                     "IFNb.L.24_IL4_vs_none_IFNb.L.24", "IFNb.H.6_IL4_vs_IFNb.H.6_none",
#                     "IFNb.M.6_IL4_vs_IFNb.M.6_none","IFNb.L.6_IL4_vs_IFNb.L.6_none",
#                     "IFNb.H.1_IL4_vs_IFNb.H.1_none","IFNb.M.1_IL4_vs_IFNb.M.1_none",
#                     "IFNb.L.1_IL4_vs_IFNb.L.1_none","none_IL4_vs_none_none")
# 
# genes <- read.csv(file = glue("~/data/DE_results/{filestem}/{condition_list[1]}_full.csv"))$X
# FCmatrix <- data.frame(matrix(ncol = 0, nrow = length(genes),
#                               dimnames = list(genes, NULL)))
# for (i in condition_list) {
# 
#   full_csv <- read.csv(file = glue("~/data/DE_results/{filestem}/{i}_full.csv"))
#   FCmatrix[[i]] <- full_csv$log2FoldChange
# }
# 
# IL4_DEG_list <- read.csv(file=glue("~/data/DE_results/{filestem}/none_IL4_vs_none_none_DE.csv"))
# IL4_DEGs <- IL4_DEG_list[IL4_DEG_list$log2FoldChange > 1.5, ]$X
# 
# FCmatrix <- FCmatrix[rownames(FCmatrix) %in% IL4_DEGs, ]
# 
# stim_label <- data.frame(substr(colnames(z),3,nchar(colnames(z))),
#                          row.names=colnames(z))
# 
# ht <- Heatmap(FCmatrix, show_row_names = T, row_names_gp = gpar(fontsize = 8), #column_split = stim_label,
#               show_column_names = T, row_km = 2, column_title_gp = gpar(fontsize=0),
#               column_gap = unit(1, "mm"), row_gap = unit(1, "mm"), row_dend_side = "left",
#               heatmap_legend_param = list(title="z score",
#                                           title_gp=gpar(fontsize=12),
#                                           labels_gp=gpar(fontsize=10),
#                                           legend_height=unit(1.5,'in'),
#                                           legend_width=unit(0.5,'in')))
# draw(ht)
