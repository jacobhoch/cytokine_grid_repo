# demonstrating methodology for generateDEGgrid.R

getDEGnumbers <- function(cyto_A, cyto_B, filestem) {
  repol_DEGs_vsNone <- readtxt(glue("./data/DE_results/{filestem}/{cyto_A}_{cyto_B}_vs_none_none_up.txt"))
  cytoB_DEGs <- readtxt(glue("./data/DE_results/{filestem}/none_{cyto_B}_vs_none_none_up.txt"))
  cytoA_DEGs <- readtxt(glue("./data/DE_results/{filestem}/{cyto_A}_none_vs_none_none_up.txt"))
  
  A <- length(repol_DEGs_vsNone[(repol_DEGs_vsNone %in% cytoA_DEGs) &
                                          !(repol_DEGs_vsNone %in% cytoB_DEGs)])
  B <- length(repol_DEGs_vsNone[(repol_DEGs_vsNone %in% cytoB_DEGs) &
                                          !(repol_DEGs_vsNone %in% cytoA_DEGs)])
  C <- length(repol_DEGs_vsNone[!(repol_DEGs_vsNone %in% cytoB_DEGs) &
                                             !(repol_DEGs_vsNone %in% cytoA_DEGs)])
  AB <- length(repol_DEGs_vsNone[(repol_DEGs_vsNone %in% cytoB_DEGs) &
                                          (repol_DEGs_vsNone %in% cytoA_DEGs)])

  
  group <- unlist(lapply(c("{cyto_A} only","{cyto_B} only",
                           "emergent","shared {cyto_A} and {cyto_B}"),glue))
  value <- c(A, B, C, AB)

  return(data.frame(group,value))
}

source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o")
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')
parser$add_argument('-a', '--a_cyto', type='character', nargs=1, help='first cytokine')
parser$add_argument('-b', '--b_cyto', type='character', nargs=1, help='second cytokine')

args        <- parser$parse_args()
filestem    <- args$f
cyto_A      <- args$a
cyto_B      <- args$b

colors <- getCytoColors()

data <- getDEGnumbers(cyto_A, cyto_B, filestem)

pdf(file=glue("./fig/sfigs/waffle_{cyto_A}_{cyto_B}.pdf"),
    width = 7, height = 8)
waffle(data, rows=floor(sum(data$value)^(.45)), # for aesthetic purposes
       colors = c(colorRampPalette(colors[c(cyto_A,cyto_B)])(3)[c(1,3,2)],"grey90"),
       #colors = rep("grey",4),
       size = 1, legend_pos = "left", xlab = "1 square = 1 gene", flip=TRUE, reverse =TRUE) +
  theme(legend.text = element_text(size = 16), legend.direction = "vertical",
        legend.text.position = "left", legend.key.spacing.y = unit(3, "mm"),
        axis.title.x = element_text(size = 14))
dev.off()

       