# generate grid of percent DEGs

getPercentDEGs <- function(cyto_A, cyto_B, filestem) {
  
  repol_DEGs_vsA <- readtxt(glue("./data/DE_results/{filestem}/{cyto_A}_{cyto_B}_vs_{cyto_A}_none_up.txt"))
  repol_DEGs_vsNone <- readtxt(glue("./data/DE_results/{filestem}/{cyto_A}_{cyto_B}_vs_none_none_up.txt"))
  cytoB_DEGs <- readtxt(glue("./data/DE_results/{filestem}/none_{cyto_B}_vs_none_none_up.txt"))
  cytoA_DEGs <- readtxt(glue("./data/DE_results/{filestem}/{cyto_A}_none_vs_none_none_up.txt"))
  cytoA_lateDEGs <- readtxt(glue("./data/DE_results/{filestem}/none_{cyto_A}_vs_none_none_up.txt"))
  
  
  percent_cytoB <- length(repol_DEGs_vsNone[(repol_DEGs_vsNone %in% cytoB_DEGs) &
                                              !(repol_DEGs_vsNone %in% cytoA_DEGs)]) /
    length(repol_DEGs_vsNone[!(repol_DEGs_vsNone %in% intersect(cytoA_lateDEGs, cytoB_DEGs))])
  percent_cytoA <- length(repol_DEGs_vsNone[(repol_DEGs_vsNone %in% cytoA_DEGs) &
                                              !(repol_DEGs_vsNone %in% cytoB_DEGs)]) /
    length(repol_DEGs_vsNone[!(repol_DEGs_vsNone %in% intersect(cytoA_lateDEGs, cytoB_DEGs))])
  
  percent_neither <- length(repol_DEGs_vsNone[!(repol_DEGs_vsNone %in% cytoA_DEGs) &
                                              !(repol_DEGs_vsNone %in% cytoB_DEGs)]) /
    length(repol_DEGs_vsNone[!(repol_DEGs_vsNone %in% intersect(cytoA_lateDEGs, cytoB_DEGs))])
  
  return(list(percent_cytoA, percent_cytoB, percent_neither))
}

source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')

args        <- parser$parse_args()
filestem    <- args$f

cytokines <- getCytokines()
cyto_names <- getNames()

cytoA_grid <- data.frame(matrix(nrow = length(cytokines), ncol = length(cytokines)),
                    row.names = cytokines)
colnames(cytoA_grid) <- cytokines
cytoB_grid <- cytoA_grid
emerg_grid <- cytoA_grid

conditions <- unique(str_split_i(list.files(glue("./data/DE_results/{filestem}")), pattern='_vs_', i=1))
conditions <- conditions[!grepl("none",conditions)]

for (i in 1:length(conditions)){
  # pull cytokine information to determine which DEGs to look at
  stim <- unlist(str_split(conditions[i], pattern='_'))
  cyto_A <- stim[1]
  cyto_B <- stim[2]
  
  DEGnumbers <- getPercentDEGs(cyto_A, cyto_B, filestem)
  cytoA_grid[cyto_A, cyto_B] <- DEGnumbers[1]
  cytoB_grid[cyto_A, cyto_B] <- DEGnumbers[2]
  emerg_grid[cyto_A, cyto_B] <- DEGnumbers[3]
  
}

col_fun1 = colorRamp2((1:9)/9, brewer.pal(9, "OrRd"))

pdf(file=glue("./fig/cytokine_grid/indep_DEG_grid.pdf"),
    width = 7, height = 5)
ht <- Heatmap(as.matrix(cytoA_grid), col=col_fun1, rect_gp = gpar(col = "black", lwd=2.5),
              cell_fun = function(j, i, x, y, width, height, fill) {
                # lower triangle
                grid.polygon(x = unit.c(x + width/2.1, x + width/2.1, x - width/2.1),
                             y = unit.c(y - height/2.1, y + height/2.1, y - height/2.1),
                             gp = gpar(fill = col_fun1(cytoB_grid[i, j]), col = NA))
                # Upper triangle
                grid.polygon(x = unit.c(x - width/2.1, x + width/2.1, x - width/2.1),
                             y = unit.c(y + height/2.1, y + height/2.1, y - height/2.1),
                             gp = gpar(fill = col_fun1(cytoA_grid[i, j]), col = NA))
                if (!is.na(cytoA_grid[i,j])){
                  grid.text(sprintf("%.2f", cytoA_grid[i, j]),
                            unit.c(x - width/6), unit.c(y + height/4),
                            gp = gpar(fontsize = 13, col="black", fontface = "plain"))
                  grid.text(sprintf("%.2f", cytoB_grid[i, j]),
                            unit.c(x + width/6), unit.c(y - height/4),
                            gp = gpar(fontsize = 13, col="black", fontface = "bold"))
                }},
              cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = TRUE,
              row_title = "context (day 1)", column_title = "cytokine (day 2)",
              column_title_side = "bottom", width = unit(10, "cm"), height = unit(10, "cm"),
              row_names_side = "left", na_col = "grey",
              row_labels = cyto_names[rownames(cytoA_grid)],
              column_labels = cyto_names[colnames(cytoA_grid)],
              column_names_rot = 0, column_names_centered = TRUE,
              heatmap_legend_param = list(title="proportion of\nshared DEGs",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
lgd = Legend(labels = c("cyto 1","","","    cyto 2"),
             graphics = list(
               function(x,y,w,h) grid.points(x, y, gp = gpar(col = "white"), pch = .1),
               function(x,y,w,h) grid.points(x, y, gp = gpar(col = "white"), pch = .1),
               function(x, y, w, h) grid.polygon(x = unit.c(x - w, x + w, x - w),
                                                 y = unit.c(y + h, y + h, y - h),
                                                 gp = gpar(fill = "white")),
               function(x, y, w, h) grid.polygon(x = unit.c(x + w, x + w, x - w),
                                                 y = unit.c(y - h, y + h, y - h),
                                                 gp = gpar(fill = "white"))),
             ncol=2, gap=unit(3,"mm"))
draw(ht, heatmap_legend_list = list(lgd), background = "transparent",
     legend_gap = unit(10, "mm"),
     padding = unit(c(10, 1, 1, 1), "mm"))
dev.off()

# emergent DEGs grid
pdf(file=glue("./fig/sfigs/emergent_DEG_grid.pdf"),
    width = 7, height = 5)
ht <- Heatmap(as.matrix(emerg_grid), col=col_fun1, rect_gp = gpar(col = "black", lwd=2.5),
              cell_fun = function(j, i, x, y, width, height, fill) {
                if (!is.na(cytoA_grid[i,j])){
                  grid.text(sprintf("%.2f", emerg_grid[i, j]),
                            unit.c(x), unit.c(y),
                            gp = gpar(fontsize = 13, col="black", fontface = "plain"))
                }},
              cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = TRUE,
              row_title = "context (day 1)", column_title = "cytokine (day 2)",
              column_title_side = "bottom", width = unit(10, "cm"), height = unit(10, "cm"),
              row_names_side = "left", na_col = "grey",
              row_labels = cyto_names[rownames(cytoA_grid)],
              column_labels = cyto_names[colnames(cytoA_grid)],
              column_names_rot = 0, column_names_centered = TRUE,
              heatmap_legend_param = list(title="proportion of\nemergent DEGs",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
draw(ht, background = "transparent",
     legend_gap = unit(10, "mm"),
     padding = unit(c(10, 1, 1, 1), "mm"))
dev.off()
