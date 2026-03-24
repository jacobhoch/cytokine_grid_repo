source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-m', '--model', type='character', nargs=1, help='model to use')

args        <- parser$parse_args()
model       <- args$m
cytokines <- getCytokines()

repol_data <- read.csv(file=glue("./data/PLSDA/repol_predictions_{model}.csv"),
                       row.names=1)

cond_info <- setNames(as.data.frame(str_split_i(rownames(repol_data), ":", i=2)),"condition")
repol_data <- cbind(repol_data, cond_info)
repol_data_summary <- aggregate(x = repol_data[,!(names(repol_data) %in% "condition")],
                                by = cond_info, FUN=mean)
write.csv(repol_data_summary, glue("./data/PLSDA/repol_predictions_summary.csv"))
  
cytoA_grid <- data.frame(matrix(nrow = length(cytokines), ncol = length(cytokines)),
                         row.names = cytokines)
colnames(cytoA_grid) <- cytokines
cytoB_grid <- cytoA_grid

conditions <- unique(str_split_i(rownames(repol_data), pattern=':', i=2))
# removing cyto -> cyto conditions
conditions <- conditions[str_split_i(conditions, "_", i=1) != str_split_i(conditions, "_", i=2)]

for (i in 1:length(conditions)){
  # pull cytokine information to determine which DEGs to look at
  stim <- unlist(str_split(conditions[i], pattern='_'))
  
  cyto_A <- stim[1]
  cyto_B <- stim[2]
  
  cytoA_grid[cyto_A, cyto_B] <- mean(repol_data[grepl(conditions[i],rownames(repol_data)),
                                                cyto_A])
  cytoB_grid[cyto_A, cyto_B] <- mean(repol_data[grepl(conditions[i],rownames(repol_data)),
                                              cyto_B])
}

col_fun1 = colorRamp2((1:9)/9, brewer.pal(9, "OrRd"))

pdf(file=glue("./fig/cytokine_grid/PLSDA_predict_grid.pdf"),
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
              heatmap_legend_param = list(title="predicted class\nscore",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
draw(ht, background = "transparent")
dev.off()

