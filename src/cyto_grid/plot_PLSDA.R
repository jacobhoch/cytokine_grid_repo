source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-m', '--model', type='character', nargs=1, help='model to use')

args        <- parser$parse_args()
model       <- args$m
cytokines <- getCytokines()
cyto_colors <- getCytoColors()

# collect PLS-DA values
repol_data <- read.csv(file=glue("./data/PLSDA/repol_predictions_{model}.csv"),
                       row.names=1)

# split by condition and combine to create summary table
cond_info <- setNames(as.data.frame(str_split_i(rownames(repol_data), ":", i=2)),"condition")
repol_data <- cbind(repol_data, cond_info)
repol_data_summary <- aggregate(x = repol_data[,!(names(repol_data) %in% "condition")],
                                by = cond_info, FUN=mean) %>%
  column_to_rownames(var = "condition")
write.csv(repol_data_summary, glue("./data/PLSDA/repol_predictions_summary.csv"))

# create two empty grids to fill in
cytoA_grid <- data.frame(matrix(nrow = length(cytokines), ncol = length(cytokines)),
                         row.names = cytokines)
colnames(cytoA_grid) <- cytokines
cytoB_grid <- cytoA_grid
pred_by_cyto <- replicate(n=length(c(cytokines,"none")), expr = {cytoA_grid}, simplify=FALSE)
names(pred_by_cyto) <- c(cytokines, "none")

conditions <- unique(unlist(cond_info))

for (i in 1:length(conditions)){
  # pull cytokine information, then put mean regression value in each grid
  stim <- unlist(str_split(conditions[i], pattern='_'))
  
  cyto_A <- stim[1]
  cyto_B <- stim[2]

  cytoA_grid[cyto_A, cyto_B] <- repol_data_summary[conditions[i], cyto_A]
  cytoB_grid[cyto_A, cyto_B] <- repol_data_summary[conditions[i], cyto_B]
  
  for (j in names(pred_by_cyto)) {
    pred_by_cyto[[j]][cyto_A,cyto_B] <- repol_data_summary[conditions[i],
                                                           j]
  }
}

col_fun1 = colorRamp2(c(0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8), brewer.pal(9, "OrRd"))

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
              row_names_side = "left", na_col = "grey", column_names_rot = 0, column_names_centered = TRUE,
              heatmap_legend_param = list(title="predicted class\nscore",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
draw(ht, background = "transparent")
dev.off()

### plotting all cytokines
ht_list <- list()
cyto_colors[["none"]] <- "black" # for easier plotting
for (k in 1:length(pred_by_cyto)) {
  cyto_fun <- colorRamp2(c(0, 1), c("white",cyto_colors[[names(pred_by_cyto)[k]]]))
  ht_list[[k]] <- Heatmap(as.matrix(pred_by_cyto[[k]]), col = cyto_fun, rect_gp = gpar(col = "black", lwd=2.5),
                          cell_fun = function(j, i, x, y, width, height, fill) {
                            if (!is.na(pred_by_cyto[[k]][i,j])){
                              grid.text(sprintf("%.2f", pred_by_cyto[[k]][i, j]),
                                        unit.c(x), unit.c(y),
                                        gp = gpar(fontsize = 10, col="black", fontface="bold"))
                              }},
                          cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = TRUE,
                          show_row_names = if(k %in% c(1, 4, 7)){TRUE} else {FALSE}, 
                          show_column_names = if(k %in% c(4, 5, 6, 7)){TRUE} else {FALSE},
                          row_names_side = "left", column_names_rot = 20, column_names_centered = TRUE,
                          width = unit(6, "cm"), height = unit(6, "cm"),
                          na_col = "grey", column_title = glue("{names(pred_by_cyto)[k]} score"),
                          heatmap_legend_param = list(title=NULL,
                                                      labels_gp=gpar(fontsize=10),
                                                      legend_height=unit(3,'cm'),
                                                      legend_width=unit(1,'cm')))

    ht_list[[k]] <- grid.grabExpr(draw(ht_list[[k]]))
  }

pdf(file=glue("./fig/sfigs/PLSDA_allpredict.pdf"),
    width = 10, height = 6)
plot_grid(plotlist = ht_list[-7], rel_widths = c(1.2, 1, 1))
dev.off()
