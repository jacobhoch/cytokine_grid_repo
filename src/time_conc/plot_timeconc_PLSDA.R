source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-p', '--predictions_file', type='character', nargs=1, help='PLSDA predictions')
parser$add_argument('-g', '--genes_file', type='character', nargs=1, help='genes by PLSDA loadings')

args            <- parser$parse_args()
pred_file       <- args$p
gene_file       <- args$g

cytokines <- getCytokines()
cyto_colors <- getCytoColors()
cyto_names <- getNamesasUnicode()

# collect PLS-DA values
repol_data <- read.csv(file=pred_file, row.names=1)

# split by condition and combine to create summary table
cond_info <- setNames(as.data.frame(str_split_i(rownames(repol_data), ":", i=2)),"condition")
repol_data <- cbind(repol_data, cond_info)
repol_data_summary <- aggregate(x = repol_data[,!(names(repol_data) %in% "condition")],
                                by = cond_info, FUN=mean) %>%
  column_to_rownames(var = "condition")
write.csv(repol_data_summary, glue("./data/PLSDA/repol_predictions_summary.csv"))

# create two empty grids to fill in
names <- unique(unlist(strsplit(rownames(repol_data_summary),"_")))
cytoA_grid <- data.frame(matrix(nrow = 3, ncol = 3), row.names = c("1","6","24"))
colnames(cytoA_grid) <- c("H","M","L")
cytoB_grid <- cytoA_grid
pred_by_cyto <- replicate(n=dim(repol_data_summary)[2], expr = {cytoA_grid}, simplify=FALSE)
names(pred_by_cyto) <- colnames(repol_data_summary)

conditions <- unique(unlist(cond_info))
#conditions <- conditions[!grepl("IFNg",conditions) & grepl("IL4",conditions)]
conditions <- conditions[grepl("none_IFNb",conditions)]

for (i in 1:length(conditions)){
  # pull cytokine information, then put mean regression value in each grid
  stim <- unlist(str_split(conditions[i], pattern='_'))[2]
  
  conc <- str_split_i(stim, "\\.", 2)
  time <- str_split_i(stim, "\\.", 3)
  print(glue("conc: {conc}, time: {time}\n"))

  cytoA_grid[time, conc] <- repol_data_summary[conditions[i], "IFNb.H.24"]
  cytoB_grid[time, conc] <- repol_data_summary[conditions[i], "IL4"]

  for (j in names(pred_by_cyto)) {
    pred_by_cyto[[j]][time,conc] <- repol_data_summary[conditions[i],
                                                           j]
  }
}

col_fun1 = colorRamp2(c(0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8), brewer.pal(9, "OrRd"))

pdf(file=glue("./fig/time_conc/PLSDA_predict_grid.pdf"),
    width = 7, height = 5)
ht <- Heatmap(as.matrix(cytoA_grid), col=col_fun1, rect_gp = gpar(col = "black", lwd=2.5),
              cell_fun = function(j, i, x, y, width, height, fill) {
                # lower triangle
                grid.polygon(x = unit.c(x + width/2.05, x + width/2.05, x - width/2.05),
                             y = unit.c(y - height/2.05, y + height/2.05, y - height/2.05),
                             gp = gpar(fill = col_fun1(cytoB_grid[i, j]), col = NA))
                # Upper triangle
                grid.polygon(x = unit.c(x - width/2.05, x + width/2.05, x - width/2.05),
                             y = unit.c(y + height/2.05, y + height/2.05, y - height/2.05),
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
              row_title = "time (hrs)", column_title = "concentration",
              column_title_side = "bottom", width = unit(6, "cm"), height = unit(6, "cm"),
              row_names_side = "left", na_col = "grey", column_names_rot = 0, column_names_centered = TRUE,
              heatmap_legend_param = list(title="predicted class\nscore",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
lgd = Legend(labels = c("IFNb","","","    IL4"),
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
     legend_gap = unit(10, "mm"))
dev.off()

### plotting all cytokines
ht_list <- list()
cyto_colors[["none"]] <- "black" # for easier plotting
for (k in 1:length(pred_by_cyto)) {
  name <- sub("\\..*","",names(pred_by_cyto))[k]
  cyto_fun <- colorRamp2(c(0, 1), c("white",cyto_colors[[name]]))
  ht_list[[k]] <- Heatmap(as.matrix(pred_by_cyto[[k]]), col = cyto_fun, rect_gp = gpar(col = "black", lwd=2.5),
                          cell_fun = function(j, i, x, y, width, height, fill) {
                            if (!is.na(pred_by_cyto[[k]][i,j])){
                              grid.text(sprintf("%.2f", pred_by_cyto[[k]][i, j]),
                                        unit.c(x), unit.c(y),
                                        gp = gpar(fontsize = 10, col="black", fontface="bold"))
                            }},
                          cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = TRUE,
                          show_row_names = TRUE, show_column_names = TRUE,
                          row_names_side = "left", column_names_rot = 0, column_names_centered = TRUE,
                          width = unit(4, "cm"), height = unit(4, "cm"),
                          na_col = "grey", column_title = glue("{cyto_names[name]} score"),
                          heatmap_legend_param = list(title=NULL,
                                                      labels_gp=gpar(fontsize=10),
                                                      legend_height=unit(3,'cm'),
                                                      legend_width=unit(1,'cm')))
  
  ht_list[[k]] <- grid.grabExpr(draw(ht_list[[k]]))
}

pdf(file=glue("~/fig/sfigs/PLSDA_timeconc_allpredict.pdf"),
    width = 5, height =6)
plot_grid(plotlist = ht_list)
dev.off()
