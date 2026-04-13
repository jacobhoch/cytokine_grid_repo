source("~/src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-p', '--predictions_file', type='character', nargs=1, help='PLSDA predictions')

args            <- parser$parse_args()
pred_file       <- args$p

cols <- getInfColors()

# collect PLS-DA values
repol_data <- read.csv(file=pred_file, row.names=1)

# split by condition and combine to create summary table
cond_info <- setNames(as.data.frame(str_split_i(rownames(repol_data), ":", i=2)),"condition")
repol_data <- cbind(repol_data, cond_info)
repol_data_summary <- aggregate(x = repol_data[,!(names(repol_data) %in% "condition")],
                                by = cond_info, FUN=mean) %>%
  column_to_rownames(var = "condition")
write.csv(repol_data_summary, glue("~/data/PLSDA/250201_TBinfection_pred_summary.csv"))

names <- unique(unlist(strsplit(rownames(repol_data_summary),"_")))
IFNb_grid <- data.frame(matrix(nrow = 3, ncol = 2), row.names = c("none","WT","EccCa1.Tn"))
colnames(IFNb_grid) <- c("none","IL4")
IL4_grid <- IFNb_grid
pred_by_cyto <- replicate(n=dim(repol_data_summary)[2], expr = {IFNb_grid}, simplify=FALSE)
names(pred_by_cyto) <- colnames(repol_data_summary)

conditions <- unique(unlist(cond_info))
conditions <- conditions[!grepl("IFNb",conditions)]
#conditions <- conditions[grepl("none_IFNb",conditions)]

for (i in 1:length(conditions)){
  # pull cytokine information, then put mean regression value in each grid
  stim <- unlist(str_split(conditions[i], pattern='_'))
  
  stim1 <- stim[1]
  stim2 <- stim[2]
  
  IFNb_grid[stim1, stim2] <- repol_data_summary[conditions[i], "IFNb"]
  IL4_grid[stim1, stim2] <- repol_data_summary[conditions[i], "IL4"]
  
  for (j in names(pred_by_cyto)) {
    pred_by_cyto[[j]][stim1,stim2] <- repol_data_summary[conditions[i],
                                                       j]
  }
}

col_fun1 = colorRamp2(c(0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8), brewer.pal(9, "OrRd"))
test <- repol_data_summary[!grepl("IFNb",rownames(repol_data_summary)), colnames(repol_data_summary) %in% c("IFNb","IFNg","IL4","none")]

pdf(file = "~/fig/TBinfection/PLSDA_scores.pdf")
ht <- Heatmap(test, col=col_fun1, rect_gp = gpar(col = "black", lwd=2.5),
              cell_fun = function(j, i, x, y, width, height, fill) {
                  grid.text(sprintf("%.2f", test[i, j]),
                            unit.c(x), unit.c(y),
                            gp = gpar(fontsize = 13, col="black", fontface = "bold"))
                  },
              cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = TRUE,
              row_title = "condition", column_title = "class",
              column_title_side = "bottom", width = unit(6, "cm"), height = unit(9, "cm"),
              row_names_side = "left", na_col = "grey", column_names_rot = 0, column_names_centered = TRUE,
              heatmap_legend_param = list(title="predicted class\nscore",
                                          title_gp=gpar(fontsize=12),
                                          labels_gp=gpar(fontsize=10),
                                          legend_height=unit(3,'cm'),
                                          legend_width=unit(1,'cm')))
draw(ht)
dev.off()

pdf(file = "~/fig/TBinfection/PLSDA_scores.pdf")
ht <- Heatmap(as.matrix(IFNb_grid), col=col_fun1, rect_gp = gpar(col = "black", lwd=2.5),
              cell_fun = function(j, i, x, y, width, height, fill) {
                # lower triangle
                grid.polygon(x = unit.c(x + width/2.05, x + width/2.05, x - width/2.05),
                             y = unit.c(y - height/2.05, y + height/2.05, y - height/2.05),
                             gp = gpar(fill = col_fun1(IL4_grid[i, j]), col = NA))
                # Upper triangle
                grid.polygon(x = unit.c(x - width/2.05, x + width/2.05, x - width/2.05),
                             y = unit.c(y + height/2.05, y + height/2.05, y - height/2.05),
                             gp = gpar(fill = col_fun1(IFNb_grid[i, j]), col = NA))
                grid.text(sprintf("%.2f", IFNb_grid[i, j]),
                            unit.c(x - width/6), unit.c(y + height/4),
                            gp = gpar(fontsize = 13, col="black", fontface = "plain"))
                grid.text(sprintf("%.2f", IL4_grid[i, j]),
                            unit.c(x + width/6), unit.c(y - height/4),
                            gp = gpar(fontsize = 13, col="black", fontface = "bold"))
                },
              cluster_rows = FALSE, cluster_columns = FALSE, show_heatmap_legend = TRUE,
              row_title = "infection (day 1)", column_title = "cytokine (day 2)",
              column_title_side = "bottom", width = unit(4, "cm"), height = unit(6, "cm"),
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
                          width = unit(2, "cm"), height = unit(3, "cm"),
                          na_col = "grey", column_title = glue("{name} score"),
                          heatmap_legend_param = list(title=NULL,
                                                      labels_gp=gpar(fontsize=10),
                                                      legend_height=unit(3,'cm'),
                                                      legend_width=unit(1,'cm')))
  
  ht_list[[k]] <- grid.grabExpr(draw(ht_list[[k]]))
}

pdf(file=glue("~/fig/sfigs/PLSDA_TBinfect_allpredict.pdf"),
    width = 7, height = 5.5)
plot_grid(plotlist = ht_list[c(1, 2, 5, 7)])
plot_grid(plotlist = ht_list)
dev.off()
