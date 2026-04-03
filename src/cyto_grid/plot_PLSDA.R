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
cyto_names <- getNames()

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
cytoA_grid <- data.frame(matrix(nrow = length(names), ncol = length(names)),
                         row.names = names)
colnames(cytoA_grid) <- names
cytoB_grid <- cytoA_grid
pred_by_cyto <- replicate(n=dim(repol_data_summary)[2], expr = {cytoA_grid}, simplify=FALSE)
names(pred_by_cyto) <- colnames(repol_data_summary)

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
              row_labels = cyto_names[rownames(cytoA_grid)],
              column_labels = cyto_names[colnames(cytoA_grid)],
              column_title_side = "bottom", width = unit(10, "cm"), height = unit(10, "cm"),
              row_names_side = "left", na_col = "grey", column_names_rot = 0, column_names_centered = TRUE,
              heatmap_legend_param = list(title="predicted class\nscore",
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
                          row_labels = cyto_names[rownames(cytoA_grid)],
                          column_labels = cyto_names[colnames(cytoA_grid)],
                          na_col = "grey", column_title = glue("{cyto_names[names(pred_by_cyto)[k]]} score"),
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

### plotting top marker genes by rank
gene_df <- read.csv(file=gene_file)
names(gene_df)[1] <- "PLSDA_rank"
cyto_names_u <- getNamesasUnicode()

p <- list()
q <- list()
for (i in cytokines) {
  cyto_gene_df <- gene_df[gene_df$cytokine == i & gene_df$direction == "positive",]
  
  cyto_DEG_df <- read.csv(file=glue("./data/DE_results/241120_primeseq/none_{i}_vs_none_none_full.csv"))
  cyto_DEG_df$DEG_rank <- rank(-cyto_DEG_df$log2FoldChange)
  cyto_DEG_df <- cyto_DEG_df[cyto_DEG_df$X %in% cyto_gene_df$gene,]
  
  merged_df <- merge(cyto_gene_df[cyto_gene_df$PLSDA_rank < 200,],
                     cyto_DEG_df, by.x = "gene", by.y = "X")
  
  # correlation plot
  p[[i]] <- ggplot(merged_df, aes(x=coefficient*1000, y=log2FoldChange)) +
    geom_point(size = 2, col=cyto_colors[[i]]) +
    theme_classic() +
    #scale_x_continuous(labels = scales::label_scientific()) +
    labs(title = cyto_names[i], x = "PLSDA coefficient (1000x)")
  
  # venn diagram
  cyto_DEGs <- readtxt(file=glue("./data/DE_results/241120_primeseq/none_{i}_vs_none_none_up.txt"))
  plsda_genes <- cyto_gene_df$gene[cyto_gene_df$PLSDA_rank[1:length(cyto_DEGs) + 1]]
  venn_df <- list(cyto_DEGs, plsda_genes)
  names(venn_df) <- c(glue("{i}\nDEGs"), glue("{i}\nhigh coef"))
  
  q[[i]] <- plot(euler(venn_df), quantities=TRUE,
                 fill=list(fill=rep(cyto_colors[i],2),alpha=c(0.4, 0.2)),
                 edges=list(col=rep(cyto_colors[i],2), lwd=4))
}
pdf(file="./fig/sfigs/gene_coef_LFC_correlation.pdf", width=5, height=7)
do.call(grid.arrange, c(p, nrow=3))
dev.off()

pdf(file="./fig/sfigs/gene_coef_DE_venn.pdf", width=6, height=7)
do.call(grid.arrange, c(q, nrow=3))
dev.off()
