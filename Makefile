GRID1_STEM=241120_primeseq
GRID2_STEM=240722_primeseq
TB_STEM=250201_TBinfection
ATAC_STEM=240501_atacseq

ALL_STEMS = $(GRID1_STEM) $(GRID2_STEM) $(TB_STEM)

GRID1_INPUTS := $(foreach n, data/raw_counts/$(GRID1_STEM)/*.rds, $n)
GRID1_CSVS := $(foreach n, data/raw_counts/$(GRID1_STEM)/*.csv, $n)

GRID2_INPUTS := $(foreach n, data/raw_counts/$(GRID2_STEM)/*.rds, $n)
GRID2_CSVS := $(foreach n, data/raw_counts/$(GRID2_STEM)/*.csv, $n)

TB_INPUTS := $(foreach n, data/raw_counts/$(TB_STEM)/*.rds, $n)
TB_CSVS := $(foreach n, data/raw_counts/$(TB_STEM)/*.csv, $n)

### COMBINE ZUMIS OUTPUTS ###
data/raw_dds/$(GRID1_STEM).Rds: src/proc/loadData.R $(GRID1_INPUTS) $(GRID1_CSVS)
	Rscript $< -i $(GRID1_INPUTS) -m $(GRID1_CSVS) -s $(GRID1_STEM) -d Donor Stim 

data/raw_dds/$(GRID2_STEM).Rds: src/proc/loadData.R $(GRID2_INPUTS) $(GRID2_CSVS)
	Rscript $< -i $(GRID2_INPUTS) -m $(GRID2_CSVS) -s $(GRID2_STEM) -d Donor Stim

data/raw_dds/$(TB_STEM).Rds: src/proc/loadData.R $(TB_INPUTS) $(TB_CSVS)
	Rscript $< -i $(TB_INPUTS) -m $(TB_CSVS) -s $(TB_STEM) -d Donor Stim

raw := $(foreach n, $(ALL_STEMS), $(addprefix data/raw_dds/, $(addprefix $n, .Rds)))
raw_dds: $(raw)

### RUN QC AND COLLAPSE TECHNICAL REPLICATES ###
data/clean_dds/241120_primeseq.Rds: src/proc/runQC.R data/raw_dds/241120_primeseq.Rds data/241120_primeseq_remove.txt
	Rscript $< -i $(word 2, $^) -r $(word 3, $^)

data/clean_dds/240722_primeseq.Rds: src/proc/runQC.R data/raw_dds/240722_primeseq.Rds data/240722_primeseq_remove.txt
	Rscript $< -i $(word 2, $^) -r $(word 3, $^) #sample I messed up

data/clean_dds/250201_TBinfection.Rds: src/proc/runQC.R data/raw_dds/250201_TBinfection.Rds data/250201_TBinfection_remove.txt
	Rscript $< -i $(word 2, $^) -r $(word 3, $^)

clean := $(foreach n, $(ALL_STEMS), $(addprefix data/clean_dds/, $(addprefix $n, .Rds)))
clean_dds: $(clean)

data/normalized_counts/$(GRID1_STEM): data/clean_dds/$(GRID1_STEM).Rds
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

data/normalized_counts/$(GRID2_STEM): data/clean_dds/$(GRID2_STEM).Rds
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

data/normalized_counts/$(TB_STEM): data/clean_dds/$(TB_STEM).Rds
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

counts := $(foreach n, $(ALL_STEMS), $(addprefix data/normalized_counts/, $(addprefix $n, .csv)))
normalized_counts: $(counts)

### RUN DESEQ2 AND GENERATE DEG LISTS ###
data/DE_results/%_list.Rds: src/proc/runDE.R data/clean_dds/%.Rds data/comparisons/comparisons_%.txt
	Rscript $< -i $(word 2, $^) -c $(word 3, $^)

grid1_de := $(foreach n, $(shell cat data/comparisons/comparisons_$(GRID1_STEM).txt), $(addprefix data/DE_results/$(GRID1_STEM)/, $(addsuffix _full.csv, $n)))
grid2_de := $(foreach n, $(shell cat data/comparisons/comparisons_$(GRID2_STEM).txt), $(addprefix data/DE_results/$(GRID2_STEM)/, $(addsuffix _full.csv, $n)))
tb_de := $(foreach n, $(shell cat data/comparisons/comparisons_$(TB_STEM).txt), $(addprefix data/DE_results/$(TB_STEM)/, $(addsuffix _full.csv, $n)))
DE_tables: $(grid1_de) $(grid2_de) $(tb_de)

DE := $(foreach n, $(ALL_STEMS), $(addprefix data/DE_results/, $(addprefix $n, _list.Rds)))
DE_dds: $(DE)

### FIGURES 1 & 2 CYTO GRID ###
fig/cytokine_grid/correlation_heatmap.pdf: src/cyto_grid/grid_correlation.R data/DE_results/$(GRID1_STEM)_list.Rds
	Rscript $< -d $(word 2, $^)

fig/cytokine_grid/heatmap_IL4_DEGs_wIFNb.pdf: src/cyto_grid/IL4_DEGs_heatmap.R data/DE_results/$(GRID1_STEM)_list.Rds  $(grid1_de)
	Rscript $< -f $(GRID1_STEM)

fig/cytokine_grid/indep_DEG_grid.pdf: src/cyto_grid/generateDEGgrid.R $(grid1_de)
	Rscript $< -f $(GRID1_STEM)

fig/cytokine_grid/grid_PCA.pdf: src/cyto_grid/grid_PCA.R data/DE_results/$(GRID1_STEM)_list.Rds
	Rscript $< -d $(word 2, $^)

# finding list of common genes across normalized counts so PLS-DA can be applied
data/PLSDA/model_genes.txt: $(counts)
	awk -F',' 'FNR==1{next} !seen[FILENAME,$$1]++{count[$$1]++} END{for (k in count) if (count[k]==ARGC-1) {gsub(/"/, "", k); print k}}' $^ | sort > $@

data/PLSDA/plsda_model.joblib: src/cyto_grid/PLSDA_train.py data/PLSDA/model_genes.txt
	python3 $< -f data/normalized_counts/$(GRID1_STEM).csv -g $(word 2, $^)

data/PLSDA/top_marker_genes_per_cyto.csv: data/PLSDA/plsda_model.joblib
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

data/PLSDA/$(GRID1_STEM)_pred.csv: src/cyto_grid/PLSDA_predict.py data/PLSDA/plsda_model.joblib
	python3 $< -f $(GRID1_STEM) -g data/PLSDA/model_genes.txt -m $(word 2, $^)

fig/cytokine_grid/PLSDA_predict_grid.pdf: src/cyto_grid/plot_PLSDA.R data/PLSDA/$(GRID1_STEM)_pred.csv data/PLSDA/top_marker_genes_per_cyto.csv
	Rscript $< -p $(word 2, $^) -g $(word 3, $^)

data/PLSDA/repol_predictions_summary.csv: fig/cytokine_grid/PLSDA_predict_grid.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

fig/cytokine_grid/gene_coef_DE_venn.pdf: fig/cytokine_grid/PLSDA_predict_grid.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

fig1: fig/cytokine_grid/correlation_heatmap.pdf fig/cytokine_grid/heatmap_IL4_DEGs_wIFNb.pdf fig/cytokine_grid/indep_DEG_grid.pdf

fig2: fig/cytokine_grid/grid_PCA.pdf fig/cytokine_grid/PLSDA_predict_grid.pdf fig/cytokine_grid/gene_coef_DE_venn.pdf

### FIGURE 3 TIME CONCENTRATION ###

fig/time_conc/IFNb_high_DEGs_clustering.pdf: src/time_conc/timecourse_clustering.R data/DE_results/$(GRID2_STEM)_list.Rds $(grid2_de)
	Rscript $< -f $(GRID2_STEM)

fig/time_conc/IL4_DEGs_IFNb_conds.pdf: src/time_conc/timeconc_heatmap.R data/DE_results/$(GRID2_STEM)_list.Rds $(grid2_de)
	Rscript $< -f $(GRID2_STEM)

fig3: fig/time_conc/IFNb_high_DEGs_clustering.pdf fig/time_conc/IL4_DEGs_IFNb_conds.pdf

### FIGURE 5 TB INFECTION ###

fig/TBinfection/IL4_DEGs_heatmap.pdf: src/tb_infect/TBinfection_DEGclustering.R data/DE_results/$(TB_STEM)_list.Rds $(tb_de)
	Rscript $< -f $(TB_STEM)

fig/TBinfection/IFNb_DEG_venn.pdf: src/tb_infect/venns.R $(tb_de)
	Rscript $< -f $(TB_STEM) -u $(GRID1_STEM)

fig5: fig/TBinfection/IL4_DEGs_heatmap.pdf fig/TBinfection/IFNb_DEG_venn.pdf


fig: fig1 fig2 fig3 fig5

### SUPPLEMENTARY FIGURES ###

fig/sfigs/waffle_IFNb_IL4.pdf: src/sfigs/waffle_plot.R $(grid1_de)
	Rscript $< -f $(GRID1_STEM) -a "IFNb" -b "IL4"

fig/sfigs/emergent_DEG_grid.pdf: fig/cytokine_grid/indep_DEG_grid.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

fig/sfigs/cluster_by_cytokine_DEGs.pdf: src/sfigs/heatmap_clustering.R data/DE_results/$(GRID1_STEM)_list.Rds $(grid1_de)
	Rscript $< -s $(GRID1_STEM)


fig/sfigs/grid_PCA_w_violins.pdf: fig/cytokine_grid/grid_PCA.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

fig/sfigs/PLSDA_allpredict.pdf: fig/cytokine_grid/PLSDA_predict_grid.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

fig/sfigs/gene_coef_LFC_correlation.pdf: fig/cytokine_grid/PLSDA_predict_grid.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

fig/sfigs/ATAC_UMAP.pdf: src/sfigs/atac_QC_UMAP.R data/$(ATAC_STEM)/filtered_peak_bc_matrix.h5 data/$(ATAC_STEM)/singlecell.csv data/$(ATAC_STEM)/fragments.tsv.gz data/$(ATAC_STEM)/fragments.tsv.gz.tbi
	Rscript $< -f $(ATAC_STEM)

fig/sifgs/ATAC_corr.pdf: src/sfigs/atac_TFcorr.R data/$(ATAC_STEM)/chromVar_fragment_counts.Rds
	Rscript $< -f $(ATAC_STEM)

data/PLSDA/$(TB_STEM)_pred.csv: src/cyto_grid/PLSDA_predict.py data/PLSDA/plsda_model.joblib
	python3 $< -f $(TB_STEM) -g data/PLSDA/model_genes.txt -m $(word 2, $^)

fig/sfigs/PLSDA_TBinfect_allpredict.pdf: src/tb_infect/PLSDA_TBinfect.R data/PLSDA/250201_TBinfection_pred.csv
	Rscript $< -p $(word 2, $^)

fig/sfigs/IL4_DEG_venn.pdf: fig/TBinfection/IFNb_DEG_venn.pdf
	@if test -f $@; then :; else\
		rm -f $<; \
		make $<; \
	fi

sfigs: fig/sfigs/waffle_IFNb_IL4.pdf fig/sfigs/emergent_DEG_grid.pdf fig/sfigs/cluster_by_cytokine_DEGs.pdf fig/sfigs/grid_PCA_w_violins.pdf fig/sfigs/PLSDA_allpredict.pdf fig/sfigs/gene_coef_LFC_correlation.pdf fig/sfigs/ATAC_UMAP.pdf fig/sifgs/ATAC_corr.pdf fig/sfigs/PLSDA_TBinfect_allpredict.pdf fig/sfigs/IL4_DEG_venn.pdf

### MISC ####

# truth tables
fig/241120_primeseq_truthtable: src/sfigs/DEGtruthtables.R data/DE_results/241120_primeseq/*_full.csv
	Rscript $< -s "241120_primeseq" -a "IFNb" -b "IL4"
