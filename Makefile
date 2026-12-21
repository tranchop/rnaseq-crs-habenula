# Refaz toda a análise e o relatório. Requer o ambiente descrito em environment.yml.
all: report.md

results/de_CRS_vs_BT.csv: data/GSE330109_processed_raw_count.txt.gz scripts/01_qc_pca.py scripts/02_deseq.py
	cd scripts && python 01_qc_pca.py && python 02_deseq.py

results/de_CRS_vs_BT_annotated.csv: results/de_CRS_vs_BT.csv scripts/03_annotate_plots_enrich.R
	cd scripts && Rscript 03_annotate_plots_enrich.R

report.md: report.Rmd results/de_CRS_vs_BT_annotated.csv
	Rscript -e 'rmarkdown::render("report.Rmd")'
