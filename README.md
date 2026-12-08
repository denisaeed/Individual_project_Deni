# Individual_project_Deni
R Script and data used during project course individual assignment where RNA seq data from mock and RSV treated samples where analyzed.

Data processing in galaxy

Raw sequencing data was downloaded and then imported to galaxy
-FastQC generated quality reports for seqencing reads
-fastp trimmed the sequencing reads
- MultiQC summarize fastp results
- HISAT2 read alignment against human reference genome (hg38)
- FeatureCounts was used to count the number of reads assigned to each gene based on alignment results
- Data export of featurecounts ouput into R

  Downstream analysis in R
  The feuturecounts output files were imported into R for downstream analysis. Following steps were performed:

- Data import and formatting: count tables from the six samples were merged into one count matrix. Metadata table was created to identify the mock and RSV treated samples

- Normalization: raw reads counts were normalized using Counts Per Million (CPM). Normalized values were then log2 tranformed to make data suitable for downstream analysis

- Statistical analysis: two sided t-test was performed for each gene to compare gene expresssion between mock and RSV-treated groups

- Multiple testing correction: The Benjamini Hochberg method was used to adjust the P values

- Differential expression analysis:Log2 fold change (LOG2FC) was calculated to measure differences in gene expression between the RSV treated and mock smaples. Genes with adjusted P value below 0.5 were statistically significant

- Pathway analysis: KEGG pathway enrichment analysis was performed using significantly differantiallu expressed genes to identify biological pathways associated with gene expression changes--

  Visualtization of results

  -Heatmap: displays the gene expression patterns of selected differentially expressed genes across all six samples. Heatmaps visualiizes the similarities and differences in gene expression between the mock and RSV-treated groups

  -Volcano plot: Shows the relationship between log2 fold change and adjusted p values for all analyzed genes. It was chosen to vizuialize and identify genes --

  -Scatter plot: Compares the mean gene expression in mock samples with the mean gene expression in RSV trated samples for the top 10 upregulated and top 10 downregulated genes. This plot was chosen to highlight genes with the largest differences between the groups

  - KEGG dot plot: displays the enriched KEGG pathways identified in the pathway analysis. it was chosen to summarize the enriched pathways and show their gene ratios and adjusted p-values
 
  - PCA plot: shows the distrubution of the six samples based on their overall gene expression profiles. PCA was chosen to explore similarities and differences between samples and asses if the two treatment groups cluster separately

  
  



