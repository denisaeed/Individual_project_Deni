# Individual_project_Deni
R Script and data used during project course individual assignment where RNA seq data from mock and RSV treated samples where analyzed.

## Data processing in galaxy
Raw sequencing data was downloaded and then imported to galaxy
-FastQC generated quality reports for seqencing reads
-fastp trimmed the sequencing reads
- MultiQC summarize fastp results
- HISAT2 read alignment against human reference genome (hg38)
- FeatureCounts was used to count the number of reads assigned to each gene based on alignment results
- Data export of featurecounts ouput into R

 ## Downstream analysis in R
  The feuturecounts output files were imported into R for downstream analysis. Following steps were performed:

- Data import and formatting: count tables from the six samples were merged into one count matrix. Metadata table was created to identify the mock and RSV treated samples

- Normalization: raw reads counts were normalized using Counts Per Million (CPM). Normalized values were then log2 tranformed to make data suitable for downstream analysis

- Statistical analysis: two sided t-test was performed for each gene to compare gene expresssion between mock and RSV-treated groups

- Multiple testing correction: The Benjamini Hochberg method was used to adjust the P values

- Differential expression analysis:Log2 fold change (LOG2FC) was calculated to measure differences in gene expression between the RSV treated and mock smaples. Genes with adjusted P value below 0.05 were statistically significant

- Pathway analysis: KEGG pathway enrichment analysis was used to find out which biological processes or pathways that were linked to the genes that showed significant changes in expresii (between mock and rsv treated samples)

  ## Biological question

How does RSV treatment affect gene expression in cells?

The aim of this analysis was to identify differentially expressed genes between mock and RSV-treated samples and investigate which biological pathways may be associated with these changes.


## Visualization and interpretation of the results
- Histogram of p-values: The histogram shows the distribution of p-values from the statistical tests performed on all analyzed genes. It provides an overview of the statistical results and helps identify whether many genes show evidence of differences between the two groups. Low p-values indicate stronger statistical evidence for differences in gene expression, but do not necessarily mean that the differences are biologically important.

- Heatmap: The heatmap displays the expression patterns of the 20 genes with the highest positive log2 fold change across all six samples. The colors represent relative gene expression levels after column scaling. The heatmap shows differences in expression patterns between the mock and treated samples. The higher expression of these selected genes in the treated group is consistent with the positive log2 fold changes found in the statistical analysis.

- Volcano plot: The volcano plot shows the relationship between log2 fold change and adjusted p-values for all analyzed genes. The analysis identified 39 significantly upregulated genes and 11 significantly downregulated genes, using an adjusted p-value below 0.05 and an absolute log2 fold change above 1. This indicates that treatment was associated with changes in the expression of several genes. Upregulated genes had higher expression in the treated samples, while downregulated genes had lower expression compared with the mock samples.

- Scatter plot: The scatter plot compares the mean gene expression in the mock samples with the mean expression in the treated samples for the 10 most upregulated and 10 most downregulated genes. Genes further from the diagonal line show larger differences in expression between the groups.The plot makes it easier to identify genes with strong expression changes and supports the results from the differential expression analysis.

- Boxplots: The boxplots show the expression levels of six selected genes across the mock and treated samples. The genes are CPLX2, GBP4, HR, OASL, RSAD2 and TJP3.
The plots show differences in expression between the two groups. The adjusted p-values indicate statistically significant differences for these selected genes. For example, OASL and RSAD2 show higher expression in the treated samples. This may indicate that these genes are involved in a biological response to the treatment.

- KEGG pathway dot plot: The KEGG dot plot shows the enriched pathways identified in the pathway analysis. The analysis identified pathways such as Influenza A, Human papillomavirus infection and Hepatitis C. These pathway names do not mean that the samples were infected with these viruses. Instead, the pathways may contain genes involved in shared cellular processes or immune responses. The results suggest that some of the genes affected by the treatment are also involved in biological processes represented in these pathways.

- PCA plot: The PCA plot shows the distribution of the six samples based on their overall gene expression profiles. The first principal component (PC1) explains 77.96% of the variation, while the second principal component (PC2) explains 18.26%. Together, they explain 96.22% of the total variation. The PCA plot helps visualize similarities and differences between the samples and can show whether the mock and treated groups have different overall gene expression profiles.
  
  



