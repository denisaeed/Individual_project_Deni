# Individual_project_Deni
R Script and data used during project course individual assignment where RNA seq data from mock and RSV treated samples where analyzed.

Data processing in galaxy

Raw sequencing data was downloaded and then imported to galaxy
-FastQC generated quality reports for seqencing reads
-fastp trimmed the sequencing reads
- MultiQC summarize fastp results
- HISAT2 read alignment against human reference genome (hg38)
- FeatureCounts
- Data export of featurecounts ouput into R




