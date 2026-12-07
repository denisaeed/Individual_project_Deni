setwd("C:/Users/denis/OneDrive/Dokument/bioinformatik_project/bioinformatics_project_individual")

library("plotly")
library("knitr")
library("stringr")
library("RColorBrewer")
library(dplyr)
library(purrr)
library(ggplot2)

#Important data into R
#Skapa lista på datan som ska importeras
data <- list.files(pattern = ".tabular")

#importera datan från min mapp/lista
rawdata <- data %>%
  str_remove(".tabular")

for(i in 1:length(rawdata)) {
  df <- read.delim(data[i])
  assign(rawdata[i], df)
}

#Merga de 6 olika filerna från listan till en egen df som heter count_table
count_table <- list(SRR11517750, SRR11517751, SRR11517752,
                    SRR11517753, SRR11517754, SRR11517755) %>%
  reduce(full_join, by = "Geneid")

#Importera annoterings datan som heter geneIDmock
geneIDmock <- read.table("geneIDmock.tabular", header = FALSE, sep = "\t")

#Titta på taballerna och se 
View(count_table)
> View(df)
> View(count_table)
> head(count_table)

#Slå ihop count-tabellen med genannoteringen
counts_updated <- merge(count_table, geneIDmock,
                        by.x = "Geneid",
                        by.y = "ENTREZID")
dim(counts_updated)
[1] 28395     8
# 28395 rader vilket är gener, 8 kolumner an med Geneid och 1 kolumn med symbol, 6 count kolumner

#Kontrollera om det finns några saknade värden (NA) i tabellen
table(is.na(counts_updated))
FALSE   TRUE 
226543    617 
#FALSE = 226543 antal celler som innehåller ett värde och inte är NA.
#True=617 antal celler som innehåller saknade
# Ta bort rader som innehåller saknade värden (NA)
counts_updated <- na.omit(counts_updated)

#Kontrollera att det inte finns några saknade värden kvar
table(is.na(counts_updated))

#Kontrollera antal rader och kolumner
dim(counts_updated)

#Använd gensymbolerna som radnamn
rownames(counts_updated) <- counts_updated$SYMBOL

#Ta bort kolumnen med gensymboler från tabellen
counts_updated$SYMBOL <- NULL

#Kontrollera att det fungerade
View(counts_updated)
head(counts_updated)
dim(counts_updated)

#Ta bort sjunde kolumnen Geneid
md <- data.frame(colnames(counts_updated))

#CREATING A METADATAFILE

#Skapa en tabell med provnamnen från count-tabellen
md <- data.frame(colnames(counts_updated)[-1])

#Byt namn på kolumnen till SampleID
colnames(md) <- "SampleID"
 
#Ange vilka prover som tillhör mock respektive treated
md$Group <- rep(c("mock", "treated"), times = c(3, 3))
 
#Kontrollera metadatafilen
> View(md)
> md
SampleID   Group
1 SRR11517750    mock
2 SRR11517751    mock
3 SRR11517752    mock
4 SRR11517753 treated
5 SRR11517754 treated
6 SRR11517755 treated
# Ange Group som en faktor
metadata$Group <- factor(metadata$Group,
                         levels = c("mock", "treated"))
#Skapa en metadatafil i R

#Hämta provnamnen från count-tabellen
metadata <- data.frame(colnames(counts_updated)[-1])

#Byt namn på kolumnen till SampleID
colnames(metadata) <- "SampleID"

#Ange vilka prover som tillhör mock respektive treated
  metadata$Group <- rep(c("mock", "treated"), times = c(3, 3))

#Ange provtyp
metadata$Sampletype <- "A595-ACE2"

#Ange organism
metadata$Organism <- rep("Homo sapiens", times = 6)

#Ange vilken behandling proverna har fått
metadata$Treatment <- rep(c("Mock", "SARS-Cov-2"), times = c(3, 3))
 
#Ange virusstam
metadata$Strain <- rep(c("NA", "USA-WA1/2020"), times = c(3, 3))

#Ange multiplicity of infection (MOI)
metadata$MOI <- rep(c("0", "0.2"), times = c(3, 3))
 
#Ange tidpunkten för provtagning
metadata$Time <- "24 hrs"

#Ange sekvenseringsinstrument
metadata$instrument <- rep("NextSeq500", times = 6)

#Ange Group som en faktor
metadata$Group <- factor(metadata$Group,
                             +                          levels = c("mock", "treated"))
#Visa metadatafilen
View(metadata)

#Kontrollera metadata
metadata
SampleID   Group Sampletype     Organism  Treatment       Strain MOI
1 SRR11517750    mock  A595-ACE2 Homo sapiens       Mock           NA   0
2 SRR11517751    mock  A595-ACE2 Homo sapiens       Mock           NA   0
3 SRR11517752    mock  A595-ACE2 Homo sapiens       Mock           NA   0
4 SRR11517753 treated  A595-ACE2 Homo sapiens SARS-Cov-2 USA-WA1/2020 0.2
5 SRR11517754 treated  A595-ACE2 Homo sapiens SARS-Cov-2 USA-WA1/2020 0.2
6 SRR11517755 treated  A595-ACE2 Homo sapiens SARS-Cov-2 USA-WA1/2020 0.2
Time instrument
1 24 hrs NextSeq500
2 24 hrs NextSeq500
3 24 hrs NextSeq500
4 24 hrs NextSeq500
5 24 hrs NextSeq500
6 24 hrs NextSeq500

#Spara metadata som en CSV-fil
write.csv(metadata, "metadata.csv", row.names = FALSE)

#NORMALISATION

#Skapa en count-tabell med endast provens counts
count_table <- counts_updated[, -1]

#Kontrollera tabellen
head(count_table)
dim(count_table)

#Beräkna sekvenseringsdjup för varje prov
sequencing_depth <- colSums(count_table)

#Visa sekvenseringsdjupet
sequencing_depth

#Skapa en kopia av count-tabellen
count_subset_CPM <- count_table

#Normalisera counts till CPM
for (n in 1:ncol(count_table)) {
  count_subset_CPM[, n] <- 1e6 * count_table[, n] / sequencing_depth[n]
}
#Kolla resultatet
head(count_subset_CPM)

#Log-transformera CPM-värdena
count_subset_logCPM <- log2(count_subset_CPM + 1)

#Kolla resultat
head(count_subset_logCPM)

#Ta bort gener som har noll counts i samtliga prover
count_subset_logCPM_clean <- count_subset_logCPM[
  rowSums(count_subset_logCPM != 0) > 0, ]

#Kolla hur många gener som är kvar
dim(count_subset_logCPM_clean)

#STATISTICAL TEST

#T-test for statistisk jämförelse mellan grupper (mock och treated)
#skapa tom data matrix som ska lagra P-värden 
pvalue <- matrix(rep(0, nrow(count_subset_logCPM_clean)))

#Gör ett t test för varje gen
for (i in 1:nrow(count_subset_logCPM_clean)){
  pvalue[i] <- t.test(count_subset_logCPM_clean[i,1:3],
                      count_subset_logCPM_clean[i,4:6],
                      alternative = "two.sided")$p.value
}

#Gör om p värdena till en data frame
pvalue <- as.data.frame(pvalue)

#Ange gen-namnen som radnamn
rownames(pvalue) <- rownames(count_subset_logCPM_clean)

#Namnge kolumnen med p-värden
colnames(pvalue) <- "pvalue"

#Räkna antalet gener med p-värde under 0.05
sum(pvalue < 0.05)

# Rita ett histogram över alla p-värden
# Rita ett histogram över alla p-värden
pvalue %>%
  ggplot(mapping = aes(x=pvalue))+
  geom_histogram(binwidth = 0.05, color="black", fill="blue")+
  theme_bw()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

#Rita ett histogram över endast signifikanta p-värden
pvalue %>%
  filter(pvalue < 0.05) %>%
  ggplot(mapping= aes(x=pvalue))+
  geom_histogram(binwidth = 0.005, fill= "khaki", color= "black", alpha=0.9)+
  theme_light()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

#Omvandla p-värdena till numeriska värden
pvalue_numeric <- as.numeric(pvalue$pvalue)

#Korrigera p-värdena med Benjamini-Hochberg-metoden
FDR_pvalue <- as.data.frame(p.adjust(pvalue_numeric, method = "BH"))

#Ange gen-namnen som radnamn
rownames(FDR_pvalue) <- rownames(pvalue)

#Namnge kolumnen med de korrigerade p-värdena
colnames(FDR_pvalue) <- "padjusted"

#Räkna gener med korrigerat p-värde under 0.05
sum(FDR_pvalue$padjusted < 0.05)

#Beräkna medelvärdet för Mock-gruppen
log2FC_mock <- rowMeans(count_subset_logCPM_clean[,1:3])

#Beräkna medelvärdet för Treated-gruppen
log2FC_treated <- rowMeans(count_subset_logCPM_clean[,4:6])

#Beräkna skillnaden mellan grupperna
log2FC <- as.data.frame(log2FC_treated-log2FC_mock)

#Namnge kolumnen
colnames(log2FC) <- "log2FoldChange"

#Kontrollera antalet gener och kolumner
dim(log2FC)

#Kontrollera att generna ligger i samma ordning i alla tre objekten
identical(rownames(count_subset_logCPM_clean), rownames(pvalue))
identical(rownames(count_subset_logCPM_clean), rownames(FDR_pvalue))
identical(rownames(count_subset_logCPM_clean), rownames(log2FC))

#Välj gener med korrigerat p-värde under 0.05
significant_DEGs <- FDR_pvalue[FDR_pvalue$padjusted < 0.05, , drop = FALSE]

#Lägg till log2FoldChange för de signifikanta generna
significant_DEGs$log2FC <- log2FC[rownames(significant_DEGs), "log2FoldChange"]

#Visa de första raderna
head(significant_DEGs)

#Sortera generna från högst till lägst log2FC
significant_DEGs <- significant_DEGs[order(significant_DEGs$log2FC, decreasing = TRUE), , drop = FALSE]

#Välj ut de 20 generna med högst log2FC
significant_DEGs_subset <- significant_DEGs[c(1:20),]

#Hämta namnen på de utvalda generna
names_subset <- rownames(significant_DEGs_subset)

#Visa de utvalda generna
significant_DEGs_subset

#Ange den normaliserade gen expression matrix
gene_expression <- count_subset_logCPM_clean

#Plocka ut expressionsvärdena för de utvalda generna
sig_DEGs <- gene_expression %>%
  subset(rownames(gene_expression) %in% names_subset) %>%
  as.data.frame()

#Kontrollera datatypen för varje kolumn
sapply(sig_DEGs, class)

#Omvandla data frame till en matris
matrix_sig_DEGs <- as.matrix(sig_DEGs)

#Skapa heatmap 
heatmap(matrix_sig_DEGs, scale = "none", Colv = T, Rowv = F)

#Skapa en färgpalett med 256 färger
coul <- colorRampPalette(brewer.pal(11, "RdBu"))(256)

#Skapa heatmap med färgpaletten
heatmap(matrix_sig_DEGs, scale = "column", Colv = T, Rowv = T, col = coul)

#Skapa heatmap med färgpaletten och klustring av gener och prover
heatmap(matrix_sig_DEGs, scale = "column", Colv = T, Rowv = T, col = coul)

#Installera pheatmap 
install.packages("pheatmap")

#Skapa heatmap med pheatmap
pheatmap(matrix_sig_DEGs)

#Skapa heatmap med kolumnskalning och en egen färgskala
pheatmap(matrix_sig_DEGs, scale = "column",
         color = colorRampPalette(c("navy", "white", "red"))(50),
         cluster_rows = T, cluster_cols = T)
#Skapa heatmap med kolumnskalning, färgskala och provetiketter
pheatmap(matrix_sig_DEGs, scale = "column",
         color = colorRampPalette(c("navy", "white", "red"))(256),
         cluster_rows = T, cluster_cols = T,
         border_color = "black",
         labels_col = metadata$Group)

#Skapa en mapp för alla figurer
dir.create("Plots", showWarnings = FALSE)

#Lägg till log2FC för samtliga gener i FDR-tabellen
FDR_pvalue$log2FC <- log2FC[rownames(FDR_pvalue), "log2FoldChange"]

#Kontrollera resultatet
head(FDR_pvalue)

#Skapa en volcano plot
p <- FDR_pvalue %>%
  ggplot(mapping = aes(x = log2FC, y = -log10(padjusted))) +
  geom_point() +
  theme_minimal()

#Visa figuren
p

#Lägg till en horisontell linje vid justerat p-värde 0.05
p2 <- p +
  geom_hline(yintercept = -log10(0.05), col = "red")

#Visa figuren
p2

#Skapa en kolumn för att klassificera genernas uttrycksförändring
FDR_pvalue$diffexpressed <- "NO"

#Identifiera signifikant uppreglerade gener
FDR_pvalue$diffexpressed[
  FDR_pvalue$log2FC > 1 & FDR_pvalue$padjusted < 0.05
] <- "UP"

#Identifiera signifikant nedreglerade gener
FDR_pvalue$diffexpressed[
  FDR_pvalue$log2FC < -1 & FDR_pvalue$padjusted < 0.05
] <- "DOWN"

#Kontrollera antalet gener i varje grupp
table(FDR_pvalue$diffexpressed)

#Skapa ny colcano plot med färgkodade gener
# Skapa en ny volcano plot med färgkodade gener
p <- FDR_pvalue %>%
  ggplot(mapping = aes(x = log2FC,
                       y = -log10(padjusted),
                       col = diffexpressed)) +
  geom_point() +
  theme_minimal()

#Lägg till gränslinjer för p-värde och log2FC
p2 <- p +
  geom_hline(yintercept = -log10(0.05), col = "red") +
  geom_vline(xintercept = c(-1, 1), col = "red")

#Visa figuren
p2

#Ange färger för de olika genkategorierna
mycolors <- c("blue", "red", "black")
names(mycolors) <- c("DOWN", "UP", "NO")

#Lägg till de valda färgerna i volcano plot
p3 <- p2 +
  scale_color_manual(values = mycolors)

#Visa den färdiga figuren
p3

#Välj gener med signifikant justerat p-värde
sig_pvalue <- FDR_pvalue[
  FDR_pvalue$padjusted < 0.05,
  ,
  drop = FALSE
]

#Kontrollera antalet signifikanta gener
dim(sig_pvalue)

#Sortera signifikanta gener efter log2FC
sig_pvalue <- sig_pvalue[order(sig_pvalue$log2FC), , drop = FALSE]

#Visa de första 5 generna efter sorteringen
head(sig_pvalue)

#Visa de sista 5 generna efter sorteringen
tail(sig_pvalue)

#Välj de 10 mest nedreglerade och 10 mest uppreglerade generna
top_genes <- rbind(head(sig_pvalue, 10),
                   tail(sig_pvalue, 10))
#Visa de utvalda generna
top_genes

#Hämta namnen på de utvalda generna
top_genes <- rownames(top_genes)

#Visa de utvalda gen-namnen
> top_genes

#Hämta genuttrycket för de 20 utvalda generna
top_genes_expression <- gene_expression[
  rownames(gene_expression) %in% top_genes, ]

#Beräkna medelvärdet för Mock-gruppen
top_genes_expression$MockMean <- rowMeans(top_genes_expression[, 1:3])

#Beräkna medelvärdet för Treated-gruppen
top_genes_expression$TreatedMean <- rowMeans(top_genes_expression[, 4:6])

#Visa de första raderna
head(top_genes_expression)

#Lägg till gennamnen som en kolumn
top_genes_expression$genename <- rownames(top_genes_expression)

#Skapa scatterplot
ggplot(top_genes_expression, aes(x = MockMean, y = TreatedMean,
                                 label = genename)) +
  geom_point(aes(color = TreatedMean)) +
  geom_abline(intercept = 0) +
  theme_bw() +
  ggtitle(label = "Top 10 up and downregulated genes") +
  scale_color_gradient2(low = "darkblue", mid = "white",
                        high = "red", space = "Lab") +
  geom_text_repel() +
  theme(plot.title = element_text(hjust = 0.5, size = 20))

#Skapa merged_data med genuttryck för alla sex prover
merged_data <- as.data.frame(gene_expression)

#Lägg till justerade p-värden
merged_data$padjusted <- FDR_pvalue[
  rownames(merged_data), "padjusted"
]

#Lägg till log2FC
merged_data$log2FC <- log2FC[
  rownames(merged_data), "log2FoldChange"
]

#Kontrollera dimensioner och innehåll
dim(merged_data)
head(merged_data)

#Välj statistiskt signifikant differentiellt uttryckta gener
significant_genes <- merged_data[
  merged_data$padjusted < 0.05, ]

#Välj de tre mest uppreglerade generna
top_up <- significant_genes[
  order(significant_genes$log2FC, decreasing = TRUE), ][1:3, ]

#Välj de tre mest nedreglerade generna
top_down <- significant_genes[
  order(significant_genes$log2FC), ][1:3, ]

#Kombinera de utvalda generna
selected_genes <- rbind(top_up, top_down)

#Visa resultatet
selected_genes

#Behåll endast logCPM-värdena för de sex proverna
top_genes <- selected_genes[, c(1:6)]

#Lägg till gennamnen som en kolumn
top_genes$geneID <- rownames(top_genes)

#Omvandla data från brett till långt format
plot_data <- tidyr::pivot_longer(
  top_genes,
  cols = -geneID,
  names_to = "SampleID",
  values_to = "logCPM"
)

#Lägg till metadata för att identifiera grupperna
plot_data <- merge(plot_data, metadata, by = "SampleID")

#Kontrollera resultatet
head(plot_data)

#Skapa boxplots för de sex utvalda generna
ggplot(plot_data, aes(x = Group, y = logCPM, fill = Group)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~geneID, scales = "free_y") +
  theme_bw() +
  labs(x = "Condition", y = "logCPM") +
  theme(legend.position = "none")

#Lägg till justerade p-värden för de utvalda generna
plot_data$pvalue <- selected_genes$padjusted[
  match(plot_data$geneID, rownames(selected_genes))
]
#Kontrollera de nya p-värdena
head(plot_data[, c("geneID", "Group", "pvalue")])

#Skapa boxplots med justerade p-värden
ggplot(plot_data, aes(x = Group, y = logCPM, fill = Group)) +
  geom_boxplot(colour = "black") +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~geneID, scales = "free_y") +
  geom_text(data = selected_genes,
            aes(x = 1.5, y = Inf,
                label = paste0("Adj. p = ", signif(padjusted, 2))),
            inherit.aes = FALSE,
            vjust = 1.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  theme_bw() +
  labs(x = "Condition", y = "logCPM") +
  theme(legend.position = "none")

#Skapa en separat tabell med gen-ID och justerade p-värden
pvalue_labels <- data.frame(
  geneID = rownames(selected_genes),
  padjusted = selected_genes$padjusted
)

#Skapa boxplots med justerade p-värden
ggplot(plot_data, aes(x = Group, y = logCPM, fill = Group)) +
  geom_boxplot(colour = "black") +
  geom_jitter(width = 0.15, size = 2) +
  facet_wrap(~geneID, scales = "free_y") +
  geom_text(data = pvalue_labels,
            aes(x = 1.5, y = Inf,
                label = paste0("Adj. p = ",
                               signif(padjusted, 2))),
            inherit.aes = FALSE,
            vjust = 1.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  theme_bw() +
  labs(x = "Condition", y = "logCPM") +
  theme(legend.position = "none")

#PATHWAY ANALYSIS

#Installera BiocManager
install.packages("BiocManager")

# Ladda paket för pathway analysis
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

#Lägg till gennamnen som en kolumn
significant_DEGs$gene_symbol <- rownames(significant_DEGs)

#Skapa en bakgrundslista med alla uppmätta gener
background <- rownames(gene_expression)

#Kontrollera genlistan
head(significant_DEGs)
length(background)

#Översätt signifikanta gen-symboler till Entrez-ID
DEG_entrez <- bitr(
  significant_DEGs$gene_symbol,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

#Översätt alla gener i bakgrundslistan till Entrez-ID
background <- bitr(
  background,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

#Kontrollera resultaten
head(DEG_entrez)
head(background)

#Utför KEGG pathway analysis
ekegg <- enrichKEGG(
  as.character(DEG_entrez[, 2]),
  organism = "hsa",
  keyType = "kegg",
  universe = background$ENTREZID,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH"
)
#Visa resultatet från KEGG-analysen
ekegg

#Skapa dotplot över de 20 främsta signalvägarna
dotplot(ekegg, showCategory = 20, x = "count") +
  ggtitle("Pathway analysis")

#PCA

#Gör PCA på den normaliserade datan
pca <- prcomp(t(count_subset_logCPM_clean))

#Visa resultatet
summary(pca)

#Skapa en tabell med PCA-resultaten
pca_data <- as.data.frame(pca$x)

#Lägg till provgrupperna
pca_data$Group <- metadata$Group

#Gör PCA-plot
ggplot(pca_data, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 4) +
  theme_bw() +
  ggtitle("PCA plot")

