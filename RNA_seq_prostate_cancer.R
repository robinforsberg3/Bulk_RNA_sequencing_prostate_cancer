## libraries ##
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")
library(DESeq2)

## download data ##
counts = read.delim('https://www.ebi.ac.uk/gxa/experiments-content/E-MTAB-567/resources/DifferentialSecondaryDataFiles.RnaSeq/raw-counts')
metadata = read.delim('https://www.ebi.ac.uk/gxa/experiments-content/E-MTAB-567/resources/ExperimentDesignFile.RnaSeq/experiment-design')

head(metadata)
## preproccesing counts data ##
rownames(counts) = counts$Gene.ID  
genes = counts[, c('Gene.ID', 'Gene.Name')] 
counts = counts[-c(1,2)] 

## preproccesing  metadata ##
rownames(metadata) = metadata$Run
metadata = metadata[, c('Sample.Characteristic.sampling.site.'), drop=FALSE]
colnames(metadata) = c('tissue','age')
metadata$tissue[metadata$tissue == 'tumor tissue'] = 'tumor'
metadata$tissue[metadata$tissue == 'adjacent non-tumor tissue'] = 'adjacent'
metadata$tissue = factor(metadata$tissue, levels=c('adjacent','tumor'))

## DESeq2 ##
dds <- DESeqDataSetFromMatrix(countData=counts, colData=metadata, design=~tissue)
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

## results ##
res = results(dds, contrast=c('tissue', 'tumor', 'adjacent'), alpha=0.01)

## Volcano plot ##
with(res, plot(log2FoldChange, -log10(pvalue), pch=20, main="Volcano plot", xlim=c(-3,3)))
with(subset(res, padj<.01 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
with(subset(res, padj<.01 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))

## PCA ##
vsdata <- vst(dds, blind=FALSE)
plotPCA(vsdata, intgroup="tissue")

## compare with gene expression atlas ## 
res_df = as.data.frame(res)
res_df = merge(res_df, genes, by='row.names')
genes_to_check = c("MYL2", "XIRP2")
res_df[res_df$Gene.Name %in% genes_to_check, ]











