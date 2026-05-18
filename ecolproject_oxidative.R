#install packages
#install.packages("BiocManager")
#BiocManager::install("GEOquery")
#BiocManager::install("limma")
#install.packages("tidyverse")
#install.packages("pheatmap")


#load packages
library(GEOquery)
library(limma)
library(tidyverse)
library(pheatmap)

#download Dataset
gse <- getGEO("GSE20305", GSEMatrix = TRUE)
print(gse)

#extract dataset from GEO list
data <- gse[[1]]

#extract the expression matrix(gene expression values)
expr_matrix <- exprs(data)
expr_matrix <- log2(expr_matrix + 1)


#check size of matrix
dim(expr_matrix)
head(expr_matrix)

#get sample megadata (info about each sample)
metadata <- pData(data)
head(metadata) #gives me first 6 samples
colnames(metadata)

#explore sample labels
unique(metadata$title)
unique(metadata$source_name_ch1)

#match sample ID's in metadata with expression matrix
colnames(expr_matrix)
rownames(metadata)

#Summary until here: expr_matrix → gene expression values metadata → info about each sample.

#WEEK 11: Compare oxidative stress vs another condition.

#Find what each sample represents
colnames(metadata)
head(metadata)

unique(metadata$title)
unique(metadata$source_name_ch1)

#Choose the column that defines condition
unique(metadata$`treatment group:ch1`)

#create a condition variable
condition <- factor(metadata$`treatment group:ch1`)
table(condition)

#select the group i want
selected <- metadata$`treatment group:ch1` %in% c("oxidative stress", "control")
print(selected)

#subset the data
expr_sub <- expr_matrix[, selected]
meta_sub <- metadata[selected, ]
print(expr_sub)
      print(meta_sub$`treatment group:ch1`)
      
      #create factor for subset
      condition_sub <- factor(meta_sub$`treatment group:ch1`)
      table(condition_sub)
      
      #create design matrix
      design <- model.matrix(~ 0 + condition_sub)
      colnames(design) <- levels(condition_sub)
      #fix names oxidative stress to oxidative.stress
      colnames(design) <- make.names(colnames(design))
      print(design)
      
      #fit model (limma)
      fit <- lmFit(expr_sub, design)
      print(fit)
      
      #Define comparison
      contrast_matrix <- makeContrasts(oxidative.stress - control, levels = design)
      print(contrast_matrix)
      
      #Apply comparison
      fit2 <- contrasts.fit(fit, contrast_matrix)
      fit2 <- eBayes(fit2)
      
      #extract results
      results <- topTable(fit2, adjust = "fdr", number = Inf)
      head(results)
      
      #select significant genes
      sig_genes <- results[results$adj.P.Val < 0.05, ]
      head(sig_genes)
      
      #count genes
      nrow(sig_genes)
      
      #sort by most important
      results_sorted <- results[order(results$adj.P.Val), ]
      head(results_sorted, 10)
      
      #Visualization
      png("screenshots/oxidative_stress_volcano.png", width = 800, height = 600)
      plot(results$logFC, -log10(results$P.Value),
           xlab = "log Fold Change",
           ylab = "-log10 p-value",
           main = "Oxidative Stress vs Control")
      dev.off()