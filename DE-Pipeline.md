 
```{r echo=FALSE, warning=FALSE, message=FALSE}

# setwd("/dades/home/aredondo/Projects/HD/results/DE")

WD <- "C:/users/avist/Documents/R/tfm/"
setwd(WD)


library(gplots)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(scales)
library(corrplot)
library(DESeq2)
library(scatterplot3d)
library(EDASeq) 
library(tidyr)
library(genefilter)
library(tidyverse)
library(cowplot)

```

  
# II. Import data
   
## Import metadata   
   
```{r, echo=FALSE, message=FALSE, warning=FALSE}

############
# METADATA #
############

## load metadata object 

load("/dades/home/aredondo/Projects/HD/results/metadata.RData")

```
   
   
# Import counts matrices 

## Feature-level QC      
   
seBuster and exceRpt tools are imported as filtered raw data with rowsums of counts of not less than 5 in not less than 2 samples.   


### exceRpt   
  
#### Load filtered raw data object for merged rounds
   
```{r, echo=FALSE, message=FALSE, warning=FALSE}

#################
# MERGED ROUNDS #
#################

#### DATA LOAD

load(file = "/dades/home/aredondo/Projects/HD/results/counts.ex.RData")


# to make sure the same order is used
out.short <- toupper(rownames(metadata))
out <- paste(out.short,".fastq",sep="")
metadata.idx <- sapply(out, function(x) grep(x, colnames(counts.ex)))
counts.ex <- counts.ex[,metadata.idx]


```
   
   
### seqCluster from both rounds (merged)
   
Counts matrix for meged rounds, as raw data.   
   
```{r echo=FALSE, results='hide'}

#################
# MERGED ROUNDS #
#################

seqcl <- read.table(file = '/dades/home/aredondo/Projects/HD/seqfiles/processed/collapse/res/cluster/counts.tsv', sep = '\t', header = TRUE)



dim(seqcl)

##  save annotation column 

keep.ann <- seqcl[,3]

## keep only counts data columns

counts.cl <-seqcl[,4:ncol(seqcl)]



```   
     
#### Filter raw data, 10 counts cutoff in NLT 2 samples    
   
   
```{r}


summary(rowSums(counts.cl))

# Remove low counts, 5 counts cutoff in NLT 2 samples 

keep.cl_10.2 <- rowSums(counts.cl>10)>=2

filtering_10.2 <- rbind(table(keep.cl_10.2),round(prop.table(table(keep.cl_10.2)/length(keep.cl_10.2)),2))

colnames(filtering_10.2) <- c("remove","keep")
rownames(filtering_10.2) <- c("total","relative")

filtering_10.2

## Subset smalls with filtering criteria: keep for each round not less than the sum of 5 counts in not less than 2 samples ----------------------------------------------------

counts.cl<- counts.cl[keep.cl_10.2,]

# Look at the (rowsum of) counts after filtering to identify them
# Final Summary

summary(rowSums(counts.cl))


##  save annotation column 

keep.ann.10.2 <- seqcl[keep.cl_10.2,1:3]


```

   
```{r echo=FALSE, results='hide', message=FALSE, warning=FALSE}

# Blind =TRUE for QC

# blind = FALSE means that differences between cell lines and treatment (the variables in the design) will not contribute to the expected variance-mean trend of the experiment. For a fully unsupervised transformation, one can set blind = TRUE. Blind =TRUE for QC.  


###########
# colData #
###########

# all variables in design formula must be columns in colData
# ncol(countData) == nrow(colData)
colData <- data.frame(metadata$condition)
rownames(colData) <- metadata$id
colnames(colData) <- c("condition")


##############
# seqCluster #
##############

# dim(counts.cl)

# DESeqDataSetFromMatrix function converts counts into DESeqData object

dds.cl<- DESeqDataSetFromMatrix(countData =                                  round(counts.cl),                                        colData = colData,                                       design= ~ condition)

print(dds.cl)

###########
# exceRpt #
###########

dds.ex<- DESeqDataSetFromMatrix(countData =  round(counts.ex), colData = colData, design= ~ condition)

print(dds.ex)
  
```               
    
### Plot RLE 
   
Data is transformed by regularized log transform (rlog) of the normalized counts for sample-level QC as it moderates the variance across the mean, improving the clustering.[1]
   
In addition, variance stabilizing transformation is also applied to all datasets.
   
   
```{r echo=FALSE, results='hide', warning=FALSE, message=FALSE}


##############
# seqCluster #
##############

# perform normalization

rld.cl <- rlog(dds.cl, blind = TRUE)



###########
# exceRpt #
###########

# perform normalization

rld.ex <- rlog(dds.ex, blind = TRUE)


```               
   
RLE plots showing the behaviour of each sample with raw data and normalized data (rlog normalization).   
   
   
```{r echo=FALSE}

condition = c(rep(1,10),rep(2,11),rep(3,10))


dds.cl.sf <- estimateSizeFactors(dds.cl)
dds.ex.sf <- estimateSizeFactors(dds.ex)

   
# png(filename = "/dades/home/aredondo/Projects/HD/results/DE/RLE.png",width = 980, height = 980,type="cairo")

png(filename = "C:/users/avist/Documents/R/tfm/results/DE/RLE.png",width = 980, height = 580,type="cairo")

par(mfrow = c(2, 2))
plotRLE(DESeq2::counts(dds.cl, normalized = FALSE), 
        outline=FALSE, ylim=c(-2, 2), 
        col = condition, 
        main = 'Raw counts - seqCluster')

plotRLE(DESeq2::counts(dds.cl.sf, normalized = TRUE), 
        outline=FALSE, ylim=c(-2, 2), 
        col = condition, 
        main = 'rlog normalized counts - seqCluster')


plotRLE(DESeq2::counts(dds.ex, normalized = FALSE), 
        outline=FALSE, ylim=c(-2, 2), 
        col = condition, 
        main = 'Raw counts - exceRpt')

plotRLE(DESeq2::counts(dds.ex.sf, normalized = TRUE), 
        outline=FALSE, ylim=c(-2, 2), 
        col = condition, 
        main = 'rlog normalized counts - exceRpt')
par(mfrow = c(1, 1))
dev.off()


```

![**RLE plots**.](C:/users/avist/Documents/R/tfm/results/DE/RLE.png) 


## Sample-level QC   
   

### Unsupervised clustering methods
   
   
### Principal components analysis (PCA)   
   
    
```{r echo = FALSE}

condition <- as.factor(metadata$condition)

# Shorter sample names (delete _trimmed.fastq.mirna)
sample.name <- gsub("_trimmed.fastq.mirna","",metadata$id)
sample.name <- gsub("short_","",sample.name)
sample.name <- paste0(sample.name,c(rep("",10),rep("_PM",10),rep("_M",10)))


##############
# seqCluster #
##############

## assay function for accessing the counts of objects from DESeqTransform class

mat_rld.cl <- assay(rld.cl)
pca.cl <- prcomp(t(mat_rld.cl))
summary(pca.cl) 

df.cl <- cbind(metadata, pca.cl$x)


###########
# exceRpt #
###########


## assay function for accessing the counts of objects from DESeqTransform class

mat_rld.ex <- assay(rld.ex)
pca.ex <- prcomp(t(mat_rld.ex))
summary(pca.ex) 

df.ex <- cbind(metadata, pca.ex$x)


```

#### Matrix plot of PCs. 

This code chunk still does not work for plotting all PCs.
   
```{r}

library(lattice)
library(mclust)
#dat <- iris[,1:6]
#dat.pca <- prcomp(iris[,1:6])
#dat.em <- mclustBIC(dat) 
#splom(as.data.frame(dat.pca$x), 
#      col=summary(dat.em,data=dat)$classification, cex=2,pch='*')



library(lattice)
library(mclust)
#dat <- t(mat_rld.cl)[,1:6]
#dat.pca <- pca.cl[1:6]
#dat.em <- mclustBIC(dat) 
#splom(as.data.frame(dat.pca$x), 
#      col=summary(df.cl[,1:8])$classification, cex=2,pch=16)


```

    
### PCA plots
    
```{r echo = FALSE}


### Plot PCA PC1 vs PC2

p1 <- ggplot(df.cl) + geom_point(aes(x=PC1, y=PC2, color = condition)) + theme(panel.border = element_blank(),
  panel.grid.major = element_blank(),panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"))

p2 <- ggplot(df.ex) + geom_point(aes(x=PC1, y=PC2, color = condition)) + theme(panel.border = element_blank(),
  panel.grid.major = element_blank(),panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"))


# png(filename = "/dades/home/aredondo/Projects/HD/results/DE/PCAs.png", width = 960, height = 760, type="cairo")

png(filename = "C:/users/avist/Documents/R/tfm/results/DE/PCAs.png", width = 960, height = 460, type="cairo")

plot_grid(p1, p2, labels=c("A", "B"), ncol = 2, nrow = 1)

dev.off()  


#### 3D PCAs ####

colos = c(rep(2,10),rep(3,10),rep(4,10))


par(mfrow=c(3,1))

pca3d1 <-scatterplot3d(x=pca.cl$x[,1],y=pca.cl$x[,3],z=pca.cl$x[,6], xlab='PC1', ylab='PC3', zlab='PC6', main='3D PCA - PC1, PC3, PC6 - from seqCluster', pch=16,color=colos,col.grid="lightblue")
#text(pca3d1$xyz.convert(x=pca.cl$x[,1]+0.4,y=pca.cl$x[,3]+0.4,z=pca.cl$x[,6]+0.4), labels=sample.name, cex=1)

pca3d2 <-scatterplot3d(x=pca.bu$x[,1],y=pca.bu$x[,4],z=pca.bu$x[,6], xlab='PC1', ylab='PC4', zlab='PC6', main='3D PCA - PC21, PC4, PC6 - from seqBuster', pch=16,color=colos,col.grid="lightblue")
#text(pca3d2$xyz.convert(x=pca.bu$x[,1]+0.3,y=pca.bu$x[,4]+0.3,z=pca.bu$x[,6]+0.3), labels=sample.name, cex=0.8)

pca3d3 <-scatterplot3d(x=pca.ex$x[,1],y=pca.ex$x[,4],z=pca.ex$x[,6], xlab='PC1', ylab='PC4', zlab='PC6', main='3D PCA - PC1, PC4, PC6 - from exceRpt', pch=16,color=colos,col.grid="lightblue")
#text(pca3d3$xyz.convert(x=pca.ex$x[,1]+0.3,y=pca.ex$x[,4]+0.3,z=pca.ex$x[,6]+0.3), labels=sample.name, cex=0.8)


```

   
    
# III. Differential Expression Pipeline 
   
As we have already specified an experimental design when we created the DESeqDataSet, we can run the differential expression pipeline on the raw counts with a single call to the function 'DESeq'.

No filtering criteria is applied prior to the differential analysis with seqCluster and exceRpt but not with seqBuster as DESeq2 performs independent filtering.
   
  
```{r echo = FALSE, warning=FALSE, message=FALSE, results='hide'}

##############
# seqCluster #
##############

# dds.cl is DESeqDataSetFromMatrix object 

dds.Cl <- DESeq(dds.cl) 

# The DE is stored in dds.Cl (Cl with first Capital letter)




###########
# exceRpt #
###########

# dds.ex is DESeqDataSetFromMatrix object 

dds.Ex <- DESeq(dds.ex) 

# The DE is stored in dds.Ex (Ex with first Capital letter)

```         
     
   
## Results table
   
   
If there are more than 2 levels for this variable, results will extract the results table for a comparison of the last level over the first level. The comparison is printed at the top of the output: 
   
```{r echo = FALSE, message=FALSE, warning=FALSE, results='hide'}


#### Make all the different contrasts

##############
# seqCluster #
##############

# alpha to set up FDR (default 0.1)

res.cl.PM.C <- results(dds.Cl, alpha = 0.05) # contrast PM vs. C  (default)
res.cl.PM.C

res.cl.M.C <- results(dds.Cl,contrast = c("condition","HD_M","C"), alpha = 0.05) # contrast M vs. C 

res.cl.M.PM <- results(dds.Cl,contrast = c("condition","HD_M","HD_PM"), alpha = 0.05) # contrast M vs. PM 

mcols(res.cl.PM.C, use.names = TRUE)



###########
# exceRpt #
###########

res.ex.PM.C <- results(dds.Ex, alpha = 0.05) # contrast PM vs. C  (default)
res.ex.PM.C

res.ex.M.C <- results(dds.Ex,contrast = c("condition","HD_M","C"), alpha = 0.05) # contrast M vs. C 

res.ex.M.PM <- results(dds.Ex,contrast = c("condition","HD_M","HD_PM"), alpha = 0.05) # contrast M vs. PM 

mcols(res.ex.PM.C, use.names = TRUE)

```
        
     
### Contrast HD_PM vs. C individuals   
   
```{r echo = FALSE, results='hide'}

##############
# seqCluster #
##############

# FDR 0.05

summary(res.cl.PM.C)
table(res.cl.PM.C$padj < 0.05) 

# Extract some results

sum(res.cl.PM.C$padj<0.05 & abs(res.cl.PM.C$log2FoldChange)>1, na.rm=TRUE)

## Subset to p.adjusted < 0.05 and FC 1.5 times

resSig.cl.PM.C <- subset(res.cl.PM.C, padj < 0.05 & abs(log2FoldChange) > 1)

# write.table(res.cl.PM.C, file = "/dades/home/aredondo/Projects/HD/results/DE/summary_seqCluster_PMvsC.txt", sep="\t")


# pos significant features
pos.seCl.PM.C <- seqcl[rownames(resSig.cl.PM.C),1]
name.seCl.PM.C <- seqcl[rownames(resSig.cl.PM.C),3] 
# signif features
key.seCl.PM.C <- seqcl[rownames(resSig.cl.PM.C),c(1:3)]
#sRNAs names
key.clPMC <- key.seCl.PM.C[grep("miR|tR|snR",name.seCl.PM.C ),]



###########
# exceRpt #
###########

# FDR 0.05

summary(res.ex.PM.C)
table(res.ex.PM.C$padj < 0.05) 

# Extract some results

sum(res.ex.PM.C$padj<0.05 & abs(res.ex.PM.C$log2FoldChange)>1, na.rm=TRUE)
res.ex.PM.C <- res.ex.PM.C[order(res.ex.PM.C$padj),]

## Subset to p.adjusted < 0.05 and FC 2 times

resSig.ex.PM.C <- subset(res.ex.PM.C, padj < 0.05 & abs(log2FoldChange) > 1)

```


```{r}

ids.ex.PMC <- grep("miR|tRNA|snRNA|snoR|hsa|piRNA|Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|und",rownames(resSig.ex.PM.C))
names.ex.PMC <- rownames(resSig.ex.PM.C)[ids.ex.PMC]
resSig.ex.PM.C$log2FoldChange[ids.ex.PMC]

stats.ex.PMC <- res.ex.M.C[ids.ex.PMC,]

##################

##miRNAs
#identifiers
ids.miRNAs.ex.PMC <- grep("miR",rownames(resSig.ex.PM.C))

#extract stats
resSig.ex.PM.C[ids.miRNAs.ex.PMC,]
resSig.ex.PM.C[ids.miRNAs.ex.PMC,]$padj
resSig.ex.PM.C[ids.miRNAs.ex.PMC,]$log2FoldChange

# grep names
miRNAs.ex.PMC <- rownames(resSig.ex.PM.C)[grep("hsa-miR",rownames(resSig.ex.PM.C))] 

##

##piRNAs
#identifiers
ids.piRNAs.ex.PMC <- grep("piR",rownames(resSig.ex.PM.C))

#extract stats
resSig.ex.PM.C[ids.piRNAs.ex.PMC,]
resSig.ex.PM.C[ids.piRNAs.ex.PMC,]$padj
resSig.ex.PM.C[ids.piRNAs.ex.PMC,]$log2FoldChange
# grep names
piRNAs.ex.PMC <- rownames(resSig.ex.PM.C)[grep("hsa-piR",rownames(resSig.ex.PM.C))] 


##snoRNAs
#identifiers
ids.snoRNAs.ex.PMC <- grep("sno",rownames(resSig.ex.PM.C))

#extract stats
resSig.ex.PM.C[ids.snoRNAs.ex.PMC,]
resSig.ex.PM.C[ids.snoRNAs.ex.PMC,]$padj
resSig.ex.PM.C[ids.snoRNAs.ex.PMC,]$log2FoldChange

# grep names
snoRNAs.ex.PMC <- rownames(resSig.ex.PM.C)[grep("sno",rownames(resSig.ex.PM.C))] 

##snRNAs
#identifiers
ids.snRNAs.ex.PMC <- grep("sn",rownames(resSig.ex.PM.C))

#extract stats
resSig.ex.PM.C[ids.snRNAs.ex.PMC,]
resSig.ex.PM.C[ids.snRNAs.ex.PMC,]$padj
resSig.ex.PM.C[ids.snRNAs.ex.PMC,]$log2FoldChange

# grep names
snRNAs.ex.PMC <- rownames(resSig.ex.PM.C)[grep("sn",rownames(resSig.ex.PM.C))] 


##tRNAs
#identifiers
ids.tRNAs.ex.PMC <- grep("Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Und",rownames(resSig.ex.PM.C))

#extract stats
resSig.ex.PM.C[ids.tRNAs.ex.PMC,]
resSig.ex.PM.C[ids.tRNAs.ex.PMC,]$padj
resSig.ex.PM.C[ids.tRNAs.ex.PMC,]$log2FoldChange

# grep names
tRNAs.ex.PMC <- rownames(resSig.ex.PM.C)[grep("Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Und",rownames(resSig.ex.PM.C))] 


```     
     

    
### Contrast HD_M vs. C individuals   
   
```{r echo = FALSE, results='hide'}

##############
# seqCluster #
##############

# FDR 0.05

summary(res.cl.M.C)
table(res.cl.M.C$padj < 0.05) 

# Extract some results

sum(res.cl.M.C$padj<0.05 & abs(res.cl.M.C$log2FoldChange)>1, na.rm=TRUE)


## Subset to p.adjusted < 0.05 and FC 2 times

resSig.cl.M.C <- subset(res.cl.M.C, padj < 0.05 & abs(log2FoldChange) > 1)

# write.table(res.cl.M.C, file = "/dades/home/aredondo/Projects/HD/results/DE/summary_seqCluster_MvsC.txt", sep="\t")

# pos significant features
pos.seCl.M.C <- seqcl[rownames(resSig.cl.M.C),1]
name.seCl.M.C <- seqcl[rownames(resSig.cl.M.C),3] 
# signif features
key.seCl.M.C <- seqcl[rownames(resSig.cl.M.C),c(1:3)]
#sRNAs names
key.clMC <- key.seCl.M.C[grep("miR|tR|snR",name.seCl.M.C ),]

matching.ids.cl<-intersect(key.clMC$id,key.clPMC$id)

matching.names.cl<- intersect(key.clMC$ann,key.clPMC$ann)

# significance
resusClMC<- res.cl.M.C[rownames(res.cl.M.C) %in%  matching.ids.cl,]
#names 
nomsClMC <- seqcl[matching.ids.cl,c(1,3)]


# significance
resusClPMC<- res.cl.PM.C[rownames(res.cl.PM.C) %in%  matching.ids.cl,]
#names
nomsClPMC <- seqcl[matching.ids.cl,c(1,3)]


###########
# exceRpt #
###########

# FDR 0.05

summary(res.ex.M.C)
table(res.ex.M.C$padj < 0.05) 

# Extract some results

sum(res.ex.M.C$padj<0.05 & abs(res.ex.M.C$log2FoldChange)>1, na.rm=TRUE)

## Subset to p.adjusted < 0.05 and FC 1.5 times

resSig.ex.M.C <- subset(res.ex.M.C, padj < 0.05 & abs(log2FoldChange) > 1)


```     
     


```{r}

ids.ex.MC <- grep("miR|tRNA|snRNA|snoR|hsa|piRNA|Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|und",rownames(resSig.ex.M.C))
names.ex.MC <- rownames(resSig.ex.M.C)[ids.ex.MC]
resSig.ex.M.C$log2FoldChange[ids.ex.MC]

stats.ex.MC <- res.ex.M.C[ids.ex.MC,]


##################

##miRNAs
#identifiers
ids.miRNAs.ex.MC <- grep("miR",rownames(resSig.ex.M.C))

#extract stats
resSig.ex.M.C[ids.miRNAs.ex.MC,]
resSig.ex.M.C[ids.miRNAs.ex.MC,]$padj
resSig.ex.M.C[ids.miRNAs.ex.MC,]$log2FoldChange

# grep names
miRNAs.ex.MC <- rownames(resSig.ex.M.C)[grep("hsa-miR",rownames(resSig.ex.M.C))] 

##

##piRNAs
#identifiers
ids.piRNAs.ex.MC <- grep("piR",rownames(resSig.ex.M.C))
# 0

#extract stats
resSig.ex.M.C[ids.piRNAs.ex.MC,]
resSig.ex.M.C[ids.piRNAs.ex.MC,]$padj
resSig.ex.M.C[ids.piRNAs.ex.MC,]$log2FoldChange
# grep names
piRNAs.ex.MC <- rownames(resSig.ex.M.C)[grep("hsa-piR",rownames(resSig.ex.M.C))] 
 

##snRNAs
#identifiers
ids.snRNAs.ex.MC <- grep("sn",rownames(resSig.ex.M.C))

#extract stats
resSig.ex.M.C[ids.snRNAs.ex.MC,]
resSig.ex.M.C[ids.snRNAs.ex.MC,]$padj
resSig.ex.M.C[ids.snRNAs.ex.MC,]$log2FoldChange

# grep names
snRNAs.ex.MC <- rownames(resSig.ex.M.C)[grep("snR",rownames(resSig.ex.M.C))] 

##snoRNAs
#identifiers
ids.snoRNAs.ex.MC <- grep("sn",rownames(resSig.ex.M.C))

#extract stats
resSig.ex.M.C[ids.snoRNAs.ex.MC,]
resSig.ex.M.C[ids.snoRNAs.ex.MC,]$padj
resSig.ex.M.C[ids.snoRNAs.ex.MC,]$log2FoldChange

# grep names
snoRNAs.ex.MC <- rownames(resSig.ex.M.C)[grep("snR",rownames(resSig.ex.M.C))] 


##tRNAs
#identifiers
ids.tRNAs.ex.MC <- grep("Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Und",rownames(resSig.ex.M.C))

#extract stats
resSig.ex.M.C[ids.tRNAs.ex.MC,]
resSig.ex.M.C[ids.tRNAs.ex.MC,]$padj
resSig.ex.M.C[ids.tRNAs.ex.MC,]$log2FoldChange

# grep names
tRNAs.ex.MC <- rownames(resSig.ex.M.C)[grep("Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Und",rownames(resSig.ex.M.C))] 

########

common.ex <- intersect(rownames(resSig.ex.M.C)[ids.ex.MC],rownames(resSig.ex.PM.C)[ids.ex.PMC])

res.ex.M.C[common.ex,]$log2FoldChange
res.ex.PM.C[common.ex,]$log2FoldChange


```          

    
### Contrast HD_M vs. HD_PM individuals   
   
```{r echo = FALSE, results='hide'}

##############
# seqCluster #
##############

# FDR 0.05

summary(res.cl.M.PM)
table(res.cl.M.PM$padj < 0.05) 

# Extract some results

sum(res.cl.M.PM$padj<0.05 & abs(res.cl.M.PM$log2FoldChange)>1, na.rm=TRUE)
res.cl.M.PM <- res.cl.M.PM[order(res.cl.M.PM$padj),]

## Subset to p.adjusted < 0.05 and FC 1.5 times

resSig.cl.M.PM <- subset(res.cl.M.PM, padj < 0.05 & abs(log2FoldChange) > 0.58)

# write.table(res.cl.M.PM, file = "/dades/home/aredondo/Projects/HD/results/DE/summary_seqCluster_MvsPM.txt", sep="\t")

# key id. and name in decreasing order by adj p-val
key.Cl.M.PM <- seqcl[rownames(resSig.cl.M.PM),c(1,3)]
# signif in decreasing order names
ann.Cl.M.PM <- seqcl[rownames(resSig.cl.M.PM),3]
# in which position accord. to significance
stats.ids <- grep("miR|tR|snR",ann.Cl.M.PM)
resSig.cl.M.PM[stats.ids,]
# general identifiers to correlacionate with multivariate
top_Cl.M.PM <- key.Cl.M.PM$id[grep("miR|tR|snR",ann.Cl.M.PM)] # 2575 2642 2217 1500 2649 2370


###########
# exceRpt #
###########

# FDR 0.05

summary(res.ex.M.PM)
table(res.ex.M.PM$padj < 0.05) 

# Extract some results

sum(res.ex.M.PM$padj<0.05 & abs(res.ex.M.PM$log2FoldChange)>0.58, na.rm=TRUE)
res.ex.M.PM<- res.ex.M.PM[order(res.ex.M.PM$padj),]

## Subset to p.adjusted < 0.05 and FC 1.5 times

resSig.ex.M.PM <- subset(res.ex.M.PM, padj < 0.05 & abs(log2FoldChange) > 0.58)


```     
   
   
## Volcano plots
   
   
```{r echo=FALSE}

# png(filename = "/dades/home/aredondo/Projects/HD/results/DE/Volcano.png",width = 540, height = 540,type="cairo")

png(filename = "C:/users/avist/Documents/R/tfm/results/DE/Volcano.png",width = 1040, height = 1040,type="cairo")
par(mar=c(5,5,5,5), cex=1.0, cex.main=1.4, cex.axis=1.4, cex.lab=1.4)

par(mfrow=c(3,3))

with(res.cl.PM.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqCluster - PM vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.cl.PM.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.cl.PM.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))
with(subset(res.cl.PM.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.cl.PM.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))

with(res.cl.M.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqCluster - M vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.cl.M.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.cl.M.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))
with(subset(res.cl.M.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.cl.M.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))

with(res.cl.M.PM, plot(log2FoldChange, -log10(padj), pch=20, main="seqCluster - M vs PM", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.cl.M.PM, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.cl.M.PM, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))
with(subset(res.cl.M.PM, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.cl.M.PM, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))

with(res.bu.PM.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqBuster - PM vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.bu.PM.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.bu.PM.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))
with(subset(res.bu.PM.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.bu.PM.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))

with(res.bu.M.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqBuster - M vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.bu.M.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.bu.M.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))
with(subset(res.bu.M.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.bu.M.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))

with(res.bu.M.PM, plot(log2FoldChange, -log10(padj), pch=20, main="seqBuster - M vs PM", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.bu.M.PM, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.bu.M.PM, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))
with(subset(res.bu.M.PM, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.bu.M.PM, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))

with(res.ex.PM.C, plot(log2FoldChange, -log10(padj), pch=20, main="exceRpt - PM vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.ex.PM.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.ex.PM.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))
with(subset(res.ex.PM.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.ex.PM.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))

with(res.ex.M.C, plot(log2FoldChange, -log10(padj), pch=20, main="exceRpt - M vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.ex.M.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.ex.M.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))
with(subset(res.ex.M.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.ex.M.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))

with(res.ex.M.PM, plot(log2FoldChange, -log10(padj), pch=20, main="exceRpt - M vs PM", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.ex.M.PM, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.ex.M.PM, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))
with(subset(res.ex.M.PM, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.ex.M.PM, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))

dev.off()




plot_grid(p1, p2, p3, p4, p5, p6, 
          labels=c("A", "B", "C", "D", "E", "F",),
          ncol = 2, nrow = 3)

```


   
## Volcano plots
   
   
```{r echo=FALSE}

# png(filename = "/dades/home/aredondo/Projects/HD/results/DE/Volcano.png",width = 540, height = 540,type="cairo")

png(filename = "C:/users/avist/Documents/R/tfm/results/DE/Volcano.png",width = 1040, height = 1040,type="cairo")
par(mar=c(5,5,5,5), cex=1.0, cex.main=1.4, cex.axis=1.4, cex.lab=1.4)

par(mfrow=c(3,3))

with(res.cl.PM.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqCluster - PM vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.cl.PM.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.cl.PM.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))
with(subset(res.cl.PM.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.cl.PM.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))

with(res.cl.M.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqCluster - M vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.cl.M.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.cl.M.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))
with(subset(res.cl.M.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.cl.M.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))

with(res.cl.M.PM, plot(log2FoldChange, -log10(padj), pch=20, main="seqCluster - M vs PM", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.cl.M.PM, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.cl.M.PM, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))
with(subset(res.cl.M.PM, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.cl.M.PM, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))

with(res.bu.PM.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqBuster - PM vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.bu.PM.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.bu.PM.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))
with(subset(res.bu.PM.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.bu.PM.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))

with(res.bu.M.C, plot(log2FoldChange, -log10(padj), pch=20, main="seqBuster - M vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.bu.M.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.bu.M.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))
with(subset(res.bu.M.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.bu.M.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))

with(res.bu.M.PM, plot(log2FoldChange, -log10(padj), pch=20, main="seqBuster - M vs PM", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.bu.M.PM, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.bu.M.PM, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))
with(subset(res.bu.M.PM, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.bu.M.PM, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))

with(res.ex.PM.C, plot(log2FoldChange, -log10(padj), pch=20, main="exceRpt - PM vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.ex.PM.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.ex.PM.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))
with(subset(res.ex.PM.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FF6347"))
with(subset(res.ex.PM.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#FFCC66"))

with(res.ex.M.C, plot(log2FoldChange, -log10(padj), pch=20, main="exceRpt - M vs C", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.ex.M.C, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.ex.M.C, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))
with(subset(res.ex.M.C, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#00BFFF"))
with(subset(res.ex.M.C, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#B0E0E6"))

with(res.ex.M.PM, plot(log2FoldChange, -log10(padj), pch=20, main="exceRpt - M vs PM", cex=1.0,col="#f0f0f0", xlab=bquote(~Log[2]~fold~change), ylab=bquote(~-log[10]~padj)))
with(subset(res.ex.M.PM, padj<0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.ex.M.PM, padj>0.05 & log2FoldChange>=0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))
with(subset(res.ex.M.PM, padj<0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#3CB371"))
with(subset(res.ex.M.PM, padj>0.05 & log2FoldChange<=-0.58), points(log2FoldChange, -log10(padj), pch=20, col="#C4F797"))

dev.off()




plot_grid(p1, p2, p3, p4, p5, p6, 
          labels=c("A", "B", "C", "D", "E", "F",),
          ncol = 2, nrow = 3)

```
  
  
     
     
## Save objects     
     
```{r}

all.cl.M.C <- rownames(resSig.cl.M.C)
all.cl.PM.C <- rownames(resSig.cl.PM.C)
all.cl.M.PM <- rownames(resSig.cl.M.PM)
all.ex.M.C <- rownames(resSig.ex.M.C)
all.ex.PM.C <- rownames(resSig.ex.PM.C)
all.ex.M.PM <- rownames(resSig.ex.M.PM)

save(top_Cl.M.C,top_Cl.M.PM,top_Cl.PM.C,all.cl.M.C,all.cl.PM.C,all.cl.M.PM,all.ex.M.C,all.ex.PM.C,all.ex.M.PM,  file=paste(WD,"DE.for.overlaps.RData", sep=""))

```


```{r echo= FALSE, message=FALSE, warning=FALSE, eval=FALSE}


################
# VENN DIAGRAM #
################

## Final filtered data

tmp.f.ex <- list(rownames(counts.ex.1R), 
            rownames(counts.ex.2R),
            rownames(counts.ex.AR))

names(tmp.f.ex)= c("Round 1","Round 2","Merged Rounds")
 
venn(tmp.f.ex)


```











