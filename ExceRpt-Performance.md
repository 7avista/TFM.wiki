    

```{r echo=FALSE, warning=FALSE, message=FALSE}

setwd("/dades/home/aredondo/Projects/HD/results/DE")

library(isomiRs)
library(gplots)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(scales)
library(corrplot)
library(DESeq2)
library(scatterplot3d)
library(EDASeq) # to be installed
library(tidyr)
library(genefilter)
library(tidyverse)
library(cowplot)
```

  
# I. Import metadata and counts matrices from each analysis  
   
## Metadata   
   
```{r, echo=FALSE, message=FALSE, warning=FALSE}

############
# METADATA #
############

## load metadata object 

# load("/dades/home/aredondo/Projects/HD/results/metadata.RData")

load("C:/users/avist/Documents/R/tfm/results/metadata.RData")

```
   
  

   
## exceRpt   
   
```{r echo=FALSE, warning=FALSE, message=FALSE}

###############
# FIRST ROUND #
###############

load("/dades/home/aredondo/Projects/HD/excerpt/R1/exceRpt_smallRNAQuants_ReadCounts.RData")


# bind the different small RNAs into a single object

counts.ex.1R <- rbind(exprs.miRNA,exprs.tRNA,exprs.piRNA,exprs.gencode,exprs.circRNA)

################
# SECOND ROUND #
################

load("/dades/home/aredondo/Projects/HD/excerpt/R2/exceRpt_smallRNAQuants_ReadCounts.RData")


# bind the different small RNAs into a single object

counts.ex.2R <- rbind(exprs.miRNA,exprs.tRNA,exprs.piRNA,exprs.gencode,exprs.circRNA)


#################
# MERGED ROUNDS #
#################

# Load raw counts

load("/dades/home/aredondo/Projects/HD/seqfiles/processed/excerpt/exceRpt_smallRNAQuants_ReadCounts.RData")


# bind the different small RNAs into a single object

counts.ex.AR <- rbind(exprs.miRNA,exprs.tRNA,exprs.piRNA,exprs.gencode,exprs.circRNA)

```
   

    
# II. Study of the feasibility of joining the two sequencing rounds


The feasibility of performing a pool with the microRNAs obtained in the two rounds was assessed with the data obtained with seqBuster.
     

## Explore reads  
   
```{r echo=FALSE}

## Explore reads
# rowsums of counts sorted in decreasing order by round

sorting.1R <- sort(rowSums(counts.ex.1R),decreasing = TRUE)
sorting.2R <- sort(rowSums(counts.ex.2R),decreasing = TRUE)
sorting.AR <- sort(rowSums(counts.ex.AR),decreasing = TRUE)

# create table (reads) with a summary of rowsums, each row one round
reads <- rbind(summary(sorting.1R),summary(sorting.2R),summary(sorting.AR))

rownames(reads) <- c("1st Rd.","2nd Rd.","Both Rds.")

```
   
   
### Frequency of the number of microRNAs raw counts. Data inspection
   
   
The frequencies of the sum of counts per microRNA were computed and plotted with a histogram. The frequencies for the lowest counts sums appeared to be higher. Therefore, this area was zoomed (truncated plots to 300 counts) to be able to observe the frequencies distribution in a clearer way.  
   
   
   
```{r echo=FALSE, warning=FALSE, message=FALSE}

##############
# HISTOGRAMS #
##############

# prepare input for histograms, rowsums of counts matrices per round

rsum.1R <- rowSums(counts.ex.1R)
rsum.2R <- rowSums(counts.ex.2R)
rsum.AR <- rowSums(counts.ex.AR)

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram.freq.png", width = 580, height = 460, type="cairo")

# modify axis limits to plot all raw counts sums and force to generate more x bars than by default with breaks; truncate the visualization to those sections which contain higher frequencies for the rowsums intervals

par(mfrow=c(3,2))
hist(as.numeric(rsum.1R),xlim=c(0,12000),ylim=c(0,60000),breaks=5000,main="Histogram - Raw data Rd1 ExceRpt", ylab="Frequency", xlab= "microRNA counts")

hist(as.numeric(rsum.1R),xlim=c(0,300),ylim=c(0,60000),breaks=20000,main="Histogram - Raw data Rd1 ExceRpt - up to 200 counts", ylab="Frequency", xlab= "microRNA counts")

hist(as.numeric(rsum.2R),xlim=c(0,12000),ylim=c(0,60000),breaks=5000,main="Histogram - Raw data Rd2 ExceRpt", ylab="Frequency", xlab= "microRNA counts")

hist(as.numeric(rsum.2R),xlim=c(0,200),ylim=c(0,60000),breaks=40000,main="Histogram - Raw data Rd2 ExceRpt - up to 200 counts", ylab="Frequency", xlab= "microRNA counts")

hist(as.numeric(rsum.AR),xlim=c(0,12000),ylim=c(0,60000),breaks=5000, main="Histogram - Raw data ExceRpt merged Rds.",ylab="Frequency",xlab= "microRNA counts")

hist(as.numeric(rsum.AR),xlim=c(0,200),ylim=c(0,60000),breaks=50000,main="Histogram - Raw data merged Rds ExceRpt - up to 200 counts",ylab="Frequency",xlab= "microRNA counts")
par(mfrow=c(1,1))
dev.off()

```
   


### Summary table of counts (raw data)
    
Explore summary statistics of the sum of samples counts for each microRNA from raw data by round.
   
```{r echo=FALSE}
# generated previously
reads

```


### Data filtering 
   
```{r}

# Remove low counts, 5 counts cutoff in NLT 2 samples 

keep.1R_5.2 <- rowSums(counts.ex.1R>5)>=2
keep.2R_5.2 <- rowSums(counts.ex.2R>5)>=2
keep.AR_5.2 <- rowSums(counts.ex.AR>5)>=2

filtering_5.2 <- cbind(rbind(table(keep.1R_5.2),round(prop.table(table(keep.1R_5.2)/length(keep.1R_5.2)),2)),rbind(table(keep.2R_5.2),round(prop.table(table(keep.2R_5.2)/length(keep.2R_5.2)),2)),rbind(table(keep.AR_5.2),round(prop.table(table(keep.AR_5.2)/length(keep.AR_5.2)),2)))

colnames(filtering_5.2) <- c("1R_remove", "1R_keep", "2R_remove","2R_keep", "AR_remove", "AR_keep")
rownames(filtering_5.2) <- c("total","relative")

```

#### cutoff: Sum of 5 counts in NLT 2 samples

```{r echo=FALSE}

filtering_5.2 

```   

## Correlations with raw data   
   
   
### Correlations among first and second rounds with raw data
   
In order to compute Pearson's correlation we need to find the overlap between both 1st and 2nd round   
   
```{r echo = FALSE, warning=FALSE, message=FALSE, results='hide'}

################
# CORRELATIONS #
################

# overlap among first and second rounds by using rownames
rounds.overlap.rd <- intersect(rownames(counts.ex.1R),
                            rownames(counts.ex.2R))

# subset each of the 1st and 2nd rounds with the smalls that overlap both rounds
counts.ex.1R.ol <- counts.ex.1R[rounds.overlap.rd,]
counts.ex.2R.ol <- counts.ex.2R[rounds.overlap.rd,]

# check same matrix order

identical(rownames(counts.ex.1R.ol),rownames(counts.ex.2R.ol)) # TRUE


#### RESULTS

# Test for association/correlation between paired microRNAs

### Pearson's correlation

# extract the names of the overlapped smalls

micros.rd <- rownames(counts.ex.1R.ol)

# for each small(x) extract the counts by round (overlapped object by round) and calculate the correlation 
corrFunc.pearson.rd <- function(x) {
  result = cor.test(counts.ex.1R.ol[x,],counts.ex.2R.ol[x,]) # generate a df with the smalls name and statistics ofcorrelation
  data.frame(x, result[c("estimate","p.value","statistic","method")], stringsAsFactors=FALSE)
}

# apply the Pearson's correlation function for each small and transpose it
results.pearson.rd <- t(sapply(micros.rd,corrFunc.pearson.rd))


write.table(results.pearson.rd, file = "/dades/home/aredondo/Projects/HD/results/performance/corr.pearson.rawdata.csv", sep="\t")


```

      
### Correlation plots with raw data
   
    
```{r echo = FALSE , warning=FALSE, message=FALSE}

#####################
# CORRELATION PLOTS #
#####################

###########
# BOXPLOT #
###########

# Subset Pearson's estimates (column 2) as numeric
rd.pearson.estimate <- as.numeric(results.pearson.rd[,2])


png(filename = "/dades/home/aredondo/Projects/HD/results/performance/correlations_rd.png", width = 560, height = 480,type="cairo")

boxplot(rd.pearson.estimate, main="Boxplot of Pearson correlation - Raw data from Rds 1 and 2",ylab="Pearson correlation coefficient",xlab= "Paired microRNA counts")

dev.off()

```
   
   
   
**Statisics for rowSums of all samples for outliers according to boxplot**    
    
Identify the outliers from boxplot (none in this case).    
    
```{r echo=FALSE}

# Summary statistics for Pearson's corr. estimates
summary(rd.pearson.estimate)

# extract statistics and outliers from boxplot
boxplotstats <- boxplot(rd.pearson.estimate)$stats
outliers <- boxplot(rd.pearson.estimate)$out

# in case of outliers (that's not the case), identify them
id_outliers <- which(rd.pearson.estimate %in% outliers)

# find rowsums for the outliers to identify them
rowSums(counts.ex.1R.ol[id_outliers,])


# summarize the statistics from rowsums of the outliers
summary(rowSums(counts.ex.1R.ol[id_outliers,]))

```

## Paired correlations by microRNA of raw data with mean sum counts of all samples    
     
Correlation plot to explore how the mean of sum counts in all samples of each microRNA found in rounds 1 and 2 correlates among these two rounds.     
     
     
```{r echo = FALSE, results='hide', warning=FALSE, message=FALSE}

# Paired correlations 

# method "pearson" 

# common.cor compute smalls that overlap between 1st and second round)
common.cor <- intersect(rownames(counts.ex.1R),
                        rownames(counts.ex.2R))

# subset each matrix by round with common smalls
counts.ex.1R.cor <- counts.ex.1R[common.cor,]
counts.ex.2R.cor <- counts.ex.2R[common.cor,]

# calculate the samples' mean for each small
counts.ex.1R.cor <- apply(counts.ex.1R.cor,1,mean)
counts.ex.2R.cor <- apply(counts.ex.2R.cor,1,mean)

# compare the first 10 correlation values for both rounds
counts.ex.1R.cor[1:10]
counts.ex.2R.cor[1:10]

# compute correlations for each small
cor(counts.ex.1R.cor,counts.ex.2R.cor) # Pearson # ] 0.9988962


###### Correlation plot by microRNA's rowsum mean values 


png(filename = "/dades/home/aredondo/Projects/HD/results/performance/correlation.pearson.rd.png",width = 580, height = 460,type="cairo")
plot(counts.ex.1R.cor, counts.ex.2R.cor, pch = 19, col = "lightblue",main="Paired correlation plot of common microRNAs", xlab="mean samples counts of microRNAS in round 1", ylab="mean samples counts of microRNAS in round 2")
# Regression line
abline(lm(counts.ex.2R.cor ~ counts.ex.1R.cor), col = "red", lwd = 3)
# Pearson correlation
text(paste("Pearson's correlation:", round(cor(counts.ex.1R.cor, counts.ex.2R.cor), 2)), x = 50, y = 50)
dev.off()


```

## Identification of microRNAs
    
### Computing overlaps
   
Filtered normalized data. Do not run this code chunk, as we are not using normalized data in this step.
   
```{r echo= FALSE, message=FALSE, warning=FALSE, results='hide'}

############
# OVERLAPS #
############

# Filtered normalized data

# overlap.n.12 <- intersect(rownames(cpm.1R),rownames(cpm.2R)) 

# overlap.n.1A <- intersect(rownames(cpm.1R),rownames(cpm.AR))

# overlap.n.2A <- intersect(rownames(cpm.2R),rownames(cpm.AR)) 

# overlap.n.12A <- intersect(intersect(rownames(cpm.1R),                                         rownames(cpm.2R)),                                         rownames(cpm.AR)) 

# overlap round 1 and 2 only (not A)
# overlap.n.12o <- overlap.n.12[!(overlap.n.12 %in% overlap.n.12A)]

# overlap round 1 and A only (not 2)
# overlap.n.1Ao <- overlap.n.1A[!(overlap.n.1A %in% overlap.n.12A)]

# overlap round 2 and A only (not 1)
# overlap.n.2Ao <- overlap.n.2A[!(overlap.n.2A %in% overlap.n.12A)]

```   
   
   
   
Raw data.
   
```{r echo=FALSE, results = 'hide', message=FALSE, warning=FALSE}

############
# OVERLAPS #
############

## Unfiltered raw data
# number of smalls by round 

length(rownames(counts.ex.1R)) # 55706
length(rownames(counts.ex.2R)) # 62529
length(rownames(counts.ex.AR)) # 66935

# Compute all overlaps among the 3 rounds: among rounds 1 and 2, 1 and all, 2 and all, 1,2, and all

overlap.12 <- intersect(rownames(counts.ex.1R),rownames(counts.ex.2R)) 

overlap.1A <- intersect(rownames(counts.ex.1R),rownames(counts.ex.AR))

overlap.2A <- intersect(rownames(counts.ex.2R),rownames(counts.ex.AR)) 

overlap.12A <- intersect(intersect(rownames(counts.ex.1R),                                   rownames(counts.ex.2R)),
                                   rownames(counts.ex.AR)) 


# overlap round 1 and 2 only (not A)
overlap.12o <- overlap.12[!(overlap.12 %in% overlap.12A)]

# overlap round 1 and A only (not 2)
overlap.1Ao <- overlap.1A[!(overlap.1A %in% overlap.12A)]

# overlap round 2 and A only (not 1)
overlap.2Ao <- overlap.2A[!(overlap.2A %in% overlap.12A)]

```
   

     
The microRNAs found in each round were exported to a file.     
 
   
   
### Venn Diagram

   
   
```{r echo=FALSE, message=FALSE, warning=FALSE, eval=FALSE}


################
# VENN DIAGRAM #
################


library(gplots)

## Raw data

tmp <- list(rownames(counts.ex.1R), 
            rownames(counts.ex.2R),
            rownames(counts.ex.AR))

names(tmp) = c("Round 1","Round 2","Merged Rounds")
 


# venn function computes overlaps among datasets

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/Venn_raw_data.png",width = 580, height = 460, type="cairo")
venn(tmp)
dev.off()


```

### Identification of microRNAs according to how these intersect
   
   
```{r echo=FALSE}

## Number of sum counts for Round1

# microRNAs that overlap with the 2nd and merged rounds
micros1.2A <- rsum.1R[overlap.12A]

# microRNAs that only overlap with round 2
micros1.2 <- rsum.1R[overlap.12o] # length 0

# microRNAs that only overlap with the merged round only
micros1.A <- rsum.1R[overlap.1Ao]

# microRNAs that only overlap with round 2
micros1.2 <- rsum.1R[overlap.12o]

# microRNAs that do not overlap with any round
micros1 <- rsum.1R[!(names(rsum.1R) %in% unique(c(overlap.12,overlap.1A,overlap.12A)))]


## Number of sum counts for Round2

# microRNAs that overlap with the merged round only
micros2.A <- rsum.2R[overlap.2Ao]

# microRNAs that do not overlap with any round
micros2 <- rsum.2R[!(names(rsum.2R) %in% unique(c(overlap.12,overlap.2A,overlap.12A)))]


## Number of sum counts for merged Round

# microRNAs that do not overlap with any round
microsA <- rsum.AR[!(names(rsum.AR) %in% unique(c(overlap.12A,overlap.1Ao,overlap.2Ao)))]

# Table with smalls according to round and overlaps in columns: overlaps from round  on the left with round(s) on the right e.g. 1.2A (smalls in round 1 that overlap with rounds 2 and A)

coverage <- rbind(cbind(length(micros1),length(micros2),length(microsA),length(micros1.A),length(micros1.2A),length(micros2.A)),          cbind(min(micros1),min(micros2),min(microsA),min(micros1.A),min(micros1.2A),min(micros2.A)),         cbind(max(micros1),max(micros2),max(microsA),max(micros1.A),max(micros1.2A),max(micros2.A)),        cbind(median(micros1),median(micros2),median(microsA),median(micros1.A),median(micros1.2A),median(micros2.A))) 


colnames(coverage) <- c("Rd1","Rd2","RdA","Rd1_ovA","Rd1_ov2A","Rd2_ovA")
rownames(coverage) <- c("n","min","max","median")
coverage

```


### Data Filtering
   
   
```{r, echo=FALSE}


## Subset smalls with filtering criteria: keep for each round not less than the sum of 5 counts in not less than 2 samples ----------------------------------------------------

counts.ex.1R <- counts.ex.1R[keep.1R_5.2,]
counts.ex.2R <- counts.ex.2R[keep.2R_5.2,]
counts.ex.AR <- counts.ex.AR[keep.AR_5.2,]

# Look at the (rowsum of) counts after filtering to identify them by creating the table filt.reads
# Final Summaries

filt.reads <- rbind(summary(rowSums(counts.ex.1R)), summary(rowSums(counts.ex.2R)), summary(rowSums(counts.ex.AR)))

rownames(filt.reads) <- c("1st Rd.","2nd Rd.","Both Rds.")

filt.reads

```
   
After applying this filtering criteria, the overlaps with raw and normalized data are reevaluated. 
  
  
```{r echo=FALSE, message=FALSE, warning=FALSE}

## create again the rowsums counts matrices, this time computed with filtered data
rsum.1R <- rowSums(counts.ex.1R)
rsum.2R <- rowSums(counts.ex.2R)
rsum.AR <- rowSums(counts.ex.AR)


## Compute again overlaps with filtered data

# overlap 1 and 2 rounds
overlap.12 <- intersect(rownames(counts.ex.1R),rownames(counts.ex.2R)) 

# overlap 1 and merged rounds
overlap.1A <- intersect(rownames(counts.ex.1R),rownames(counts.ex.AR))

# overlap 2 and merged rounds
overlap.2A <- intersect(rownames(counts.ex.2R),rownames(counts.ex.AR))

# overlap 1, 2 and merged rounds
overlap.12A <- intersect(intersect(rownames(counts.ex.1R),                                   rownames(counts.ex.2R)),                             rownames(counts.ex.AR))

# select those small that only overlap among rounds 1 and 2(discard those also in merged round)
overlap.12o <- overlap.12[!(overlap.12 %in% overlap.12A)]

# select those small that only overlap among rounds 1 and merged(discard those also in 2nd round)
overlap.1Ao <- overlap.1A[!(overlap.1A %in% overlap.12A)]

# select those small that only overlap among rounds 2 and merged(discard those also in 1st round)
overlap.2Ao <- overlap.2A[!(overlap.2A %in% overlap.12A)]


# extract the smalls for each overlap
micros1.2A <- rsum.1R[overlap.12A]
micros1.2 <- rsum.1R[overlap.12o] # length 0
micros1.A <- rsum.1R[overlap.1Ao]
micros1 <- rsum.1R[!(names(rsum.1R) %in% unique(c(overlap.12,overlap.1A,overlap.12A)))]
micros2.A <- rsum.2R[overlap.2Ao]
micros2 <- rsum.2R[!(names(rsum.2R) %in% unique(c(overlap.12,overlap.2A,overlap.12A)))]
microsA <- rsum.AR[!(names(rsum.AR) %in% unique(c(overlap.12A,overlap.1Ao,overlap.2Ao)))]

# create the table with rows total number of smalls, min, max and median, for each condition in columns: solely in each round in round 1 that overlap with merged  (Rd1_ovA), round1 that overlap with round 2 and merged, and round 2 that overlap with merged
coverage <- rbind(cbind(length(micros1),length(micros2),length(microsA),length(micros1.A),length(micros1.2A),length(micros2.A)),          cbind(min(micros1),min(micros2),min(microsA),min(micros1.A),min(micros1.2A),min(micros2.A)),         cbind(max(micros1),max(micros2),max(microsA),max(micros1.A),max(micros1.2A),max(micros2.A)),        cbind(median(micros1),median(micros2),median(microsA),median(micros1.A),median(micros1.2A),median(micros2.A))) 


colnames(coverage) <- c("Rd1","Rd2","RdA","Rd1_ovA","Rd1_ov2A","Rd2_ovA")
rownames(coverage) <- c("n","min","max","median")
coverage

```     
      

   
### Final Venn Diagram   
   
**Venn Diagram with filtered counts data after applying the last filtering criteria.**
   
```{r echo= FALSE, message=FALSE, warning=FALSE, eval=FALSE}


################
# VENN DIAGRAM #
################

## Final filtered data

tmp.f <- list(rownames(counts.ex.1R), 
            rownames(counts.ex.2R),
            rownames(counts.ex.AR))

names(tmp.f)= c("Round 1","Round 2","Merged Rounds")


png(filename = "/dades/home/aredondo/Projects/HD/results/performance/Venn_final_filtered_data.png",width = 580, height = 460, type="cairo")
venn(tmp.f)
dev.off()

```

  
