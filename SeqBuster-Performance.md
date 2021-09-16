setwd(WD)

library(isomiRs)
library(pheatmap)
library(ggplot2)
library(DESeq2)
library(dplyr)
library(scales)
library(corrplot)

############
# METADATA #
############

# Prepare metadata to list files by condition
metadata <- readxl::read_excel(path = "/dades/home/aredondo/Projects/HD/seqfiles1/#2_RNAsamples_Control_HD_210212.xlsx",sheet=1)

metadata<- data.frame(metadata)
rownames(metadata) <- metadata[,2]

metadata[1:10,1]<- "C"
metadata[11:20,1]<- "HD_PM"
metadata[21:30,1]<- "HD_M" 
metadata <- metadata[,c(2,1)]
colnames(metadata) <- c("id","condition")

metadata$id <- paste("short_",metadata$id,"_trimmed.fastq.mirna")
metadata$id <- gsub(" ", "", metadata$id)

## Summarize the isomiRs counts matrix 

###############
# FIRST ROUND #
###############

#### DATA PREPARATION

# Prepare list of files

InDir <- "/dades/home/aredondo/Projects/HD/seqfiles1/processed/collapse/seqbuster/"
fn_list <- list.files(path=InDir)
sel <- endsWith(fn_list, "mirna")
fn_list <- fn_list[sel]

# Include files with complete path 

fun <- function(x){
        paste(InDir,x,sep = "")
                  }

fn_list <- lapply(fn_list,fun)

# Check all files were listed

length(fn_list) # 30
length(metadata$id) # 30
length(unique(fn_list,metadata$id)) # 30


#### SUMMARIZE COUNT MATRIX 

## Collapse 1st Round -------------------------------------------

# Loads miRNA annotation from seqbuster
ids.1R <- isomiRs::IsomirDataSeqFromFiles(fn_list, coldata=metadata) # Total samples filtered due to low number of hits: 0

# Create count matrix
ids.1R <- isomiRs::isoCounts(ids.1R)
ma.1R <- SummarizedExperiment::assay(ids.1R)
dim(ma.1R) 

# Explore reads
sorting.1R <- sort(rowSums(ma.1R),decreasing = TRUE)
summary(sorting.1R)

###############
# SECOND ROUND #
###############

#### DATA PREPARATION

# Prepare list of files

InDir <- "/dades/home/aredondo/Projects/HD/seqfiles2/processed/collapse/seqbuster/"
fn_list <- list.files(path=InDir)
sel <- endsWith(fn_list, "mirna")
fn_list <- fn_list[sel]

# Include files with complete path 

fun <- function(x){
        paste(InDir,x,sep = "")
                  }

fn_list <- lapply(fn_list,fun)

# Check all files were listed

length(fn_list) # 30
length(metadata$id) # 30
length(unique(fn_list,metadata$id)) # 30

#### SUMMARIZE COUNT MATRIX 

## Collapse 2nd Round -------------------------------------------

# Loads miRNA annotation from seqbuster
ids.2R <- isomiRs::IsomirDataSeqFromFiles(fn_list, coldata=metadata) # Total samples filtered due to low number of hits: 0

# Create count matrix
ids.2R <- isomiRs::isoCounts(ids.2R)
ma.2R <- SummarizedExperiment::assay(ids.2R)
dim(ma.2R)

# Explore reads
sorting.2R <- sort(rowSums(ma.2R),decreasing = TRUE)
summary(sorting.2R) 

#################
# MERGED ROUNDS #
#################

#### DATA PREPARATION

# Prepare list of files

InDir <- "/dades/home/aredondo/Projects/HD/seqfiles/processed/collapse/seqbuster/"
fn_list <- list.files(path=InDir)
sel <- endsWith(fn_list, "mirna")
fn_list <- fn_list[sel]

# Include files with complete path 

fun <- function(x){
        paste(InDir,x,sep = "")
                  }

fn_list <- lapply(fn_list,fun)


# Check all files were listed

length(fn_list) # 30
length(metadata$id) # 30
length(unique(fn_list,metadata$id)) # 30

#### SUMMARIZE COUNT MATRIX 

## Collapse Both Rounds -------------------------------------------

# Loads miRNA annotation from seqbuster
ids.AR <- isomiRs::IsomirDataSeqFromFiles(fn_list, coldata=metadata) # Total samples filtered due to low number of hits: 0

# Create count matrix
ids.AR <- isomiRs::isoCounts(ids.AR)
ma.AR <- SummarizedExperiment::assay(ids.AR)
dim(ma.AR) 

# Explore reads
sorting.AR <- sort(rowSums(ma.AR),decreasing = TRUE)
summary(sorting.AR) 

### Comparative on the number of counts by round
   
summary.table <- cbind(summary(sorting.1R),summary(sorting.2R),summary(sorting.AR))
colnames(summary.table) <- c('ma.1R','ma.2R','ma.AR')
summary.table


####################### EVALUATE FOR EACH ROUND #######################################


## Frequency of the number of microRNAs raw counts. Data inspection
 
 ##############
# HISTOGRAMS #
##############

rsum.1R <- rowSums(ma.1R)


png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram.freq1R.png",width = 580, height = 460,type="cairo")
hist(as.numeric(rsum.1R),xlim=c(0,7850),breaks=2617,main="Histogram - Raw data Rd1",ylab="Frequency",xlab= "microRNA counts")
dev.off()

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram2.freq1R.png",width = 580, height = 460,type="cairo")
hist(as.numeric(rsum.1R),xlim=c(0,1000),breaks=2617,main="Histogram - Raw data Rd1",ylab="Frequency",xlab= "microRNA counts")
dev.off()

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram3.freq1R.png",width = 580, height = 460,type="cairo")
hist(as.numeric(rsum.1R),xlim=c(0,200),breaks=2617,main="Histogram - Raw data Rd1",ylab="Frequency",xlab= "microRNA counts")
dev.off()


### Obtain frequencies numerically as per the histogram (code not required)

identifier.1R <- cut(rsum.1R, breaks=seq(0, 7851, 3))  # max value as multiple of 3
freq.1R <- table(cut(rsum.1R, breaks=seq(0, 7851, 3)))

# x-axis as the second term of the interval e.g. [0,3] as 3, computed as seq(3, 7851, 3)

# Now we have the frequencies by max. value of count range 
freq.1R <- data.frame(cbind(freq.1R,rownames(freq.1R),seq(3, 7851, 3)))
colnames(freq.1R) <- c('frequency', 'range','cnt.1R')

# Incoporate microRNAs names on the matrix

names(identifier.1R) <- rownames(ma.1R)
identifier.1R <- data.frame(identifier.1R)
# strsplit(as.character(identifier.1R[,1]),",",perl = TRUE) separates both terms (first term of the range and second term of the range)

# keep second term and clean it from brackets
ident2clean.1R <- sapply(strsplit(as.character(identifier.1R[,1]),",",perl = TRUE), "[", 2 )

microbycountrange.1R <- as.numeric(gsub("\\]","",ident2clean.1R))
names(microbycountrange.1R) <- rownames(ma.1R)
# The differences between microbycountrange.1R, identifier.1R, and rsum.1R is that microbycountrange.1R vector establishes to which frequency group has been added (clean version), while identifier.1R shows the range, and rsum.1R indicates the total number of counts. 

#####----------------------------------

############
# OVERLAPS #
############

# Unfiltered normalized data

length(rownames(ma.1R)) 
length(rownames(ma.2R)) 
length(rownames(ma.AR)) 

overlap.12 <- intersect(rownames(ma.1R),rownames(ma.2R)) 
length(overlap.12)
overlap.1A <- intersect(rownames(ma.1R),rownames(ma.AR))
length(overlap.1A)
overlap.2A <- intersect(rownames(ma.2R),rownames(ma.AR)) 
length(overlap.2A)
overlap.12A <- intersect(intersect(rownames(ma.1R),
                                   rownames(ma.2R)),
                                   rownames(ma.AR)) 
length(overlap.12A) 


# overlap round 1 and 2 only (not A)
overlap.12o <- overlap.12[!(overlap.12 %in% overlap.12A)]
length(overlap.12o)

# overlap round 1 and A only (not 2)
overlap.1Ao <- overlap.1A[!(overlap.1A %in% overlap.12A)]
length(overlap.1Ao) 

# overlap round 2 and A only (not 1)
overlap.2Ao <- overlap.2A[!(overlap.2A %in% overlap.12A)]
length(overlap.2Ao) 



################
# VENN DIAGRAM #
################


library(gplots)

tmp <- list(rownames(ma.1R), 
            rownames(ma.2R),
            rownames(ma.AR))

names(tmp) = c("Round 1","Round 2","Merged Rounds")

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/Venn_raw_data.png",width = 580, height = 460, type="cairo") 
venn(tmp)
dev.off()

#######

library(VennDiagram)

VennDiagram::venn.diagram(tmp, 
  fill = c("cornflowerblue", "yellow", "darkorchid1"),
  "/dades/home/aredondo/Projects/HD/results/performance/Venn_raw_data.tiff")

## Number of sum counts for Round1

# microRNAs that overlap with the 2nd and merged rounds
micros1.2A <- rsum.1R[overlap.12A]
length(micros1.2A) # 211
summary(micros1.2A)

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram.freq1R.2A.png",width = 580, height = 460,type="cairo")
hist(as.numeric(micros1.2A),xlim=c(0,7850),breaks=2617,main="Histogram - Raw data Rd1 overlapping 2Rd and merged Rd",ylab="Frequency",xlab= "microRNA counts")
dev.off()

# microRNAs that only overlap with the merged round only
micros1.A <- rsum.1R[overlap.1Ao]
length(micros1.A) 
summary(micros1.A)

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram.freq1R.A.png",width = 580, height = 460,type="cairo")
hist(as.numeric(micros1.A),xlim=c(0,18),breaks=9,main="Histogram - Raw data Rd1 overlapping merged Rd only",ylab="Frequency",xlab= "microRNA counts")
dev.off()

# microRNAs that do not overlap with any round
micros1 <- rsum.1R[!(names(rsum.1R) %in% unique(c(overlap.12,overlap.1A,overlap.12A)))]
micros1
length(micros1) 
min(micros1) 
max(micros1) 
median(micros1) 

## Correlations among first and second rounds with raw data
   
```{r warning=FALSE, message=FALSE}

################
# CORRELATIONS #
################


rounds.overlap.rd <- intersect(rownames(ma.1R),
                            rownames(ma.2R))

ma.1R.ol <- ma.1R[rounds.overlap.rd,]
ma.2R.ol <- ma.2R[rounds.overlap.rd,]

# check same matrix order

identical(rownames(ma.1R.ol),rownames(ma.2R.ol)) # TRUE


#### RESULTS

# Test for association/correlation between paired microRNAs

# Pearson's correlations

micros.rd <- rownames(ma.1R.ol)

corrFunc.pearson.rd <- function(x) {
  result = cor.test(ma.1R.ol[x,],ma.2R.ol[x,])
  data.frame(x, result[c("estimate","p.value","statistic","method")], 
             stringsAsFactors=FALSE)
}

results.pearson.rd <- t(sapply(micros.rd,corrFunc.pearson.rd))


# Spearman's correlations

corrFunc.spearman.rd <- function(x) {
  result = cor.test(ma.1R.ol[x,],ma.2R.ol[x,], method ="spearman")
  data.frame(x, result[c("estimate","p.value","statistic","method")], 
             stringsAsFactors=FALSE)
}

results.spearman.rd <- t(sapply(micros.rd,corrFunc.spearman.rd))

### Correlation plots for raw data


   
```{r warning=FALSE, message=FALSE}

#####################
# CORRELATION PLOTS #
#####################

###########
# BOXPLOT #
###########

rd.pearson.estimate <- as.numeric(results.pearson.rd[,2])
rd.spearman.estimate <- as.numeric(results.spearman.rd[,2])

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/boxplot.pearson.rd.png",width = 560, height = 480,type="cairo")
boxplot(rd.pearson.estimate, main="Boxplot of Pearson correlation - Raw data from Rds 1 and 2",ylab="Pearson correlation coefficient",xlab= "Paired microRNA counts")
dev.off()


png(filename = "/dades/home/aredondo/Projects/HD/results/performance/boxplot.spearman.rd.png",width = 560, height = 480,type="cairo")
boxplot(rd.spearman.estimate, main="Boxplot of Spearman correlation - Raw data from Rds 1 and 2",ylab="Spearman correlation coefficient",xlab= "Paired microRNA counts")

#############
# HISTOGRAM #
#############

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram.pearson.rd.png",width = 580, height = 460,type="cairo")
hist(rd.pearson.estimate, main="Histogram of Pearson correlation - Raw data from Rds 1 and 2",xlab= "Pearson correlation coefficients")
dev.off()

png(filename = "/dades/home/aredondo/Projects/HD/results/performance/histogram.spearman.rd.png",width = 580, height = 460,type="cairo")
hist(rd.spearman.estimate, main="Histogram of Spearman correlation - Raw data from Rds 1 and 2",xlab= "Spearman correlation coefficients")
dev.off()

## Paired correlations by microRNA of raw data with mean sum counts     
     
     
```{r}

library(corrplot)
# Correlations 

# method "pearson" "spearman"


common.cor <- intersect(rownames(ma.1R),
                        rownames(ma.2R))

ma.1R.cor <- ma.1R[common.cor,]
ma.2R.cor <- ma.2R[common.cor,]

ma.1R.cor <- apply(ma.1R.cor,1,mean)
ma.2R.cor <- apply(ma.2R.cor,1,mean)

ma.1R.cor[1:10]
ma.2R.cor[1:10]

cor(ma.1R.cor,ma.2R.cor) # Pearson # ] 0.9988962
cor(ma.1R.cor,ma.2R.cor,method = "spearman") # 0.9716425

###################### PLOT by microRNA's mean values ######################


png(filename = "/dades/home/aredondo/Projects/HD/results/performance/correlation.pearson.rd.png",width = 580, height = 460,type="cairo")
plot(ma.1R.cor, ma.2R.cor, pch = 19, col = "lightblue")
# Regression line
abline(lm(ma.2R.cor ~ ma.1R.cor), col = "red", lwd = 3)
# Pearson correlation
text(paste("Pearson's correlation:", round(cor(ma.1R.cor, ma.2R.cor), 2)), x = 50, y = 50)
dev.off()

## microRNAs not found in second Round with raw data

Coverage implications.



# Overlaps among rounds, summary -----------------------------------------------

length(rownames(ma.1R)) 

length(rownames(ma.2R))

length(rownames(ma.AR)) 

first.second <- intersect(rownames(ma.1R),rownames(ma.2R))
length(first.second) 

first.all <- intersect(rownames(ma.1R),rownames(ma.AR))
length(first.all) 

second.all<- intersect(rownames(ma.2R),rownames(ma.AR))
length(second.all) 

three.rounds <- intersect(intersect(rownames(ma.1R),rownames(ma.2R)),
                          rownames(ma.AR))
length(three.rounds) 
          

# Subsetting looses ------------------------------------------------------------

# Subset first and second round for non-coincident microRNAs among them 

ma.1R.lost <- ma.1R[-which(rownames(ma.1R) %in% first.second),]
dim(ma.1R.lost) 

ma.2R.lost <- ma.2R[-which(rownames(ma.2R) %in% first.second),]
dim(ma.2R.lost) 


# Subset merged round for non-coincident microRNAs with original rounds

ma.AR.gains <- ma.AR[-which(rownames(ma.AR) %in% three.rounds),]
dim(ma.AR.gains) 


# Summaries of non-detected microRNAs-------------------------------------------

summary.lost.1R.rd <- t(apply(data.frame(ma.1R.lost),1,summary))
summary.lost.2R.rd <- t(apply(data.frame(ma.2R.lost),1,summary))
summary.gain.AR.rd <- t(apply(data.frame(ma.AR.gains),1,summary))

# define a list of all rows

df.wh.1R <- seq(1:length(rownames(ma.1R.lost)))
df.wh.2R <- seq(1:length(rownames(ma.2R.lost)))
df.wh.AR <- seq(1:length(rownames(ma.AR.gains)))



# Functions to obtain samples that contain counts

whichFunc.1R <- function(x){
   wh.1R <- which(ma.1R.lost[x,]!=0)
}

whichFunc.2R <- function(x){
   wh.2R <- which(ma.2R.lost[x,]!=0)
}

whichFunc.AR <- function(x){
   wh.AR <- which(ma.AR.gains[x,]!=0)
}

# apply functions

toPaste.1R <- sapply(df.wh.1R,whichFunc.1R)
toPaste.2R <- sapply(df.wh.2R,whichFunc.2R)          
toPaste.AR <- sapply(df.wh.AR,whichFunc.AR)

# Functions to convert list into a string

whichPaste.1R <- function(x){
   wh.1R.p <- paste(toPaste.1R[x],collapse=" ")
} 

whichPaste.2R <- function(x){
   wh.2R.p <- paste(toPaste.2R[x],collapse=" ")
} 

whichPaste.AR <- function(x){
   wh.AR.p <- paste(toPaste.AR[x],collapse=" ")
} 

# apply functions

wh.1R <- sapply(df.wh.1R,whichPaste.1R) 
wh.2R <- sapply(df.wh.2R,whichPaste.2R) 
wh.AR <- sapply(df.wh.AR,whichPaste.AR) 
   

## Include new data to summary dataframes

summary.lost.1R.rd <- cbind(summary.lost.1R.rd,wh.1R)
summary.lost.2R.rd <- cbind(summary.lost.2R.rd,wh.2R)
summary.gain.AR.rd <- cbind(summary.gain.AR.rd,wh.AR)   

## Clean new data

summary.lost.1R.rd <- gsub("c","",summary.lost.1R.rd)
summary.lost.1R.rd <- gsub("\\(","",summary.lost.1R.rd)
summary.lost.1R.rd <- gsub("\\)","",summary.lost.1R.rd)

summary.lost.2R.rd <- gsub("c","",summary.lost.2R.rd)
summary.lost.2R.rd <- gsub("\\(","",summary.lost.2R.rd)
summary.lost.2R.rd <- gsub("\\)","",summary.lost.2R.rd)

summary.gain.AR.rd <- gsub("c","",summary.gain.AR.rd)
summary.gain.AR.rd <- gsub("\\(","",summary.gain.AR.rd)
summary.gain.AR.rd <- gsub("\\)","",summary.gain.AR.rd)

## Complete data frame with all annotated microRNAs
  

###############################
# FINAL DATA FRAME ALL COUNTS #
###############################

# Data frame for the sum of all raw data counts

fdf1R <- as.data.frame(sort(rowSums(ma.1R),decreasing=TRUE))
fdf1R$row.s.1r <- fdf1R[,1]
fdf1R$micro.1r <- rownames(fdf1R)
fdf1R <- fdf1R[,c(3,2)]

fdf2R <- as.data.frame(sort(rowSums(ma.2R),decreasing=TRUE))
fdf2R$row.s.2r <- fdf2R[,1]
fdf2R$micro.2r <- rownames(fdf2R)
fdf2R <- fdf2R[,c(3,2)]

fdfAR <- as.data.frame(sort(rowSums(ma.AR),decreasing=TRUE))
fdfAR$row.s.ar <- fdfAR[,1]
fdfAR$micro.ar <- rownames(fdfAR)
fdfAR <- fdfAR[,c(3,2)]

# Bind rows in 1R and in A 
fdf <- fdfAR
fdf <- cbind(fdf, fdf1R[,"micro.1r"][match(rownames(fdf), rownames(fdf1R))])
fdf <- cbind(fdf, fdf1R[,"row.s.1r"][match(rownames(fdf), rownames(fdf1R))])

# Bind rows in 1R and not in A 

length(intersect(rownames(ma.1R),
                 rownames(ma.2R))) 

length(intersect(rownames(ma.1R),
                 rownames(ma.AR))) 

add1R <- fdf1R[-(which(rownames(fdf1R) %in% rownames(fdfAR))),]
dim(add1R) # 7 2

fdf <- bind_rows(fdf,add1R)
colnames(fdf)[3:4] <- c("micro.1r","row.s.1r")


# Bind rows in 2R and in A 
length(intersect(rownames(ma.2R),
                 rownames(ma.AR))) 

fdf <- cbind(fdf, fdf2R[,"micro.2r"][match(rownames(fdf), rownames(fdf2R))])
fdf <- cbind(fdf, fdf2R[,"row.s.2r"][match(rownames(fdf), rownames(fdf2R))])
colnames(fdf)<- c("micro.ar","row.s.ar","micro.1r","row.s.1r","micro.2r","row.s.2r")

# Bind rows in 2R and not in A 
length(intersect(rownames(ma.1R),
                 rownames(ma.2R))) 

length(intersect(rownames(ma.2R),
                 rownames(ma.AR))) 

length(rownames(ma.2R))

add2R <- fdf2R[-(which(rownames(fdf2R) %in% rownames(fdfAR))),]
dim(add2R) 

fdf <- bind_rows(fdf,add2R)
colnames(fdf)[5:6] <- c("micro.2r","row.s.2r")

head(fdf)
