setwd(WD)

library(DESeq2)
library(DiscriMiner)
library(lattice)


## load metadata object 

load(file= paste(WD,"metadata.RData",sep=""))
metadata

## Subset metadata for M vs C

metadata <- metadata[c(1:10,21:30),]

colData <- data.frame(metadata$condition)
rownames(colData) <- metadata$id
colnames(colData) <- c("condition")

##ma-> la matriu amb counts


load(file=paste(WD,"/dades/home/aredondo/Projects/HD/seqfiles/processed/excerpt/exceRpt_smallRNAQuants_ReadCounts.RData",sep="")
l
# bind the different small RNAs into a single object
counts.ex.AR <- exprs.gencode
load(file = "C:/users/avist/Documents/R/tfm/results/counts.ex.pos.RData")
counts.ex <- counts.ex.AR[,counts.ex.pos]

# select the type of small RNAs 
counts.ex <- counts.ex[apply(counts.ex>5,1,sum)>=2,]
ma <- counts.ex
ma <- ma[,c(1:10,21:30)]

dim(ma) # 194 20

idx.ma <- grep("snoR",rownames(ma))
ma<- ma[idx.ma,]

dds.ex<- DESeqDataSetFromMatrix(countData =  round(ma), 
                                colData = colData, 
                                design= ~ condition)

rld.ex <- rlog(dds.ex, blind = TRUE)

## Subset to snoRNAs


norm<-assay(rld.ex)


Y <- as.factor(metadata$condition)
X <- t(as.matrix(norm))

set.seed(121)

resultats <- plsDAres(variables=X, group=Y, validation = NULL, learn = NULL, test = NULL, tol = 0.01, nperm = 50, refinment = TRUE, vip = 1.0)
#resultats$VIPs <- resultats3$VIPs[resultats3$VIPs$vip.value > 1.0,]