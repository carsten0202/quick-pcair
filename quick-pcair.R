#!/usr/bin/env Rscript

# This script is inspired from:
# https://bioconductor.org/packages/devel/bioc/vignettes/GENESIS/inst/doc/pcair.html

# -%  Process Arguments  %-

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3 || length(args) > 4) {
    stop("Usage: process_matrix.R <plink file without extension> <kinship matrix> <prefix for output files> [file with subject ids to exclude]")
}

plinkfile  <- "Geminakar_PLUS_b37_final"
kinfile    <- "kinship_matrix.kinship"
outputfile <- "tester"
exclfile   <- "QCfail_remove_individuals.txt"

plinkfile  <- args[1]  # First input file
kinfile    <- args[2]  # Second input file
outputfile <- args[3]   # Output file
exclfile   <- ifelse(length(args) == 4, args[4], NULL)  # Optional argument

eivalfile  <- paste0(outputfile, ".eigenvalues.tsv")
eivecfile  <- paste0(outputfile, ".eigenvectors.tsv")
pca12file  <- paste0(outputfile, ".pcair_1v2.png")
pca34file  <- paste0(outputfile, ".pcair_3v4.png")
pcarelfile <- paste0(outputfile, ".pcrelate_1v2.png")

excludeids <- if (!is.null(exclfile)) unique(scan(exclfile, what=character())) else list()


# -%  Set library paths and load libraries  %-

library(GENESIS)
library(GWASTools)
library(Matrix)
library(SNPRelate)


# -%  Process Plink files and fetch 'pruned'  %-

gdsfile <- snpgdsBED2GDS(
    bed.fn = paste0(plinkfile, ".bed"),    bim.fn = paste0(plinkfile,  ".bim"), 
    fam.fn = paste0(plinkfile, ".fam"), out.gdsfn = paste0(outputfile, ".gds")
)
gds <- snpgdsOpen(gdsfile)

snpset <- snpgdsLDpruning(gds, method="corr", slide.max.bp=10e6, ld.threshold=sqrt(0.1), verbose=FALSE)
pruned <- unlist(snpset, use.names=FALSE)

sample_ids <- read.gdsn(index.gdsn(gds, "sample.id"))
includeids <- setdiff(sample_ids, excludeids)

snpgdsClose(gds)


# -%  Load KINSHIP File  %-

kinmat <- read.table(kinfile, header=TRUE, row.names=2, check.names = FALSE)
kinmat[[1]] <- NULL
dense_matrix <- as.matrix(kinmat/2)
if (!all.equal(dense_matrix, t(dense_matrix))) {
    stop("The data.frame is not symmetrical.")
}
KINGmat <- Matrix(dense_matrix, sparse = TRUE)


# -%  Run PCAiR on pruned SNPs and save the eigen(vals/vecs)  %-

HapMap_geno <- GdsGenotypeReader(filename = gdsfile)
HapMap_genoData <- GenotypeData(HapMap_geno)
mypcair <- pcair(HapMap_genoData, kinobj = KINGmat, divobj = KINGmat, snp.include = pruned, sample.include = includeids)

write.table(mypcair$values,  file=eivalfile, row.names=FALSE, col.names=FALSE, sep="\t")
write.table(mypcair$vectors, file=eivecfile, row.names=TRUE,  col.names=NA,    sep="\t", quote=FALSE)


# -%  Plot top 1,2 and 3,4 PCs  %-

png(filename = pca12file, width = 1024, height = 1024, units = "px", pointsize = 12)
plot(mypcair)

png(filename = pca34file, width = 1024, height = 1024, units = "px", pointsize = 12)
plot(mypcair, vx = 3, vy = 4)

graphics.off()


# -%  Run PC-Relate and Plot it  %-

HapMap_genoData <- GenotypeBlockIterator(HapMap_genoData, snpInclude=pruned)
mypcrelate <- pcrelate(HapMap_genoData, pcs = mypcair$vectors[,1:2], training.set = mypcair$unrels, sample.include=includeids, BPPARAM = BiocParallel::SerialParam())

png(filename = pcarelfile, width = 1024, height = 1024, units = "px", pointsize = 12)
plot(mypcrelate$kinBtwn$k0, mypcrelate$kinBtwn$kin, xlab="k0", ylab="kinship")

graphics.off()



# -%  Extra stuff we didn't add  %-

# A function is provided for making a genetic relationship matrix (GRM). Using a threshold for kinship will create a sparse matrix by setting kinship for pairs less than the threshold to 0. This can be useful to reduce memory usage for very large sample sizes.

#iids <- as.character(getScanID(HapMap_genoData))
#pcrelateToMatrix(mypcrelate, sample.include = iids[1:5], thresh = 2^(-11/2), scaleKin = 2)

# Reference Population Samples

# As PCA is an unsupervised method, it is often difficult to identify what population structure each of the top PCs represents. In order to provide some understanding of the inferred structure, it is sometimes recommended to include reference population samples of known ancestry in the analysis. If the data set contains such reference population samples, we may want to make sure that these reference population samples are included in the “unrelated subset.” This can be accomplished by setting the input unrel.set equal to a vector, IDs, of the individual IDs for the reference population samples.

#mypcair <- pcair(HapMap_genoData, kinobj = KINGmat, divobj = KINGmat, snp.include = pruned, unrel.set = IDs)


# Partition a Sample without Running PCA

# It may be of interest to partition a sample into an ancestry representative “unrelated subset” of individuals and a “related subset” of individuals without performing a PCA. The pcairPartition function, which is called within the pcair function, enables the user to do this.

#part <- pcairPartition(kinobj = KINGmat, divobj = KINGmat)

# As with the pcair function, the input unrel.set can be used to specify certain individuals that must be part of the “unrelated subset.”

