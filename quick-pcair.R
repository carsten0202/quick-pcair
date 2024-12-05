#!/usr/bin/env Rscript

# This script is inspired from:
# https://bioconductor.org/packages/devel/bioc/vignettes/GENESIS/inst/doc/pcair.html

#
# -%  Process Arguments  %-

# Load necessary libraries for processing arguments
library(optparse)

# Define CLI options
option_list <- list(
    make_option(c("-p", "--plink"), type = "character", help = "Plink input file without extension [required]", metavar = "FILE"),
    make_option(c("-e", "--exclude"), type = "character", help = "File with sample IDs to exclude", metavar = "FILE"),
    make_option(c("-i", "--include"), type = "character", help = "File with sample IDs to include", metavar = "FILE"),
    make_option(c("-k", "--kinship"), type = "character", help = "File with knship matrix, values 0 through 1", metavar = "FILE"),
    make_option(c("-o", "--output"), type = "character", help = "Prefix for output files with PCA results [required]", metavar = "FILE"),
    make_option(c("-t", "--threads"), type = "integer", default = 1, help = "Number of threads to use [default: %default]")
)

# Add a description (generic information about the script)
description <- "
This script performs PCA analysis on genetic data in Plink format.\n
It allows optional inclusion or exclusion of specific samples and supports multithreading for faster computation.
"

# Add an epilogue (optional additional info, e.g., citation or usage example)
epilogue <- "
Due to the Plink practice of joining family and individual ids as FID_IID or FID-IID the sample names in the include
and exclude arguments will be checked both against the IID column and the combined FID IID ids.

Avoid using the characters '-' and '_' in include/exclude sample names, as they will behave spuriously when matching.

Example usage:
./quick-pcair --input dataset.gds --exclude exclude_samples.txt --output pca_results.txt --threads 4
"

# Parse the command-line arguments
opt_parser <- OptionParser(option_list = option_list, description = description, epilogue = epilogue)
opt <- parse_args(opt_parser)

# Validate required arguments
if (is.null(opt$plink) || is.null(opt$output)) {
    print_help(opt_parser)
    stop("Input and output files are required!", call. = FALSE)
}

# FOR TESTING: opt <- list(plink="decode_final_b38_plus", output="testing", include="glostrup_T2D_female_ids.txt", threads=8)

kingKfile <- paste0(opt$output, ".KINGkinship.png")
eivalfile <- paste0(opt$output, ".eigenvalues.tsv")
eivecfile <- paste0(opt$output, ".eigenvectors.tsv")
pca12file <- paste0(opt$output, ".pcair_1v2.png")
pca34file <- paste0(opt$output, ".pcair_3v4.png")
pcrelfile <- paste0(opt$output, ".pcrelate_1v2.png")



#
# -%  Set library paths and load libraries  %-

library(GENESIS)
suppressMessages(library(GWASTools))
library(Matrix)
suppressMessages(library(SNPRelate))



#
# -%  Process Plink files and Handle sample inclusion/exclusion if provided  %-

gdsfile <- snpgdsBED2GDS(
    bed.fn = paste0(opt$plink, ".bed"),    bim.fn = paste0(opt$plink,  ".bim"), 
    fam.fn = paste0(opt$plink, ".fam"), out.gdsfn = paste0(opt$output, ".gds"),
    family=TRUE
)
gds <- snpgdsOpen(gdsfile)

gds_sample_orig <- read.gdsn(index.gdsn(gds, "sample.id"))
gds_sample_fids <- read.gdsn(index.gdsn(gds, "sample.annot/family"))
gds_sample_iids <- mapply(FUN=function(x,y) rev(strsplit(x,y)[[1]])[1], gds_sample_orig, paste0(gds_sample_fids, "-"))

if (!is.null(opt$exclude)) {
    if (!file.exists(opt$exclude)) {
        stop("Exclude file does not exist: ", opt$exclude)
    }
    samples_exclude <- unique(scan(opt$exclude, what=character(), quiet=TRUE)) # readLines(opt$exclude)i
    cat(opt$exclude, "- Found ", length(samples_exclude), "potential sample names in exclude-list\n")
} else {
    samples_exclude <- c()
}
if (!is.null(opt$include)) {
    if (!file.exists(opt$include)) {
        stop("Include file does not exist: ", opt$include)
    }
    samples_include <- unique(scan(opt$include, what=character(), quiet=TRUE)) # readLines(opt$include)
    cat(opt$include, "- Found ", length(samples_include), "potential sample names in include-list\n")
} else {
    samples_include <- gds_sample_orig
}

x <- c(gds_sample_orig, gds_sample_iids)
sample_ids <- unique(na.omit(ifelse(x %in% samples_include & ! x %in% samples_exclude, gds_sample_orig, NA)))

cat("Including", length(sample_ids), "samples for analysis...\n")



#
# -%  Load or Calculate KINSHIP File  %-

if (is.null(opt$kinship)) {
    # Incorporate with pedigree information
    cat("Perforning KING robust kinship calculations with", opt$threads, "threads...\n")
    family.id <- gds_sample_fids[match(sample_ids, gds_sample_orig)]
    ibd.robust <- snpgdsIBDKING(gds, sample.id=sample_ids, family.id=family.id, num.thread=opt$threads)
    KINGmat <- Matrix(ibd.robust$kinship, dimnames=list(ibd.robust$sample.id, ibd.robust$sample.id), sparse=TRUE)

    # Pairs of individuals
    dat <- snpgdsIBDSelection(ibd.robust)
    png(filename = kingKfile, width = 1024, height = 1024, units = "px", pointsize = 12)
    plot(dat$IBS0, dat$kinship, xlab="Proportion of Zero IBS", ylab="Estimated Kinship Coefficient (KING-robust)")
    dev.off()
    cat("KING kinship completed.\n")
} else {
    kinmat <- read.table(kinfile, header=TRUE, row.names=2, check.names = FALSE)
    kinmat[[1]] <- NULL
    dense_matrix <- as.matrix(kinmat/2)
    if (!all.equal(dense_matrix, t(dense_matrix))) {
        stop("The data.frame is not symmetrical.")
    }
    KINGmat <- Matrix(dense_matrix, sparse = TRUE)
}



#
# -%  Perform LD pruning  %-

cat("Performing LD pruning using snpgdsLDpruning from SNPRelate with", opt$threads, "threads...\n")

snpset <- snpgdsLDpruning(gds, method="corr", slide.max.bp=10e6, ld.threshold=sqrt(0.1), verbose=FALSE, sample.id=sample_ids, num.thread=opt$threads)
pruned <- unlist(snpset, use.names=FALSE)

snpgdsClose(gds)
 
cat("PCAiR completed. Results saved to:", opt$output, "\n")



#
# -%  Run PCAiR on pruned SNPs and save the eigen(vals/vecs)  %-

cat("Performing PCAiR with", opt$threads, "threads...\n")

HapMap_geno <- GdsGenotypeReader(filename = gdsfile)
HapMap_genoData <- GenotypeData(HapMap_geno)
mypcair <- pcair(HapMap_genoData, kinobj=KINGmat, divobj=KINGmat, snp.include=pruned, sample.include=sample_ids, num.cores=opt$threads)

write.table(mypcair$values,  file=eivalfile, row.names=FALSE, col.names=FALSE, sep="\t")
write.table(mypcair$vectors, file=eivecfile, row.names=TRUE,  col.names=NA,    sep="\t", quote=FALSE)

# -%  Plot top 1,2 PCs  %-
png(filename = pca12file, width = 1024, height = 1024, units = "px", pointsize = 12)
plot(mypcair)

# -%  Plot top 3,4 PCs  %-
png(filename = pca34file, width = 1024, height = 1024, units = "px", pointsize = 12)
plot(mypcair, vx = 3, vy = 4)

graphics.off()

cat("PCAiR completed. Results saved to:\n", 
    eivalfile, "\n",
    eivecfile, "\n",
    pca12file, "\n",
    pca34file, "\n")



#
# -%  Run PC-Relate and Plot it  %-

if (TRUE) {
    HapMap_genoData <- GenotypeBlockIterator(HapMap_genoData, snpInclude=pruned)
    mypcrelate <- pcrelate(HapMap_genoData, pcs=mypcair$vectors[,1:2], training.set=mypcair$unrels, sample.include=sample_ids, BPPARAM=BiocParallel::SnowParam(opt$threads))

    png(filename = pcrelfile, width = 1024, height = 1024, units = "px", pointsize = 12)
    plot(mypcrelate$kinBtwn$k0, mypcrelate$kinBtwn$kin, xlab="k0", ylab="kinship")
}

graphics.off()



#
# -%  Extra stuff we didn't add  %-

# Reference Population Samples
# As PCA is an unsupervised method, it is often difficult to identify what population structure each of the top PCs represents. In order to provide some understanding of the inferred structure, it is sometimes recommended to include reference population samples of known ancestry in the analysis. If the data set contains such reference population samples, we may want to make sure that these reference population samples are included in the “unrelated subset.” This can be accomplished by setting the input unrel.set equal to a vector, IDs, of the individual IDs for the reference population samples.
#mypcair <- pcair(HapMap_genoData, kinobj = KINGmat, divobj = KINGmat, snp.include = pruned, unrel.set = IDs)


# Partition a Sample without Running PCA
# It may be of interest to partition a sample into an ancestry representative “unrelated subset” of individuals and a “related subset” of individuals without performing a PCA. The pcairPartition function, which is called within the pcair function, enables the user to do this.
#part <- pcairPartition(kinobj = KINGmat, divobj = KINGmat)

# As with the pcair function, the input unrel.set can be used to specify certain individuals that must be part of the “unrelated subset.”

