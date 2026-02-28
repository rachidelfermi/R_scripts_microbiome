rm(list=ls())
library(readr)
library(dada2); packageVersion("dada2")

path<-"/home/bio/Genomics/dada2_github/Dr_RAOUAA-DATA_OCP/ITS" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files(path)
getwd()
#path <- file.path(path, "trim")
# Forward and reverse fastq filenames have format: SAMPLENAME_R1_001.fastq and SAMPLENAME_R2_001.fastq
fnFs <- sort(list.files(path, pattern="_R1_001.fastq.gz", full.names = TRUE))
#fnRs <- sort(list.files(path, pattern="_R2_001.fastq", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 2)

plotQualityProfile(fnFs[1:1])

# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
#filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
#names(filtRs) <- sample.names


if (!file.exists("results")) {
  dir.create("results")
}
#out <- filterAndTrim(fnFs,filtFs, maxEE = maxEE, truncLen = truncLen, trimLeft = trimLeft)
if (!file.exists("results/filterAndTrim.RData")) {
  out <- filterAndTrim(fnFs,filtFs, truncLen = 230, , maxEE = 6,truncQ=7,rm.phix=TRUE)#, trimLeft = trimLeft)
  save(out, file = "results/filterAndTrim.RData")
} else {
  load("results/filterAndTrim.RData")
}


class(out) # matrix
dim(out) # 20 2
head(out)

plotQualityProfile(filtFs[1:1])

#plotQualityProfile(filtRs[1:4])
# filtername <- sort(list.files(file.path(path, "filtered"), pattern="_filt.fastq.gz", full.names = TRUE))
# # Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
# sample.names <- sapply(strsplit(basename(filtername), "_"), `[`, 1)
# filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
errF <- learnErrors(filtFs, multithread=TRUE)

## Inferring ASVs
if (!file.exists("results/dadaFs.RData")) {
  dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
  
  save(dadaFs, file = "results/dadaFs.RData")
} else {
  load("results/dadaFs.RData")
}
#dadaRs <- dada(derep_reverse, err=errR, multithread=TRUE)

dadaFs[[1]]

#mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs,minOverlap=20,  trimOverhang=TRUE,verbose=TRUE)

# Inspect the merger data.frame from the first sample


#this for fowrad
#################################################################################################################################################################

if (!file.exists("results/seqtab.RData")) {
  seqtab <- makeSequenceTable(dadaFs)
  save(seqtab, file = "results/seqtab.RData")
} else {
  load('results/seqtab.RData')
}
dim(seqtab)

table(nchar(getSequences(seqtab)))

if (!file.exists("results/seqtab.nochim.RData")) {
  seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
  save(seqtab.nochim, file = "results/seqtab.nochim.RData")
  
} else{
  load("results/seqtab.nochim.RData")
}
dim(seqtab.nochim)

sum(seqtab.nochim)/sum(seqtab)
transposed_data <- t(seqtab.nochim)
index <- row.names(transposed_data)
transposed <- cbind(transposed_data, index)
#save the data
write.table(transposed, "results/ASVs_counts_SEQ.tsv", sep = "\t", quote = FALSE, col.names = TRUE, row.names = FALSE)

getN <- function(x) sum(getUniques(x))

# Extract sample names correctly (ensure uniqueness)
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 2)

# Ensure sample.names are used consistently
names(filtFs) <- sample.names
names(dadaFs) <- sample.names
rownames(seqtab.nochim) <- sample.names

# Build summary table
summary_tab <- data.frame(
  sample = sample.names,
  trim_dada_input = out[, 1],
  filtered = out[, 2],
  dada_f = sapply(dadaFs, getN),
  nonchim = rowSums(seqtab.nochim),
  final_perc_reads_retained = round(rowSums(seqtab.nochim) / out[, 1] * 100, 1)
)

# Write table to file
write.table(summary_tab, "results/read-count-tracking.tsv",
            quote = FALSE, sep = "\t", row.names = FALSE)

# Show the table
summary_tab
#taxonomy with silva 

if (!file.exists("results/taxa_silva.RData")) {
  #UNITE-25.07.2023.fasta
  #silva_nr99_v138.1_train_set.fa
  #rdp_19_toGenus_trainset.fa.gz
  #uchime_reference_dataset_16_10_2022.fasta
  taxa <- assignTaxonomy(seqtab.nochim, "/home/bio/Genomics/dada2_github/silva/gg2_2024_09_toGenus_trainset.fa.gz" , multithread=TRUE)
  # Save the object if it hasn't been saved before
  save(taxa, file = "results/taxa_silva.RData")
} else{
  load("results/taxa_silva.RData")
}

################################################



asv_seqs <- colnames(seqtab.nochim)
asv_headers <- vector(dim(seqtab.nochim)[2], mode="character")

for (i in 1:dim(seqtab.nochim)[2]) {
  asv_headers[i] <- paste(">ASV", i, sep="_")
}

# making and writing out a fasta of our final ASV seqs:
asv_fasta <- c(rbind(asv_headers, asv_seqs))
df <- data.frame(ASV = asv_headers, index = asv_seqs)
df$ASV <- gsub(">", "", df$ASV)
write(asv_fasta, "results/ASVs.fa")

# count table:
asv_tab <- t(seqtab.nochim)
row.names(asv_tab) <- sub(">", "", asv_headers)
write.table(asv_tab, "results/ASVs_counts.tsv", sep="\t", quote=F, col.names=NA)


# tax table:
# creating table of taxonomy and setting any that are unclassified as "NA"
#################################################################################################
index <- row.names(taxa)
transposed_taxa <- cbind( index,taxa)
merged_taxa <- merge(df, transposed_taxa, by = "index")
#sorted_taxa <- merged_taxa[order(merged_taxa$index), ]
numeric_values <- as.integer(sub("ASV_", "", merged_taxa$ASV))
# Sort the column based on the numeric values
sorted_taxa <- merged_taxa[order(numeric_values), ]
# Reset row names if desired
row.names(sorted_taxa) <- NULL
sorted_taxa <- sorted_taxa[, c(2:length(sorted_taxa), 1)]
sorted_taxa <- sorted_taxa[, -which(names(sorted_taxa) == "index")]
write.table(sorted_taxa, "results/ASVs_taxonomy.tsv", sep = "\t", quote=F, col.names=NA)
