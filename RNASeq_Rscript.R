

#Install Rsubread package

if (!requireNamespace("Rsubread", quietly = TRUE)) {
  install.packages("BiocManager")
  BiocManager::install("Rsubread")
}
library(Rsubread)

# Set file paths
list.files("C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/")
fastq_dir <- "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/RNA_Seq"  # Directory containing FASTQ files
reference_genome <- "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/GCF_036512215.1_SLM_r2.1_genomic.fna"  # reference genome
annotation_gtf <- "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/genomic.gtf"  # Annotation file (GTF)
output_dir <- "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/processed files/"  # Directory for BAM and count files

fastq_files_R1 <- sort(list.files(
  fastq_dir,
  pattern = "_1\\.fastq\\.gz$",
  full.names = TRUE
))

fastq_files_R2 <- sort(list.files(
  fastq_dir,
  pattern = "_2\\.fastq\\.gz$",
  full.names = TRUE
))

sample_names <- sub("_1\\.fastq\\.gz$", "", basename(fastq_files_R1))

bam_output <- file.path(output_dir, paste0(sample_names, ".bam"))

data.frame(
  sample = sample_names,
  R1 = basename(fastq_files_R1),
  R2 = basename(fastq_files_R2),
  BAM = basename(bam_output)
)

sample_names

data.frame(
  Sample = sample_names,
  Forward = basename(fastq_files_R1),
  Reverse = basename(fastq_files_R2)
)

# Step 1: Build Index (*** this step will take long hours***)
buildindex(basename = "tomato_index", reference = reference_genome)

# Allignment and generating BAM files (*** this step will take long hours***)

align(
  index = "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/processed files/tomato_index",
  readfile1 = fastq_files_R1,
  readfile2 = fastq_files_R2,
  input_format = "gzFASTQ",
  output_file = bam_output,
  nthreads = 16
)

#******************************************************************************************************
# If want to process sample one by one (applicable to those having less storage in the computer)
align(
  index = "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/processed files/tomato_index",
  readfile1 = fastq_files_R1[2],
  readfile2 = fastq_files_R2[2],
  input_format = "FASTQ",
  output_file = "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/processed files/Sample_2.bam",
  nthreads = 2
)

#*******************************************************************************************************


# Check BAM files
bam.files <- list.files(
  output_dir,
  pattern = "\\.bam$",
  full.names = TRUE
)

bam.files

# Create count table
fc <- featureCounts(
  files = bam.files,
  annot.ext = "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/genomic.gtf",
  isGTFAnnotationFile = TRUE,
  GTF.featureType = "exon",
  GTF.attrType = "gene_id",
  useMetaFeatures = TRUE,
  isPairedEnd = TRUE,
  countReadPairs = TRUE,
  countMultiMappingReads = FALSE,
  strandSpecific = 0,
  nthreads = 8
)
--------------
# Step 4: Save Count Data

write.csv(fc$counts,
          file = "C:/Users/bishr/OneDrive/Desktop/Articles/Lamar_University/Glutamine_Tomato/RNA_Bioinformatics/processed files/featureCounts_counts.csv")


# Step 5: QC - Print Read Mapping Summary
print(feature_counts$stat)
