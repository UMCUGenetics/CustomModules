# Load required libraries
library("dplyr")

# Define parameters
cmd_args <- commandArgs(trailingOnly = TRUE)

hmdbpart_main_file <- cmd_args[1]
scripts_dir <- cmd_args[2]
z_score <- as.numeric(cmd_args[3])
adducts_pos <- cmd_args[4]
adducts_neg <- cmd_args[5]

# Load in function scripts
source(paste0(scripts_dir, "/sum_intensities_adducts.R"))

if (grepl("positive_hmdb", hmdbpart_main_file)) {
  scanmode <- "positive"
  adducts_colname <- "adducts_pos"
  adducts <- adducts_pos
} else if (grepl("negative_hmdb", hmdbpart_main_file)) {
  scanmode <- "negative"
  adducts_colname <- "adducts_neg"
  adducts <- adducts_neg
}

# Load input files
collect_file <- paste0("peakgroup_list_identified_", scanmode, ".RData")
peakgroup_list <- get(load(collect_file))
hmdb_main_part <- get(load(hmdbpart_main_file))

# replace default adducts in hmdb_main_part to variable input
if (scanmode == "positive" && adducts_pos != "1,2") {
  hmdb_main_part$adducts_pos[hmdb_main_part$adducts_pos == "1,2"] <- adducts_pos
} else if (scanmode == "negative" && adducts_neg != "1") {
  hmdb_main_part$adducts_pos[hmdb_main_part$adducts_neg == "1"] <- adducts_neg
}

# convert string to numbers
adducts_pos <- as.numeric(strsplit(adducts_pos, ",")[[1]])
adducts_neg <- as.numeric(strsplit(adducts_neg, ",")[[1]])

# Get the number from the file name
batch_number <- strsplit(basename(hmdbpart_main_file), ".", fixed = TRUE)[[1]][2]

# Sum adducts and save output
adductsum <- sum_intensities_adducts_perclass(peakgroup_list, hmdb_main_part, z_score, adducts, adducts_colname)
save(adductsum, file = paste(scanmode, "_", batch_number, "_SummedAdducts.RData", sep = ""))
