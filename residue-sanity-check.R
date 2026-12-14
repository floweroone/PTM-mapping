# This was created when we realized PTMs were getting mapped onto the wrong amino acid

library(dplyr)
library(Biostrings)

# =========================================================================
# GLOBAL SANITY CHECK
# Confirms every feature written into jalview_features/*.features lands on
# a biologically valid residue for that modification type:
#   - Phos (phosphorylation): only valid on S, T, or Y
#   - Hex  (glycosylation):   only valid on S or T
#   - Both:                   only valid on S or T
#
# This reads the .features files directly 
# ========================================================================

valid_residues <- list(
  Phos = c("S", "T", "Y"),
  Hex  = c("S", "T"),
  Both = c("S", "T")
)

feature_files <- list.files("jalview_features", pattern = "\\.features$", full.names = TRUE)

if (length(feature_files) == 0) {
  stop("No .features files found in jalview_features/ -- run the main script first.")
}

all_violations <- list()
total_features_checked <- 0

for (ff in feature_files) {
  
  lines <- readLines(ff)
  
  # Feature lines are everything after the blank line that follows the
  # color header block (Phos/Hex/Both color definitions)
  blank_idx <- which(lines == "")
  if (length(blank_idx) == 0) {
    message("Skipping ", basename(ff), " -- no blank separator found, unexpected format")
    next
  }
  feature_lines <- lines[(blank_idx[1] + 1):length(lines)]
  feature_lines <- feature_lines[nzchar(feature_lines)]
  
  if (length(feature_lines) == 0) {
    next  # no actual feature rows in this file
  }
  
  parsed <- do.call(rbind, lapply(feature_lines, function(l) {
    parts <- strsplit(l, "\t")[[1]]
    data.frame(
      description = parts[1],
      seq_id      = parts[2],
      start       = as.integer(parts[4]),
      end         = as.integer(parts[5]),
      featureType = parts[6],
      score       = parts[7],
      stringsAsFactors = FALSE
    )
  }))
  
  # Extract the residue letter from the description, e.g. "Hex (T)" -> "T"
  parsed$residue <- sub(".*\\(([A-Za-z])\\).*", "\\1", parsed$description)
  
  total_features_checked <- total_features_checked + nrow(parsed)
  
  parsed$expected_valid <- mapply(function(ftype, res) {
    allowed <- valid_residues[[ftype]]
    if (is.null(allowed)) return(NA)  # unknown feature type, flag separately
    res %in% allowed
  }, parsed$featureType, parsed$residue)
  
  bad_rows <- parsed %>% filter(is.na(expected_valid) | !expected_valid)
  
  if (nrow(bad_rows) > 0) {
    bad_rows$file <- basename(ff)
    all_violations[[length(all_violations) + 1]] <- bad_rows
  }
}

# =========================
# REPORT RESULTS
# =========================

cat("\n===== PTM RESIDUE SANITY CHECK =====\n")
cat("Feature files scanned:  ", length(feature_files), "\n")
cat("Total features checked: ", total_features_checked, "\n")

if (length(all_violations) > 0) {
  violations_table <- bind_rows(all_violations) %>%
    select(file, seq_id, start, end, featureType, residue, description)
  
  cat("VIOLATIONS FOUND:       ", nrow(violations_table), "\n")
  cat("(featureType/residue combinations that are not biologically valid)\n\n")
  print(violations_table)
  
  write.csv(violations_table, "jalview_features/RESIDUE_SANITY_VIOLATIONS.csv", row.names = FALSE)
  message("\nFull violation list written to jalview_features/RESIDUE_SANITY_VIOLATIONS.csv")
} else {
  cat("VIOLATIONS FOUND:        0\n")
  cat("Every Phos/Hex/Both feature landed on a valid S/T/Y residue.\n")
}

cat("\nDone.\n")