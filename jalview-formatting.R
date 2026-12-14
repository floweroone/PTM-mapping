#=====================================
# PACKAGES NEEDED (already installed)
#=====================================
library(dplyr)
library(Biostrings)

# =========================
# LOAD AND CLEAN PTM DATA
# =========================
fam <- "AgSp1"
# fam <- "AgSp2"

out_dir <- paste0("jalview_features_", fam)

ptm        <- read.csv(file.path("TMT_quantified_raw", paste0(fam, "_TMT_quantified_joined_reduced.csv")))
master_map <- read.csv(file.path("aligned-fasta-files", fam, paste0(fam, "_MASTER_alignment_map.csv")))

# OPTIONAL: remove stale exclusion file from a prior run, so an old failure list doesn't linger 
#if (file.exists("TMT_quantified_raw/ptm_EXCLUDED_join_mismatch.csv")) {
#  file.remove("TMT_quantified_raw/ptm_EXCLUDED_join_mismatch.csv")
#}

# =========================
# CALCULATE LINE_POS
# line_pos = ungapped residue position within each named sequence (FASTA line), taken from AlnCol. 
#
# Using AlnCol as the position handle (rather than an ordinal recount) means that if a future alignment introduces new gaps, the ungapped residue position itself does not shift.
#
# Join key: Sequence + MasterID + Residue + AlnCol (all four together).
#
# ptm already carries its own AlnCol (inherited from the earlier master_map join upstream). 
# Requiring all four keys to match in one join means any row where they disagree will fail
#
# Rows that fail to join are excluded below, not carried forward.
# =========================

line_pos_map <- master_map %>%
  filter(Residue != "-") %>%
  select(MasterID, Sequence, Residue, AlnCol) %>%
  mutate(line_pos = AlnCol)

# Now test the join
ptm %>%
  filter(!is.na(Modification)) %>%
  left_join(line_pos_map, by = c("Sequence", "MasterID", "Residue", "AlnCol")) %>%
  summarise(
    total = n(),
    has_line_pos = sum(!is.na(line_pos)),
    missing_line_pos = sum(is.na(line_pos))
  )

# Verify all PTM sequences are covered
cat("Total PTM sequences:               ", length(unique(ptm$Sequence)), "\n")
cat("PTM sequences covered by line_pos: ", 
    sum(unique(ptm$Sequence) %in% unique(line_pos_map$Sequence)), "\n")

# =========================
# LOAD AND CLEAN PTM DATA
# Join line_pos onto PTM data using Sequence + MasterID + Residue + AlnCol
# =========================

ptm_clean <- ptm %>%
  filter(!is.na(Modification)) %>%
  left_join(line_pos_map, by = c("Sequence", "MasterID", "Residue", "AlnCol")) %>%
  mutate(fraction = case_when(
    Fraction.modified == "Cannot Determine"       ~ 0,
    Fraction.modified == "Only modified detected" ~ 1,
    TRUE ~ suppressWarnings(as.numeric(Fraction.modified))
  ))

# Check any PTM sites that didn't get a line_pos (failed the Sequence/MasterID/Residue/AlnCol join)
# this will print a csv of all failed residues, which can be directly referenced and corrected
missing_line_pos <- ptm_clean %>% filter(is.na(line_pos))
if (nrow(missing_line_pos) > 0) {
  message("WARNING: ", nrow(missing_line_pos),
          " PTM sites failed Sequence/MasterID/Residue/AlnCol join -- EXCLUDING from output")
  print(missing_line_pos %>% select(Sequence, MasterID, Residue, Modification) %>% distinct())
  write.csv(missing_line_pos, "TMT_quantified_raw/ptm_EXCLUDED_join_mismatch.csv", row.names = FALSE)
} else {
  message("All PTM sites successfully joined on Sequence/MasterID/Residue/AlnCol")
}

ptm_clean <- ptm_clean %>% filter(!is.na(line_pos))

# =============================
# SUMMARISE PTM SITES
# group by Sequence + line_pos
# =============================

# Single modification positions (phos/hex)
single_positions <- ptm_clean %>%
  group_by(Sequence, line_pos) %>%
  filter(n_distinct(Modification) == 1) %>%
  summarise(
    Modification = dplyr::first(Modification),
    fraction     = max(fraction),
    Residue      = dplyr::first(Residue),
    .groups = "drop"
  )

# Positions with both Phos and Hex
both_positions <- ptm_clean %>%
  group_by(Sequence, line_pos) %>%
  filter(n_distinct(Modification) > 1) %>%
  summarise(
    fraction = max(fraction),
    Residue      = dplyr::first(Residue),
    .groups = "drop"
  ) %>%
  mutate(Modification = "Both")

# Combine into final PTM table
ptm_final <- bind_rows(single_positions, both_positions)

message("PTM modification counts:")
print(table(ptm_final$Modification))

# =========================
# NOTE ON POSITION NUMBERING
# Jalview's features file format expects start/end as the sequence's own ungapped residue numbering, NOT the alignment column position. 
# Jalview anchors features to the sequence itself and recalculates the correct  on-screen column from the current alignment's gap layout 
# line_pos (derived from AlnCol) is that ungapped residue number, and can be writteninto the features file with no column-position conversion step.
# =========================
# JALVIEW COLOR DEFINITIONS
# Jalview format: <featureType>\t<RRGGBB>
# =========================

color_lines <- c(
  paste("Phos", "score|d4efec|2ab0a0|absolute|0|1", sep = "\t"),   # pale teal   -> teal
  paste("Hex",  "score|ffebd7|ff9937|absolute|0|1", sep = "\t"),   # pale orange -> orange
  paste("Both", "score|ffd7d7|ff3737|absolute|0|1", sep = "\t")   # pale red    -> red
)

# =========================
# PROCESS EACH ALIGNMENT
# =========================

unlink("jalview_features", recursive = TRUE)
dir.create("jalview_features", showWarnings = FALSE)

aln_files <- list.files("cross_species_alignments",
                        pattern = "\\.fasta$",
                        full.names = TRUE)

# Initialise summary table
summary_rows <- list()

for (aln_file in aln_files) {
  
  aln <- readAAStringSet(aln_file)
  aln_name <- tools::file_path_sans_ext(basename(aln_file))
  seqs_in_aln <- names(aln)
  
  ptm_sub <- ptm_final %>% filter(Sequence %in% seqs_in_aln)
  
  if (nrow(ptm_sub) == 0) {
    message("No PTM data for ", aln_name, " — skipping")
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      alignment        = aln_name,
      status           = "No PTM data",
      ptm_sites_found  = 0,
      ptm_sites_mapped = 0,
      feature_file     = NA_character_,
      stringsAsFactors = FALSE
    )
    next
  }
  
  message("Processing ", aln_name, " (", nrow(ptm_sub), " PTM sites)")
  
  # Build the ungapped (residue-only) version of each sequence in this
  # alignment. Jalview positions features using this same ungapped
  # numbering, so line_pos can be checked directly against it
  aln <- as(aln, "AAStringSet")
  
   ungapped_lookup <- setNames(
    lapply(seq_along(aln), function(i) {
      chars <- strsplit(as.character(aln[[i]]), "")[[1]]
      paste(chars[chars != "-"], collapse = "")
    }),
    names(aln)
  )
  
  ptm_mapped <- ptm_sub %>%
    rowwise() %>%
    mutate(
      ungapped_seq = ungapped_lookup[[Sequence]],
      seq_length   = if (!is.null(ungapped_seq)) nchar(ungapped_seq) else NA_integer_
    ) %>%
    ungroup() %>%
    filter(!is.na(seq_length), line_pos <= seq_length)
  
  if (nrow(ptm_mapped) == 0) {
    message("No mappable PTM positions for ", aln_name, " — skipping")
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      alignment        = aln_name,
      status           = "PTM data found but no positions mappable",
      ptm_sites_found  = nrow(ptm_sub),
      ptm_sites_mapped = 0,
      feature_file     = NA_character_,
      stringsAsFactors = FALSE
    )
    next
  }
  
  # =========================
  # VALIDATE RESIDUE MATCHES
  # Check that Residue from PTM data matches what is actually at line_pos
  # in this alignment's own (ungapped) sequence. Rows that fail this check
  # are dropped before feature lines are built
  # =========================
  
  ptm_mapped <- ptm_mapped %>%
    rowwise() %>%
    mutate(
      aln_residue   = substr(ungapped_seq, line_pos, line_pos),
      residue_match = (aln_residue == Residue)
    ) %>%
    ungroup() %>%
    select(-ungapped_seq, -seq_length)
  
  mismatches <- ptm_mapped %>% filter(!residue_match)
  if (nrow(mismatches) > 0) {
    message("  WARNING: ", nrow(mismatches), " residue mismatches found in ", aln_name,
            " -- EXCLUDING from feature file")
    print(mismatches %>% select(Sequence, line_pos, Residue, aln_residue, Modification))
    mismatch_file <- file.path("jalview_features", paste0(aln_name, "_MISMATCHES.csv"))
    write.csv(
      mismatches %>% select(Sequence, line_pos, Residue, aln_residue, Modification, fraction),
      mismatch_file, row.names = FALSE
    )
    message("  Mismatches written to: ", mismatch_file)
  } else {
    message("  All residues validated OK")
  }
  
  # Drop mismatches -- only validated rows go into the feature file
  ptm_mapped <- ptm_mapped %>% filter(residue_match)
  
  if (nrow(ptm_mapped) == 0) {
    message("  No validated PTM positions remain for ", aln_name, " — skipping feature file")
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      alignment        = aln_name,
      status           = "PTM data found but none passed residue validation",
      ptm_sites_found  = nrow(ptm_sub),
      ptm_sites_mapped = 0,
      feature_file     = NA_character_,
      stringsAsFactors = FALSE
    )
    next
  }
  
  # IT IS EXTREMELY IMPORTANT THAT THESE FILES ARE CORRECTED BEFORE MAPPED IN JALVIEW!!!!!!!
  
  # =========================
  # BUILD FEATURE LINES
  # Jalview features file format (tab-delimited):
  #   Col 1: description (tooltip — shows modification and residue)
  #   Col 2: sequence ID
  #   Col 3: sequence index (-1 = match by ID)
  #   Col 4: start position (ungapped residue number in the sequence)
  #   Col 5: end position (ungapped residue number in the sequence)
  #   Col 6: featureType (matches color header)
  #   Col 7: score for gradient (fraction modified, 0-1)
  # =========================
  
  feature_lines <- apply(ptm_mapped, 1, function(row) {
    paste(
      paste0(row["Modification"], " (", row["Residue"], ")"),
      row["Sequence"],
      "-1",
      trimws(row["line_pos"]),
      trimws(row["line_pos"]),
      row["Modification"],
      format(round(as.numeric(row["fraction"]), 2), nsmall = 2),
      sep = "\t"
    )
  })
  
  # Combine: color header, blank line, feature lines
  lines <- c(color_lines, "", feature_lines)
  
  out_file <- file.path("jalview_features", paste0(aln_name, ".features"))
  writeLines(lines, out_file)
  
  message("  Written: ", out_file)
  
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    alignment        = aln_name,
    status           = "Written",
    ptm_sites_found  = nrow(ptm_sub),
    ptm_sites_mapped = nrow(ptm_mapped),
    feature_file     = out_file,
    stringsAsFactors = FALSE
  )
}

# =========================
# WRITE SUMMARY TABLE
# =========================

summary_table <- bind_rows(summary_rows)

write.csv(summary_table, "jalview_features/alignment_summary.csv", row.names = FALSE)

message("\nSummary:")
message("  Written:                                  ", sum(summary_table$status == "Written"))
message("  No PTM data:                              ", sum(summary_table$status == "No PTM data"))
message("  PTM found but not mappable:               ", sum(summary_table$status == "PTM data found but no positions mappable"))
message("  PTM found but none passed validation:     ", sum(summary_table$status == "PTM data found but none passed residue validation"))
message("  Total alignments processed:               ", nrow(summary_table))
message("\nSummary table written to jalview_features/alignment_summary.csv")
message("\nDone!")