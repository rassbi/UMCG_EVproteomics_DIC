for (cond in colnames(metadata)) {
  metadata[[cond]] <- as.factor(metadata[[cond]])
  cat(cond, ":", nlevels(metadata[[cond]]), "levels\n")
}

table(metadata$Tech, metadata$Drug)
table(metadata$CB, metadata$Control)
table(metadata$Rat)
table(metadata$Rat, metadata$Tech)

QCdfMETA <- DATA_BioQC # making seperate dataframe for metadata
QCsamplenames <- colnames(QCdfMETA) 
length(QCsamplenames) # Checking no samples get lost



QCmetadata <- data.frame(SampleID = QCsamplenames) %>%
  separate(SampleID, 
           into = c("Rat", "Tech", "Control", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) # Keep the original ID as first column

table(QCmetadata$Tech, QCmetadata$Drug)
table(QCmetadata$CB, QCmetadata$Control)
table(QCmetadata$Rat, QCmetadata$Tech)

library("DoE.base")
show.oas(nlevels = c(14, 5, 3, 2, 2))


# ==============================================================================
# CONFOUNDING ALARM SYSTEM: CHECKING FOR IMBALANCED OVERLAPS
# ==============================================================================

# Define the variables you want to cross-check
# We are mostly worried about Technical/Batch variables overlapping with Biology
biological_vars <- c("Drug", "BileAcid", "CB")
technical_vars <- c("Technician", "Rat")

cat("\n--- RUNNING CONFOUNDING CHECK (Threshold: > 80% overlap) ---\n\n")

# Loop through biological variables
for (bio in biological_vars) {
  # Loop through technical variables
  for (tech in technical_vars) {
    
    # Create a table counting the occurrences of each combination
    counts <- table(df[[bio]], df[[tech]])
    
    # Convert counts to percentages (row-wise)
    # This answers: "What percentage of Drug X was handled by Tech Y?"
    props <- prop.table(counts, margin = 1) * 100
    
    # Loop through the table to find high percentages
    for (row_name in rownames(props)) {
      for (col_name in colnames(props)) {
        
        # If the overlap is greater than 80%, sound the alarm!
        if (!is.nan(props[row_name, col_name]) && props[row_name, col_name] > 80) {
          
          # Only flag it if there's actually more than 2 samples (ignore tiny Ns)
          if (counts[row_name, col_name] > 2) {
            cat(sprintf("⚠️  WARNING: %s '%s' is highly confounded with %s '%s'!\n", 
                        bio, row_name, tech, col_name))
            cat(sprintf("   -> %1.1f%% of all '%s' samples (n=%d) belong to this single %s.\n\n", 
                        props[row_name, col_name], row_name, counts[row_name, col_name], tech))
          }
        }
      }
    }
  }
}

cat("--- CONFOUNDING CHECK COMPLETE ---\n")

