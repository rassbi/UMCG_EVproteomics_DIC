## ============================================================
## Sample Count Table: Drug group (by rat) × Condition
## Before and after biological QC
## ============================================================
## 
## SampleID format: RAT_TECH_BA_DRUG_CB
##   - Position 1: Rat (confounding, ignored)
##   - Position 2: Technician (confounding, ignored)
##   - Position 3: BA condition  (01, 02)
##   - Position 4: Drug condition (01–05)
##   - Position 5: CB condition  (01, 02)
##
## Treatment groups:
##   48h Control  = BA02, CB02, Drug05
##   BA Control   = BA01, CB02, Drug05
##   BA+CB        = BA01, CB01, Drug05
##   BA+Drugs     = BA01, CB02, Drug01-04
##   BA+CB+Drugs  = BA01, CB01, Drug01-04
## ============================================================

library(tidyverse)

metadata <- read_csv2("COREDATA/metadataPROT.csv")

sample_col <- "SampleID"

qc_passed <- good_samples

# --- PARSE CONDITIONS FROM SAMPLE ID -----------------------------------
parsed <- metadata %>%
  select(sampleID = all_of(sample_col)) %>%
  separate(sampleID, 
           into = c("Rat", "Technician", "BA", "Drug", "CB"), 
           sep = "_", 
           remove = FALSE) %>%
  mutate(
    BA   = as.integer(BA),
    Drug = as.integer(Drug),
    CB   = as.integer(CB),
    QC_pass = sampleID %in% qc_passed
  )

# --- MAP RATS TO DRUG GROUPS -------------------------------------------
rat_drug_lookup <- parsed %>%
  filter(Drug != 5) %>%
  distinct(Rat, Drug) %>%
  mutate(DrugGroup = paste0("Drug", sprintf("%02d", Drug))) %>%
  select(Rat, DrugGroup)

cat("\n===== Rat-Drug mapping =====\n")
rat_drug_lookup %>%
  arrange(DrugGroup) %>%
  group_by(DrugGroup) %>%
  summarise(Rats = paste(Rat, collapse = ", "), n_Rats = n()) %>%
  as.data.frame() %>%
  print()

# --- ASSIGN DRUG GROUP BY RAT (not by sampleID) -----------------------
parsed <- parsed %>%
  left_join(rat_drug_lookup, by = "Rat", relationship = "many-to-many") %>%
  mutate(
    # Generic condition (no drug number — that's the row)
    Condition = case_when(
      BA == 2 & CB == 2 & Drug == 5 ~ "48h Control",
      BA == 1 & CB == 2 & Drug == 5 ~ "BA Control",
      BA == 1 & CB == 1 & Drug == 5 ~ "BA+CB",
      BA == 1 & CB == 2 & Drug != 5 ~ "BA+Drug",
      BA == 1 & CB == 1 & Drug != 5 ~ "BA+CB+Drug",
      TRUE ~ "Unknown"
    ),
    Condition = factor(Condition, levels = c(
      "48h Control", "BA Control", "BA+CB", "BA+Drug", "BA+CB+Drug"
    )),
    DrugGroup = factor(DrugGroup, levels = paste0("Drug", sprintf("%02d", 1:4)))
  )

# --- CHECK FOR UNMATCHED SAMPLES ----------------------------------------
n_unknown <- sum(parsed$Condition == "Unknown", na.rm = TRUE)
if (n_unknown > 0) {
  warning(paste(n_unknown, "samples did not match any treatment group:"))
  print(parsed %>% filter(Condition == "Unknown") %>% select(sampleID))
}

# --- SAMPLE COUNT TABLE: DRUG ROWS × CONDITION COLS --------------------
count_long <- parsed %>%
  filter(!is.na(DrugGroup)) %>%
  count(DrugGroup, Condition, .drop = FALSE, name = "Before") %>%
  left_join(
    parsed %>% filter(!is.na(DrugGroup), QC_pass) %>%
      count(DrugGroup, Condition, .drop = FALSE, name = "After"),
    by = c("DrugGroup", "Condition")
  ) %>%
  replace_na(list(After = 0)) %>%
  filter(Before > 0) %>%
  mutate(Label = paste0(Before, "/", After)) %>%
  select(DrugGroup, Condition, Label)

count_table <- count_long %>%
  pivot_wider(names_from = Condition, values_from = Label, values_fill = "-") %>%
  arrange(DrugGroup)

# --- PRINT RESULTS ------------------------------------------------------
cat("\n===== Sample counts per Drug group (Before/After): =====\n")
print(as.data.frame(count_table))

# --- VERIFY TOTALS ------------------------------------------------------
# Total unique samples (no duplication from shared rats)
n_total_before <- parsed %>% distinct(sampleID) %>% nrow()
n_total_after  <- parsed %>% filter(QC_pass) %>% distinct(sampleID) %>% nrow()

cat("\nTotal  samples - Before:", n_total_before, "| After:", n_total_after, "\n")

# Compare to original metadata
cat("Original metadata rows:", nrow(metadata), "\n")


