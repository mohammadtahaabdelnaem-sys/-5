# Load libraries
library(Biostrings)
library(tidyverse)


# ============================================================
# 2. DNA Sequence Manipulation with Biostrings
# Step 2: Create a DNA string object
# ============================================================

# Create a DNA sequence
dna_sequence <- DNAString("ATGCCGTAGCCTGAA")
print(paste("Original DNA:", dna_sequence))


# Step 3: Translate the DNA sequence into protein
protein_seq <- translate(dna_sequence)
print(paste("Protein Sequence:", protein_seq))


# Step 4: Get the reverse complement of the DNA sequence
rev_complement <- reverseComplement(dna_sequence)
print(paste("Reverse Complement:", rev_complement))


# Step 5: Calculate GC content percentage
gc_percent <- letterFrequency(dna_sequence, letters = "GC", as.prob = TRUE) * 100
print(paste("GC Content:", round(gc_percent, 2), "%"))


# ============================================================
# 3. Gene Expression Data Wrangling with dplyr
# Step 6: Create the gene data frame
# ============================================================

gene_dataset <- data.frame(
  gene       = c("TP53", "BRCA1", "EGFR", "MYC", "PTEN", "GAPDH"),
  expression = c(12.5, 45.2, 8.9, 33.1, 2.4, 105.0),
  p_value    = c(0.01, 0.002, 0.45, 0.001, 0.04, 0.99),
  category   = c("Tumor", "Tumor", "Normal", "Tumor", "Normal", "Control")
)


# Step 7: Filter out significant genes
sig_genes <- gene_dataset %>%
  filter(p_value < 0.05)


# Step 8: Create a new column for log expression
sig_genes <- sig_genes %>%
  mutate(log_expr = log2(expression))


# Step 9: Sort genes by log expression
sig_genes <- sig_genes %>%
  arrange(desc(log_expr))

print("Significant Genes (Sorted):")
print(sig_genes)


# ============================================================
# 4. Integrating Sequences with Gene Data
# Step 10: Create a DNA sequence set
# ============================================================

dna_seq_set <- DNAStringSet(c(
  "ATGCGT", "ATGCGC", "ATGCGG", "ATGCGA", "ATGCGC", "ATGCGT"
))
names(dna_seq_set) <- gene_dataset$gene


# Step 11: Convert sequence set to a data frame
seq_details <- data.frame(
  gene     = names(dna_seq_set),
  sequence = as.character(dna_seq_set),
  seq_len  = width(dna_seq_set)
)


# Step 12: Merge gene expression data with sequence data
combined_data <- left_join(gene_dataset, seq_details, by = "gene")

print("Combined Gene Expression and Sequence Data:")
print(combined_data)


# ============================================================
# 5. Summary Statistics by Group
# Step 13: Summarize mean expression by group
# ============================================================

group_stats <- gene_dataset %>%
  group_by(category) %>%
  summarize(
    mean_expression = mean(expression),
    gene_count      = n()
  )

print("Group Summary Statistics:")
print(group_stats)