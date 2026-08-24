data <- read.delim("D:/SEQ/Tiziana/AGF_cows_goats/Table/Level 6_1.txt", 
                   sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
colnames(data)

# Define the taxonomy levels
taxonomy_levels <- c("domain", "phylum", "class", "order", "family", "genus")

process_taxonomy <- function(x) {
  tax <- strsplit(as.character(x), ";")[[1]]
  
  tax <- tax[tax != ""]
  
  # Check if taxonomy is unassigned at any level
  unassigned_levels <- which(tax == "__")
  
  if (length(unassigned_levels) > 0) {
    
    last_assigned_level <- max(which(tax != "__"))
    
    last_assigned_name <- tax[last_assigned_level]
    
    last_assigned_taxonomy_level <- taxonomy_levels[last_assigned_level]
    
    next_taxonomy_level <- taxonomy_levels[last_assigned_level + 1]
    
    return(paste0("Unclassified ", next_taxonomy_level, " within ", last_assigned_taxonomy_level, " ", last_assigned_name))
  } else {
    return(tail(tax, 1))
  }
}

# renaming
data <- data %>%
  rename_with(.cols = -c(index, `Animal.species`, Age, Lactating, Pregnant),
              .fn = function(x) sapply(x, process_taxonomy))
colnames(data)

data$Age <- NULL
data$Lactating <- NULL
data$Pregnant <- NULL
data$Animal.species <- as.factor(data$Animal.species)

taxonomy_table <- data %>% 
  select(-index, -Animal.species)
ncol(taxonomy_table)


metadata <- data$Animal.species

long_data <- taxonomy_table %>%
  mutate(sample_id = data$index) %>%
  pivot_longer(-sample_id, names_to = "taxa", values_to = "abundance")

metadata_df <- data.frame(sample_id = data$index, Animal.species = metadata)
long_data <- left_join(long_data, metadata_df, by = "sample_id")

counts_matrix <- with(long_data, tapply(abundance, list(taxa = taxa, sample_id = sample_id), sum, default = 0))
nrow(counts_matrix)

# preparation for DESEQ
coldata_df <- data.frame(Animal.species = metadata)

se <- SummarizedExperiment(
  assays = list(counts = counts_matrix),
  colData = DataFrame(coldata_df)
)

dds <- DESeqDataSet(se, design = ~ Animal.species)

# filtering: keep taxa with at least 10 counts in total across all samples
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

# DESEQ
dds <- DESeq(dds)
# RESULTS
res <- results(dds, contrast = c("Animal.species", "Cow", "Goat"))
summary(res)
alpha = 0.05
sigtab = res[which(res$padj < alpha), ]
sigtab
res_lfc_genus <- lfcShrink(dds, coef = "Animal.species_Goat_vs_Cow", type = "apeglm")

# show only taxa with log2FC > 2
sig_res_df <- as.data.frame(res_lfc_genus) %>%
  rownames_to_column(var = "taxa") %>%
  filter(padj < 0.05)

plot <- ggplot(sig_res_df, aes(x = reorder(taxa, log2FoldChange), y = log2FoldChange, fill = log2FoldChange > 0)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#b22222", "FALSE" = "#FFD700"), labels = c("Cow", "Goat")) +
  labs(x = "Taxa", y = "Log2 Fold Change", fill = "Enriched in") +
  theme_minimal() +
  theme(legend.title = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA))

plot
ggsave("Level_6.jpg", plot = plot, dpi = 300)

# table with results
res_df <- as.data.frame(res_lfc_genus)
res_df <- res_df %>% 
  rownames_to_column(var = "Taxon")

res_df <- res_df %>% 
  arrange(padj)
View(res_df)
