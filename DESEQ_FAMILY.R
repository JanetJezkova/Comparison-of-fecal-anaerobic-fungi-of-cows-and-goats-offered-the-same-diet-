library(phyloseq)
library(tidyverse)
library(SummarizedExperiment)
library(ggplot2)

df <- read.delim("D:/SEQ/Tiziana/AGF_cows_goats/Table/Level 5.txt", sep = "\t", header = TRUE,check.names = FALSE, stringsAsFactors = FALSE)
df

# Define the taxonomy levels
taxonomy_levels <- c("domain", "phylum", "class", "order", "family", "genus")

# Process the taxonomy names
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
ncol(df)

df <- df %>%
  rename_with(.cols = -c(index, `Animal.species`, Age, Lactating, Pregnant),
              .fn = function(x) {
                sapply(x, process_taxonomy)
              })

df$Age<-NULL
df$Lactating<-NULL
df$Pregnant<-NULL
df$Animal.species<-as.factor(df$Animal.species)

df

taxonomy_table <- df[, 1:8]
metadata <- df$Animal.species

long_data <- taxonomy_table %>%
  mutate(sample_id = df$index) %>%
  pivot_longer(-sample_id, names_to = "taxa", values_to = "abundance")

metadata_df <- data.frame(sample_id = df$index, Animal.species = metadata)
long_data <- left_join(long_data, metadata_df, by = "sample_id")

# Create a matrix for counts
counts_matrix <- with(long_data, tapply(abundance, list(taxa = taxa, sample_id = sample_id), sum, default = 0))

# Create a dataframe for colData
coldata_df <- data.frame(Animal.species = metadata)

# Create a SummarizedExperiment object
se <- SummarizedExperiment(
  assays = list(counts = counts_matrix),
  colData = DataFrame(coldata_df)
)

library(DESeq2)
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

# Graphs
# Filter the data for the significant taxa
sig_taxa <- rownames(sigtab)
df_sig <- df %>% select(index, Animal.species, all_of(sig_taxa))

# Pivot the data to long format
df_sig_long <- df_sig %>%
  pivot_longer(-c(index, Animal.species), names_to = "taxa", values_to = "rel_abund")

library(apeglm)
res_lfc <- lfcShrink(dds, coef = "Animal.species_Goat_vs_Cow", type = "apeglm")

# GRAPH
sig_res_df <- as.data.frame(res_lfc) %>%
  rownames_to_column(var = "taxa") %>%
  filter(padj < 0.05)

# Vykreslení LFC
plot<-ggplot(sig_res_df, aes(x = reorder(taxa, log2FoldChange), y = log2FoldChange, fill = log2FoldChange > 0)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c("TRUE" = "#b22222", "FALSE" = "#FFD700"), labels = c("Cow", "Goat")) +
  labs(x = "Taxa", y = "Log2 Fold Change", fill = "Enriched in") +
  theme(legend.title = element_blank())+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background = element_rect(fill = "white", colour = NA))
plot
getwd()
ggsave("Level_5.jpg", plot = plot, dpi = 300)

# table with results
res_df <- as.data.frame(res_lfc)
res_df <- res_df %>% 
  rownames_to_column(var = "Taxon")

res_df <- res_df %>% 
  arrange(padj)
View(res_df)
