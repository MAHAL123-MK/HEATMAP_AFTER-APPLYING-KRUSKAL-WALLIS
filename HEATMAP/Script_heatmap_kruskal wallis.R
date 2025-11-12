# === Load Libraries ===
library(pheatmap)
library(tidyverse)
library(matrixStats)

# === Step 1: Load your data ===
all_data <- read.csv("FOR HEATMAP.csv", stringsAsFactors = FALSE)

# Remove "X" prefix from column names (optional but recommended)
colnames(all_data) <- gsub("^X", "", colnames(all_data))

# === Step 2: Replace 0s with 1s to avoid log2(0) ===
all_data[all_data == 0] <- 1

# === Step 3: Extract group info ===
group_info <- all_data[, c("Name", "Sample_Type")]

# === Step 4: Set rownames as sample names and remove metadata columns ===
rownames(all_data) <- all_data$Name
all_data <- all_data %>% select(-Name, -Sample_Type)

# === Step 5: Transpose — rows = metabolites, columns = samples ===
data_t <- t(all_data)

# === Step 6: Log2 transform and mean-center each metabolite ===
log2_data <- log2(data_t)
log2_centered <- sweep(log2_data, 1, rowMeans(log2_data, na.rm = TRUE), FUN = "-")

# Prepare column annotation for heatmap
sample_groups <- group_info$Sample_Type[match(colnames(log2_centered), group_info$Name)]
col_annotation <- data.frame(Sample_Type = sample_groups)
rownames(col_annotation) <- colnames(log2_centered)

# Clean whitespace & replace labels
col_annotation$Sample_Type <- trimws(as.character(col_annotation$Sample_Type))
col_annotation$Sample_Type[col_annotation$Sample_Type == "R.mucosa+S.aureus"] <- "Co-culture"

# Define colors for sample groups with updated names
group_colors <- c(
  "R. mucosa + 5% CS" = "green",
  "R. mucosa" = "red",
  "R. mucosa + 75% CS" = "blue"
)

# Convert to factor with proper levels to map colors correctly
col_annotation$Sample_Type <- factor(col_annotation$Sample_Type, levels = names(group_colors))

# === Step 8: (Optional) Statistical testing — kept if needed elsewhere ===
# long_data <- as.data.frame(log2_centered) %>%
#   rownames_to_column(var = "Metabolite") %>%
#   pivot_longer(cols = -Metabolite, names_to = "Sample", values_to = "Value") %>%
#   left_join(group_info, by = c("Sample" = "Name"))

# kruskal_results <- long_data %>%
#   group_by(Metabolite) %>%
#   summarise(p_value = kruskal.test(Value ~ Sample_Type)$p.value) %>%
#   mutate(FDR = p.adjust(p_value, method = "BH"))

# sig_mets_rawp <- kruskal_results %>%
#   filter(p_value < 0.05) %>%
#   pull(Metabolite)

# === Step 9: Transpose back for heatmap plotting (samples as rows) ===
log2_centered_t <- t(log2_centered)

# === Step 10: Plot Heatmap (no significance annotation) ===
pheatmap(
  log2_centered_t,
  annotation_row = col_annotation,  # Only show sample group info
  annotation_colors = list(Sample_Type = group_colors),
  cluster_rows = FALSE,     # Do not cluster samples
  cluster_cols = TRUE,      # Cluster metabolites
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  fontsize_col = 8,
  annotation_names_row = TRUE,
  annotation_legend = TRUE,
  angle_col = 90
)

