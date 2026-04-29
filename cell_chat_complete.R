
#  CELLCHAT PIPELINE
# Two-cluster communication analysis


library(Seurat)
library(CellChat)
library(patchwork)
library(dplyr)
library(ggplot2)
install.packages("wordcloud2")
library(wordcloud2)
library(ggplot2)
library(dplyr)
library(presto)
library(NMF)
library(ggalluvial)


# 1. LOAD DATA

obj <- readRDS("GSM8195555_Nras_MBMs_stroma.rds")   # <-- change path

# check clusters
print(table(Idents(obj)))


# 2. SELECT TWO CLUSTERS


clusters.use <- c("OPCs","Melanoma cells")   
sub <- subset(obj, idents = clusters.use)


# 3. PREPARE INPUT FOR CELLCHAT


data.input <- GetAssayData(sub, assay = "RNA")

meta <- data.frame(group = Idents(sub))
rownames(meta) <- colnames(sub)

cellchat <- createCellChat(
  object = data.input,
  meta = meta,
  group.by = "group"
)


# 4. LOAD DATABASE 


#cellchat@DB <- CellChatDB.human
cellchat@DB <- CellChatDB.mouse
showDatabaseCategory(cellchat@DB)

# 5. PREPROCESSING


cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

# 6. COMPUTE COMMUNICATION


cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)


# 7. PATHWAY LEVEL ANALYSIS

cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)


# 8. GLOBAL NETWORK VISUALIZATION


groupSize <- as.numeric(table(cellchat@idents))

pdf("01_global_network.pdf", width = 6, height = 6)
netVisual_circle(
  cellchat@net$count,
  vertex.weight = groupSize,
  weight.scale = TRUE,
  label.edge = TRUE
)
dev.off()


# 9. DIRECTIONAL SIGNALING


pdf("02_cluster2_to_5_bubble.pdf")
netVisual_bubble(cellchat, sources.use = clusters.use[1], targets.use = clusters.use[2])
dev.off()

pdf("03_cluster5_to_2_bubble.pdf")
netVisual_bubble(cellchat, sources.use = clusters.use[2], targets.use = clusters.use[1])
dev.off()


# 10. NETWORK CENTRALITY (SENDER / RECEIVER)


cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

# See if any interactions exist
cellchat@net$count  # should be a matrix with counts >0

# Or check aggregated pathways
cellchat@netP  # pathway-level probabilities
netVisual_bubble(cellchat, sources.use = "OPCs", targets.use = "Melanoma cells")
netVisual_bubble(cellchat, sources.use = "Melanoma cells", targets.use = "OPCs")
# Rank pathways for a single CellChat object
pathway_rank <- rankNet(cellchat, mode = "single")

# See the top pathways
head(pathway_rank)

# Access the data frame inside rankNet output
pathway_df <- pathway_rank$data

# Sort by contribution (absolute contribution to outgoing signaling)
top_pathways <- pathway_df %>%
  arrange(desc(contribution)) %>%
  slice(1:5) %>%
  pull(name)

top_pathways
# Bubble plot of top pathways between OPCs and Melanoma cells
pdf("top_pathways_bubble.pdf", width = 8, height = 6)
netVisual_bubble(cellchat, signaling = top_pathways, sources.use = "OPCs", targets.use = "Melanoma cells")
dev.off()

pdf("top_pathways_bubble_rev.pdf", width = 8, height = 6)
netVisual_bubble(cellchat, signaling = top_pathways, sources.use = "Melanoma cells", targets.use = "OPCs")
dev.off()

pdf("top_pathways_heatmap.pdf", width = 8, height = 6)
netVisual_heatmap(cellchat, signaling = top_pathways)
dev.off()
library(ggplot2)
# Extract ligand-receptor table for top pathways
lr_top <- subsetCommunication(cellchat, signaling = top_pathways)

# Make a simple dot plot: source → target, dot size = probability, color = pathway
ggplot(lr_top, aes(x = source, y = target, size = prob, color = signaling)) +
  geom_point() +
  theme_minimal() +
  labs(title = "Top pathway interactions", x = "Source cluster", y = "Target cluster")


pdf("04_top_pathway_networks.pdf", width = 6, height = 6)
for(p in top_pathways){
  print(netVisual_aggregate(cellchat, signaling = p, layout = "circle"))
}
dev.off()



pdf("05_signaling_roles_network.pdf", width = 7, height = 6)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

netAnalysis_signalingRole_network(cellchat, signaling = NULL)
dev.off()


# 11. CENTRALITY HEATMAP


pdf("05_signaling_role_heatmap.pdf", width = 7, height = 6)
netAnalysis_signalingRole_heatmap(cellchat, signaling = NULL)
dev.off()


# 12. DOMINANT COMMUNICATION PATTERNS
library(ggalluvial)
selectK(cellchat, pattern = "outgoing")
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 2)
pdf("06_outgoing_pattern_river.pdf", width = 8, height = 6)
netAnalysis_river(cellchat, pattern = "outgoing")
dev.off()



# 13. PATHWAY STRENGTH RANKING

# Estimate optimal number of communication patterns


pathway_rank <- rankNet(cellchat, mode = "single")
write.csv(pathway_rank, "07_pathway_ranking.csv")


# 14. TOP PATHWAYS VISUALIZATION


top_pathways <- names(sort(pathway_rank, decreasing = TRUE))[1:5]

pdf("08_top_pathway_networks.pdf", width = 6, height = 6)
for(p in top_pathways){
  print(netVisual_pathway(cellchat, signaling = p, layout = "circle"))
}
dev.off()


# 15. EXTRACT LIGAND–RECEPTOR TABLE


lr_table <- subsetCommunication(cellchat)
write.csv(lr_table, "09_all_ligand_receptor_pairs.csv", row.names = FALSE)


# 16. TOP LR PER PATHWAY (example TGFb)


tgfb_lr <- subsetCommunication(cellchat, signaling = "TGFb") %>%
  arrange(desc(prob))

write.csv(tgfb_lr, "10_TGFb_top_LR.csv", row.names = FALSE)


###################################################################


#saveRDS(cellchat, "11_cellchat_complete_object.rds")

# Extract top ligands from subsetCommunication results for all signaling
lr_table <- subsetCommunication(cellchat)

# Count frequency of ligands or receptors (you can decide which side)
ligand_freq <- as.data.frame(table(lr_table$ligand))

# Rename columns for wordcloud2
colnames(ligand_freq) <- c("word", "freq")

# Plot word cloud
wordcloud2(ligand_freq, size = 1)
receptor_freq <- as.data.frame(table(lr_table$receptor))
colnames(receptor_freq) <- c("word", "freq")
wordcloud2(receptor_freq, size = 1)

pdf("global_communication_plots.pdf", width = 10, height = 25)

# Circle plot showing number of interactions between clusters
netVisual_circle(cellchat@net$count, vertex.weight = table(cellchat@idents), weight.scale = TRUE, label.edge = TRUE)

# Bubble plot example for signaling pathways (optional)
netVisual_bubble(cellchat)

# Heatmap showing communication strength across groups
netVisual_heatmap(cellchat)

dev.off()


###########################################################
library(circlize)

# Use communication weight matrix
mat <- cellchat@net$weight

# Make sure matrix has row and column names
rownames(mat) <- colnames(mat) <- levels(cellchat@idents)

# Create chord diagram
pdf("chord_diagram.pdf", width = 8, height = 8)
chordDiagram(mat, transparency = 0.5)
dev.off()
############################
library(circlize)

# Communication strength matrix
mat <- cellchat@net$weight
rownames(mat) <- colnames(mat) <- levels(cellchat@idents)

# Optional: normalize to 0–1 for coloring
mat_norm <- mat / max(mat)

# Color palette
col_fun <- colorRamp2(c(0, max(mat)), c("lightblue", "darkblue"))

# Plot chord without numbers, width = strength
pdf("chord_plot2.pdf", width = 8, height = 8)
chordDiagram(
  mat,
  grid.col = c("OPCs" = "orange", "Melanoma cells" = "purple"),
  transparency = 0.2,
  annotationTrack = "grid",
  preAllocateTracks = 1
)

# Optional: add custom labels instead of numbers
circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
  sector.name <- get.cell.meta.data("sector.index")
  circos.text(CELL_META$xcenter, CELL_META$ycenter, sector.name, facing = "bending.inside")
}, bg.border = NA)

dev.off()


#################################################################

pdf("heatmap_and_bubble_plots.pdf", width = 10, height = 6)

# Heatmap of communication probabilities per LR pair or pathway
netVisual_heatmap(cellchat)

# Bubble plot of signaling pathways between OPCs and Melanoma cells
netVisual_bubble(cellchat, sources.use = "OPCs", targets.use = "Melanoma cells")
netVisual_bubble(cellchat, sources.use = "Melanoma cells", targets.use = "OPCs")

dev.off()

#####################################################################
# Install if not already installed
install.packages("wordcloud2")
library(wordcloud2)

# Extract ligand-receptor table
lr_table <- subsetCommunication(cellchat)

# Count frequency of ligands
ligand_freq <- as.data.frame(table(lr_table$ligand))
colnames(ligand_freq) <- c("word", "freq")

# Make word cloud
wordcloud2(ligand_freq, size = 1)

# Or for receptors
receptor_freq <- as.data.frame(table(lr_table$receptor))
colnames(receptor_freq) <- c("word", "freq")
wordcloud2(receptor_freq, size = 1)

###################################################################


cellchat@netP  # should be a list of matrices per signaling pathway
names(cellchat@netP)

##########################################################

library(dplyr)

# Convert to a dataframe
# Use the chosen k
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 2)  # replace 2 with your selected k

pattern_df <- cellchat@netP$pattern$outgoing$pattern$signaling

# Top 5 pathways by contribution
top_pathways <- pattern_df %>%
  arrange(desc(Contribution)) %>%
  slice(1:5) %>%
  pull(Signaling)

top_pathways 

library(ggplot2)

# Extract cluster-pathway contributions
df <- cellchat@netP$pattern$outgoing$data %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "cluster") %>%
  tidyr::pivot_longer(-cluster, names_to = "pathway", values_to = "contribution")

# Optional: focus on top pathways
df_top <- df %>% filter(pathway %in% top_pathways)

# Dot plot
ggplot(df_top, aes(x = pathway, y = cluster, size = contribution, color = contribution)) +
  geom_point() +
  scale_color_viridis_c() +
  theme_bw() +
  coord_flip() +
  ggtitle("Top Signaling Pathways Between OPCs and Melanoma Cells")
ggsave("top_signaling_pathways_dotplot.pdf", plot = df_top, width = 8, height = 6)


library(ggplot2)
library(viridis)

# Assuming df_top is your dataframe with columns: pathway, cluster, contribution
p <- ggplot(df_top, aes(x = pathway, y = cluster, size = contribution, color = contribution)) +
  geom_point() +
  scale_color_viridis_c() +
  theme_bw() +
  coord_flip() +
  ggtitle("Top Signaling Pathways Between OPCs and Melanoma Cells")

# Display the plot
print(p)

# Save the plot to a PDF
ggsave("top_signaling_pathways_dotplot.pdf", plot = p, width = 8, height = 6)

# Or save as PNG
ggsave("top_signaling_pathways_dotplot.png", plot = p, width = 8, height = 6, dpi = 300)


library(pheatmap)

# Using outgoing pattern data
colnames(cellchat@netP$pattern$outgoing$data)

# Only keep pathways that exist in the pattern data
top_pathways_filtered <- intersect(top_pathways, colnames(cellchat@netP$pattern$outgoing$data))
top_pathways_filtered

# Extract only the top pathways
df_top <- cellchat@netP$pattern$outgoing$data[, top_pathways_filtered, drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "cluster") %>%
  tidyr::pivot_longer(-cluster, names_to = "pathway", values_to = "contribution")
library(ggplot2)
library(viridis)

p <- ggplot(df_top, aes(x = pathway, y = cluster, size = contribution, color = contribution)) +
  geom_point() +
  scale_color_viridis_c() +
  theme_bw() +
  coord_flip() +
  ggtitle("Top Signaling Pathways Between OPCs and Melanoma Cells")

print(p)
ggsave("top_signaling_pathways_dotplot.pdf", plot = p, width = 8, height = 6)

####################################################################################
# Automatically find an optimal number of patterns
# Identify communication patterns first
library(ggalluvial)
cellchat <- identifyCommunicationPatterns(
  cellchat,
  pattern = "outgoing",
  k = 2
)

# Save a large outgoing pattern river plot
pdf("outgoing_pattern_river.pdf", width = 12, height = 8)  # bigger width & height
netAnalysis_river(cellchat, pattern = "outgoing")
dev.off()

# Save a large heatmap of signaling roles
pdf("signaling_role_heatmap.pdf", width = 12, height = 8)
netAnalysis_signalingRole_heatmap(cellchat, signaling = NULL)
dev.off()

library(ComplexHeatmap)

# Directly create a larger heatmap
netAnalysis_signalingRole_heatmap(
  cellchat, 
  signaling = NULL,         # all pathways
  font.size = 14,           # larger font
  color.heatmap = viridis::viridis(100), # optional: nicer colors
  show_rownames = TRUE,     # show cell types
  show_colnames = TRUE      # show pathways
)


library(ComplexHeatmap)
library(viridis)

# Extract signaling role data from CellChat
heatmap_data <- cellchat@netP$pattern$outgoing$data

# Convert to matrix (ComplexHeatmap prefers numeric matrix)
mat <- as.matrix(heatmap_data)

# Create a large, publication-ready heatmap
Heatmap(
  mat,
  name = "Contribution",
  col = viridis(100),       # color scale
  cluster_rows = TRUE,      # cluster cell types
  cluster_columns = TRUE,   # cluster pathways
  row_names_gp = gpar(fontsize = 16),    # bigger row labels
  column_names_gp = gpar(fontsize = 16), # bigger column labels
  heatmap_legend_param = list(title = "Contribution", title_gp = gpar(fontsize = 14))
)
pdf("signaling_role_heatmap_big.pdf", width = 16, height = 12)
Heatmap(
  mat,
  name = "Contribution",
  col = viridis(100),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  row_names_gp = gpar(fontsize = 18),
  column_names_gp = gpar(fontsize = 18),
  heatmap_legend_param = list(title = "Contribution", title_gp = gpar(fontsize = 16))
)
dev.off()
#########################################################################3
library(CellChat)
library(ggplot2)
library(reshape2)

# Run selectK to get scores for different k values (e.g., 2 to 10)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

k_results <- selectK(cellchat, pattern = "outgoing", k.range = 2:10)

# k_results is a list with cophenetic and silhouette vectors
df <- data.frame(
  k = 2:10,
  Cophenetic = k_results$cophenetic,
  Silhouette = k_results$silhouette
)

# Reshape to long format for ggplot2
df_long <- melt(df, id.vars = "k", variable.name = "Measure", value.name = "Score")

# Plot
ggplot(df_long, aes(x = k, y = Score, color = Measure)) +
  geom_point(size = 3) +
  geom_line(size = 1) +
  labs(
    x = "Number of patterns",
    y = "Measure score",
    title = "Outgoing signaling"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )


nPatterns = 2
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns, heatmap.show = TRUE, height=18, width=5)
pdf("signaling_outgoing_pattern_heatmap.pdf", width = 8, height = 12)
cellchat <- identifyCommunicationPatterns(
  cellchat, 
  pattern = "outgoing", 
  k = nPatterns,
  heatmap.show = TRUE
)
dev.off()
library(pheatmap)

# Extract the pattern contribution matrix for outgoing signaling
pattern_matrix <- cellchat@netP$pattern$outgoing$data

pdf("custom_outgoing_patterns_heatmap.pdf", width = 16, height = 8)
pheatmap(
  pattern_matrix,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 12,
  fontsize_col = 14,
  main = "Outgoing Signaling Patterns",
  angle_col = 45
)
dev.off()


netAnalysis_river(cellchat, pattern = "outgoing")



#########################################################
g1 <- selectK(cellchat, pattern = "incoming")
g1



nPatterns = 2
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns, heatmap.show = TRUE, height=30, width=5)
pdf("signaling_incoming_pattern_heatmap.pdf", width = 8, height = 10)
cellchat <- identifyCommunicationPatterns(
  cellchat, 
  pattern = "incoming", 
  k = nPatterns,
  heatmap.show = TRUE
)
dev.off()
netAnalysis_river(cellchat, pattern = "incoming")

pattern_matrix <- cellchat@netP$pattern$outgoing$data

pdf("custom_incoming_patterns_heatmap.pdf", width = 16, height = 8)
pheatmap(
  pattern_matrix,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 12,
  fontsize_col = 14,
  main = "incoming Signaling Patterns",
  angle_col = 45
)
dev.off()
####################################################################################

library(CellChat)
library(ggplot2)
library(patchwork)  # for combining ggplots with '+'

# Step 1: Extract the communication data (all interactions)
df.net <- subsetCommunication(cellchat)

# Step 2: Define pathway groups by their annotation
secreted_signaling_pathways <- unique(df.net$pathway_name[df.net$annotation == "Secreted Signaling"])
ecm_receptor_pathways <- unique(df.net$pathway_name[df.net$annotation == "ECM-Receptor"])
cell_cell_contact_pathways <- unique(df.net$pathway_name[df.net$annotation == "Cell-Cell Contact"])

# Step 3: Generate the scatter plots for signaling roles

# Plot for all pathways
gg1 <- netAnalysis_signalingRole_scatter(cellchat, title = "All Datasets")

# Plot for secreted signaling pathways
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = secreted_signaling_pathways, title = "Secreted Signaling")

# Plot for ECM receptor pathways
gg3 <- netAnalysis_signalingRole_scatter(cellchat, signaling = ecm_receptor_pathways, title = "ECM receptor")

# Optional: Plot for cell-cell contact pathways (if you want)
gg4 <- netAnalysis_signalingRole_scatter(cellchat, signaling = cell_cell_contact_pathways, title = "Cell-Cell Contact")

# Step 4: Combine plots with patchwork
combined_plot <- gg1 + gg2 + gg3 + gg4 + plot_layout(ncol = 2)

# Step 5: Display the combined plot
print(combined_plot)

# Step 6: Save combined plot to file (PDF or PNG)
ggsave("signaling_role_scatter_combined.pdf", gg1, width = 14, height = 10)

######################################################

# Make sure pathway names exactly match the CellChat object
pathways.show <- c("PTN", "NRXN", "MK")

# Compute centrality (already done, but safe to repeat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

# Generate the signaling role network
netAnalysis_signalingRole_network(
  cellchat, 
  signaling = pathways.show, 
  width = 8, 
  height = 2.5, 
  font.size = 10
)
pdf("signaling_role_network_selected_pathways.pdf", width = 8, height = 2.5)
netAnalysis_signalingRole_network(
  cellchat, 
  signaling = pathways.show, 
  font.size = 10
)
dev.off()

