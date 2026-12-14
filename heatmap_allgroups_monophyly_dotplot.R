#!/bin/env Rscript

# This script reads a file containing the monophyly status and the support value for each taxonomic group of interest within the phylogenetic trees considered,
# and creates a dot plot that allows you to visualize the monophyly of each group. On the x-axis of the graph every phylogenetic trees will be reported, while on
# the y-axis there will be all taxonomic groups.
# I suggest for the imput file to use MonoPhylo.py, that creates a tsv file with all the necessary parameters, but every script that returns the same output is fine:
# it's just important that this file has this expected columns: Tree Name, Taxonomic Group, Monophyly Status and Support Value.


library(ggplot2)
library(dplyr)

# Read the tab-separated file created with MonoPhylo.py and run_MonoPhylo.sh (change with the correct file name).
data <- read.delim("INPUT_FILE", header = TRUE)

# Filters the data while keeping only the columns of interest :
# -Tree Name,
# -Taxonomic Group,
# -Monophyly Status,
# -Support Value.
# Change with the correct column number.
df <- data[,c(1,2,5,6)]

# Remove the duplicated rows (run_MonoPhylo.sh writes every group more than once).
df <- distinct(df)

# Add a column and create the simplified labels for the final graph.
# In this case it is expected the following structure: "NAME.treefile" (or "NAME_pruned.treefile" for the pruned trees).
df <- df |>
  mutate(tree_label = source_tree |>
           # Remove the extension (change accordingly).
           # "([._]pruned)?" also removes the "_pruned" (or ".pruned") suffix, when present.
           gsub("([._]pruned)?\\.treefile$", "", x = _))

# Use this line ONLY if you want to remove all the lines where Category has NA across ALL trees in the graph.
df <- df |>
  group_by(Grouping) |>
  filter(!all(is.na(Category))) |>
  ungroup()

# Creates a vector to order the taxonomic groups on the y-axis.
# Change with your groups or skip to use a random oreder.
# The vector is split into three blocks (phyla, groups joined with "+", higher clades),
# so that each block can be shown as a separate panel, divided by a white space.
phyla_vector <- c(
  "Acanthocephala", "Annelida", "Arthropoda", "Brachiopoda", "Bryozoa",
  "Chaetognatha", "Cycliophora", "Entoprocta", "Gastrotricha", "Gnathostomulida",
  "Kinorhyncha", "Micrognathozoa", "Mollusca", "Nematoda", "Nematomorpha",
  "Nemertea", "Onychophora", "Phoronida", "Platyhelminthes", "Priapulida",
  "Rotifera", "Tardigrada")

combined_vector <- c(
  "Annelida+Brachiopoda+Phoronida", "Annelida+Brachiopoda+Phoronida+Mollusca",
  "Annelida+Nemertea", "Annelida+Nemertea+Brachiopoda+Phoronida",
  "Brachiopoda+Phoronida", "Entoprocta+Cycliophora", "Mollusca+Brachiopoda+Phoronida",
  "Mollusca+Nemertea", "Mollusca+Brachiopoda+Phoronida+Nemertea",
  "Platyzoa+Entoprocta+Cycliophora", "Platyzoa+Polyzoa",
  "Trochozoa+Bryozoa", "Trochozoa+Entoprocta+Cycliophora", "Trochozoa+Polyzoa")

clades_vector <- c(
  "Eutrochozoa", "Lophophorata", "Platytrochozoa", "Platyzoa", "Polyzoa",
  "Kryptrochozoa", "Tetraneuralia", "Chaetognathifera", "Trochozoa", "Syndermata",
  "Ecdysozoa", "Rouphozoa", "Gnathifera", "Lophotrochozoa")

taxa_vector <- c(phyla_vector, combined_vector, clades_vector)

# Set the order in which the labels will appear on the axis.
df <- df |>
  mutate(
    # Add a column with the phylogenetic approach of each tree, read from the end of its label.
    # It is used to order the trees on the x-axis: change the order of 'levels' to change the order of the approaches.
    model = factor(case_when(
      grepl("_MM$", tree_label) ~ "MM",
      grepl("_6aa$", tree_label) ~ "6aa",
      grepl("_PM$", tree_label) ~ "PM",
      grepl("_CAT_PMSF$", tree_label) ~ "CAT_PMSF"),
      levels = c("MM", "6aa", "PM", "CAT_PMSF")),
    
    # Set the elements on the x-axis ordered by approach and then in alphabetical order.
    tree_label = factor(tree_label, levels = unique(tree_label[order(model, tree_label)])),
    
    # Set the elements on the y-axis based on the order previously defined.
    Grouping = factor(Grouping,
                      levels = taxa_vector),
    
    # Add a column with the block of each taxonomic group (phyla, "+" groups, higher clades).
    # It defines the horizontal panels.
    row_block = factor(case_when(
      Grouping %in% phyla_vector ~ "Phyla",
      Grouping %in% combined_vector ~ "Combined groups",
      Grouping %in% clades_vector ~ "Higher clades"),
      levels = c("Phyla", "Combined groups", "Higher clades")),
    
    # Add a column with the class of each group (it sets the symbol and the colour of the point).
    # The threshold of 95 is the one usually adopted for UltraFast bootstrap support.
    # The groups not tested (NA) get no class, so they will stay empty in the graph.
    Status = factor(case_when(
      Category == "Monophyletic" & Support >= 95 ~ "Monophyletic (support ≥ 95)",
      Category == "Monophyletic" ~ "Monophyletic (support < 95)",
      Category %in% c("Paraphyletic", "Polyphyletic") ~ "Non-monophyletic"),
      levels = c("Monophyletic (support ≥ 95)",
                 "Monophyletic (support < 95)",
                 "Non-monophyletic")))


# Set the legend labels, one for each class (in the same order of the 'levels' above).
# They are written as expressions, so that the "≥" symbol is drawn correctly also in the PDF file on Windows.
status_labels <- expression("Monophyletic (support" >= " 95)", "Monophyletic (support < 95)", "Non-monophyletic")

# Create the plot (the groups not tested are removed, so that their place stays empty).
d <- ggplot(filter(df, !is.na(Status)), aes(
  x = tree_label,
  # This line sets the y-axis by redefining the order of the Grouping levels in reverse.
  y = factor(Grouping,
             levels = rev(levels(factor(Grouping)))),
  # Symbol, border colour and inside colour of each point depend on its class.
  shape = Status,
  colour = Status,
  fill = Status
)) +
  
  # Draw one point for each tree and group.
  geom_point(size = 2.5, stroke = 0.5) +
  
  # Set the symbol of each class (in the same order of the classes):
  # 21 = circle filled with a colour, 4 = cross.
  scale_shape_manual(values = c(21, 21, 4), labels = status_labels, drop = FALSE, name = NULL) +
  # Set the border colour of the circles and the colour of the crosses.
  scale_colour_manual(values = c("#2C6A94", "#2C6A94", "#C8796B"), labels = status_labels, drop = FALSE, name = NULL) +
  # Set the inside colour of the circles (the crosses have no inside colour).
  scale_fill_manual(values = c("#2C6A94", "#9CC3DE", NA), labels = status_labels, drop = FALSE, name = NULL) +
  
  # Split the graph in three panels, one for each block of groups, divided by a white space.
  facet_grid(rows = vars(row_block), scales = "free_y", space = "free_y") +
  # Write the names of the trees above the graph.
  scale_x_discrete(position = "top") +
  
  # Remove the titles of the axes (they are not needed).
  labs(x = NULL, y = NULL) +
  # Add a minimal theme to the graph, with a text size of 7 pt.
  theme_minimal(base_size = 7) +
  # Set the elements of the graph.
  theme(
    # Names of the trees: rotated, aligned to the points and in black.
    axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, colour = "black"),
    # Names of the groups in black.
    axis.text.y = element_text(colour = "black"),
    # Remove the vertical lines of the background (only the horizontal ones remain).
    panel.grid.major.x = element_blank(),
    # Hide the names of the blocks of groups on the right side of the graph.
    strip.text.y = element_blank(),
    # Set the height of the white spaces between the blocks of groups.
    panel.spacing.y = unit(3, "mm"),
    # Place the legend below the graph, with one class per line.
    legend.position = "bottom",
    legend.direction = "vertical",
    # Align the legend labels on the left and reduce the space between them.
    legend.text = element_text(hjust = 0),
    legend.key.height = unit(3, "mm")
  )
