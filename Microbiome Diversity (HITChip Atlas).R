# Microbiome Diversity (HITChip Atlas)
# Goal: Load, preprocess, and analyze the diversity of a human gut microbiome dataset.

setwd("~/Microbiome Diversity (HITChip Atlas)")

# -----------------------------------------------------------------------------
# 1: SETUP - INSTALLING AND LOADING PACKAGES
# -----------------------------------------------------------------------------

# The 'pacman' package helps manage other R packages. It will install any missing packages
# and then load them. This makes your script easily runnable for others.
if (!requireNamespace("pacman", quietly = TRUE)) {
  install.packages("pacman")
}

# Use pacman to load (and install if needed) all the necessary libraries.
pacman::p_load(
  microbiome, # Core microbiome analysis tools and datasets
  phyloseq,   # The data format we will use
  ggplot2,    # For creating high-quality plots
  dplyr,      # For data manipulation
  knitr       # For creating nice tables (optional, but good to have)
)

# -----------------------------------------------------------------------------
# PART 2: LOADING AND EXPLORING THE DATA
# -----------------------------------------------------------------------------

# Load the "atlas1006" dataset, which is part of the microbiome package.
# This dataset is already in the 'phyloseq' format.
data(atlas1006)

# Let's rename it for simplicity. We'll call it 'pseq' (phyloseq object).
pseq <- atlas1006

# Print a summary of the phyloseq object to understand its contents.
# It will show us the number of samples, taxa, and available sample variables.
print(pseq)
# Expected output shows: 1151 samples, 130 taxa, and sample variables like age, BMI, nationality.

# Look at the first few rows of the sample metadata.
# The head() function shows the first 6 rows.
# The sample_data() function extracts the metadata from our phyloseq object.
print(head(sample_data(pseq)))

# -----------------------------------------------------------------------------
# PART 3: PREPROCESSING THE DATA
# -----------------------------------------------------------------------------

# Microbiome data is often "sparse" (contains many zeros) and has varying library sizes (total reads per sample).
# Preprocessing helps to clean the data for more reliable analysis.

# STEP 3.1: Filtering low-abundance taxa.
# We will remove taxa that are not present in at least 5% of the samples.
# This is a common step to reduce noise.
pseq_filtered <- core(pseq, detection = 0, prevalence = 0.05)

# Compare the original and filtered data.
print(pseq)          # Before filtering
print(pseq_filtered) # After filtering (you'll see fewer taxa)

# STEP 3.2: Transforming the data.
# Raw counts are not ideal for diversity analysis due to uneven sequencing depth.
# We transform the counts to "relative abundance" (compositional data).
# Each value will now be a proportion of the total for that sample.
pseq_transformed <- microbiome::transform(pseq_filtered, "compositional")


# -----------------------------------------------------------------------------
# PART 4: ALPHA DIVERSITY ANALYSIS (Within-sample diversity) - CORRECTED
# -----------------------------------------------------------------------------

# Calculate alpha diversity metrics
alpha_div <- alpha(pseq_transformed, index = c("observed", "chao1", "shannon"))

# Let's look at the first few rows of our results.
print(head(alpha_div))

# First, we need to add the alpha diversity results to our sample metadata.
# *** THIS IS THE CORRECTED LINE ***
# We are using 'diversity_shannon' which is the correct column name from the alpha_div object.
sample_data(pseq_transformed)$shannon <- alpha_div$diversity_shannon

# Now, create the plot using ggplot2.
# This code will now work because the 'shannon' column exists in the metadata.
p <- ggplot(meta(pseq_transformed), aes(x = nationality, y = shannon, fill = nationality)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5) +
  labs(
    title = "Alpha Diversity (Shannon Index) by Nationality",
    x = "Nationality",
    y = "Shannon Diversity Index"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

# Display the plot.
print(p)

# Save the plot to your computer.
ggsave("alpha_diversity_by_nationality.png", plot = p, width = 8, height = 6)

# -----------------------------------------------------------------------------
# PART 5: BETA DIVERSITY ANALYSIS (Between-sample diversity)
# -----------------------------------------------------------------------------
# (The rest of the script from the original email will work perfectly now)

# Calculate Bray-Curtis dissimilarity
bray_dist <- phyloseq::distance(pseq_transformed, method = "bray")

# Perform the PCoA ordination
pcoa_bray <- ordinate(pseq_transformed, method = "PCoA", distance = bray_dist)

# Visualize the PCoA plot
pcoa_plot <- plot_ordination(
  pseq_transformed,
  pcoa_bray,
  color = "nationality"
) +
  geom_point(size = 3, alpha = 0.7) +
  labs(
    title = "Beta Diversity (PCoA) of Gut Microbiome",
    subtitle = "Bray-Curtis Dissimilarity",
    color = "Nationality"
  ) +
  theme_minimal()

# Display the plot.
print(pcoa_plot)

# Save the plot.
ggsave("beta_diversity_pcoa.png", plot = pcoa_plot, width = 8, height = 6)

# -----------------------------------------------------------------------------
# PART 5: BETA DIVERSITY ANALYSIS (Between-sample diversity)
# -----------------------------------------------------------------------------

# Beta diversity measures how different the microbial communities are from each other.

# We will use Principal Coordinates Analysis (PCoA) based on the Bray-Curtis dissimilarity index.
# This is the most common ordination method in microbiome studies.

# STEP 5.1: Calculate Bray-Curtis dissimilarity. This gives us a distance matrix.
bray_dist <- phyloseq::distance(pseq_transformed, method = "bray")

# STEP 5.2: Perform the PCoA ordination.
pcoa_bray <- ordinate(pseq_transformed, method = "PCoA", distance = bray_dist)

# STEP 5.3: Visualize the PCoA plot.
# We will color the points by nationality to see if samples cluster together.
pcoa_plot <- plot_ordination(
  pseq_transformed,
  pcoa_bray,
  color = "nationality" # Color points by the 'nationality' variable
) +
  geom_point(size = 3, alpha = 0.7) + # Set point size and transparency
  labs(
    title = "Beta Diversity (PCoA) of Gut Microbiome",
    subtitle = "Bray-Curtis Dissimilarity",
    color = "Nationality" # Legend title
  ) +
  theme_minimal()

# Display the plot.
print(pcoa_plot)

# Save the plot to your computer.
ggsave("beta_diversity_pcoa.png", plot = pcoa_plot, width = 8, height = 6)

