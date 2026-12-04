\donttest{
### 1. Prepare metadata to workspace
library(proteoQ)

species <- "mouse"
species_lookup <- c(human = "hs", mouse = "mm", rat = "rn")
abbr_species <- species_lookup[[species]]
id <- "gene"

fasta <- c("fasta/file_1.fasta", "fasta/crap.fasta")
dat_dir <- "A/working/directory"

load_expts()

### 2. Prepare peptide and protein tables
## 2.1 Process DIANN inputs
makePepDIANN(fasta = fasta, use_lowercase_aa = TRUE)
makeProtDIANN(fasta = fasta)

## 2.2 Standardize peptide and protein data by selected species subset
standPep(
  method_align = "MC",
  range_log2r = c(5, 95),
  range_int = c(5, 95),
  n_comp = 3,
  seed = 749662,
  maxit = 200,
  epsilon = 1e-05,
  slice_ = exprs(species == !!species)
)

standPrn(
  method_align = "MC",
  range_log2r = c(5, 95),
  range_int = c(5, 95),
  n_comp = 2,
  seed = 749662,
  maxit = 200,
  epsilon = 1e-05,
  slice_ = exprs(species == !!species)
)

### 3. Metadata
## 3.1 Link metadata column keys
load(file.path(dat_dir, "label_scheme.rda"))

col_select <- "Select"
col_order <- "Order"
col_group <- "Group" # For quantile summary of experimental expression data

col_fraction <- "Fraction"
levels_fraction <- c(
  "1K", "3K", "5K", "9K", "12K", "15K", "30K", "79K", "120K", "SN"
)

col_subtype <- "Type"
levels_subtype <- "Acute_D2" # Need to match the value in 'label_scheme'

## 3.2 Prepare reference markers
# Reference marker compartments (pseudo fractions)
levels_ref_compartments <- c(
  "Cytosol", "Endosome", "ER", "Golgi", "Nucleus", "Lysosome",
  "Mitochondrion", "Peroxisome", "PM", "Proteasome", "Ribosome",
  "Centrosome", "P_body", "Stress_granule"
) # "Chromatin",

if (FALSE) {
  data(list = paste0("subcell_", abbr_species))
  levels_ref_compartments <- names(sort(table(subcell_mm$location), decreasing = TRUE))
}

colors_ref <- c(
  Cytosol = "#E41A1C", Nucleus = "#984EA3", # Chromatin = "#FF7F00",
  Centrosome = "#00BFFF", ER = "#377EB8", Mitochondrion = "#4DAF4A",
  Lysosome = "#FFFF33", Golgi = "#008080", PM = "#A65628",
  Proteasome = "#F781BF", Peroxisome = "#3A1188", Endosome = "#808000",
  Ribosome = "#882255", P_body = "#99d8c9", Stress_granule = "#fee6ce"
)

col_ref <- "location" # The column key in 'df_ref' encoding 'levels_ref_compartments'

df_ref <- load_ref_markers(
  species = species,
  col_ref = col_ref,
  levels_ref_compartments = levels_ref_compartments
)

## 3.3 Set up pseudo sample groups
# (typically different to experimental groups with supervised learning)
# Use the format of [levels_subtype]_[levels_ref_compartments]
levels_pseudo_group <-
  c(outer(levels_subtype, levels_ref_compartments, paste, sep = "_"))

### 4. Classification of protein subcellular locations (supervised)
n_clust <- 16:36
min_prot_n_peps <- 2

## 4.1 Initial unsupervised classification
## SVM classification to assess marker qualities
classify_subcellular_supervised(
  id = id,
  species = species,
  n_clust = n_clust,
  col_group = col_group,
  col_fraction = col_fraction,
  levels_fraction = levels_fraction,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  df_ref = df_ref,
  col_ref = col_ref,
  levels_group = levels_pseudo_group,
  levels_ref_compartments = levels_ref_compartments,
  
  # Sole SVM without prior weight adjustments
  type_supervision = "sole",
  adjust_weights = FALSE
)

## 4.2 UMAP visualization of marker proteins
method_supervision <- "supervised"

# One-to-one correspondence between pseudo fractions and reference compartments
colors_frac <- colors_ref

# Combined SVM UMAP
plot_prnSubcell_UMAP(
  species = species,
  method_supervision = method_supervision,
  # "log10Int" for consistency with SVM learning in 'classify_subcellular_supervised'
  key_col = "log10Int",
  col_group = col_group,
  levels_group = levels_pseudo_group,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  col_fraction = col_fraction,
  levels_fraction = levels_ref_compartments,
  colors_frac = colors_frac,
  col_pred = "svm",
  levels_pred = levels_ref_compartments,
  levels_ref_compartments = levels_ref_compartments,
  colors_ref = colors_ref,
  alpha = 1,
  drop = TRUE,
  dat_dir = dat_dir,
  xmin = -8,
  xmax = 10,
  ymin = -12,
  ymax = 10,
  wrap_facets = TRUE,
  nrow = 2,
  ncol = 7,
  width_sep = 14,
  height_sep = 4,
  width_combined = 5.5,
  height_combined = 4,
  use_cache = TRUE,
  seed = 123,
  filename = "svm.png"
)

# Each facet corresponding to a pseudo fraction
plot_prnSubcell_UMAP(
  species = species,
  method_supervision = method_supervision,
  key_col = "log10Int",
  col_group = col_group,
  levels_group = levels_pseudo_group,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  col_fraction = col_fraction,
  levels_fraction = levels_ref_compartments,
  colors_frac = colors_frac,
  col_pred = "svm",
  levels_pred = levels_ref_compartments,
  
  # Reference database
  df_ref = df_ref,
  
  # Map markers to the full proteome
  highlight_markers = TRUE,
  colors_ref = colors_ref,
  levels_ref_compartments = levels_ref_compartments,
  col_ref = col_ref,
  
  # Each facet correspond to a pseudo fraction
  wrap_facets = TRUE,
  wrap_facets_by = col_fraction,
  
  # Control the aesthetics
  xmin = -8,
  xmax = 10,
  ymin = -12,
  ymax = 8,
  nrow = 2,
  ncol = 7,
  break_width = 5,
  hide_grids = TRUE,
  drop = TRUE,
  width_combined = 5.75,
  height_combined = 4,
  width_sep = 21,
  height_sep = 6,
  use_cache = TRUE,
  seed = 123,
  filename = "markers_umap_no_grid.png"
)

## 4.3 User-defined polygons for identifying markers according to the above UMAP
# Can have multiple polygons under one subcellular compartment
polygons <- list(
  Acute_D2 = list(
    Cytosol = list(x = c(-7, 4.5, 4.5, -7), y = c(1, 1, 8, 8)),
    Endosome = list(x = c(4.5, 8, 8, 4.5), y = c(1, 1, 5, 5)),
    ER = list(x = c(3, 7, 7, 3), y = c(-4.5, -4.5, 5, 5)),
    Golgi = list(x = c(3, 5, 5, 3), y = c(-4.5, -4.5, -1, -1)),
    Nucleus = list(x = c(-8, 6, 6, 2.5, -1, -8), y = c(-4.5, -4.5, -0.5, -0.5, 2.5, 2.5)),
    Lysosome = list(x = c(7.5, 10, 10, 7.5), y = c(-0.5, -0.5, 1.5, 1.5)),
    Mitochondrion = list(x = c(-1.5, 1.5, 1.5, -1.5), y = c(-12, -12, -8, -8)),
    Peroxisome = list(x = c(4.5, 6.5, 6.5, 4.5), y = c(-2, -2, 3.5, 3.5)),
    PM = list(x = c(-0.5, 7.5, 7.5, -0.5), y = c(1, 1, 4.5, 4.5)),
    Proteasome = list(x = c(-7, -4, -4, -7), y = c(2, 2, 3.5, 3.5)),
    Ribosome = list(x = c(-7, -4, -4, -7), y = c(-3, -3, -0.5, -0.5)),
    Centrosome = list(x = c(-4, 4, 4, -4), y = c(-4.5, -4.5, 0, 0)),
    P_body = list(x = c(-5, -2, -2, -5), y = c(-3, -3, 3, 3)),
    Stress_granule = list(x = c(-6.5, -3, -3, -6.5), y = c(-3, -3, 1, 1))
  )
)

# polygons <- polygons[names(polygons) %in% levels_subtype]

## 4.4 Confirmatory visualization of polygons
plot_prnSubcell_UMAP(
  species = species,
  method_supervision = method_supervision,
  key_col = "log10Int",
  col_group = col_group,
  levels_group = levels_pseudo_group,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  col_fraction = col_fraction,
  levels_fraction = levels_ref_compartments,
  colors_frac = colors_frac,
  col_pred = "svm",
  levels_pred = levels_ref_compartments,
  df_ref = df_ref,
  col_ref = col_ref,
  highlight_markers = TRUE,
  colors_ref = colors_ref,
  levels_ref_compartments = levels_ref_compartments,
  
  # Show confirmatory polygons
  polygons = polygons,
  
  # Use polygon interiors for markers
  exclude_inside = FALSE,
  wrap_facets = TRUE,
  wrap_facets_by = col_fraction,
  xmin = -8,
  xmax = 10,
  ymin = -12,
  ymax = 8,
  nrow = 2,
  ncol = 7,
  break_width = 5,
  hide_grids = TRUE,
  drop = FALSE,
  width_combined = 5.75,
  height_combined = 4,
  width_sep = 21,
  height_sep = 6,
  use_cache = TRUE,
  seed = 123,
  filename = "polygon_no_grid.png"
)

## 4.5 Update reference database
df_ref_0 <- df_ref

df_ref <- update_ref_markers(
  df_ref = df_ref,
  col_ref = col_ref,
  id = id,
  species = species,
  col_fraction = col_fraction
)

## 4.6 Classification at type_supervision = "both" against the updated reference
# ranges <- get_svm_pars()
# ranges[["gamma"]] <- ranges[["gamma"]] / 5

classify_subcellular_supervised(
  id = id,
  species = species,
  n_clust = n_clust,
  col_group = col_group,
  col_fraction = col_fraction,
  levels_fraction = levels_fraction,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  df_ref = df_ref,
  col_ref = col_ref,
  levels_ref_compartments = levels_ref_compartments,
  levels_group = levels_pseudo_group,
  
  # "both": supervised SVM + unsupervised clustering
  type_supervision = "both",
  # ranges = ranges,
  
  method_prob_co = "dynamic",
  threshold = 0.05
)

## 4.7 Visualize classification results
# Separate UMAP panels by pseudo fractions
plot_prnSubcell_UMAP(
  species = species,
  method_supervision = method_supervision,
  key_col = "log10Int",
  col_group = col_group,
  levels_group = levels_pseudo_group,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  col_fraction = col_fraction,
  levels_fraction = levels_ref_compartments,
  colors_frac = colors_frac,
  col_pred = "sub_location",
  levels_pred = levels_ref_compartments,
  
  # Highlight markers
  highlight_markers = TRUE,
  levels_ref_compartments = levels_ref_compartments,
  colors_ref = colors_ref,
  alpha = 1,
  drop = FALSE,
  xmin = -8,
  xmax = 10,
  ymin = -12,
  ymax = 10,
  wrap_facets = TRUE,
  nrow = 2,
  ncol = 7,
  width_sep = 14,
  height_sep = 4,
  use_cache = TRUE,
  seed = 123,
  filename = "sep_markers.png"
)

# Combined UMAP
plot_prnSubcell_UMAP(
  species = species,
  method_supervision = method_supervision,
  key_col = "log10Int",
  col_group = col_group,
  levels_group = levels_pseudo_group,
  col_subtype = col_subtype,
  levels_subtype = levels_subtype,
  col_fraction = col_fraction,
  levels_fraction = levels_ref_compartments,
  colors_frac = colors_frac,
  col_pred = "sub_location",
  levels_pred = levels_ref_compartments,
  levels_ref_compartments = levels_ref_compartments,
  colors_ref = colors_ref,
  alpha = 1,
  drop = TRUE,
  xmin = -8,
  xmax = 10,
  ymin = -12,
  ymax = 10,
  wrap_facets = TRUE,
  nrow = 2,
  ncol = 7,
  width_sep = 14,
  height_sep = 4,
  width_combined = 5.5,
  height_combined = 4,
  use_cache = TRUE,
  seed = 123,
  filename = "final.png"
)
}