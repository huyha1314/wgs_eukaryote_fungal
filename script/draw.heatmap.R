suppressPackageStartupMessages({
  library(reshape2)
  library(plotly)
  library(htmlwidgets)
})

# 1. Load Data
input_file <- "/mnt/10T2/huyha/precisiongene/wgs_pen/result/ANI_analysis/63/matrix_63.tsv"
df <- read.table(input_file, header = FALSE, sep = "\t")
colnames(df) <- c("Query", "Subject", "ANI", "Aligned", "Total")

# 2. Clean Names
clean_names <- function(path) {
  name <- basename(path)
  name <- gsub(".fasta", "", name)
  if (name == "63_final_polished") return("Sample 63")
  return(name)
}
df$Query <- sapply(df$Query, clean_names)
df$Subject <- sapply(df$Subject, clean_names)

# 3. Pivot to Matrix and Cluster
mat <- acast(df, Query ~ Subject, value.var = "ANI")
dist_mat <- dist(100 - mat)
clustering <- hclust(dist_mat, method = "average")
ordered_names <- clustering$labels[clustering$order]

# 4. Prepare Staircase Matrix
mat_plot <- mat[ordered_names, ordered_names]
mat_plot[upper.tri(mat_plot)] <- NA

# 5. Highlight 'Sample 63' using HTML tags (Plotly supports basic HTML in labels)
highlighted_names <- sapply(ordered_names, function(x) {
  if (x == "Sample 63") return("<b><span style='color:red'>Sample 63</span></b>")
  return(x)
})

# 6. Generate cell annotations (Replaces ComplexHeatmap's cell_fun)
# This loops through the matrix and creates text for non-NA cells
annotations_list <- list()
for(i in 1:nrow(mat_plot)) {
  for(j in 1:ncol(mat_plot)) {
    if(!is.na(mat_plot[i, j])) {
      annotations_list[[length(annotations_list) + 1]] <- list(
        x = highlighted_names[j],
        y = highlighted_names[i],
        text = sprintf("%.1f", mat_plot[i, j]),
        showarrow = FALSE,
        font = list(color = "black", size = 10)
      )
    }
  }
}

# 7. Create the Interactive Plotly Heatmap
p <- plot_ly(
  x = highlighted_names,
  y = highlighted_names,
  z = mat_plot,
  type = "heatmap",
  colors = colorRamp(c("#f7fbff", "#6baed6", "#2171b5")), # Native R color interpolation
  
  # Clean up the hover tooltip
  hovertemplate = "<b>Query:</b> %{y}<br><b>Subject:</b> %{x}<br><b>ANI:</b> %{z:.2f}%<extra></extra>",
  
  # Format the legend (colorbar) so it doesn't get hidden
  colorbar = list(
    title = "ANI (%)",
    x = 1.05,        # Pushes legend slightly to the right of the plot area
    y = 0.5,         # Centers it vertically
    outlinewidth = 0 # Removes border around the colorbar
  )
)

# 8. Define Layout & Margins to prevent label clipping
p <- p %>% layout(
  title = "Pairwise ANI Comparison (%)",
  
  # X-axis configuration
  xaxis = list(
    title = "",
    tickangle = -45,
    categoryorder = "array",            # Force Plotly to respect hierarchical clustering order
    categoryarray = highlighted_names 
  ),
  
  # Y-axis configuration
  yaxis = list(
    title = "",
    autorange = "reversed",             # Reverses Y-axis so staircase is lower-left, like ComplexHeatmap
    categoryorder = "array",
    categoryarray = highlighted_names
  ),
  
  # --- NEW: Adjust margins so labels and legend have enough breathing room ---
  margin = list(
    l = 150, # Left margin: Increases room for long Y-axis labels
    r = 100, # Right margin: Increases room for the colorbar/legend
    b = 150, # Bottom margin: Increases room for rotated X-axis labels
    t = 80   # Top margin: Room for title
  ),
  
  # Add the text numbers inside the cells
  annotations = annotations_list 
)

# 9. Save to Interactive HTML File
saveWidget(p, "ANI_Staircase_Heatmap_Interactive.html", selfcontained = TRUE)