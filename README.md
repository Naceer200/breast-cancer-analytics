# Breast Cancer Analytics
Interactive exploratory analysis of the Wisconsin Diagnostic Breast Cancer dataset, built in R Shiny. Educational use only; not a diagnostic tool.

## Run locally in RStudio
1. Install R and RStudio Desktop if needed.
2. Open `app.R` from this folder, keeping `data/wdbc.csv` in the `data` subfolder.
3. In the R console, run `install.packages(c("shiny", "ggplot2", "scales", "rsconnect"))` once.
4. Click **Run App**, or set the working directory to this folder and run `shiny::runApp()`.

## Features
- Overview and class balance
- Interactive histogram, boxplot, scatterplot, and group summaries
- Pearson and Spearman correlation heatmaps
- Standardized PCA: score plot, scree plot, loadings
- Ward hierarchical clustering: ordered heatmap, dendrogram and cluster composition
- Filterable data preview and CSV download

## Source
Wolberg, W., Mangasarian, O., Street, N., & Street, W. (1995). *Breast Cancer Wisconsin (Diagnostic)*. UCI Machine Learning Repository. https://doi.org/10.24432/C5DW2B
Bundled CSV exported from `sklearn.datasets.load_breast_cancer`, a copy of the UCI data. Numeric identifiers were replaced by sequential display IDs; 30 features and diagnosis retained. UCI lists the dataset under CC BY 4.0. No missing values in the bundled copy.

## Publish
Create a public GitHub repository and upload `app.R`, `README.md`, `.gitignore`, and `data/wdbc.csv` preserving the directory structure. For hosting, create a shinyapps.io account, copy the private rsconnect setup command from the account's Tokens page into your local R console (never commit credentials), then run `rsconnect::deployApp(appDir = ".", appName = "breast-cancer-analytics")` from this directory. Copy the resulting public URL. Alternatively, connect the repository to Posit Connect Cloud following its R Shiny instructions.

## Links
- Repository: add the actual GitHub URL after upload.
- Live app: add the actual hosting URL after deployment.
