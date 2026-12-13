# Breast Cancer Analytics
# DATA 824 Final Project using R Shiny

library(shiny)
library(ggplot2)

data_path <- if (file.exists("data/wdbc.csv")) {
  "data/wdbc.csv"
} else {
  "wdbc.csv"
}

cases <- read.csv(
  data_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
cases$diagnosis <- factor(cases$diagnosis, levels = c('Benign','Malignant'))
features <- setdiff(names(cases), c('sample_id','diagnosis'))
stopifnot(nrow(cases) == 569, length(features) == 30, !anyNA(cases))
pretty <- function(x) tools::toTitleCase(gsub('_',' ',x))
choices <- setNames(features, pretty(features))
pal <- c(Benign='#167D88', Malignant='#B84E31')
base_theme <- theme_minimal(base_size=13) + theme(panel.grid.minor=element_blank(), plot.title.position='plot', legend.position='bottom', plot.title=element_text(face='bold'), axis.title=element_text(color='#27384B'))
Z <- scale(cases[,features])
pca <- prcomp(cases[,features], center=TRUE, scale.=TRUE)
# Orient components deterministically; signs have no mathematical significance.
for (j in seq_len(ncol(pca$rotation))) {
  ii <- which.max(abs(pca$rotation[,j]))
  if (pca$rotation[ii,j] < 0) { pca$rotation[,j] <- -pca$rotation[,j]; pca$x[,j] <- -pca$x[,j] }
}
variance <- 100*pca$sdev^2/sum(pca$sdev^2)
obs_tree <- hclust(dist(Z), method='ward.D2')
feat_tree <- hclust(dist(t(Z)), method='ward.D2')



draw_matrix_heatmap <- function(mat, limits, legend_title, main,
                                correlation = FALSE, subtitle = NULL) {
  nr <- nrow(mat)
  nc <- ncol(mat)
  colors <- grDevices::colorRampPalette(c('#285DA3', 'white', '#B84E31'))(201)
  breaks <- seq(limits[1], limits[2], length.out = length(colors) + 1L)
  
  # Clipping only the displayed values; leaving the analytical matrix unchanged.
  display <- mat
  display[display < limits[1]] <- limits[1]
  display[display > limits[2]] <- limits[2]
  
  graphics::layout(matrix(c(1, 2), nrow = 1), widths = c(5.5, 1.2))
  graphics::par(mar = c(8, if (correlation) 8.5 else 4.5, 4.2, 0.7),
                mgp = c(2.6, 0.55, 0), tcl = -0.2)
  label_cex <- if (nc > 15) 0.62 else 0.85
  
  # image() taking omly columns along x; reversing rows places the first at the top.
  graphics::image(seq_len(nc), seq_len(nr),
                  t(display[rev(seq_len(nr)), , drop = FALSE]),
                  col = colors, breaks = breaks, axes = FALSE,
                  xlab = '', ylab = '', xaxs = 'i', yaxs = 'i',
                  xlim = c(0.5, nc + 0.5), ylim = c(0.5, nr + 0.5),
                  asp = if (correlation) 1 else NA,
                  useRaster = TRUE)
  graphics::axis(1, at = seq_len(nc), labels = pretty(colnames(mat)),
                 las = 2, cex.axis = label_cex, tick = FALSE)
  if (correlation) {
    graphics::axis(2, at = nr + 1L - seq_len(nr),
                   labels = pretty(rownames(mat)), las = 2,
                   cex.axis = label_cex, tick = FALSE)
  } else {
    ticks <- unique(c(1L, seq(100L, nr, by = 100L), nr))
    graphics::axis(2, at = nr + 1L - ticks, labels = ticks, las = 1,
                   cex.axis = 0.8)
    graphics::mtext('Ordered sample', side = 2, line = 2.8, cex = 0.9)
  }
  graphics::box(col = '#dce3e9')
  graphics::title(main = main, line = if (is.null(subtitle)) 1.2 else 2.3,
                  col.main = '#173249', cex.main = 1.1)
  if (!is.null(subtitle)) {
    graphics::mtext(subtitle, side = 3, line = 0.6, cex = 0.72,
                    col = '#526579')
  }
  
  # Separating the fixedscale legend, using the same breaks as the heatmap.
  graphics::par(mar = c(8, 0.4, 4.2, 3.1), mgp = c(2, 0.4, 0), tcl = -0.2)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = limits, xaxs = 'i', yaxs = 'i')
  graphics::rect(0.15, head(breaks, -1L), 0.65, tail(breaks, -1L),
                 col = colors, border = NA)
  graphics::rect(0.15, limits[1], 0.65, limits[2], border = '#aab4be')
  legend_ticks <- if (correlation) seq(-1, 1, by = 0.5) else seq(-3, 3)
  graphics::axis(4, at = legend_ticks, las = 1, cex.axis = 0.75)
  graphics::mtext(legend_title, side = 3, line = 0.8, cex = 0.8)
}

ui <- navbarPage('Breast Cancer Analytics', id='page', fluid=TRUE,
                 header=tags$head(tags$style(HTML('
    body {background:#f5f7fa;color:#24364a;font-family:Arial,sans-serif;}
    .navbar-default {background:#173249;border:0;border-radius:0;} .navbar-default .navbar-brand,.navbar-default .navbar-nav>li>a{color:#fff;} .navbar-default .navbar-nav>.active>a,.navbar-default .navbar-nav>.active>a:hover{background:#167D88;color:white;} .navbar-default .navbar-nav>li>a:hover{color:#b9e4e8;}
    h2,h3 {font-weight:700;color:#173249;} .panelbox {background:white;border:1px solid #dce3e9;border-radius:8px;padding:18px;margin:12px 0;} .metric {background:white;border-left:4px solid #167D88;padding:16px;margin:10px 0;border-radius:5px;} .metric strong{display:block;font-size:30px;color:#173249;} .subtle{color:#526579;} .well{background:white;border:1px solid #dce3e9;} .footer-note{margin:20px 0;color:#526579;font-size:13px;}
  '))),
                 tabPanel('Overview',
                          h2('Explore the structure of breast tumor measurements'),
                          p(class='subtle','Wisconsin Diagnostic Breast Cancer | UCI Machine Learning Repository'),
                          fluidRow(column(3,div(class='metric',strong('569'),'Samples')),column(3,div(class='metric',strong('30'),'Numerical features')),column(3,div(class='metric',strong('357'),'Benign cases')),column(3,div(class='metric',strong('212'),'Malignant cases'))),
                          fluidRow(column(6,div(class='panelbox',h3('Diagnostic composition'),plotOutput('counts',height=320))),column(6,div(class='panelbox',h3('What is measured?'),p('Ten cell-nucleus characteristics from digitized fine-needle aspirate images, each summarized as mean, standard error and worst (mean of the three largest values).'),p('Radius, texture, perimeter, area, smoothness, compactness, concavity, concave points, symmetry and fractal dimension.'),h3('Research question'),p('Which measurements distinguish diagnostic groups, and what structure emerges when multiple features are considered together?'),p('Feel free to Use the tabs to compare variables, examine correlations, reduce dimensionality and explore unsupervised clusters.'),tags$a(href='https://archive.ics.uci.edu/dataset/17/breast-cancer-wisconsin-diagnostic',target='_blank','Original UCI dataset'))))),
                 tabPanel('Feature exploration',
                          h2('Compare individual measurements'),
                          sidebarLayout(sidebarPanel(selectInput('x','First feature',choices,'mean_radius'),selectInput('y','Second feature',choices,'mean_concave_points'),checkboxGroupInput('groups','Diagnosis groups',c('Benign','Malignant'),selected=c('Benign','Malignant')),sliderInput('bins','Histogram bins',10,60,30,step=5),checkboxInput('density','Use density instead of counts',TRUE)),
                                        mainPanel(div(class='panelbox',plotOutput('hist',height=300)),fluidRow(column(6,div(class='panelbox',plotOutput('boxplot',height=320))),column(6,div(class='panelbox',plotOutput('scatter',height=320)))),div(class='panelbox',h3('Group summary'),tableOutput('summary'))))),
                 tabPanel('Correlation',h2('Discover redundant measurements'),
                          sidebarLayout(sidebarPanel(selectInput('corrset','Feature set',c('All 30'='all','Means'='mean','Standard errors'='error','Worst values'='worst')),selectInput('corrmethod','Correlation method',c('Pearson'='pearson','Spearman'='spearman')),checkboxInput('corrorder','Order by hierarchical clustering',TRUE),p('The same scale from -1 to +1 is retained for every selection.')),mainPanel(div(class='panelbox',plotOutput('correlation',height=650)),div(class='panelbox',h3('Strongest absolute correlations'),tableOutput('topcorr'))))),
                 tabPanel('PCA',h2('Reduce 30 dimensions to a visual map'),
                          sidebarLayout(sidebarPanel(selectInput('pcx','Horizontal component',setNames(1:10,paste0('PC',1:10)),1),selectInput('pcy','Vertical component',setNames(1:10,paste0('PC',1:10)),2),sliderInput('nload','Number of loadings',5,15,10),p('PCA is fitted on all 569 samples after centering and scaling. Diagnosis is used only for coloring.')),mainPanel(div(class='panelbox',plotOutput('pca_scores',height=390)),fluidRow(column(6,div(class='panelbox',plotOutput('scree',height=340))),column(6,div(class='panelbox',plotOutput('loadings',height=340)))),div(class='panelbox',textOutput('pca_note'))))),
                 tabPanel('Clustering',h2('Discover natural groups without diagnosis labels'),
                          sidebarLayout(sidebarPanel(sliderInput('k','Number of clusters',2,6,2),checkboxInput('show_dendro','Show observation dendrogram',TRUE),p('Euclidean distance on standardized features; Ward.D2 linkage. Both rows and columns of the heatmap are hierarchically ordered.'),p('Diagnosis is not used for clustering. Cluster numbers are arbitrary.')),mainPanel(div(class='panelbox',plotOutput('heatmap',height=470)),conditionalPanel("input.show_dendro",div(class='panelbox',plotOutput('dendrogram',height=250))),div(class='panelbox',h3('Cluster composition'),tableOutput('cluster_table'),p('Compare cluster assignments against known diagnoses after clustering. Mixed groups indicate overlap.'))))),
                 tabPanel('Data explorer',h2('Inspect and export the data'),sidebarLayout(sidebarPanel(checkboxGroupInput('data_groups','Diagnosis',c('Benign','Malignant'),selected=c('Benign','Malignant')),selectizeInput('columns','Features to display',choices,selected=c('mean_radius','mean_texture','mean_concave_points'),multiple=TRUE),sliderInput('nrows','Preview rows',10,100,20,step=10),downloadButton('download','Download filtered CSV')),mainPanel(div(class='panelbox',textOutput('data_count'),div(style='overflow-x:auto',tableOutput('data_table')))))),
                 tabPanel('About',h2('Methods, source and limitations'),div(class='panelbox',h3('Data provenance'),p('Wolberg, W., Mangasarian, O., Street, N., & Street, W. (1995). Breast Cancer Wisconsin (Diagnostic). UCI Machine Learning Repository. DOI: 10.24432/C5DW2B.'),tags$a(href='https://doi.org/10.24432/C5DW2B',target='_blank','Dataset DOI'),p('The bundled CSV is a repackaging of the UCI dataset via scikit-learn load_breast_cancer. Original numeric IDs are replaced by sequential display IDs. All 30 measurements and diagnostic labels are retained.'),h3('Methods'),p('Histograms, boxplots, scatterplots, Pearson/Spearman correlations, standardized PCA, and hierarchical clustering with Euclidean distance and Ward linkage.'),h3('Limitations'),p('This is an exploratory analysis of a historical benchmark dataset. Findings are descriptive and do not establish causal effects, diagnostic accuracy, clinical validity or population prevalence. This app is not intended for medical diagnosis. This app was developed specifically for my Data 824 final project'),h3('Visualization design'),p('Consistent diagnosis colors, labeled axes, aligned comparisons, zero baseline for counts, common correlation scales, and controls that expose analytical choices.'))),
                 footer=div(class='footer-note','Educational analysis only | Source: UCI WDBC | Built with R, Shiny and ggplot2')
)
server <- function(input, output, session) {
  output$counts <- renderPlot({
    d <- as.data.frame(table(cases$diagnosis)); names(d) <- c('diagnosis','n')
    ggplot(d,aes(diagnosis,n,fill=diagnosis))+geom_col(width=.6)+geom_text(aes(label=paste0(n,' (',round(100*n/sum(n),1),'%)')),vjust=-.6)+scale_fill_manual(values=pal)+scale_y_continuous(expand=expansion(mult=c(0,.15)))+labs(x=NULL,y='Number of samples')+base_theme+theme(legend.position='none')
  })
  selected <- reactive({validate(need(length(input$groups)>0,'Select at least one diagnostic group.')); cases[cases$diagnosis %in% input$groups,,drop=FALSE]})
  output$hist <- renderPlot({d<-selected(); d$value<-d[[input$x]]; p<-ggplot(d,aes(value,fill=diagnosis)); if(input$density) p<-p+geom_histogram(aes(y=after_stat(density)),bins=input$bins,position='identity',alpha=.55) else p<-p+geom_histogram(bins=input$bins,position='identity',alpha=.55); p+scale_fill_manual(values=pal)+labs(title='Distribution by diagnosis',x=pretty(input$x),y=if(input$density) 'Density' else 'Count',fill='Diagnosis')+base_theme})
  output$boxplot <- renderPlot({d<-selected();d$value<-d[[input$x]];ggplot(d,aes(diagnosis,value,fill=diagnosis))+geom_boxplot(width=.55,alpha=.8)+scale_fill_manual(values=pal)+labs(title='Median and spread',x=NULL,y=pretty(input$x))+base_theme+theme(legend.position='none')})
  output$scatter <- renderPlot({d<-selected();d$x<-d[[input$x]];d$y<-d[[input$y]];ggplot(d,aes(x,y,color=diagnosis))+geom_point(alpha=.65,size=1.8)+scale_color_manual(values=pal)+labs(title='Relationship between features',x=pretty(input$x),y=pretty(input$y),color='Diagnosis')+base_theme})
  output$summary <- renderTable({d<-selected(); do.call(rbind,lapply(split(d,d$diagnosis,drop=TRUE),function(g) data.frame(Diagnosis=as.character(g$diagnosis[1]),N=nrow(g),Mean=mean(g[[input$x]]),Median=median(g[[input$x]]),SD=sd(g[[input$x]]))))},digits=4)
  corr <- reactive({f<-switch(input$corrset,all=features,mean=grep('^mean_',features,value=TRUE),error=grep('_error$',features,value=TRUE),worst=grep('^worst_',features,value=TRUE)); C<-cor(cases[,f,drop=FALSE],method=input$corrmethod); if(input$corrorder){o<-hclust(as.dist(1-C))$order; C<-C[o,o]}; C})
  output$correlation <- renderPlot({
    draw_matrix_heatmap(corr(), limits = c(-1, 1),
                        legend_title = 'Correlation',
                        main = 'Feature correlation matrix', correlation = TRUE)
  })
  output$topcorr <- renderTable({C<-corr();i<-which(upper.tri(C),arr.ind=TRUE);d<-data.frame(Feature_1=pretty(rownames(C)[i[,1]]),Feature_2=pretty(colnames(C)[i[,2]]),Correlation=C[i]);head(d[order(-abs(d$Correlation)),],5)},digits=4)
  output$pca_scores <- renderPlot({a<-as.integer(input$pcx);b<-as.integer(input$pcy);validate(need(a!=b,'Choose two different components.'));d<-data.frame(x=pca$x[,a],y=pca$x[,b],diagnosis=cases$diagnosis);ggplot(d,aes(x,y,color=diagnosis))+geom_point(alpha=.7,size=2)+scale_color_manual(values=pal)+labs(title='Principal component score plot',x=sprintf('PC%d (%.1f%%)',a,variance[a]),y=sprintf('PC%d (%.1f%%)',b,variance[b]),color='Diagnosis')+base_theme})
  output$scree <- renderPlot({d<-data.frame(PC=1:10,Variance=variance[1:10]);ggplot(d,aes(PC,Variance))+geom_col(fill='#167D88')+geom_line(color='#173249')+geom_point(color='#173249')+scale_x_continuous(breaks=1:10)+labs(title='Explained variance',x='Principal component',y='Variance (%)')+base_theme})
  output$loadings <- renderPlot({a<-as.integer(input$pcx);v<-pca$rotation[,a];i<-head(order(abs(v),decreasing=TRUE),input$nload);d<-data.frame(Feature=pretty(names(v)[i]),Loading=v[i]);ggplot(d,aes(reorder(Feature,Loading),Loading,fill=Loading>0))+geom_col()+coord_flip()+scale_fill_manual(values=c('TRUE'='#167D88','FALSE'='#B84E31'),guide='none')+labs(title=paste('Largest absolute loadings: PC',a),x=NULL,y='Signed loading')+base_theme})
  output$pca_note <- renderText(sprintf('PC1 explains %.1f%% and PC2 %.1f%% of variance (%.1f%% combined). Separation in this plot is descriptive, not a validated diagnostic classifier.',variance[1],variance[2],sum(variance[1:2])))
  output$heatmap <- renderPlot({
    mat <- Z[obs_tree$order, feat_tree$order, drop = FALSE]
    draw_matrix_heatmap(mat, limits = c(-3, 3), legend_title = 'Z-score',
                        main = 'Hierarchically ordered heatmap',
                        subtitle = 'All 569 samples; colors clipped at +/-3 standard deviations')
  })
  output$dendrogram <- renderPlot({par(mar=c(2,4,3,1));plot(obs_tree,labels=FALSE,hang=-1,main='Observation dendrogram',xlab='',sub='',ylab='Ward linkage height');rect.hclust(obs_tree,k=input$k,border='#167D88')})
  output$cluster_table <- renderTable({t<-as.data.frame.matrix(table(Cluster=cutree(obs_tree,k=input$k),Diagnosis=cases$diagnosis));data.frame(Cluster=rownames(t),t,Total=rowSums(t),Malignant_percent=round(100*t$Malignant/rowSums(t),1),row.names=NULL)},digits=1)
  filtered <- reactive({validate(need(length(input$data_groups)>0,'Select at least one diagnosis.'));cases[cases$diagnosis %in% input$data_groups,c('sample_id','diagnosis',input$columns),drop=FALSE]})
  output$data_count <- renderText(paste(nrow(filtered()),'matching samples. Preview shows up to',input$nrows,'rows.'))
  output$data_table <- renderTable(head(filtered(),input$nrows),digits=4)
  output$download <- downloadHandler(filename=function() 'wdbc_filtered.csv',content=function(file) write.csv(filtered(),file,row.names=FALSE))
}
shinyApp(ui,server)
