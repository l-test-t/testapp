```r
# --- Load Golub Data ------

library(golubEsets)
data(Golub_Train)

# get the expression data
x = exprs(Golub_Train)

# indicate for each patient ALL or AML
colnames(x) <- paste(pData(Golub_Train)$Samples,
                     pData(Golub_Train)$ALL.AML,
                     sep="_")

# set all values to at least 1 to avoid NaNs
xWithoutLT1 = replace(x, x<1,1)

# logarithmize x
xLogarithmised = log2(xWithoutLT1)

# ------------------------

library("RColorBrewer")
library("shiny")

# List of all genes
geneList <- rownames(xLogarithmised)

# user interface object
ui <- fluidPage(
  
  titlePanel("Heatmap of Patients and Genes"),
  
  sidebarLayout(
    
    sidebarPanel(
      
      sliderInput("numberOfGenes",
                  "Number of Genes",
                  min = 2,
                  max = 100,
                  value = 50),
      
      # Searchable gene list
      selectizeInput("selectedGene",
                     "Search for a Gene",
                     choices = geneList,
                     multiple = FALSE,
                     options = list(
                       placeholder = "Type gene name...",
                       maxOptions = 20
                     )),
      
      selectInput("distMea",
                  "Distance Measure",
                  choices = c("euclidean", "maximum",
                              "manhattan", "canberra",
                              "binary", "minkowski")),
      
      selectInput("clustMeth",
                  "Clustering Method",
                  choices = c("ward.D", "ward.D2",
                              "single", "complete",
                              "average", "mcquitty",
                              "median", "centroid"))
    ),
    
    mainPanel(
      plotOutput("heatmap", height = 900),
      
      # Display selected gene
      textOutput("geneSelected")
    )
  )
)

# server logic unit
server <- function(input, output) {
  
  # Show selected gene
  output$geneSelected <- renderText({
    paste("Selected gene:", input$selectedGene)
  })
  
  # rendering the heatmap plot
  output$heatmap <- renderPlot({
    
    # first the user chosen number of genes with the highest expression are selected
    xHighestEX = xLogarithmised[
      names(sort(
        apply(xLogarithmised, 1, var),
        decreasing = TRUE
      )[1:input$numberOfGenes]),
    ]
    
    # matrix is transposed for better understanding of the heatmap
    tx = t(xHighestEX)
    
    # heatmap
    heatmap(
      tx,
      distfun = function(c) {
        dist(c, method = input$distMea)
      },
      hclustfun = function(c) {
        hclust(c, method = input$clustMeth)
      },
      col = colorRampPalette(
        brewer.pal(8, "Blues")
      )(25)
    )
  })
}

# Generate the app
shinyApp(ui, server)
```
