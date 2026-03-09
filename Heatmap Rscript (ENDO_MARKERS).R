
### Set Working Directory
setwd("S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Combination 23-0210 + 23-0212/Analysis")

### Install needed packages ###
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("ComplexHeatmap")
install.packages("openxlsx")

### Load needed libraries ###
library(ComplexHeatmap)
library(openxlsx)
library(circlize)
library(grid)

###Read excel file

Endo <- read.xlsx("Gene Reference (ENDO_MARKERS).xlsx")


###Set gene column as row name
rownames(Endo) <- Endo$SYMBOL
Data_Matrix <- as.matrix(Endo[, c(#"wt-C2_Flow"
                                  "wt-C2_Flow_IFN"
                                  #"wt-C2_Static"
                                  #,"Wt_HCMV_CC_Static"
                                  #,"ko.C24_Flow_IFN"
                                  #,"ko.C24_Static"
                                  ,"Wt_HCMV_CC_Flow"
                                  #,"ko.C24_Flow"
                                  #,"ko.C24_HCMV_CC_Flow"
                                  #,"ko.C24._HCMV_CC_Static"
)])




###Generate and print heatmap
png("Endo.png", width = 419, height = 766)
col_fun = colorRamp2(c(0,4,8), c("blue", "white", "red"))
col_fun(seq(-3,3))


 
Heatmap(Data_Matrix,
        heatmap_legend_param = list(
          at = c(0, 8),  
          labels = c("low", "high"),
          title = "Normalized Counts",
          legend_heigt = unit(4, "cm"),
          title_position = "lefttop-rot"
        ),
        col = col_fun,
        cluster_columns = FALSE,
        column_names_rot = 60,
        column_names_gp = gpar(fontsize(24)),
        #show_row_names = FALSE,
)

dev.off()
