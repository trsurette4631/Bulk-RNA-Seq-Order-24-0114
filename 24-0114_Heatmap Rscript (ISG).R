
### Set Working Directory
setwd("S:/MSYS-STAMM/TSU22/Data/Sequencing Data/Order 24-0114/Analysis")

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

ISGs <- read.xlsx("24-0114_Gene Reference (Tonic_ISG).xlsx")


###Set gene column as row name
rownames(ISGs) <- ISGs$SYMBOL
Data_Matrix <- as.matrix(ISGs[, c("IFNARko_C24_NT",
                                  "Wt_HuARLT_1_NT",
                                  "Wt_HuARLT_1_Ruxolitinib",
                                  "Wt-HuARLT-1_Flow_IFN"	
)])


###Generate and print heatmap
png("ISGs.png", width = 419, height = 766)
col_fun = colorRamp2(c(0,4,8), c("darkblue", "white", "red"))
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
        show_row_names = TRUE,
)

dev.off()

