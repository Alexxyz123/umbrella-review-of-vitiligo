library(readxl)
library(tidyverse)
library(forestplot)
library(grid)
library(gridExtra)
#####1. forestplot#####
dat <- read_csv("forest_data1.csv")
head(dat)

forestplot(as.matrix(dat[,1:5]), 
           dat$OR, 
           dat$LowerCI, 
           dat$UpperCI, 
           zero=1, 
           graph.pos=4, 
           graphwidth=unit(80,"mm"), 
           lineheight=unit(6,"mm"),
           colgap = unit(5,"mm"),
           boxsize=0.5, 
           is.summary = c(TRUE,
                          TRUE,FALSE,FALSE,
                          TRUE,FALSE,FALSE,
                          TRUE,FALSE,FALSE,
                          TRUE,FALSE,FALSE,
                          TRUE,FALSE,FALSE,
                          TRUE,FALSE,FALSE,
                          FALSE,FALSE,FALSE,FALSE), 
           text_align = "left",       
           refline_gp = gpar(col = "grey20", lty = "dashed", lwd = 0.5),
           vertline_gp = gpar(col = "grey20", lty = "dashed", lwd = 0.5),
           ci.vertices = FALSE,
           xticks=(c(0,1,10)), 
           clip=c(0,10), 
           lwd.zero = 1, 
           lwd.xaxis=1, 
           lwd.ci =1,
           txt_gp=fpTxtGp(label = gpar(cex=1),
                          ticks = gpar(cex=0.6)),
           xlab="ES(95% CI)",
           col= fpColors(lines = "black",
                         box="springgreen4",
                         zero = "grey50"))

#####2. circo plot#####
rm(list = ls())
library(tidyverse)
library(gridExtra)
library(ggraph)
library(tidygraph)

edges = read_excel("edges_exposure.xlsx")
nodes = read_excel("nodes_exposure.xlsx")
# 

# 
country_graph = tbl_graph(nodes = nodes, edges = edges)
country_graph


pal = c(
  "Vitiligo" = "#388E3C",     
  "Cardiometabolism" = "#C2185B", 
  "Autoimmune" = "#0288D1",  
  "Dermatosis" = "#8E24AA",  
  "Psychiatry/Neurology/Senses" ="#FF7043",  
  "Biomarker/Lifestyle" = "#FBC02D" ,     
  "Cancer" = "#D32F2F",        
  "Other" = "#757575"       
  
)

#          
p <- ggraph(country_graph,layout = 'dendrogram',circular = TRUE) + 
  geom_edge_diagonal(aes(color=node1.node_branch),
                     alpha=0.5, linewidth=0.1) + 
  geom_node_point(aes(size=population, color=node_branch),
                  alpha=0.35) + 
  geom_node_text(aes(x = x*1.05, y = y*1.05, 
                     label=node_name, angle=node_angle(x, y), 
                     filter = leaf, color = node_branch),
                 size = 3.3, hjust = 'outward') +
  geom_node_text(aes(label=node_name,
                     filter = !leaf,
                     color = node_branch),
                 fontface="bold", size=4.2) +
  scale_size(range = c(0.5,35)) +
  scale_color_manual(values = pal) +
  scale_edge_color_manual(values = pal) +
  scale_x_continuous(limits = c(-1.35, 1.35)) +
  scale_y_continuous(limits = c(-1.25, 1.25)) +
  coord_fixed() +
  theme_void() +
  theme(legend.position = "none",
        plot.background = element_rect(fill = "white", color = "white"))

p