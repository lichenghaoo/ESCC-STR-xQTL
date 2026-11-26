library(VennDiagram)
library(grid)
library(ggplot2)
dir.create("PDF", showWarnings = FALSE)
sets <- list(
  aGenes = read.csv("Fig3a_normal_APA_foreground.csv", header = FALSE, check.names = FALSE)[[1]],
  eGenes = read.csv("Fig3a_normal_expression_foreground.csv", header = FALSE, check.names = FALSE)[[1]],
  sGenes = read.csv("Fig3a_normal_splicing_foreground.csv", header = FALSE, check.names = FALSE)[[1]],
  mGenes = read.csv("Fig3a_normal_methylation_foreground.csv", header = FALSE, check.names = FALSE)[[1]]
)
sets <- sets[c(1, 4, 2, 3)]
pal <- c("#f1c0be", "#acbedc", "#DEAAD4", "#F1C89A")
v <- venn.diagram(
  sets,filename=NULL,force.unique=TRUE,category.names=names(sets),
  fill=unname(pal[c(1,4,2,3)]),alpha=.5,lwd=1,
  cex=10.5/12,cat.cex=11/12,fontfamily='sans',cat.fontfamily='sans',
  margin=.08,disable.logging=TRUE
)
is_poly <- vapply(v,function(g)inherits(g,'polygon'),logical(1))
xx <- range(unlist(lapply(v[is_poly],function(g)as.numeric(g$x))))
yy <- range(unlist(lapply(v[is_poly],function(g)as.numeric(g$y))))
width_in <- 4
height_in <- 3.8
body_width <- .82
body_height <- body_width*width_in/(1.25*height_in)
body_bottom <- .16
for(i in seq_along(v)){
  if(!is.null(v[[i]]$x))v[[i]]$x <- unit(.09+(as.numeric(v[[i]]$x)-xx[1])/diff(xx)*body_width,'npc')
  if(!is.null(v[[i]]$y))v[[i]]$y <- unit(body_bottom+(as.numeric(v[[i]]$y)-yy[1])/diff(yy)*body_height,'npc')
}
p <- grobTree(
  grobTree(children=v),
  textGrob('Four QTL Genes Overlap',x=.5,y=.065,gp=gpar(fontfamily='sans',fontsize=10.5)),
  textGrob('a',x=.025,y=.975,just=c('left','top'),gp=gpar(fontfamily='sans',fontsize=14))
)

# 保存图片
ggsave("PDF/Fig3a_靶基因交集.pdf", plot = p, width = 4, height = 3.8, device = cairo_pdf, bg = "white")
