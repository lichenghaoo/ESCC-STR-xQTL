# VennDiagram orders the 15 exclusive regions by their positions in the diagram.
# Each input row is one disjoint combination such as "aSTR & eSTR".
venn_counts <- function(data, types, ...) {
  members <- strsplit(data$sets, " & ", fixed = TRUE)
  regions <- list(3L, c(3,4), 4L, c(1,3), c(1,3,4), 1:4, c(2,3,4),
                  c(2,4), 1L, c(1,4), c(1,2,4), c(1,2,3), c(2,3), 2L, 1:2)
  area <- vapply(regions, function(region) {
    hit <- vapply(members, setequal, logical(1), types[region])
    sum(data$count[hit])
  }, numeric(1))
  stopifnot(length(area) == nrow(data), sum(area) == sum(data$count))
  VennDiagram::venn.diagram(x = list(), category.names = types, filename = NULL,
                            direct.area = TRUE, area.vector = area, disable.logging = TRUE, ...)
}


plot_ternary <- function(panel) {
  # Draw on the simplex: complete mediation at left, colocalization at top,
  # partial mediation at right. The three displayed coordinates are closed to 1.
  library(ggplot2)
  coords <- function(d){
    total <- d$complete+d$colocal+d$partial
    ok <- is.finite(total)&total>0
    d <- d[ok,]; total <- total[ok]
    d$x <- (d$partial+.5*d$colocal)/total
    d$y <- (sqrt(3)/2)*d$colocal/total
    d
  }
  d <- coords(read_plot(paste0("FigS", panel, "_三元图.csv")))
  l <- d[!is.na(d$label) & nzchar(d$label), ]
  cols<-c("complete"="#DB498E","co-local"="#A29EC1","partial"="#609ACA","other"="#D6D6D6")
  d$Model<-factor(d$Model,names(cols))
  frame<-data.frame(x=c(0,.5,1,0),y=c(0,sqrt(3)/2,0,0))
  p<-ggplot(d,aes(x,y))+
    geom_point(aes(colour=Model,size=log10_qvalue),alpha=.48)+
    geom_path(data=frame,colour="black",linewidth=.6)+
    annotate("segment",x=c(.34,.235,.88),xend=c(.64,.145,.78),y=c(-.025,.455,.26),yend=c(-.025,.30,.433),
      arrow=grid::arrow(length=grid::unit(.11,"cm")),linewidth=.4)+
    geom_point(data=l,colour="black",size=2)+
    ggrepel::geom_text_repel(data=l,aes(label=label),size=3,seed=1,min.segment.length=0,max.overlaps=Inf)+
    annotate("text",x=c(.16,.84,.5),y=c(.40,.40,-.085),label=c("Complete med","Co-local","Partial med"),angle=c(60,-60,0),size=3)+
    scale_colour_manual(values=cols,name=NULL)+scale_size_continuous(name="−log10(q.value)",range=c(.4,4.7))+
    coord_equal(xlim=c(-.1,1.1),ylim=c(-.12,.90),clip="off")+theme_void()+theme(legend.position="right")
  color_first <- panel == "14f"
  p <- p + guides(colour=guide_legend(order=if (color_first) 1 else 2),
                  size=guide_legend(order=if (color_first) 2 else 1))
  ggsave(paste0("FigS",panel,"_mediation.pdf"),p,width=6.8,height=4.7,device=cairo_pdf)

}
