## FigS03a-b
local({
  library(ggplot2)
  library(patchwork)
  n <- read_plot("FigS03a_位点交集.csv")
  x <- read_plot("FigS03b_一致率.csv")
  circle <- function(cx,id) {a<-seq(0,2*pi,length.out=501);data.frame(x=cx+cos(a),y=sin(a),id=id)}
  circles <- rbind(circle(-.1,"Tumor STRs"),circle(.1,"Normal STRs"))
  circles$id <- factor(circles$id,c("Tumor STRs","Normal STRs"))
  p <- ggplot(circles,aes(x,y,group=id,fill=id))+geom_polygon(alpha=.58,colour="black",linewidth=.4)+
    scale_fill_manual(values=c("Tumor STRs"="#EAA46F","Normal STRs"="#70A8B1"),guide="none")+
    annotate("text",x=c(-.74,.74),y=1.25,label=c("Tumor STRs","Normal STRs"),size=3.4)+
    annotate("text",x=0,y=0,label=scales::comma(n$shared),size=3.5)+
    annotate("segment",x=c(-1.02,1.02),xend=c(-1.17,1.17),y=-.05,yend=-.95,linewidth=.3)+
    annotate("text",x=c(-1.17,1.17),y=-1.12,label=scales::comma(c(n$tumor_only,n$normal_only)),size=3.3)+
    coord_equal(xlim=c(-1.55,1.55),ylim=c(-1.3,1.5))+labs(title="Normal–tumor STR locus overlap")+theme_void()
  x$scope <- "All jointly called"
  q <- ggplot(x,aes(period,exact_rate))+geom_line(colour="#457F85")+geom_point(colour="#457F85",size=2.2)+
    facet_wrap(~scope)+scale_y_continuous(limits=c(0,1),labels=scales::label_percent())+
    scale_x_continuous(breaks=2:6)+labs(title="Normal–tumor STR genotype concordance",x="Motif length (bp)",y="Exact diploid length agreement")+theme_classic()
  ggsave("FigS03.pdf",p+q+plot_annotation(tag_levels="a"),width=10.5,height=4,device=cairo_pdf)
})
