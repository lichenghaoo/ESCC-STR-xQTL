## FigS02a-f
local({
  library(ggplot2)
  library(patchwork)
  d <- read_plot("FigS02a-f_分型一致率.csv")
  criteria <- c("Exact","≤1 bp","≤1 motif")
  cols <- setNames(c("#38759a","#db9745","#459a7b"),criteria)
  p <- lapply(letters[1:6],function(id) {
    x <- d[d$panel==id,];x$criterion <- factor(x$criterion,criteria)
    ylab <- if (id %in% c("a","b","c")) "Genotype concordance (%)" else "Mendelian consistency (%)"
    if (id %in% c("a","d")) {
      return(ggplot(x,aes(percent,factor(criterion,rev(criteria)),fill=criterion))+
        geom_col(width=.45)+geom_text(aes(x=percent/2,label=sprintf("%.2f%%",percent)),size=3)+
        scale_fill_manual(values=cols,guide="none")+scale_x_continuous(limits=c(0,100),breaks=seq(0,100,25))+
        labs(x=ylab,y=NULL)+theme_classic())
    }
    x$group <- factor(x$group,unique(x$group))
    ggplot(x,aes(group,percent,group=criterion,colour=criterion,shape=criterion))+
      geom_line(linewidth=.5)+geom_point(size=2)+scale_colour_manual(values=cols)+
      scale_shape_manual(values=c(16,15,17))+scale_y_continuous(limits=c(0,102),breaks=seq(0,100,25))+
      labs(x=if(id %in% c("b","e")) "Motif length (bp)" else "STR allele (bp)",y=ylab,colour=NULL,shape=NULL)+
      theme_classic()+theme(legend.position=if(id=="c") "none" else "inside",
        legend.position.inside=c(.23,.23),legend.key.height=grid::unit(.28,"cm"),legend.text=element_text(size=8))
  })
  fig <- wrap_plots(p,ncol=3)+plot_annotation(tag_levels="a")
  ggsave("FigS02.pdf",fig,width=11,height=6.2,device=cairo_pdf)
})
