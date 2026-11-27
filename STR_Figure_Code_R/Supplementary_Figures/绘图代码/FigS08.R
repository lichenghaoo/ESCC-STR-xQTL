## FigS08a-f
local({
  library(ggplot2)
  library(patchwork)
  rd <- function(prefix) {
    filename <- list.files(data_dir, pattern=paste0("^", prefix, "_.*[.]csv$"))
    stopifnot(length(filename) == 1)
    read_plot(filename)
  }
  colors <- c(aSTR="#efbfbe",eSTR="#aabdd9",sSTR="#c798c0",mSTR="#efc89e")
  types <- names(colors)
  op <- function(x){x$type<-factor(x$type,types);x}
  bars <- function(x) ggplot(op(x),aes(factor(motif_length),proportion,fill=type))+
    geom_col(position="dodge",width=.85)+scale_fill_manual(values=colors)+scale_y_continuous(labels=scales::label_percent())+
    labs(x="Motif length (bp)",y="Proportion of STR loci",title="Motif-length composition",fill=NULL)+
    theme_classic()+theme(legend.position="top")
  ecdfplot <- function(d,metric,title,xlab,xmax){
    x <- op(d);x$v <- x[[metric]];x<-x[is.finite(x$v),]
    m <- aggregate(v~type,x,median)
    ggplot(x,aes(v,colour=type))+geom_hline(yintercept=.5,colour="#BBBBBB",linetype="dashed",linewidth=.3)+
      geom_segment(data=m,aes(x=v,xend=v,y=0,yend=.5),linetype="dashed",linewidth=.4)+
      stat_ecdf(geom="step",linewidth=.55)+
      scale_colour_manual(values=colors,breaks=as.character(m$type),labels=sprintf("%s (median = %.2f)",m$type,m$v))+
      coord_cartesian(xlim=c(0,xmax),ylim=c(0,1))+
      labs(x=xlab,y="Cumulative fraction of loci",title=title,colour=NULL)+theme_classic()+
      theme(legend.position="inside",legend.position.inside=c(.69,.21),legend.background=element_blank(),
            legend.key.height=grid::unit(.28,"cm"),legend.key.width=grid::unit(.35,"cm"),legend.text=element_text(size=7))
  }
  row <- function(m,d) list(bars(m),ecdfplot(d,"allele_repeat_mean","Single-allele repeat number","Per-locus mean repeat count",30),
    ecdfplot(d,"dosage_mean","Diploid STR dosage","Per-locus mean diploid dosage",60))
  panels <- c(row(rd("FigS08a"),rd("FigS08b-c")),row(rd("FigS08d"),rd("FigS08e-f")))
  ggsave("FigS08.pdf",wrap_plots(panels,ncol=3)+plot_annotation(tag_levels="a"),width=13,height=7.7,device=cairo_pdf)
})
