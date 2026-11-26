# From the four complete, ascending arrays of nominal P values, one point per test.
# File format: little-endian IEEE 754 binary64, without a header.
suppressPackageStartupMessages(library(ggplot2))
draw_qq <- function() {
  expected_counts <- c(APA = 1474421, expression = 1628304, splicing = 13186864, methylation = 10701315)
  sizes <- file.size(file.path("Fig1c_QQ数据", paste0(names(expected_counts), ".sorted_p.f64")))
  stopifnot(!anyNA(sizes), all(sizes == 8 * expected_counts))
  mods <- c(aSTR='APA',eSTR='expression',sSTR='splicing',mSTR='methylation')
  pal <- c(aSTR='#f1c0be',eSTR='#acbedc',sSTR='#DEAAD4',mSTR='#F1C89A')
  shapes <- c(aSTR=17,eSTR=15,sSTR=16,mSTR=18)
  xlim <- c(-0.15,7.65);ylim <- c(-1,52)
  panel_ratio <- 459/554
  layer <- tempfile(fileext = '.png')
  on.exit(unlink(layer), add = TRUE)
  ragg::agg_png(layer,width=3200,height=round(3200*panel_ratio),units='px',res=600,background='transparent')
  par(mar=c(0,0,0,0),xaxs='i',yaxs='i',ps=12)
  plot.new();plot.window(xlim=xlim,ylim=ylim)
  draw_counts <- list()
  for(g in names(mods)) {
    mod <- unname(mods[g]); n <- expected_counts[[mod]]
    con <- file(file.path('Fig1c_QQ数据',paste0(mod,'.sorted_p.f64')),'rb')
    last_p <- 0
    drawn <- 0
    repeat {
      pv <- readBin(con,what='double',n=250000,size=8,endian='little')
      if(!length(pv)) break
      stopifnot(all(is.finite(pv)), all(pv >= 0 & pv <= 1), !is.unsorted(pv), pv[1] >= last_p)
      last_p <- pv[length(pv)]
      ranks <- seq.int(drawn+1,drawn+length(pv))
      # Every test is passed to the raster graphics device: no sampling, thinning or interpolation.
      points(-log10((ranks-0.5)/n),-log10(pmax(pv,.Machine$double.xmin)),
             pch=shapes[g],cex=0.32,col=pal[g])
      drawn <- drawn+length(pv)
    }
    close(con);stopifnot(drawn==n)
    draw_counts[[g]] <- list(modality=mod,tests=n,points_sent_to_device=drawn)
    cat('DRAWN ',g,' ',format(drawn,scientific=FALSE),'\n',sep='');flush.console()
  }
  dev.off()
  stopifnot(sum(vapply(draw_counts,function(z)z$points_sent_to_device,numeric(1)))==26990904)
  img <- png::readPNG(layer)
  labels <- setNames(names(mods),names(mods))
  legend_data <- data.frame(group=factor(names(mods),levels=names(mods)))
  p <- ggplot() +
    annotation_raster(img,xmin=xlim[1],xmax=xlim[2],ymin=ylim[1],ymax=ylim[2],interpolate=FALSE) +
    geom_abline(slope=1,intercept=0,linetype='dashed',linewidth=0.55) +
    # Transparent guide-only points; scientific scatter is exclusively the complete raster layer above.
    geom_point(data=legend_data,aes(x=0,y=0,color=group,shape=group),alpha=0) +
    scale_color_manual(values=pal,labels=labels,breaks=names(pal)) +
    scale_shape_manual(values=shapes,labels=labels,breaks=names(pal)) +
    scale_x_continuous(breaks=c(0,2,4,6)) + scale_y_continuous(breaks=seq(0,50,10)) +
    coord_cartesian(xlim=xlim,ylim=ylim,expand=FALSE) +
    labs(x='Expected -log10(P)',y='Observed -log10(P)',color=NULL,shape=NULL) +
    guides(color=guide_legend(nrow=1,byrow=TRUE,override.aes=list(alpha=1,size=2)),
           shape=guide_legend(nrow=1,byrow=TRUE)) +
    theme_classic(base_size=13,base_family='Arial') +
    theme(panel.border=element_rect(color='black',fill=NA,linewidth=0.55),axis.line=element_blank(),
          axis.text=element_text(color='black'),legend.position='top',legend.text=element_text(size=13),
          legend.key.width=grid::unit(0.35,'cm'),legend.spacing.x=grid::unit(0.12,'cm'),
          aspect.ratio=panel_ratio,plot.margin=margin(6,7,6,6))
  dir.create("PDF", showWarnings = FALSE)
  ggsave("PDF/Fig1c_QQ.pdf",p,width=5.8,height=5.3,device=cairo_pdf,bg="white")
}
draw_qq()
