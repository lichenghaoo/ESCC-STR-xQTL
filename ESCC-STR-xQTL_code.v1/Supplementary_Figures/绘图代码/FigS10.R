## FigS10a-c
local({
  library(ggplot2)
  library(patchwork)
  labs <- c("APA","Expression","Splicing","DNA methylation")
  cols <- c("#eeb6b9","#adbed6","#d4a5d1","#f0c397")
  snp <- read_plot("FigS10a_SNP遗传力数据.csv")
  add_str <- read_plot("FigS10b_纳入STR后遗传力差值数据.csv")
  add_snp <- read_plot("FigS10c_纳入SNP后遗传力差值数据.csv")
  values <- list(
    split(snp$h2, snp$phenotype)[c("APA", "Gene", "Splicing", "CpG")],
    split(add_str$h2_chazhi, add_str$phenotype)[labs],
    split(add_snp$h2_chazhi, add_snp$phenotype)[labs]
  )
  xlabs <- c("cis-SNP heritability (h²)","Δh² (Total − SNP joint)","Δh² (Total − STR joint)")
  figs <- lapply(seq_len(3),function(j){
    parts <- lapply(seq_along(labs),function(i){
      v <- values[[j]][[i]]
      mu <- mean(v)
      # The archived SNP-only plotting protocol specifies bw=0.1 and adjust=1.5.
      kernel <- if(j==1) geom_density(fill=cols[i],colour=cols[i],alpha=.62,bw=.1,adjust=1.5,linewidth=.45) else
        geom_density(fill=cols[i],colour=cols[i],alpha=.55,linewidth=.4)
      g <- ggplot(data.frame(v),aes(v))+kernel+
        scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.25),oob=scales::oob_keep)+
        coord_cartesian(xlim=c(0,1),ylim=if(j==1) c(0,2.4) else if(j==2) c(0,15.5) else c(0,10.5))+
        scale_y_continuous(breaks=if(j==1) seq(0,2,.5) else if(j==2) c(0,5,10,15) else c(0,5,10))+
        labs(title=if(j>1) labs[i] else NULL,x=if(i==4) xlabs[j] else NULL,
        y=if(j==1) labs[i] else if(i==2) "Density" else NULL)+theme_classic(base_size=10)+
        theme(plot.title=element_text(hjust=.5),axis.text.x=if(i==4) element_text() else element_blank(),
          axis.ticks.x=if(i==4) element_line() else element_blank(),plot.margin=margin(2,3,1,3))
      g<-g+annotate("text",x=if(j==1) .29 else .39,y=Inf,vjust=1.4,
                 label=if(j==1) sprintf("%.3f",mu) else sprintf("mean value = %.3f",mu),size=3)
      if(i==1) g<-g+labs(tag=letters[j])
      if(j==1) g<-g+geom_vline(xintercept=mu,linetype=3,colour=cols[i],linewidth=.5)+theme(axis.title.y=element_text(angle=0,vjust=.5),panel.border=element_rect(colour="grey45",fill=NA,linewidth=.4))
      if(j>1) g<-g+geom_vline(xintercept=0,colour="grey60",linetype=2,linewidth=.4)
      g
    })
    wrap_plots(parts,ncol=1)
  })
  ggsave("FigS10.pdf",wrap_plots(figs,ncol=3),width=13.2,height=4.4,device=cairo_pdf)
})
