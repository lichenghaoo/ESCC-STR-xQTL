## FigS16a
local({
  library(ggplot2)

  # 沿用原来按免疫关键词筛选的示例。
  plotdata <- read_plot("FigS16a_GO气泡图.csv")

  plotdata$QTL_type <- factor(plotdata$QTL_type, levels = c("aQTL", "eQTL", "sQTL", "mQTL"))
  plotdata$term_label <- factor(plotdata$term_label, levels = rev(unique(plotdata$term_label)))
  p<-ggplot(plotdata,aes(QTL_type,term_label,colour=logP,size=logP))+geom_point()+
   scale_y_discrete(labels=function(x)sub(' \\(GO:[0-9]+\\)$','',x))+
   scale_color_gradient(low='grey',high='#E54924')+scale_size_continuous(range=c(.7,3.8))+
   guides(colour=guide_colourbar(order=1,barheight=grid::unit(28,'mm'),barwidth=grid::unit(3.5,'mm')),
          size=guide_legend(order=2,keyheight=grid::unit(3.5,'mm')))+
   theme_minimal(base_size=10)+theme(
   axis.text.x=element_text(size=12,colour='black'),axis.text.y=element_text(size=7.8,colour='black'),
   axis.ticks=element_blank(),panel.grid=element_blank(),aspect.ratio=1.85,
   panel.border=element_rect(colour='black',fill=NA,linewidth=.5),
   plot.title=element_text(size=12,hjust=.5),plot.subtitle=element_text(size=8.5,hjust=.5,colour='grey30'),
   plot.tag=element_text(size=18),plot.tag.position=c(0,1),
   legend.title=element_text(size=9),legend.text=element_text(size=9),
   legend.spacing.y=grid::unit(2,'mm'),plot.margin=margin(5,5,3,5))+
   labs(x=NULL,y=NULL,colour='-log10(P)',size='-log10(P)',
   title='GO Biological Processes across Non STR-xQTL',
   subtitle='Immune-keyword-selected examples',tag='a')

  # 保存图片
  ggsave("FigS16a_GO筛选示例.pdf", plot = p, width = 11, height = 7, device = cairo_pdf, bg = "white")
})

## FigS16b
local({
  library(ggplot2)

  d <- read_plot("FigS16b_突变基因富集.csv")

  d$QTL <- factor(d$QTL, levels = c("aQTL", "eQTL", "sQTL", "mQTL"))
  p <- ggplot(d,aes(QTL,OR))+geom_col(fill='#CEC1DC',alpha=.8,width=.6)+
   geom_errorbar(aes(ymin=CI_low,ymax=CI_high),width=.2,linewidth=.6)+
   geom_hline(yintercept=1,linetype='dashed',colour='#ED7E8B',linewidth=.45)+
   geom_text(aes(y=CI_high+.07,label=signif),vjust=0,size=4.5)+
   scale_y_continuous(limits=c(0,6.2),breaks=c(0,2,4,6),minor_breaks=c(1,3,5),expand=expansion(mult=c(.015,.01)))+
   labs(x=NULL,y='OR (Fisher test)',tag='b')+theme_bw(base_size=11)+theme(
   panel.grid.major.x=element_blank(),panel.grid.minor.x=element_blank(),
   panel.grid.major.y=element_blank(),panel.grid.minor.y=element_line(colour='#F5F5F5',linewidth=.3),
   panel.border=element_rect(colour='grey30',fill=NA,linewidth=.5),
   axis.text=element_text(colour='black',size=11),axis.title.y=element_text(size=12),
   axis.ticks=element_line(colour='grey40',linewidth=.4),plot.tag=element_text(size=18),
   plot.tag.position=c(0,1),plot.margin=margin(9,7,5,6))

  # 保存图片
  ggsave("FigS16b_突变基因富集.pdf", plot = p, width = 3.8, height = 5.7, device = cairo_pdf, bg = "white")
})

## FigS16c
local({
  library(ggplot2)
  library(patchwork)

  data <- read_plot("FigS16c_CNV频率.csv")

  mods <- c(APA = "aQTL", expression = "eQTL", splicing = "sQTL", methylation = "mQTL")
  ymax <- max(.1, ceiling(max(data$Frequency) * 10) / 10)
  plots <- list()
  for (m in names(mods)) {
    long <- data[data$modality == m, ]
    genes <- unique(long$gene)
    long$symbol <- factor(long$gene, levels = genes)
   p <- ggplot(long,aes(x=symbol,y=Frequency,color=CNV_type))+
     geom_segment(aes(xend=symbol,y=0,yend=Frequency),linewidth=.8)+geom_point(size=3)+
     scale_color_manual(values=c(Gain='#E41A1C',Loss='#377EB8'))+
     scale_y_continuous(limits=c(0,ymax),expand=expansion(mult=c(.02,.03)))+
     labs(x=paste0(mods[m],' top10 Gene'),y='Frequency',color='CNV Type')+
     theme_bw()+theme(axis.text.x=element_text(hjust=1,size=14,angle=60),axis.text.y=element_text(size=14),
       axis.title.x=element_text(size=15),axis.title.y=element_text(size=15),axis.line=element_line(linewidth=1),
       plot.title=element_text(hjust=.5,size=15),legend.position='right',legend.title=element_blank(),
       legend.background=element_rect(fill='transparent'),legend.text=element_text(size=14))

    plots[[m]] <- p
  }
  p <- wrap_plots(plots,ncol=2,guides='collect')+
   plot_annotation(title='CNV frequency in STR-xQTL-associated genes',
    subtitle='663-patient cohort: symmetric +/-0.2 thresholds applied to FACETS log2 ratios',
    tag_levels='a',theme=theme(plot.title=element_text(size=20,face='bold'),plot.subtitle=element_text(size=13)))

  # 保存图片
  ggsave("FigS16c_CNV四类合图.pdf", plot = p, width = 18, height = 12, device = cairo_pdf, bg = "white")
})
