## FigS12a
local({
  library(ggplot2)

  all_hmm_or <- read_plot("FigS12a_染色质状态富集.csv")
  state_order <- rev(c("Tx", "TxWk", "TssA", "TssFlnk", "EnhG", "EnhWk", "EnhA", "EnhBiv",
                       "TssBiv", "ReprPCWk", "ReprPC", "Het", "ZNF/Rpts", "Quies"))
  all_hmm_or$Element <- factor(all_hmm_or$Element, levels = state_order)
  all_hmm_or$phenotype <- factor(all_hmm_or$phenotype, levels = rev(c("aSTR", "eSTR", "sSTR", "mSTR")))
  pd <- position_dodge(width = 0.6)
  p <- ggplot(all_hmm_or, aes(x = logOR, y = Element, color = phenotype)) +
    geom_point(position = pd, size = 3) +
    geom_errorbar(aes(xmin = log_CI_low, xmax = log_CI_high), orientation = "y", position = pd, width = 0.2) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    scale_color_manual(values = c(aSTR = "#E58B87", eSTR = "#89A3CD", sSTR = "#D28AC4", mSTR = "#E79F57")) +
    labs(x = "log(OR)", y = "", color = "Phenotype") + theme_classic() +
    theme(axis.text = element_text(size = 13, colour = "black"), axis.title = element_text(size = 14),
          legend.text = element_text(size = 13))

  # 保存图片
  ggsave("FigS12a_染色质状态.pdf", plot = p, width = 7, height = 7, device = cairo_pdf, bg = "white")
})

## FigS12b
local({
  library(ggplot2)
  library(grid)

  freq <- read_plot("FigS12b-c_频率.csv")
  freq <- freq[freq$panel == "b", ]
  s <- read_plot("FigS12b-c_分面标签与均值.csv")
  s <- s[s$panel == "b", ]
  freq$facet <- s$facet[match(freq$modality, s$modality)]
  mods <- c("APA", "expression", "splicing", "methylation")
  cols <- c(APA = "#E8A5A4", expression = "#A2B7D6", splicing = "#DDA9D2", methylation = "#EDBF8E")
  freq$bin <- factor(freq$bin, levels = c(as.character(1:9), "≥10"))
  facet_labels <- freq$facet[match(mods, freq$modality)]
  freq$facet <- factor(freq$facet, levels = facet_labels)
  s <- s[match(mods, s$modality), ]
  s$facet <- factor(facet_labels, levels = facet_labels)
  s$label <- paste0("Mean ", sprintf("%.2f", s$mean))
  panel <- "b"
  title <- "Associated STRs per phenotype"
  ymax <- 50
    p <- ggplot(freq,aes(bin,percent,fill=modality))+
      geom_col(width=.74,colour=NA)+
      geom_text(data=s,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=1.04,vjust=1.5,size=3.0,colour='#454545')+
      facet_wrap(~facet,ncol=2)+
      scale_fill_manual(values=cols,guide='none')+
      scale_x_discrete(drop=FALSE,expand=expansion(add=.55))+
      scale_y_continuous(limits=c(0,ymax),breaks=if(panel=='b')seq(0,50,10) else seq(0,90,30),expand=expansion(mult=c(0,0)))+
      labs(title=title,tag=panel,x=if(panel=='b')'Number of associated STRs' else 'Number of associated phenotypes',
        y=if(panel=='b')'Phenotypes (%)' else 'STRs (%)')+
      theme_classic(base_size=10.5)+
      theme(strip.background=element_blank(),strip.text=element_text(face='bold',size=10,hjust=0,margin=margin(b=7,t=7)),
        axis.text=element_text(colour='black'),axis.text.x=element_text(size=9),axis.line=element_line(linewidth=.35),
        axis.ticks=element_line(linewidth=.35),panel.spacing=unit(15,'pt'),plot.title=element_text(face='bold',size=13,margin=margin(b=5)),
        plot.tag=element_text(face='bold',size=14),plot.margin=margin(10,12,10,10))

  # 保存图片
  ggsave("FigS12b_关联数量分布.pdf", plot = p, width = 7.5, height = 5.1, device = cairo_pdf, bg = "white")
})

## FigS12c
local({
  library(ggplot2)
  library(grid)

  freq <- read_plot("FigS12b-c_频率.csv")
  freq <- freq[freq$panel == "c", ]
  s <- read_plot("FigS12b-c_分面标签与均值.csv")
  s <- s[s$panel == "c", ]
  freq$facet <- s$facet[match(freq$modality, s$modality)]
  mods <- c("APA", "expression", "splicing", "methylation")
  cols <- c(APA = "#E8A5A4", expression = "#A2B7D6", splicing = "#DDA9D2", methylation = "#EDBF8E")
  freq$bin <- factor(freq$bin, levels = c(as.character(1:9), "≥10"))
  facet_labels <- freq$facet[match(mods, freq$modality)]
  freq$facet <- factor(freq$facet, levels = facet_labels)
  s <- s[match(mods, s$modality), ]
  s$facet <- factor(facet_labels, levels = facet_labels)
  s$label <- paste0("Mean ", sprintf("%.2f", s$mean))
  panel <- "c"
  title <- "Associated phenotypes per STR"
  ymax <- 90
    p <- ggplot(freq,aes(bin,percent,fill=modality))+
      geom_col(width=.74,colour=NA)+
      geom_text(data=s,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=1.04,vjust=1.5,size=3.0,colour='#454545')+
      facet_wrap(~facet,ncol=2)+
      scale_fill_manual(values=cols,guide='none')+
      scale_x_discrete(drop=FALSE,expand=expansion(add=.55))+
      scale_y_continuous(limits=c(0,ymax),breaks=if(panel=='b')seq(0,50,10) else seq(0,90,30),expand=expansion(mult=c(0,0)))+
      labs(title=title,tag=panel,x=if(panel=='b')'Number of associated STRs' else 'Number of associated phenotypes',
        y=if(panel=='b')'Phenotypes (%)' else 'STRs (%)')+
      theme_classic(base_size=10.5)+
      theme(strip.background=element_blank(),strip.text=element_text(face='bold',size=10,hjust=0,margin=margin(b=7,t=7)),
        axis.text=element_text(colour='black'),axis.text.x=element_text(size=9),axis.line=element_line(linewidth=.35),
        axis.ticks=element_line(linewidth=.35),panel.spacing=unit(15,'pt'),plot.title=element_text(face='bold',size=13,margin=margin(b=5)),
        plot.tag=element_text(face='bold',size=14),plot.margin=margin(10,12,10,10))

  # 保存图片
  ggsave("FigS12c_关联数量分布.pdf", plot = p, width = 7.5, height = 5.1, device = cairo_pdf, bg = "white")
})
