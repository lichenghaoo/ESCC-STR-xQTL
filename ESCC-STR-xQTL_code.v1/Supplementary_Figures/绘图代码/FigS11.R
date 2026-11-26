## FigS11a
local({
  library(ggplot2)
  library(grid)

  data <- read_plot("FigS11a_基因组元件富集.csv")
  themesmall <- theme(axis.text = element_text(colour = "black", size = 10),
                      axis.title = element_text(size = 11),
                      plot.title = element_text(size = 12, hjust = 0.5),
                      plot.subtitle = element_text(size = 9, hjust = 0.5),
                      legend.text = element_text(size = 9), legend.title = element_text(size = 9))
  types <- c("aSTR", "eSTR", "sSTR", "mSTR")
  elements <- rev(c("3' UTR", "Promoter", "Exon", "Downstream", "5' UTR", "Intron", "Distal Intergenic"))
  offset <- c(aSTR=.225,eSTR=.075,sSTR=-.075,mSTR=-.225)
  data$ydraw <- match(data$Element, elements) + offset[data$phenotype]
  bg <- data.frame(row=1:7,fill=rep(c("grey95","white"),length.out=7))
  forest <- c(aSTR = "#E58B87", eSTR = "#89A3CD", sSTR = "#D28AC4", mSTR = "#E79F57")
  tis <- "Tumor tissue"
  p <- ggplot(data,aes(x,ydraw,colour=phenotype))+
    geom_rect(data=bg,aes(xmin=-Inf,xmax=Inf,ymin=row-.5,ymax=row+.5,fill=fill),inherit.aes=FALSE)+
    scale_fill_identity()+
    geom_errorbar(aes(xmin=lo,xmax=hi),orientation='y',width=.08,linewidth=.5)+
    geom_point(data=data[is.finite(data$x),],size=2)+
    geom_vline(xintercept=0,linetype='dashed',colour='grey40')+
    scale_y_continuous(breaks=1:7,labels=elements)+
    scale_colour_manual(values=forest,breaks=types)+
    labs(x='ln(Odds ratio)',y=NULL,title='Genomic elements',colour=NULL)+
    theme_classic()+
    themesmall+
    theme(legend.position='bottom')

  # 保存图片
  ggsave("FigS11a_基因组元件.pdf", plot = p, width = 6, height = 5, device = cairo_pdf, bg = "white")
})

## FigS11b
local({
  library(ggplot2)
  library(grid)

  data <- read_plot("FigS11b_基序长度富集.csv")
  trend <- read_plot("FigS11b_趋势线.csv")
  cols <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")
  themesmall <- theme(axis.text = element_text(colour = "black", size = 10),
                      axis.title = element_text(size = 11),
                      plot.title = element_text(size = 12, hjust = 0.5),
                      plot.subtitle = element_text(size = 9, hjust = 0.5),
                      legend.text = element_text(size = 9), legend.title = element_text(size = 9))
  data$phenotype <- factor(data$phenotype, levels = names(cols))
  trend$phenotype <- factor(trend$phenotype, levels = names(cols))
  # 使用已经保存的回归系数绘制直线
  line_data <- trend[rep(seq_len(nrow(trend)), each = 80), ]
  line_data$length <- rep(seq(2, 6, length.out = 80), nrow(trend))
  line_data$OR <- line_data$intercept + line_data$slope * line_data$length
  labels <- parse(text = sprintf('plain("%s")~"("*R^2~"="~"%.2f"*","~italic(P)~"="~"%.3f"*")"',
                                 trend$phenotype, trend$R2, trend$P))
  upper <- max(2.5, ceiling(max(data$OR) * 1.06 * 2) / 2)

  p <- ggplot(data, aes(length, OR, colour = phenotype)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = 1, ymax = Inf, fill = "#F1C89A", alpha = 0.15) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "#e66c2a") +
    geom_point(size = 2.5) +
    geom_smooth(data = line_data, stat = "identity", se = FALSE, linewidth = 0.6) +
    scale_colour_manual(values = cols, breaks = names(cols), labels = labels) +
    scale_x_continuous(breaks = 2:6) +
    scale_y_continuous(breaks = seq(0.5, upper, 0.5), expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(0.5, upper)) +
    labs(x = "Motif length (bp)", y = "Odds Ratio", colour = NULL) +
    theme_classic() + themesmall +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2.5, linewidth = 0.6))) +
    theme(aspect.ratio = 1.37,
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          axis.line = element_blank(),
          legend.position = "inside", legend.position.inside = c(0.025, 0.985),
          legend.justification = c(0, 1), legend.direction = "vertical",
          legend.background = element_rect(fill = NA, colour = NA),
          legend.key = element_rect(fill = NA, colour = NA),
          legend.text = element_text(size = 11, colour = "black"),
          legend.key.width = unit(0.28, "in"), legend.key.height = unit(0.29, "in"),
          legend.margin = margin(0, 0, 0, 0))

  # 保存图片
  ggsave("FigS11b_motif长度.pdf", plot = p, width = 6, height = 6, device = cairo_pdf, bg = "white")
})

## FigS11c
local({
  for (type in c("aSTR","eSTR","sSTR","mSTR")) {
    library(ggplot2)

    d <- read_plot("FigS11c_基序富集.csv")
    d <- d[d$phenotype == type, ]
    cols <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")

    types <- names(cols)
    d$phenotype <- factor(d$phenotype, levels = types)
    d$key <- factor(d$motif, levels=unique(d$motif))
    p <- ggplot(d, aes(key, OR, fill = phenotype)) +
      geom_col(width = .8) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "#e66c2a", linewidth = .45) +
      scale_fill_manual(values = cols, drop = FALSE) +
      scale_x_discrete(labels = function(x) sub("^[^_]+__", "", x)) +
      scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .08))) +
      labs(x = "Canonical motif", y = "Odds ratio",
           title = paste(type,"motif units")) +
      theme_minimal() +
      theme(axis.text = element_text(colour = "black", size = 10),
            axis.title = element_text(size = 11), plot.title = element_text(size = 12, hjust = .5),
            plot.subtitle = element_text(size = 9, hjust = .5),
            legend.text = element_text(size = 9), legend.title = element_text(size = 9),
            panel.grid = element_blank(), axis.line = element_line(colour = "black", linewidth = .5),
            axis.ticks = element_line(colour = "black"), axis.text.x = element_text(angle = 35, hjust = 1, size = 9),
            legend.position = "none")

    # 保存图片
    ggsave(paste0("FigS11c_",type,"_motif.pdf"), plot = p, width = 5.7, height = 3.7, device = cairo_pdf, bg = "white")
  }
})

## FigS11d
local({
  library(ggplot2)

  all_hmm_or <- read_plot("FigS11d_染色质状态富集.csv")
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
  ggsave("FigS11d_染色质状态.pdf", plot = p, width = 7, height = 7, device = cairo_pdf, bg = "white")
})

## FigS11e
local({
  library(ggplot2)
  library(grid)

  freq <- read_plot("FigS11e-f_频率.csv")
  freq <- freq[freq$panel == "e", ]
  s <- read_plot("FigS11e-f_分面标签与均值.csv")
  s <- s[s$panel == "e", ]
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
  ymax <- max(if (panel == "b") 50 else 90, ceiling(max(freq$percent) / 10) * 10)
    p <- ggplot(freq,aes(bin,percent,fill=modality))+
      geom_col(width=.74,colour=NA)+
      geom_text(data=s,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=1.04,vjust=1.5,size=3.0,colour='#454545')+
      facet_wrap(~facet,ncol=2)+
      scale_fill_manual(values=cols,guide='none')+
      scale_x_discrete(drop=FALSE,expand=expansion(add=.55))+
      scale_y_continuous(limits=c(0,ymax),breaks=seq(0,ymax,if(panel=='b')10 else 30),expand=expansion(mult=c(0,0)))+
      labs(title=title,tag=panel,x=if(panel=='b')'Number of associated STRs' else 'Number of associated phenotypes',
        y=if(panel=='b')'Phenotypes (%)' else 'STRs (%)')+
      theme_classic(base_size=10.5)+
      theme(strip.background=element_blank(),strip.text=element_text(face='bold',size=10,hjust=0,margin=margin(b=7,t=7)),
        axis.text=element_text(colour='black'),axis.text.x=element_text(size=9),axis.line=element_line(linewidth=.35),
        axis.ticks=element_line(linewidth=.35),panel.spacing=unit(15,'pt'),plot.title=element_text(face='bold',size=13,margin=margin(b=5)),
        plot.tag=element_text(face='bold',size=14),plot.margin=margin(10,12,10,10))

  # 保存图片
  ggsave("FigS11e_关联数量分布.pdf", plot = p, width = 7.5, height = 5.1, device = cairo_pdf, bg = "white")
})

## FigS11f
local({
  library(ggplot2)
  library(grid)

  freq <- read_plot("FigS11e-f_频率.csv")
  freq <- freq[freq$panel == "f", ]
  s <- read_plot("FigS11e-f_分面标签与均值.csv")
  s <- s[s$panel == "f", ]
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
  ymax <- max(if (panel == "b") 50 else 90, ceiling(max(freq$percent) / 10) * 10)
    p <- ggplot(freq,aes(bin,percent,fill=modality))+
      geom_col(width=.74,colour=NA)+
      geom_text(data=s,aes(x=Inf,y=Inf,label=label),inherit.aes=FALSE,hjust=1.04,vjust=1.5,size=3.0,colour='#454545')+
      facet_wrap(~facet,ncol=2)+
      scale_fill_manual(values=cols,guide='none')+
      scale_x_discrete(drop=FALSE,expand=expansion(add=.55))+
      scale_y_continuous(limits=c(0,ymax),breaks=seq(0,ymax,if(panel=='b')10 else 30),expand=expansion(mult=c(0,0)))+
      labs(title=title,tag=panel,x=if(panel=='b')'Number of associated STRs' else 'Number of associated phenotypes',
        y=if(panel=='b')'Phenotypes (%)' else 'STRs (%)')+
      theme_classic(base_size=10.5)+
      theme(strip.background=element_blank(),strip.text=element_text(face='bold',size=10,hjust=0,margin=margin(b=7,t=7)),
        axis.text=element_text(colour='black'),axis.text.x=element_text(size=9),axis.line=element_line(linewidth=.35),
        axis.ticks=element_line(linewidth=.35),panel.spacing=unit(15,'pt'),plot.title=element_text(face='bold',size=13,margin=margin(b=5)),
        plot.tag=element_text(face='bold',size=14),plot.margin=margin(10,12,10,10))

  # 保存图片
  ggsave("FigS11f_关联数量分布.pdf", plot = p, width = 7.5, height = 5.1, device = cairo_pdf, bg = "white")
})
