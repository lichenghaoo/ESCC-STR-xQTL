library(ggplot2)
library(grid)
dir.create("PDF", showWarnings = FALSE)
data <- read.csv("Fig2a_NN.csv", check.names = FALSE)
themesmall <- theme(axis.text = element_text(colour = "black", size = 10),
                    axis.title = element_text(size = 11),
                    plot.title = element_text(size = 12, hjust = 0.5),
                    plot.subtitle = element_text(size = 9, hjust = 0.5),
                    legend.text = element_text(size = 9), legend.title = element_text(size = 9))
types <- c("aSTR", "eSTR", "sSTR", "mSTR")
elements <- rev(c("3' UTR", "Promoter", "Exon", "Downstream", "5' UTR", "Intron", "Distal Intergenic"))
data$Element <- factor(data$Element, levels = elements)
vertical_offset <- c(aSTR = 0.225, eSTR = 0.075, sSTR = -0.075, mSTR = -0.225)
data$ydraw <- as.integer(data$Element) + unname(vertical_offset[as.character(data$phenotype)])
bg <- data.frame(row = 1:7, fill = rep(c("grey95", "white"), length.out = 7))
cap <- max(abs(c(data$log_CI_low, data$log_CI_high)[is.finite(c(data$log_CI_low, data$log_CI_high))])) * 1.05
forest <- c(aSTR = "#E58B87", eSTR = "#89A3CD", sSTR = "#D28AC4", mSTR = "#E79F57")
tis <- "Normal tissue"
p <- ggplot(data,aes(logOR, ydraw, colour = phenotype))+
  geom_rect(data=bg,aes(xmin=-Inf,xmax=Inf,ymin=row-.5,ymax=row+.5,fill=fill),inherit.aes=FALSE)+
  scale_fill_identity()+
  geom_errorbar(aes(xmin = pmax(log_CI_low, -cap), xmax = pmin(log_CI_high, cap)),
                orientation = 'y', width = .08, linewidth = .5)+
  geom_point(data=data[is.finite(data$logOR),],size=2)+
  geom_vline(xintercept=0,linetype='dashed',colour='grey40')+
  scale_y_continuous(breaks=1:7,labels=elements)+
  scale_colour_manual(values=forest,breaks=types)+
  labs(x='ln(Odds ratio)',y=NULL,title='Genomic elements',colour=NULL)+
  theme_classic()+
  themesmall+
  theme(legend.position='bottom')
dlo <- data[is.infinite(data$log_CI_low), ]
dhi <- data[is.infinite(data$log_CI_high), ]
if (nrow(dlo)) p <- p + geom_segment(data = dlo, aes(x = -cap + 0.25, xend = -cap, yend = ydraw),
                                    arrow = arrow(length = unit(0.07, "inches")), show.legend = FALSE)
if (nrow(dhi)) p <- p + geom_segment(data = dhi, aes(x = cap - 0.25, xend = cap, yend = ydraw),
                                    arrow = arrow(length = unit(0.07, "inches")), show.legend = FALSE)
dz <- data[!is.finite(data$logOR) & !is.na(data$logOR), ]
if (nrow(dz)) {
  dz$edge <- ifelse(dz$OR == 0, -cap + 0.2, cap - 0.5)
  dz$lab <- ifelse(dz$OR == 0, "OR=0", "OR=Inf")
  p <- p + geom_text(data = dz, aes(x = edge, label = lab), hjust = 0, vjust = -0.6, size = 2.7,
                    show.legend = FALSE)
}

# 保存图片
ggsave("PDF/Fig2a_基因组元件.pdf", plot = p, width = 4, height = 6, device = cairo_pdf, bg = "white")
