source(file.path(code_dir, "overlap_ternary.R"), encoding="UTF-8")

## FigS07a
local({
  library(ggplot2)
  library(ggbreak)

  cnt <- read_plot("FigS07a_肿瘤关联数量.csv")
  pal <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")
  cnt$TR_xQTL <- factor(cnt$TR_xQTL, levels = c("aQTL", "eQTL", "sQTL", "mQTL"))
  p<-ggplot(cnt,aes(TR_xQTL,Num,fill=TR_xQTL))+
    geom_col()+
    geom_text(aes(label=format(Num,big.mark=',',trim=TRUE)),vjust=-.2,size=5)+
    scale_fill_manual(values=unname(pal))+
    scale_y_continuous(limits=c(0,20000),breaks=c(0,500,1000,1500,2000,10000,12500,15000,17500,20000))+
    scale_y_break(c(2000,9000),scales=1,expand=expansion(add=c(0,200)),space=.13)+
    labs(title='Tumor STR-xQTL counts',x='QTL type',y='Significant STR record-phenotype pairs')+
    theme_minimal()+
    theme(axis.text=element_text(size=13,color='black'),axis.title=element_text(size=14),axis.line=element_line(linewidth=.5),plot.title=element_text(hjust=.5),legend.position='none',panel.grid=element_blank())
  p <- p + scale_x_discrete(labels = c(aSTR = "aQTL", eSTR = "eQTL", sSTR = "sQTL", mSTR = "mQTL"))

  # 保存图片
  ggsave("FigS07a_肿瘤关联数量.pdf", plot = p, width = 5.7, height = 5.2, device = cairo_pdf, bg = "white")
})

## FigS07b
local({
  options(stringsAsFactors = FALSE)
  suppressPackageStartupMessages({library(ggplot2)})
  root <- getwd()
  stopifnot(requireNamespace("png",quietly=TRUE), requireNamespace("ragg",quietly=TRUE))
  mods <- c(aSTR='APA',eSTR='expression',sSTR='splicing',mSTR='methylation')
  pal <- c(aSTR='#f1c0be',eSTR='#acbedc',sSTR='#DEAAD4',mSTR='#F1C89A')
  shapes <- c(aSTR=17,eSTR=15,sSTR=16,mSTR=18)
  xlim <- c(-0.15,7.65);ylim <- c(-1,52)
  panel_ratio <- 498/657
  layer <- tempfile(fileext=".png")
  ragg::agg_png(layer,width=3200,height=round(3200*panel_ratio),units='px',res=600,background='transparent')
  par(mar=c(0,0,0,0),xaxs='i',yaxs='i',ps=12)
  plot.new();plot.window(xlim=xlim,ylim=ylim)
  draw_counts <- list()
  for(g in names(mods)) {
    mod <- mods[[g]]
    filename <- file.path(data_dir, paste0("FigS07b_", mod, ".sorted_p.f64"))
    n <- file.size(filename) / 8
    stopifnot(is.finite(n), n > 0, n == floor(n))
    con <- file(filename, "rb")
    drawn <- 0
    repeat {
      pv <- readBin(con,what='double',n=250000,size=8,endian='little')
      if(!length(pv)) break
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
  stopifnot(sum(vapply(draw_counts,function(z)z$points_sent_to_device,numeric(1)))==26980994)
  img <- png::readPNG(layer)
  unlink(layer)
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
  stem <- file.path(root,'FigS07b_QQ_26980994')
  ggsave(paste0(stem,'.pdf'),p,width=5.8,height=5.3,device=cairo_pdf,bg='white')
})

## FigS07c
local({
  library(ggplot2)

  # 读取QQ点
  qq <- read_plot("FigS07c_置换QQ.csv")
  cols <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")
  qq$group <- factor(qq$group, levels = names(cols))

  p <- ggplot(qq, aes(expected, observed, color = group, shape = group)) +
    geom_point(size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    scale_color_manual(values = cols) +
    scale_shape_manual(values = c(aSTR = 17, eSTR = 15, sSTR = 16, mSTR = 18)) +
    labs(x = "Expected -log10(P)", y = "Observed -log10(P)",
         title = "Residual-permutation null", color = NULL, shape = NULL) +
    theme_classic(base_size = 13) +
    theme(panel.border = element_rect(color = "black", fill = NA),
          legend.position = "top", plot.title = element_text(hjust = 0.5))

  # 保存图片
  ggsave("FigS07c_QQ.pdf", plot = p, width = 5.8, height = 5.3, device = cairo_pdf, bg = "white")
})

## FigS07d
local({
  library(ggplot2)

  d <- read_plot("FigS07d_置换QQ.csv")
  pal <- c(aSTR = "#f1c0be", eSTR = "#acbedc", sSTR = "#DEAAD4", mSTR = "#F1C89A")
  d$group <- factor(d$group, levels = names(pal))
  title <- "Residual-permutation null"
  p <- ggplot(d,aes(expected,observed,color=group,shape=group))+
    geom_point(size=1)+
    geom_abline(slope=1,intercept=0,linetype='dashed')+
    scale_color_manual(values=pal)+
    scale_shape_manual(values=c(aSTR=17,eSTR=15,sSTR=16,mSTR=18))+
    labs(x='Expected -log10(P)',y='Observed -log10(P)',title=title,color=NULL,shape=NULL)+
    theme_classic(base_size=13)+
    theme(panel.border=element_rect(color='black',fill=NA),legend.position='top',plot.title=element_text(hjust=.5))

  # 保存图片
  ggsave("FigS07d_肿瘤QQ.pdf", plot = p, width = 5.8, height = 5.3, device = cairo_pdf, bg = "white")
})

## FigS07e
local({
  # OAS1 肿瘤箱线图
  data <- read_plot("FigS07e_OAS1散点.csv")
  stat <- read_plot("FigS07e-h_位点及效应.csv")
  stat <- stat[stat$gene == "OAS1", ]
  data <- data[complete.cases(data[, c("value", "NCOPYsum")]), ]

  geno_levels <- sort(unique(data$NCOPYsum))
  data$NCOPYsum <- factor(data$NCOPYsum, levels = geno_levels)
  group_n <- table(data$NCOPYsum)
  group_max <- tapply(data$value, data$NCOPYsum, max, na.rm = TRUE)
  y_range <- diff(range(data$value))
  n_y <- group_max + 0.05 * y_range
  y_limits <- range(data$value) + c(-0.05, 0.20) * y_range

  pdf("FigS07e_OAS1.pdf", width = 4, height = 5, family = "Helvetica", useDingbats = FALSE)
  par(mar = c(5, 5, 5, 2), family = "Helvetica", ps = 12)
  boxplot(value ~ NCOPYsum, data = data,
          col = "#f1c0be", border = "black", outline = FALSE, boxwex = 0.65,
          xlab = "Sum number of STR units", ylab = "APA level",
          main = "aQTL of OAS1", ylim = y_limits,
          las = 1, cex.axis = 1.1, cex.lab = 1.2, cex.main = 1.3, gap.axis = 0)

  set.seed(20261024)
  stripchart(value ~ NCOPYsum, data = data, vertical = TRUE,
             method = "jitter", jitter = 0.15, pch = 21, cex = 0.8,
             bg = adjustcolor("#B75D5D", alpha.f = 0.5),
             col = adjustcolor("#B75D5D", alpha.f = 0.7), add = TRUE)
  text(seq_along(geno_levels), n_y, labels = paste0("n=", as.integer(group_n)),
       cex = 0.8, font = 2, col = "black")
  mtext(paste0("STR: ", stat$variant_id, "\n", "Motif: ", sub(".*:", "", stat$variant_id),
               " Beta=", signif(stat$slope, 3), " p=", signif(stat$pval_nominal, 3),
               " q=", signif(stat$qval, 3)), side = 3, line = 0.3, cex = 0.8)
  dev.off()
})

## FigS07f
local({
  # HORMAD1 肿瘤箱线图
  data <- read_plot("FigS07f_HORMAD1散点.csv")
  stat <- read_plot("FigS07e-h_位点及效应.csv")
  stat <- stat[stat$gene == "HORMAD1", ]
  data <- data[complete.cases(data[, c("value", "NCOPYsum")]), ]

  geno_levels <- sort(unique(data$NCOPYsum))
  data$NCOPYsum <- factor(data$NCOPYsum, levels = geno_levels)
  group_n <- table(data$NCOPYsum)
  group_max <- tapply(data$value, data$NCOPYsum, max, na.rm = TRUE)
  y_range <- diff(range(data$value))
  n_y <- group_max + 0.05 * y_range
  y_limits <- range(data$value) + c(-0.05, 0.20) * y_range

  pdf("FigS07f_HORMAD1.pdf", width = 4, height = 5, family = "Helvetica", useDingbats = FALSE)
  par(mar = c(5, 5, 5, 2), family = "Helvetica", ps = 12)
  boxplot(value ~ NCOPYsum, data = data,
          col = "#acbedc", border = "black", outline = FALSE, boxwex = 0.65,
          xlab = "Sum number of STR units", ylab = "Expression log2(TPM + 1)",
          main = "eQTL of HORMAD1", ylim = y_limits,
          las = 1, cex.axis = 1.1, cex.lab = 1.2, cex.main = 1.3, gap.axis = 0)

  set.seed(20261025)
  stripchart(value ~ NCOPYsum, data = data, vertical = TRUE,
             method = "jitter", jitter = 0.15, pch = 21, cex = 0.8,
             bg = adjustcolor("#365F91", alpha.f = 0.5),
             col = adjustcolor("#365F91", alpha.f = 0.7), add = TRUE)
  text(seq_along(geno_levels), n_y, labels = paste0("n=", as.integer(group_n)),
       cex = 0.8, font = 2, col = "black")
  mtext(paste0("STR: ", stat$variant_id, "\n", "Motif: ", sub(".*:", "", stat$variant_id),
               " Beta=", signif(stat$slope, 3), " p=", signif(stat$pval_nominal, 3),
               " q=", signif(stat$qval, 3)), side = 3, line = 0.3, cex = 0.8)
  dev.off()
})

## FigS07g
local({
  # RMDN1 肿瘤箱线图
  data <- read_plot("FigS07g_RMDN1散点.csv")
  stat <- read_plot("FigS07e-h_位点及效应.csv")
  stat <- stat[stat$gene == "RMDN1", ]
  data <- data[complete.cases(data[, c("value", "NCOPYsum")]), ]

  geno_levels <- sort(unique(data$NCOPYsum))
  data$NCOPYsum <- factor(data$NCOPYsum, levels = geno_levels)
  group_n <- table(data$NCOPYsum)
  group_max <- tapply(data$value, data$NCOPYsum, max, na.rm = TRUE)
  y_range <- diff(range(data$value))
  n_y <- group_max + 0.05 * y_range
  y_limits <- range(data$value) + c(-0.05, 0.20) * y_range

  pdf("FigS07g_RMDN1.pdf", width = 4, height = 5, family = "Helvetica", useDingbats = FALSE)
  par(mar = c(5, 5, 5.5, 2), family = "Helvetica", ps = 12)
  boxplot(value ~ NCOPYsum, data = data,
          col = "#DEAAD4", border = "black", outline = FALSE, boxwex = 0.65,
          xlab = "Sum number of STR units", ylab = "Splicing ratio",
          main = "", ylim = y_limits,
          las = 1, cex.axis = 1.1, cex.lab = 1.2, cex.main = 1.3, gap.axis = 0)

  set.seed(20261026)
  stripchart(value ~ NCOPYsum, data = data, vertical = TRUE,
             method = "jitter", jitter = 0.15, pch = 21, cex = 0.8,
             bg = adjustcolor("#99548F", alpha.f = 0.5),
             col = adjustcolor("#99548F", alpha.f = 0.7), add = TRUE)
  text(seq_along(geno_levels), n_y, labels = paste0("n=", as.integer(group_n)),
       cex = 0.8, font = 2, col = "black")
  title(main = "sQTL of RMDN1", line = 3.45, cex.main = 1.3)
  mtext(paste("STR:", stat$variant_id), side = 3, line = 1.95, cex = 0.8)
  mtext(sprintf("Motif: %s   Beta(INT) = %.3g", sub(".*:", "", stat$variant_id), stat$slope), side = 3, line = 1.05, cex = 0.8)
  mtext(sprintf("P = %.3g   q = %.3g", stat$pval_nominal, stat$qval), side = 3, line = 0.15, cex = 0.8)
  dev.off()
})

## FigS07h
local({
  # TAF1B 肿瘤箱线图
  data <- read_plot("FigS07h_TAF1B散点.csv")
  stat <- read_plot("FigS07e-h_位点及效应.csv")
  stat <- stat[stat$gene == "TAF1B", ]
  data <- data[complete.cases(data[, c("value", "NCOPYsum")]), ]

  geno_levels <- sort(unique(data$NCOPYsum))
  data$NCOPYsum <- factor(data$NCOPYsum, levels = geno_levels)
  group_n <- table(data$NCOPYsum)
  group_max <- tapply(data$value, data$NCOPYsum, max, na.rm = TRUE)
  y_range <- diff(range(data$value))
  n_y <- group_max + 0.05 * y_range
  y_limits <- range(data$value) + c(-0.05, 0.20) * y_range

  pdf("FigS07h_TAF1B.pdf", width = 4, height = 5, family = "Helvetica", useDingbats = FALSE)
  par(mar = c(5, 5, 5, 2), family = "Helvetica", ps = 12)
  boxplot(value ~ NCOPYsum, data = data,
          col = "#F1C89A", border = "black", outline = FALSE, boxwex = 0.65,
          xlab = "Sum number of STR units", ylab = "Methylation level",
          main = "mQTL of TAF1B", ylim = y_limits,
          las = 1, cex.axis = 1.1, cex.lab = 1.2, cex.main = 1.3, gap.axis = 0)

  set.seed(20261027)
  stripchart(value ~ NCOPYsum, data = data, vertical = TRUE,
             method = "jitter", jitter = 0.15, pch = 21, cex = 0.8,
             bg = adjustcolor("#BF803D", alpha.f = 0.5),
             col = adjustcolor("#BF803D", alpha.f = 0.7), add = TRUE)
  text(seq_along(geno_levels), n_y, labels = paste0("n=", as.integer(group_n)),
       cex = 0.8, font = 2, col = "black")
  mtext(paste0("STR: ", stat$variant_id, "\n", "Motif: ", sub(".*:", "", stat$variant_id),
               " Beta=", signif(stat$slope, 3), " p=", signif(stat$pval_nominal, 3),
               " q=", signif(stat$qval, 3)), side = 3, line = 0.3, cex = 0.8)
  dev.off()
})

## FigS07i
local({
  library(VennDiagram)
  library(grid)

  d <- read_plot("FigS07i_STR基因对交集.csv")
  venn.plot <- venn_counts(d, c("aSTR","mSTR","eSTR","sSTR"),
                           fill=c("#f1c0be","#F1C89A","#acbedc","#DEAAD4"),
                           alpha=.5, cex=1.5, cat.cex=1.2, main="Four QTL STR-Gene Overlap")
  cairo_pdf("FigS07i_STR基因对交集.pdf", width = 5, height = 5)
  grid.draw(venn.plot)
  dev.off()
})
