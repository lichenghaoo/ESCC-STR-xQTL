local({
  library(ggplot2)
  library(patchwork)

  workbook_name <- "FigS09a-c_癌旁肿瘤交集.xlsx"
  workbook <- file.path(dirname(package_dir), "Source Data", "Supplementary Figure 09", workbook_name)
  if (!file.exists(workbook)) workbook <- file.path(data_dir, workbook_name)
  data <- as.data.frame(readxl::read_xlsx(workbook))

  data$NN_total <- data$NN_only + data$both
  data$tumor_total <- data$TT_only + data$both
  data$NN_shared_pct <- 100 * data$both / data$NN_total
  data$tumor_shared_pct <- 100 * data$both / data$tumor_total
  qtl <- c(APA="aQTL",expression="eQTL",splicing="sQTL",methylation="mQTL",pooled="All four QTL types")
  data$QTL_type <- unname(qtl[data$modality])
  unitnames <- c(pairs = "STR-phenotype pairs", STRs = "STR loci")
  fmt <- function(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)

  circle_lens_area <- function(d, r1, r2) {
   if (d >= r1+r2) return(0)
   if (d <= abs(r1-r2)) return(pi*min(r1,r2)^2)
   a <- max(-1,min(1,(d*d+r1*r1-r2*r2)/(2*d*r1)))
   b <- max(-1,min(1,(d*d+r2*r2-r1*r1)/(2*d*r2)))
   rad <- max(0,(-d+r1+r2)*(d+r1-r2)*(d-r1+r2)*(d+r1+r2))
   r1*r1*acos(a)+r2*r2*acos(b)-.5*sqrt(rad)
  }

  venn_geometry <- function(r) {
   area_unit <- pi*1.45^2/max(r$NN_total,r$tumor_total)
   r1 <- sqrt(area_unit*r$NN_total/pi)
   r2 <- sqrt(area_unit*r$tumor_total/pi)
   target <- area_unit*r$both
   if (r$both==0) {
    d <- r1+r2+.08
   } else if (r$both==min(r$NN_total,r$tumor_total)) {
    d <- abs(r1-r2)
   } else {
    d <- uniroot(function(x)circle_lens_area(x,r1,r2)-target,
                 c(abs(r1-r2),r1+r2),tol=1e-12)$root
   }
   data.frame(NN_radius = r1, tumor_radius = r2, center_distance = d)
  }

  vennplot <- function(r) {
   g <- venn_geometry(r);r1<-g$NN_radius;r2<-g$tumor_radius;d<-g$center_distance
   theta <- seq(0,2*pi,length.out=2001)
   xmin <- min(-r1,d-r2);xmax<-max(r1,d+r2);shift<-(xmin+xmax)/2
   circles <- rbind(data.frame(x=r1*cos(theta)-shift,y=r1*sin(theta),tissue='Adjacent normal'),
                    data.frame(x=d+r2*cos(theta)-shift,y=r2*sin(theta),tissue='Tumor'))
   label_x <- c((-r1+min(r1,d-r2))/2,
                (max(-r1,d-r2)+min(r1,d+r2))/2,
                (max(r1,d-r2)+d+r2)/2)
   cap <- c((d-r2+r1)/2,NA,(d+r2-r1)/2)
   labels <- data.frame(x=label_x-shift,y=0,
                        label=vapply(c(r$NN_only,r$both,r$TT_only),fmt,character(1)),
                        hjust=.5)
   leaders <- data.frame(x=numeric(),y=numeric(),xend=numeric(),yend=numeric())
   for (i in c(1,3)) {
    needed <- .055*nchar(labels$label[i])+.07
    if (cap[i]<needed) {
     side<-if(i==1)-1 else 1
     edge<-if(i==1)xmin-shift else xmax-shift
     endpoint<-edge+side*.15
     leaders<-rbind(leaders,data.frame(x=labels$x[i],y=0,xend=endpoint,yend=-.48))
     labels$x[i]<-endpoint;labels$y[i]<--.64
    }
   }
   ggplot()+
    geom_polygon(data=circles,aes(x,y,fill=tissue,group=tissue),alpha=.40,color='#4b5560',linewidth=.5)+
    scale_fill_manual(values=c('Adjacent normal'='#89A3CD',Tumor='#E78686'))+
    geom_segment(data=leaders,aes(x,y,xend=xend,yend=yend),linewidth=.4,color='#4b5560')+
    geom_text(data=labels,aes(x,y,label=label,hjust=hjust),size=4.7,fontface='bold',family='Arial')+
    annotate('text',x=-1.25,y=1.83,label=paste0('Adjacent normal\nn = ',fmt(r$NN_total)),size=3.8,family='Arial',lineheight=1.05)+
    annotate('text',x=1.25,y=1.83,label=paste0('Tumor\nn = ',fmt(r$tumor_total)),size=3.8,family='Arial',lineheight=1.05)+
    annotate('text',x=0,y=-1.83,label=sprintf('Shared: %.1f%% of tumor; %.1f%% of adjacent normal',r$tumor_shared_pct,r$NN_shared_pct),size=3.3,family='Arial')+
    coord_fixed(xlim=c(-2.4,2.4),ylim=c(-2.05,2.22),clip='off')+theme_void(base_family='Arial')+
    labs(title=paste(r$QTL_type,'|',unitnames[r$unit]))+
    theme(legend.position='none',plot.title=element_text(size=14,face='bold',hjust=.5),
          plot.margin=margin(12,12,12,12))
  }

  plots <- list()
  for (i in seq_len(nrow(data))) {
    row <- data[i, ]
    key <- paste(row$modality, row$unit, sep = "_")
    p <- vennplot(row)
    plots[[key]] <- p
    if (row$modality == "pooled") ggsave(paste0("FigS09", if (row$modality == "pooled") "a" else if (row$unit == "STRs") "b" else "c", "_", key, ".pdf"), p, width = 6, height = 5.4,
           device = cairo_pdf, family = "Arial", bg = "white")
  }
  for (unit in c("STRs", "pairs")) {
    keys <- paste(c("APA", "expression", "splicing", "methylation"), unit, sep = "_")
    p <- wrap_plots(plots[keys], ncol = 2)
    ggsave(paste0("FigS09", if (unit == "STRs") "b" else "c", "_四类交集_", unit, ".pdf"), p, width = 11.5, height = 10.8,
           device = cairo_pdf, family = "Arial", bg = "white")
  }
})
