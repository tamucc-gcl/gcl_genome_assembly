suppressPackageStartupMessages({library(ggplot2);library(readr)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Expected Gretl report directory')
out <- args[[1]]
data <- read_tsv(file.path(out,'heatmap_values.tsv'),show_col_types=FALSE)
metrics <- c('Traversed sequence (Mb)','Distinct sequence (Mb)','Node traversals',
             'Distinct/traversed fraction','Reverse-oriented bp fraction')
data$metric <- factor(data$metric,levels=metrics)
data$grouping <- factor(data$grouping,levels=c('haplotype','individual'))
figure <- ggplot(data,aes(metric,unit,fill=heatmap_value))+geom_tile(color='white',linewidth=.25)+
  facet_wrap(~grouping,ncol=1,scales='free_y')+
  scale_fill_gradient(low='#f7fbff',high='#08519c',limits=c(0,1),name='Display\nvalue')+
  scale_x_discrete(labels=function(x) vapply(x,function(s) paste(strwrap(s,width=19),collapse='\n'),character(1)))+
  theme_minimal(base_size=11)+theme(panel.grid=element_blank(),plot.title.position='plot',
    strip.text=element_text(face='bold'),axis.text.x=element_text(size=10))+
  labs(title='Gretl QC across the full CLIP graph',
    subtitle='Audited haplotype and individual groups; nonduplicate fields checked against graph paths',
    x=NULL,y=NULL,
    caption=paste('Counts and lengths: scaled to the grouping maximum. Fractions: native 0-1 scale.',
      'Individual haplotypes share sequence. Reverse orientation is not an inversion call.',
      'Descriptive QC only; no clustering or combined score.',sep='\n'))
height <- max(7,.24*sum(vapply(split(data$unit,data$grouping),function(x) length(unique(x)),integer(1)))+3)
ggsave(file.path(out,'gretl_heatmap.png'),figure,width=12,height=height,dpi=180,bg='white')
ggsave(file.path(out,'gretl_heatmap.pdf'),figure,width=12,height=height,bg='white',device=cairo_pdf)
packages <- c('ggplot2','readr')
write_tsv(data.frame(process='PANGENOME_GRETL_REPORT',tool=c('R',packages),
  version=c(as.character(getRversion()),vapply(packages,function(p) as.character(packageVersion(p)),character(1)))),file.path(out,'plot_versions.tsv'))
