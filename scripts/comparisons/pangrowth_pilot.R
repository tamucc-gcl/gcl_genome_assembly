suppressPackageStartupMessages({library(ggplot2);library(readr)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Expected report directory')
out <- args[[1]]
data <- read_tsv(file.path(out,'growth_comparison.tsv'),show_col_types=FALSE)
data$grouping <- factor(data$grouping,levels=c('haplotype','individual'))
data$kind <- factor(data$kind,levels=c('growth','core'),labels=c('Expected union','Expected strict core'))
figure <- ggplot(data,aes(cohort_size,relative_to_full_union,color=measurement,shape=measurement))+
  geom_line(linewidth=.65)+geom_point(size=1.7)+facet_wrap(vars(grouping,kind),ncol=2,scales='free_x')+
  scale_x_continuous(breaks=function(x) seq(ceiling(min(x)),floor(max(x))))+
  scale_color_manual(values=c('#0072B2','#D55E00','#009E73'))+
  theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),legend.position='bottom',plot.title.position='plot')+
  labs(title='Pangenome accumulation: canonical k-mers versus graph sequence',
       subtitle='Full CLIP paths and the same biological cohort; each method scaled by its own full-cohort union',
       x='Included biological units',y='Fraction of full-cohort union',color=NULL,shape=NULL,
       caption='K-mer counts and graph base pairs measure different objects. Raw counts and counting policies are retained. No population confidence interval.')
ggsave(file.path(out,'growth_comparison.png'),figure,width=12,height=8,dpi=180,bg='white')
ggsave(file.path(out,'growth_comparison.pdf'),figure,width=12,height=8,bg='white',device=cairo_pdf)
packages <- c('ggplot2','readr')
write_tsv(data.frame(tool=c('R',packages),version=c(as.character(getRversion()),
 vapply(packages,function(p) as.character(packageVersion(p)),character(1)))),file.path(out,'plot_versions.tsv'))
