suppressPackageStartupMessages({library(ggplot2);library(readr)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Expected report output directory')
directory <- args[[1]]
data <- read_tsv(file.path(directory,'presentation.tsv'),show_col_types=FALSE)
data$grouping <- factor(data$grouping,levels=c('haplotype','individual'))
data$metric <- factor(data$metric,levels=c('Traversed sequence (Mb)','Distinct / traversed sequence'))
figure <- ggplot(data,aes(value,unit))+geom_col(fill='#0072B2',width=.7)+
  facet_wrap(vars(grouping,metric),ncol=2,scales='free')+
  theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),plot.title.position='plot')+
  labs(title='Gretl: grouped sequence within the extracted region',
       subtitle='Native metrics checked against the regional GFA; sample identities follow the assembly ledger',
       x=NULL,y=NULL,
       caption='Distinct sequence is deduplicated within a group, not private sequence. Regional extraction truncates paths.')
ggsave(file.path(directory,'gretl_groups.png'),figure,width=13,height=8,dpi=180,bg='white')
ggsave(file.path(directory,'gretl_groups.pdf'),figure,width=13,height=8,bg='white',device=cairo_pdf)
packages <- c('ggplot2','readr')
write_tsv(data.frame(tool=c('R',packages),version=c(as.character(getRversion()),
  vapply(packages,function(p) as.character(packageVersion(p)),character(1)))),file.path(directory,'plot_versions.tsv'))
