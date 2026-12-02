suppressPackageStartupMessages({library(ggplot2);library(readr)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Expected Gretl report directory')
out <- args[[1]]
data <- read_tsv(file.path(out,'heatmap_values.tsv'),show_col_types=FALSE)
metrics <- c('Traversed sequence (Mb)','Distinct sequence (Mb)','Node traversals',
             'Distinct/traversed fraction','Reverse-oriented bp fraction')
if(anyDuplicated(data[c('grouping','unit','metric')]) || any(!is.finite(data$value))) stop('Invalid Gretl display input')
data$metric <- factor(data$metric,levels=metrics)
data$grouping <- factor(data$grouping,levels=c('haplotype','individual'))
data$unit <- factor(data$unit,levels=rev(sort(unique(data$unit))))
theme_set(theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),plot.title.position='plot'))
# Presentation only: accepted native values and the legacy table remain unchanged.
actual <- subset(data,metric %in% metrics[c(2,4,5)])
actual$panel <- factor(as.character(actual$metric),levels=metrics[c(2,4,5)],
  labels=c('Distinct graph sequence (Mb)','Repeated traversal (%)','Reverse-oriented sequence (%)'))
actual$display_value <- ifelse(actual$metric==metrics[4],100*(1-actual$value),
  ifelse(actual$metric==metrics[5],100*actual$value,actual$value))
actual$label <- ifelse(actual$metric==metrics[2],sprintf('%.1f',actual$display_value),sprintf('%.3f',actual$display_value))
groups <- ggplot(actual,aes(display_value,unit))+
  geom_point(color='#0072B2',size=2)+geom_text(aes(label=label),hjust=-.18,size=3)+
  facet_wrap(vars(grouping,panel),ncol=3,scales='free')+
  scale_x_continuous(expand=expansion(mult=c(.08,.42)))+
  labs(title='How represented sequence differs between groups',
    subtitle='Actual units and labelled values; each panel has its own axis range',x=NULL,y=NULL,
    caption=paste('Distinct sequence: deduplicated graph bp visited by a group. Repeated traversal: 100 × (1 − distinct bp / traversed bp).',
      'Individuals combine haplotypes, so repeated traversal includes shared homologous sequence. Reverse orientation follows graph strand conventions.',
      'These measurements do not diagnose assembly errors, inversions or missing DNA.',sep='\n'))+
  theme(strip.text=element_text(face='bold'),axis.text.y=element_text(size=8))
# Standardize separately for each metric/grouping, retaining actual magnitudes.
data$within_group_sd <- ave(data$value,interaction(data$grouping,data$metric),FUN=function(x) {
  spread <- sd(x)
  if(length(x)<2 || is.na(spread) || spread==0) rep(0,length(x)) else (x-mean(x))/spread
})
data$cell_label <- ifelse(grepl('fraction',data$metric),sprintf('%.3f%%',100*data$value),
  ifelse(data$metric=='Node traversals',sprintf('%.1fM',data$value/1e6),sprintf('%.1f',data$value)))
write_tsv(data.frame(grouping=data$grouping,unit=data$unit,metric=data$metric,native_value=data$value,
  within_group_sd=data$within_group_sd,cell_label=data$cell_label),file.path(out,'display_values.tsv'))
limit <- max(1,max(abs(data$within_group_sd)))
figure <- ggplot(data,aes(metric,unit,fill=within_group_sd))+geom_tile(color='white',linewidth=.25)+
  geom_text(aes(label=cell_label),size=3)+
  facet_wrap(~grouping,ncol=1,scales='free_y')+
  scale_fill_gradient2(low='#80b1d3',mid='white',high='#fb9a99',midpoint=0,limits=c(-limit,limit),name='Within-group\ndeviation (SD)')+
  scale_x_discrete(labels=function(x) vapply(x,function(s) paste(strwrap(s,width=19),collapse='\n'),character(1)))+
  theme_minimal(base_size=11)+theme(panel.grid=element_blank(),plot.title.position='plot',
    strip.text=element_text(face='bold'),axis.text.x=element_text(size=10))+
  labs(title='Gretl comparisons: relative position and actual magnitude',
    subtitle='Colour: deviation within each metric and grouping. Labels: native Mb, millions of traversals or percentages.',
    x=NULL,y=NULL,
    caption=paste('SD = sample standard deviation; constant columns are neutral. Audited identity order is retained.',
      'Colour highlights relative differences, including small ones; it is not an effect size, quality score or alarm threshold.',
      'Distinct/traversed fraction is not private sequence. Strand orientation is not an inversion call.',sep='\n'))
height <- max(8,.25*sum(vapply(split(data$unit,data$grouping),function(x) length(unique(x)),integer(1)))+3)
ggsave(file.path(out,'gretl_groups.png'),groups,width=15,height=height,dpi=180,bg='white')
ggsave(file.path(out,'gretl_groups.pdf'),groups,width=15,height=height,bg='white',device=cairo_pdf)
ggsave(file.path(out,'gretl_heatmap.png'),figure,width=15,height=height,dpi=180,bg='white')
ggsave(file.path(out,'gretl_heatmap.pdf'),figure,width=15,height=height,bg='white',device=cairo_pdf)
packages <- c('ggplot2','readr')
write_tsv(data.frame(process='PANGENOME_GRETL_REPORT',tool=c('R',packages),
  version=c(as.character(getRversion()),vapply(packages,function(p) as.character(packageVersion(p)),character(1)))),file.path(out,'plot_versions.tsv'))
