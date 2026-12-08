suppressPackageStartupMessages({library(ggplot2);library(readr);library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=3L) stop('Expected input directory, output directory and kind')
input <- args[[1]]; output <- args[[2]]; kind <- args[[3]]
dir.create(output,recursive=TRUE,showWarnings=FALSE)
theme_set(theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),plot.title.position='plot'))
read_table <- function(name) read_tsv(file.path(input,name),show_col_types=FALSE)
if(kind=='variability') {
  data <- read_table('growth_variability.tsv')
  if(nrow(data)) {
    data$unit <- factor(data$unit,levels=c('haplotype','individual'))
    data <- data[order(data$unit,data$cohort_size),]
    stopifnot(!anyNA(data$unit),all(is.finite(data$expected_bp)))
    data$added_bp <- ave(data$expected_bp,data$unit,FUN=function(x) if(length(x)) c(NA_real_,diff(x)) else numeric())
    stopifnot(all(vapply(split(data$cohort_size,data$unit),function(x) all(x==seq_along(x)),logical(1))))
    gain <- subset(data,cohort_size>1)
    write_tsv(gain[c('unit','cohort_size','expected_bp','added_bp')],file.path(output,'marginal_growth.tsv'))
    figure <- ggplot(data,aes(cohort_size,expected_bp/1e6))+
      geom_ribbon(aes(ymin=lower_bp/1e6,ymax=upper_bp/1e6),fill='#56B4E9',alpha=.35)+
      geom_line(color='#0072B2',linewidth=.8)+geom_point(color='#0072B2',size=1.6)+
      facet_wrap(~unit,ncol=2,scales='free_x',drop=FALSE)+
      scale_x_continuous(breaks=function(x) seq(ceiling(min(x)),floor(max(x))))+
      labs(title='Sequence accumulation within the observed cohort',
           subtitle='Line: exact expected union; band: central 95% of observed-cohort subsets',
           x='Number of observed biological units',y='Distinct CLIP graph sequence (Mb)',
           caption='Conditional subset variability, not a population or fitted-model confidence interval. Full-cohort spread is zero by construction.')
    if(nrow(gain)) {
      lower <- ggplot(data,aes(cohort_size,added_bp/1e6))+
        geom_col(fill='#007873',width=.68,na.rm=TRUE)+
        facet_wrap(~unit,ncol=2,scales='free_x',drop=FALSE)+
        scale_x_continuous(breaks=function(x) seq(ceiling(min(x)),floor(max(x))))+
        labs(title='Additional sequence per new haplotype or individual',
             subtitle='Change in expected graph span from the previous cohort size, starting at size two.',
             x='Cohort size',y='Additional sequence (Mb)')
      figure <- (figure + labs(x=NULL,caption=NULL)) / lower + plot_layout(heights=c(1.2,1))
    }
  } else {
    figure <- ggplot()+annotate('text',x=0,y=0,label='Variability not estimated; see variability_scope.json')+theme_void()
  }
  name <- 'growth_variability';report <- 'variability_report.md'
} else if(kind=='retained') {
  data <- read_table('carrier_depth_histograms.tsv');summary <- read_table('carrier_depth_summary.tsv')
  global <- subset(data,scope=='whole graph')
  p1 <- ggplot(global,aes(carrier_count,bp/1e6))+geom_col(fill='#0072B2')+
    facet_wrap(~unit,ncol=2,scales='free_x')+
    scale_x_continuous(breaks=function(x) seq(ceiling(min(x)),floor(max(x))))+
    labs(title='Distinct-sequence carrier depth',x='Biological units carrying sequence',y='Distinct graph sequence (Mb)')
  regional_all <- subset(summary,scope!='whole graph')
  regional <- subset(regional_all,!grepl('^composite:',scope))
  scopes <- unique(regional$scope)
  chr <- scopes[grepl('^chr[0-9]+$',scopes)]
  chr <- chr[order(as.integer(sub('^chr','',chr)))]
  regional$scope <- factor(regional$scope,levels=rev(c(chr,setdiff(scopes,chr))))
  p2 <- ggplot(regional,aes(bp_weighted_mean_carriers,scope))+geom_point(color='#009E73',size=2)+
    labs(title='Chromosome attribution',x='Mean haplotype carriers, weighted by represented graph bp',y=NULL,
         subtitle=paste0('Chromosome unions may overlap; ',sum(grepl('^composite:',regional_all$scope)),
                         ' composite scopes retained in the tables'))
  full <- read_table('full_clip_graph.tsv')
  p3 <- ggplot(full,aes(graph,sequence_bp/1e6))+geom_col(fill='#999999')+
    labs(title='Retained graph sequence accounting',x=NULL,y='Distinct graph sequence (Mb)')
  figure <- p1/(p2+p3)+plot_layout(heights=c(1,1.4))+
    plot_annotation(caption='Carrier depth is biological-unit presence, not read coverage or copy number. FULL is a support graph.')
  name <- 'graph_evidence';report <- 'graph_evidence_report.md'
} else if(kind=='degree') {
  data <- read_table('node_degree_histogram.tsv')
  figure <- ggplot(data,aes(degree,nodes))+geom_col(fill='#0072B2')+
    scale_y_continuous(trans='log1p',
      breaks=c(0,10^(0:ceiling(log10(max(data$nodes))))),
      labels=function(x) { x <- signif(x,8)
        ifelse(x>=1e6,paste0(x/1e6,'M'),
          ifelse(x>=1e3,paste0(x/1e3,'k'),as.character(x))) })+
    labs(title='CLIP node-degree distribution',x='Native ODGI node degree',y='Nodes (log1p scale)',
         caption='Node-weighted topology measurement, not a copy-number estimate or biological pass/fail criterion.')
  name <- 'node_degree';report <- 'node_degree_report.md'
  writeLines(c('# CLIP graph node degree','','![Native node-degree distribution](node_degree.png)','',
    '[PDF](node_degree.pdf) · [Histogram](node_degree_histogram.tsv) · [Summary](node_degree_summary.json) · [Native node table](degree_nodes.tsv.gz) · [Graph identity](graph_identity.tsv)','',
    'All nodes from the accepted CLIP graph; native odgi degree -d. Mean degree is weighted by nodes, not bases or biological samples. '
  ),file.path(output,report))
} else stop('Unknown plot kind: ',kind)
ggsave(file.path(output,paste0(name,'.png')),figure,width=12,height=if(kind %in% c('retained','variability')) 9 else 6,dpi=180,bg='white')
ggsave(file.path(output,paste0(name,'.pdf')),figure,width=12,height=if(kind %in% c('retained','variability')) 9 else 6,bg='white',device=cairo_pdf)
if(kind!='degree') file.copy(file.path(input,report),file.path(output,report),overwrite=TRUE)
if(kind=='variability' && nrow(data)>0 && nrow(gain)>0)
  cat('\n[Additional expected sequence by cohort size](marginal_growth.tsv)\n',file=file.path(output,report),append=TRUE)
packages <- c('ggplot2','readr','patchwork','scales')
write_tsv(data.frame(process='PANGENOME_QC_EXTENSION_PLOTS',tool=c('R',packages),
  version=c(as.character(getRversion()),vapply(packages,function(p) as.character(packageVersion(p)),character(1)))),
  file.path(output,'plot_versions.tsv'))
