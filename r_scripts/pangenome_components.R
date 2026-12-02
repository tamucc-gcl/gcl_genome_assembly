suppressPackageStartupMessages({library(ggplot2);library(readr);library(jsonlite);library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop('Expected component evidence directory')
out <- args[[1]]
matrix <- read_tsv(file.path(out,'component_chromosome.tsv'),show_col_types=FALSE)
summary <- read_tsv(file.path(out,'component_summary.tsv'),show_col_types=FALSE)
scope <- fromJSON(file.path(out,'component_scope.json'))
if(any(!is.finite(matrix$fraction_of_label_bp)) || any(matrix$fraction_of_label_bp<0 | matrix$fraction_of_label_bp>1)) stop('Invalid matrix proportions')
order <- summary$component[order(-summary$graph_bp,summary$component)]
regular <- unique(matrix$chromosome_label[grepl('^chr[0-9]+$',matrix$chromosome_label)])
regular <- regular[order(as.integer(sub('chr','',regular)))]
ordinary <- c(regular,intersect('unplaced',matrix$chromosome_label))
composite <- setdiff(unique(matrix$chromosome_label),ordinary)
pages <- function(x,n) if(length(x)) split(x,ceiling(seq_along(x)/n)) else list(character())
draw <- function(components,labels) {
    a <- summary[match(components,summary$component),]
    a$component <- factor(a$component,levels=rev(components))
    p1 <- ggplot(a,aes(graph_bp/1e6,component))+geom_col(fill='#777777')+
      labs(x='Distinct graph sequence (Mb)',y=NULL)+theme_minimal(base_size=10)
    b <- matrix[matrix$component %in% components & matrix$chromosome_label %in% labels,]
    b$component <- factor(b$component,levels=rev(components));b$chromosome_label <- factor(b$chromosome_label,levels=labels)
    if(!nrow(b)) return(p1+labs(title='Connected components: no ordinary chromosome labels'))
    p2 <- ggplot(b,aes(chromosome_label,component,fill=fraction_of_label_bp))+
      geom_tile(color='grey90',linewidth=.2)+
      geom_text(aes(label=ifelse(distinct_graph_bp==0,'',ifelse(distinct_graph_bp<1e5,
          sprintf('%.2g',distinct_graph_bp/1e6),sprintf('%.1f',distinct_graph_bp/1e6)))),size=2.4)+
      scale_fill_gradient(low='white',high='#56B4E9',limits=c(0,1),name='Fraction of\nlabelled bp')+
      labs(x='Chromosome label from original paths',y=NULL)+theme_minimal(base_size=10)+
      theme(axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_blank(),panel.grid=element_blank())
    p1+p2+plot_layout(widths=c(1.2,3))+
      plot_annotation(title='CLIP components and chromosome-labelled sequence',
        subtitle='Left: component size. Matrix labels: distinct Mb visited by paths with each label.',
        caption='Colour is normalized within each chromosome-label column. Different labels may visit the same nodes; cells are not an additive partition of component size.')
}
main_rows <- head(order,40);main_labels <- head(ordinary,20)
figure <- draw(main_rows,main_labels)
ggsave(file.path(out,'component_chromosome.png'),figure,width=15,height=max(6,.28*length(main_rows)+3),dpi=180,bg='white')
cairo_pdf(file.path(out,'component_chromosome.pdf'),width=15,height=10)
for(r in pages(order,40)) for(c in pages(ordinary,20)) print(draw(r,c))
dev.off()
if(length(composite)) {
    cairo_pdf(file.path(out,'component_composites.pdf'),width=15,height=10)
    for(r in pages(order,40)) for(c in pages(composite,12)) print(draw(r,c))
    dev.off()
}
lines <- c('# Component/chromosome correspondence','',
  '![Component sizes and chromosome attribution](component_chromosome.png)','',
  sprintf('PNG: %s of %s components, %s of %s ordinary chromosome/unplaced labels; ordered by component size. Full paginated PDFs and tables retain all measurements.',
      length(main_rows),length(order),length(main_labels),length(ordinary)),'',
  '[All ordinary labels and components (PDF)](component_chromosome.pdf) · [Component sizes](component_summary.tsv) · [Full matrix](component_chromosome.tsv)',
  if(length(composite)) '[All composite labels (PDF)](component_composites.pdf)' else 'No composite-labelled paths observed.','',
  '| Measurement | Count |','|---|---:|',
  sprintf('| Weak components | %s |',scope$components),
  sprintf('| Original paths spanning multiple components | %s |',scope$paths_spanning_components),
  sprintf('| Components with multiple ordinary chromosome labels | %s |',scope$components_with_multiple_regular_labels),
  sprintf('| Empty original paths | %s |',scope$empty_paths),'',
  'Components are calculated natively by ODGI from unchanged nodes and edges. Original paths are assigned afterwards so disconnected path steps and pathless components remain explicit. Component IDs are ordered by minimum original node ID; they do not encode chromosome identity.','',
  'Chromosome labels use the existing source-name policy: chrN_part becomes chrN, composites remain separate, and other names are unplaced. Labels describe input-path attribution, not independently verified chromosome homology.','',
  'Each matrix cell deduplicates nodes within a label across assemblies and repeated visits. Columns sum to one when their labelled bp total is nonzero. Different labels can share nodes, so cells must not be summed as mutually exclusive portions of a component. Unvisited graph bp remain in the component-size table.','',
  '[Path/component membership](path_component_membership.tsv) · [Contiguous path segments](path_component_segments.tsv) · [Original node-ID membership ranges](node_component_ranges.tsv.gz) · [Scope and observations](component_scope.json) · [Accepted graph identity](accepted_identity.tsv)','',
  'Segment coordinates are 0-based, half-open positions along each original CLIP path, not original FASTA coordinates. Repeated visits count in path traversal bp but once in distinct labelled bp. Multi-label components and multi-component paths are descriptive observations, not automatic biological errors.','')
writeLines(lines,file.path(out,'component_report.md'),useBytes=TRUE)
packages <- c('ggplot2','readr','jsonlite','patchwork')
write_tsv(data.frame(process='PANGENOME_COMPONENT_PLOTS',tool=c('R',packages),
    version=c(as.character(getRversion()),vapply(packages,function(p) as.character(packageVersion(p)),character(1)))),file.path(out,'component_plot_versions.tsv'))
