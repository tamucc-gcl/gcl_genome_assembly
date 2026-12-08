suppressPackageStartupMessages({library(ggplot2);library(readr)})
root <- commandArgs(TRUE)[1]
folders <- list.dirs(root,recursive=FALSE,full.names=TRUE)
stopifnot(length(folders)>0)
classes <- c(haplotype_private='Haplotype-private',individual_private_multi_haplotype='Individual-private',
             shared_accessory='Shared accessory',shared_control='Matched core')
read <- function(folder,name) read_tsv(file.path(folder,name),show_col_types=FALSE,
    col_types=cols(.default=col_character()),na='')
collect <- function(folder) {
    regions <- read(folder,'regions.tsv')
    stopifnot(all(regions$category %in% names(classes)),!anyDuplicated(regions$region_id))
    assemble <- function(name,column,target,method) {
        if(!file.exists(file.path(folder,name))) return(NULL)
        x <- read(folder,name)
        x <- x[x$relation=='other_individual',]
        if(!nrow(x)) return(NULL)
        idx <- match(x$region_id,regions$region_id)
        stopifnot(!anyNA(idx),all(x$category==regions$category[idx]),all(x$source_individual==basename(folder)),
                  !anyDuplicated(x[c('region_id',target)]))
        values <- as.numeric(x[[column]])
        stopifnot(all(is.na(x[[column]]) | is.finite(values)),all(is.na(values) | (values>=0 & values<=1)))
        data.frame(method=method,category=x$category,value=values)
    }
    availability <- read(folder,'read_availability.tsv')
    other <- availability$individual!=basename(folder)
    list(unavailable=sum(other & availability$status!='available'),
         counts=table(factor(regions$category,levels=names(classes))),
         values=rbind(assemble('assembly_evidence.tsv','matching_query_fraction','target_assembly','Other assemblies'),
                      assemble('read_kmer_evidence.tsv','fraction_observed','read_individual','Other read sets')))
}
parts <- lapply(folders,collect)
counts <- Reduce('+',lapply(parts,'[[','counts'))
data <- do.call(rbind,lapply(parts,'[[','values'))
grid <- expand.grid(category=names(classes),method=c('Other assemblies','Other read sets'),stringsAsFactors=FALSE)
summary <- do.call(rbind,lapply(seq_len(nrow(grid)),function(i) {
    g <- grid[i,]
    v <- data$value[data$category==g$category & data$method==g$method]
    z <- v[is.finite(v)]
    data.frame(g,windows=as.integer(counts[g$category]),assessed_pairs=length(z),undefined_pairs=sum(is.na(v)),
               median_fraction=if(length(z)) median(z) else NA_real_)
}))
write_tsv(summary,file.path(root,'cohort_support.tsv'))
# Each target has one observation per window. Equal-width bins include zero and one.
histogram <- do.call(rbind,lapply(seq_len(nrow(summary)),function(i) {
    g <- summary[i,]
    v <- data$value[data$category==g$category & data$method==g$method]
    n <- tabulate(pmin(20L,1L+floor(20*v[is.finite(v)])),nbins=20)
    stopifnot(sum(n)==g$assessed_pairs)
    data.frame(category=g$category,method=g$method,lower=0:19/20,upper=1:20/20,pairs=n,
               pct=if(g$assessed_pairs) 100*n/g$assessed_pairs else NA_real_)
}))
write_tsv(histogram,file.path(root,'cohort_support_bins.tsv'))
for_plot <- function(d) {
    d$category <- factor(d$category,names(classes),paste0(classes,'\n',format(as.integer(counts),trim=TRUE,big.mark=','),' windows'))
    d
}
summary$label <- ifelse(summary$assessed_pairs==0,'No measurements',
    sprintf('%s pairs   /   median %.1f%%',format(summary$assessed_pairs,trim=TRUE,big.mark=','),100*summary$median_fraction))
p <- ggplot(for_plot(histogram),aes(x=100*(lower+.025),y=pct,fill=method))+
    geom_col(width=4.7,na.rm=TRUE)+
    geom_text(data=for_plot(summary),aes(label=label),x=1,y=91,hjust=0,inherit.aes=FALSE,size=3.5)+
    facet_grid(category~method,switch='y',labeller=labeller(method=c('Other assemblies'='Matching query bases (%)',
        'Other read sets'='Distinct window k-mers detected (%)')))+
    scale_fill_manual(values=c('#22678a','#00796e'))+guides(fill='none')+
    scale_x_continuous(breaks=seq(0,100,25),limits=c(0,100),expand=expansion(mult=.01))+
    scale_y_continuous(breaks=c(0,50,100),limits=c(0,100))+
    theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),strip.text.y.left=element_text(angle=0),
        strip.placement='outside',panel.spacing=grid::unit(.9,'lines'),plot.title.position='plot')+
    labs(title='Sequence support in other individuals',subtitle='Each comparison pairs one sampled window with one assembly or one individual’s read set.',
         y='Comparisons within class (%)',x=NULL)
ggsave(file.path(root,'cohort_support.png'),p,width=12,height=7.5,dpi=170,bg='white')
file <- file.path(root,'private_evidence_report.md')
lines <- readLines(file)
first <- grep('^## ',lines)[1]
stopifnot(!is.na(first))
writeLines(c(lines[1],'','![Sequence support in other individuals](cohort_support.png)','',
    sprintf('Across %d focal individuals, %d of %d candidate windows had a matched core control. Missing read databases excluded %d focal–target pairs.',
        length(parts),counts['shared_control'],sum(counts)-counts['shared_control'],sum(vapply(parts,'[[',numeric(1),'unavailable'))),'',
    'Each panel uses all measured window and target pairs in that class. Assembly comparisons count each target haplotype separately. Read comparisons count each available individual once per window. Missing databases and undefined fractions are excluded. Bins span five percentage points and include 100% in the final bin.','',
    'Individual-private windows occur in multiple haplotypes of one individual. Matched core windows provide a comparison. Sequence similarity and k-mer detection can reflect repeated sequence and do not establish the same genomic location.','',
    '[Window and comparison counts](cohort_support.tsv) · [Histogram values](cohort_support_bins.tsv)','',lines[first:length(lines)]),file)
