#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(readr);library(jsonlite)})
root <- commandArgs(trailingOnly=TRUE)[[1]]
scope <- fromJSON(file.path(root,'read_qc_scope.json'))
status <- read_tsv(file.path(root,'read_qc_status.tsv'),show_col_types=FALSE)
files <- list.files(file.path(root,'cases'),'read_qc_summary.tsv$',recursive=TRUE,full.names=TRUE)
expected <- if(is.data.frame(scope$cases)) nrow(scope$cases) else length(scope$cases)
if(length(files)!=expected) stop('Missing/extra current-cohort read-QC results')
lines <- c('# Sampled HiFi read-to-graph QC','',paste0('Status: ',scope$status,'.'),'',
  sprintf('Mapper: %s. Biological CLIP GBZ SHA-256: `%s`.',scope$mapper,scope$gbz_sha256),'',
  sprintf('One whole-read subset per contributing individual: %s reads. Reads are selected by seeded read-ID hashes over the complete individual HiFi FASTQ. No haplotype duplication or Hi-C substitution.',scope$count),'',
  '| Individual | Input status | Reason |','| --- | --- | --- |')
for(i in seq_len(nrow(status))) lines <- c(lines,sprintf('| %s | %s | %s |',status$sample[i],status$status[i],ifelse(is.na(status$reason[i]),'',status$reason[i])))
versions <- data.frame(process='PANGENOME_READ_QC',tool=c('R','ggplot2','readr','jsonlite'),
  version=c(as.character(getRversion()),as.character(packageVersion('ggplot2')),as.character(packageVersion('readr')),as.character(packageVersion('jsonlite'))))
if(length(files)) {
  summaries <- lapply(files,function(f) {
    x <- read_tsv(f,show_col_types=FALSE);directory <- dirname(f)
    timing <- fromJSON(file.path(directory,'mapping.json'));sampling <- fromJSON(file.path(directory,'sampling.json'))
    stopifnot(x$gbz_sha256==scope$gbz_sha256,x$sample==sampling$sample,x$reads==scope$count,
      sampling$seed==scope$seed,timing$exit_code==0,x$mapper==scope$mapper)
    x$mapping_wall_minutes <- timing$wall_seconds/60
    x$mapping_peak_rss_gib <- timing$peak_rss_kib/1024^2
    x$reused_alignment <- file.exists(file.path(directory,'reuse.json'))
    x$evidence <- substring(directory,nchar(root)+2)
    x
  })
  summary <- do.call(rbind,summaries)
  stopifnot(!anyDuplicated(summary$sample),setequal(summary$sample,status$sample[status$status=='ready']))
  write_tsv(summary,file.path(root,'read_qc_cohort.tsv'))
  accounting <- rbind(data.frame(sample=summary$sample,category='Matching graph bases',fraction=summary$matching_query_fraction),
    data.frame(sample=summary$sample,category='Substitutions',fraction=summary$paired_query_fraction-summary$matching_query_fraction),
    data.frame(sample=summary$sample,category='Not paired',fraction=1-summary$paired_query_fraction))
  if(any(accounting$fraction < -1e-10)) stop('Invalid base accounting')
  accounting$category <- factor(accounting$category,levels=c('Matching graph bases','Substitutions','Not paired'))
  theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),legend.position='bottom'))
  metrics <- c('Reads mapped','Matching bases','Substitutions','Unpaired bases')
  dots <- rbind(data.frame(sample=summary$sample,category=metrics[1],fraction=summary$mapped_reads/summary$reads),
                transform(accounting,category=metrics[as.integer(category)+1]))
  dots$category <- factor(dots$category,levels=metrics)
  dots$pct <- 100*pmax(0,dots$fraction)
  p <- ggplot(dots,aes(pct,sample,colour=category))+
    geom_point(size=3.4)+facet_wrap(~category,nrow=1,scales='free_x')+
    geom_text(aes(label=sprintf('%.2f%%',pct)),hjust=-.2,size=3.4,colour='#18344a')+
    scale_colour_manual(values=c('#345980','#007873','#a35519','#804789'))+guides(colour='none')+
    scale_x_continuous(expand=expansion(mult=c(.09,.58),add=.001),
      breaks=function(lim) {b <- pretty(lim,n=4);b[b>=0 & b<=100]})+
    theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),strip.text=element_text(face='bold'),
        panel.spacing=grid::unit(1.6,'lines'),plot.title.position='plot')+
    labs(x='Percentage within individual (independent scales)',y=NULL,title='HiFi read agreement with the graph',
         subtitle=sprintf('%s reads per individual  /  %s. Mapping counts reads. The remaining panels divide all sampled bases into three groups.',format(scope$count,big.mark=','),scope$mapper))
  ggsave(file.path(root,'read_qc_bases.png'),p,bg='white',width=13,height=max(4,.45*nrow(summary)+1.9),dpi=160)
  footprints <- do.call(rbind,lapply(files,function(f)read_tsv(file.path(dirname(f),'read_qc_chromosomes.tsv'),show_col_types=FALSE)))
  stopifnot(all(abs(tapply(footprints$fraction,footprints$sample,sum)-1)<1e-10))
  write_tsv(footprints,file.path(root,'read_qc_chromosome_counts.tsv'))
  labels <- unique(footprints$label)
  numbered <- grepl('^chr[0-9]+$',labels)
  ordered <- c(labels[numbered][order(as.integer(sub('^chr','',labels[numbered])))],sort(labels[!numbered]))
  footprints$label <- factor(footprints$label,levels=rev(ordered))
  p <- ggplot(footprints,aes(sample,label,fill=100*fraction))+geom_tile(colour='white')+
    scale_y_discrete(labels=function(x) {
      names <- c(ambiguous_reference_nodes='Ambiguous reference label',multiple_reference_labels='Multiple reference labels',
        no_reference_nodes='No reference-path nodes',reference_unplaced='Unplaced reference',reference_composite='Composite reference',unmapped='Unmapped')
      result <- unname(names[x]);ifelse(is.na(result),x,result)
    })+
    scale_fill_gradient(low='#F7FBFF',high='#08519C')+labs(x=NULL,y='Reference-path\nchromosome footprint',fill='Reads (%)')+
    theme(axis.text.x=element_text(angle=30,hjust=1))
  ggsave(file.path(root,'read_qc_chromosomes.png'),p,width=max(8,.8*nrow(summary)+4),height=max(4,.24*length(unique(footprints$label))+1.8),dpi=160)
  lines <- c(lines,'','![Sampled read-base accounting](read_qc_bases.png)','',
    'Matching bases are query positions with an exact graph-base match. Substitutions are query bases paired with a different graph base. Not paired includes insertions and query bases outside emitted alignments. Every sampled read base contributes once. Native cs/cg edit scripts define these counts; query coordinates are unioned across all records, preventing overlap from multiplying bases. Native query-span/block-length fields are not substituted for base pairing.','',
    '[Cohort measurements](read_qc_cohort.tsv) · [Input status](read_qc_status.tsv)','',
    '## Reference-chromosome footprints','',
    '![Reference-chromosome footprints](read_qc_chromosomes.png)','',
    'Each sampled read contributes one count. Labels come from reference paths in the exact mapped GBZ internal node space; no ODGI ID substitution is used. A read with nodes on multiple reference labels or shared ambiguous nodes stays explicit. A named footprint may also include graph nodes absent from the reference paths; the per-read table flags this. Unplaced/composite reference paths, nodes absent from reference paths and unmapped reads remain explicit. These are read footprints, not normalized chromosome coverage, physical read coordinates or validation of private-sequence absence.','',
    '[All chromosome counts](read_qc_chromosome_counts.tsv)','',
    '## Retained evidence','',
    '| Individual | Reads with any alignment | Paired query bp (%) | Matching query bp (%) | Multiple-record reads | Mapping minutes | Peak RSS GiB | Reused | Evidence |',
    '| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |')
  for(i in seq_len(nrow(summary))) {
    x <- summary[i,];d <- x$evidence
    lines <- c(lines,sprintf('| %s | %s / %s | %.2f | %.2f | %s | %.2f | %.1f | %s | [Reads](%s/read_qc_per_read.tsv), [GAF](%s/alignments.gaf.gz), [sampling](%s/sampling.json), [command/timing](%s/mapping.json), [reference scope](%s/chromosome_scope.json) |',
      x$sample,x$mapped_reads,x$reads,100*x$paired_query_fraction,100*x$matching_query_fraction,x$multi_record_reads,
      x$mapping_wall_minutes,x$mapping_peak_rss_gib,x$reused_alignment,d,d,d,d,d))
    version <- readLines(file.path(root,d,'mapper_version.txt'),warn=FALSE)[1]
    versions <- rbind(versions,data.frame(process='PANGENOME_READ_QC',tool=x$mapper,version=version))
    versions <- rbind(versions,as.data.frame(read_tsv(file.path(root,d,'reference_versions.tsv'),show_col_types=FALSE)))
  }
  lines <- c(lines,'','Mapping times include native graph loading/seeding and alignment; reused rows show the original measured mapping resources. They exclude shared index construction and current summarization. Source commands, mapper versions and retained alignments remain available.','',
    'Any emitted alignment can be very short. Low paired/matching fraction can reflect mapper limitations, repeats, split reads or graph representation. Multiple records are not automatically errors; MAPQ is not assumed comparable between methods and 255 means unavailable. Contributing reads provide consistency evidence, not an independent truth set. No automatic biological pass/fail or second-pass routing is applied.','')
  index <- fromJSON(file.path(root,'index/index.json'))
  lines <- c(lines,'## Shared preparation','',
    if(!is.null(index$wall_seconds)) sprintf('Native index construction: %.2f minutes; %.1f GiB peak RSS. These are original measurements when the index bundle is reused.',index$wall_seconds/60,index$peak_rss_kib/1024^2) else 'No separate mapper index required; GraphAligner preparation is included in mapping.',
    '',paste0('Index bundle reused: ',file.exists(file.path(root,'index/reuse.json')),'.'),'',
    '[Index measurement/command](index/index.json) · [Exact graph/index fingerprints](index/sha256.tsv) · [Input scope](read_qc_scope.json)','')
} else lines <- c(lines,'','No eligible HiFi input for this cohort; no indexes or mappings were requested.','')
writeLines(lines,file.path(root,'read_qc_report.md'),useBytes=TRUE)
write_tsv(unique(versions),file.path(root,'read_qc_versions.tsv'))
