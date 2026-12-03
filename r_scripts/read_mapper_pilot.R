#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(readr);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[[1]], mustWork=TRUE)
scope <- fromJSON(file.path(root, 'scope.json'))
files <- list.files(file.path(root, 'cases'), 'summary.tsv$', recursive=TRUE, full.names=TRUE)
stopifnot(length(files) == 2 * length(scope$selected_samples))
cases <- lapply(files, function(f) {
  x <- read_tsv(f, show_col_types=FALSE)
  directory <- dirname(f)
  timing <- fromJSON(file.path(directory, 'mapping.json'))
  sampling <- fromJSON(file.path(directory, 'sampling.json'))
  stopifnot(timing$exit_code == 0, sampling$sample == x$sample,
            sampling$sampled_reads == x$reads, sampling$sampled_reads == scope$reads_per_sample)
  x$wall_minutes <- timing$wall_seconds / 60
  x$cpu_hours <- timing$cpu_seconds / 3600
  x$peak_rss_gib <- timing$peak_rss_kib / 1024^2
  x$reads_sha256 <- sampling$reads_sha256
  x$source_sha256 <- sampling$source_sha256
  x$case_directory <- substring(directory, nchar(root) + 2)
  x
})
summary <- do.call(rbind, cases)
stopifnot(!anyDuplicated(paste(summary$sample, summary$mapper)),
          setequal(summary$sample, scope$selected_samples))
for(s in scope$selected_samples) {
  x <- summary[summary$sample == s, ]
  stopifnot(setequal(x$mapper, c('giraffe','graphaligner')),
            length(unique(x$reads_sha256)) == 1,
            length(unique(x$reads_ledger_sha256)) == 1,
            length(unique(x$source_sha256)) == 1)
}
write_tsv(summary, file.path(root,'comparison.tsv'))
theme_set(theme_bw(base_size=11) + theme(panel.grid.minor=element_blank(), legend.position='bottom'))
palette <- c(giraffe='#0072B2',graphaligner='#D55E00')
long <- do.call(rbind, lapply(c('mapped_fraction','aligned_query_fraction','record_weighted_identity'), function(metric) {
  data.frame(sample=summary$sample,mapper=summary$mapper,metric=metric,value=summary[[metric]])
}))
long$metric <- factor(long$metric, levels=c('mapped_fraction','aligned_query_fraction','record_weighted_identity'),
  labels=c('Reads with an alignment (%)','Sampled query bp aligned (%)','Identity across alignment records (%)'))
p <- ggplot(long,aes(sample,value*100,colour=mapper,group=mapper)) +
  geom_point(position=position_dodge(width=.5),size=2.6) + coord_flip() +
  facet_wrap(~metric,nrow=1) + scale_colour_manual(values=palette) +
  scale_y_continuous(limits=c(0,100)) + labs(x=NULL,y=NULL,colour='Mapper')
ggsave(file.path(root,'mapping_summary.png'),p,width=12,height=max(3.6,.45*length(scope$selected_samples)+1.4),dpi=160)
performance <- do.call(rbind,lapply(c('wall_minutes','peak_rss_gib'),function(metric) {
  data.frame(sample=summary$sample,mapper=summary$mapper,metric=metric,value=summary[[metric]])
}))
performance$metric <- factor(performance$metric,levels=c('wall_minutes','peak_rss_gib'),labels=c('Mapping wall time (minutes)','Peak resident memory (GiB)'))
p <- ggplot(performance,aes(sample,value,colour=mapper)) + geom_point(position=position_dodge(width=.5),size=2.6) +
  coord_flip() + facet_wrap(~metric,scales='free_x') + scale_colour_manual(values=palette) +
  labs(x=NULL,y=NULL,colour='Mapper')
ggsave(file.path(root,'mapping_resources.png'),p,width=10,height=max(3.6,.45*length(scope$selected_samples)+1.4),dpi=160)
index <- fromJSON(file.path(root,'index/index.json'))
export <- fromJSON(file.path(root,'index/export.json'))
lines <- c('# HiFi read-to-graph mapper pilot','',
  'Matched subsets of contributing individuals’ reads mapped to the biological CLIP graph. This is a bounded consistency and resource comparison, not independent assembly validation or a production mapper selection.','',
  sprintf('Graph SHA-256: `%s`. Seed: `%s`; %s whole HiFi reads per individual.',scope$gbz_sha256,scope$seed,scope$reads_per_sample),
  'Sampling scans the entire published HiFi FASTQ and keeps the smallest seeded read-ID hashes without replacement. Both mappers receive the identical retained FASTQ; no Hi-C reads are substituted.','',
  '![Mapping measurements](mapping_summary.png)','',
  'Read mapping uses every sampled read as its denominator, including reads omitted from GAF. Aligned query bp are the union of query intervals per read, including all emitted alignments. Record-weighted identity is the sum of GAF matches divided by the sum of alignment block lengths; overlapping records can contribute more than once. It is not a truth-set accuracy estimate.','',
  '![Mapping resources](mapping_resources.png)','',
  'Mapping wall time includes graph loading, seeding setup and alignment. Giraffe reuses its separate indexes. GraphAligner’s standard minimizer setup occurs within each mapping job; no artificial separate index benchmark is reported. Both receive the same alignment-thread count; the allocation reserves two additional CPUs for GraphAligner IO. Cold/warm filesystem caches and shared-storage contention are uncontrolled; these are single-run observations, not precise comparative speed estimates.','',
  '| Shared preparation | Wall minutes | CPU hours | Peak RSS GiB |',
  '| --- | ---: | ---: | ---: |',
  sprintf('| Giraffe long-read indexes | %.2f | %.2f | %.2f |',index$wall_seconds/60,index$cpu_seconds/3600,index$peak_rss_kib/1024^2),
  sprintf('| Same-GBZ GFA export for GraphAligner | %.2f | %.2f | %.2f |',export$wall_seconds/60,export$cpu_seconds/3600,export$peak_rss_kib/1024^2),'',
  'Giraffe uses the native `hifi` preset and long-read indexes. GraphAligner uses `-x vg --precise-clipping 0.9`, following its HiFi recommendation. The graph is exported with `vg convert -f --no-translation` from the unchanged input GBZ, preserving its internal numeric node space. The supplied GBZ is checked before and after indexing.','',
  'Multiple emitted records can reflect split alignments or alternative placements; their count alone is not a calibrated ambiguity score. Primary/secondary tags are retained when emitted; untyped records remain untyped. MAPQ 255 is unavailable, and numeric MAPQ is not assumed calibrated between tools. Per-read tables retain these fields.','',
  'Chromosome support is not inferred in this first pilot: the accepted ODGI component IDs have not been proven equivalent to GBZ internal node IDs. Any later regional support analysis requires a verified coordinate translation. This read subset cannot establish absence of private sequence.','',
  '[Comparison table](comparison.tsv) · [Scope and source graph identity](scope.json) · [Index timing](index/index.json) · [Graph and index checksums](index/sha256.tsv)','',
  '## Retained alignments and measurements','',
  '| Individual | Mapper | Evidence |', '| --- | --- | --- |')
for(i in seq_len(nrow(summary))) {
  x <- summary[i,];d <- x$case_directory
  lines <- c(lines,sprintf('| %s | %s | [Per-read table](%s/per_read.tsv), [GAF](%s/alignments.gaf.gz), [timing/command](%s/mapping.json), [sampling](%s/sampling.json), [stderr](%s/mapping.stderr) |',x$sample,x$mapper,d,d,d,d,d))
}
writeLines(lines,file.path(root,'mapper_report.md'),useBytes=TRUE)
writeLines(c('tool\tversion',paste('R',getRversion(),sep='\t'),
  paste('ggplot2',packageVersion('ggplot2'),sep='\t'),paste('readr',packageVersion('readr'),sep='\t'),
  paste('jsonlite',packageVersion('jsonlite'),sep='\t')),file.path(root,'plot_versions.tsv'))
