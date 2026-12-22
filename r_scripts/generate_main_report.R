# Main report presentation. All inputs are explicit current-run artifacts.
suppressPackageStartupMessages({library(tidyverse);library(jsonlite);library(patchwork)})
argv <- commandArgs(trailingOnly=TRUE)
if(length(argv)!=1) stop('Supply report_spec.json')
spec <- fromJSON(argv[[1]],simplifyVector=FALSE)
out <- 'reports/main'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
chars <- function(x) unlist(x,use.names=FALSE)
optional_tsv <- function(path) {
    if(is.null(path) || !file.exists(path) || grepl('^NO_',basename(path))) return(tibble())
    read_delim(path,delim=if(grepl('\\.csv$',path)) ',' else '\t',
               col_types=cols(.default=col_character()),show_col_types=FALSE)
}
cell <- function(x) {
    x <- ifelse(is.na(x),'Not measured',as.character(x))
    str_replace_all(str_replace_all(x,'[\r\n]+',' '),fixed('|'),'\\|')
}
md_table <- function(x) {
    if(nrow(x)==0) return(character())
    c(paste0('| ',paste(cell(names(x)),collapse=' | '),' |'),
      paste0('| ',paste(rep('---',ncol(x)),collapse=' | '),' |'),
      apply(x,1,function(r) paste0('| ',paste(cell(r),collapse=' | '),' |')))
}
link <- function(label,path) paste0('[',label,'](',str_replace_all(path,' ','%20'),')')
report_label <- function(paths) {
    labels <- c(clipping_report.md='Graph sequence accounting',source_report.md='Assembly representation and review flags',
        sequence_graph_audit.md='Source-coordinate validation',comparison_report.md='Haplotype similarity and comparisons',
        regional_report.md='Chromosome-level sharing',regional_figures.md='Chromosome sharing figures',
        sharing_report.md='Core and accessory sequence sharing',sharing_figures.md='Sharing and growth figures',
        variant_report.md='Variant export audit',pangenome_input_report.md='Graph inputs and eligibility',
        pangenome_build_report.md='Graph construction',pangenome_report.md='Graph summary',
        graph_qc_report.md='Graph structure and MultiQC',gretl_report.md='Group comparisons (Gretl)',
        node_degree_report.md='Node-degree distribution',component_report.md='Component/chromosome correspondence',read_qc_report.md='Sampled read-to-graph consistency',graph_evidence_report.md='Carrier depth and retained graph scope',
        variability_report.md='Observed-cohort growth variability',growth_model_report.md='Descriptive accumulation model',
        private_evidence_report.md='Private/accessory sequence support',swave_pilot_report.md='Swave structural variation',
        sequence_accounting.md='Input sequence accounting',sv_summary.md='Structural variation figures and measurements',
        pilot_report.md='Canonical k-mer accumulation (Pangrowth)')
    result <- unname(labels[basename(paths)])
    ifelse(is.na(result),str_to_sentence(str_replace_all(tools::file_path_sans_ext(basename(paths)),'_',' ')),result)
}
density_note <- 'Each 1 Mb window counts sites with at least one Swave call once, even when several alleles were called. Rates use the actual window length. Low density can reflect limited graph representation or fewer eligible sites. Blank space lies beyond the sequence end.'
graph_highlights <- function(rows) {
    panel <- function(report,image,label,caption) {
        i <- match(report,basename(rows$path))
        if(is.na(i) || is.null(rows$content) || !isTRUE(str_detect(rows$content[[i]],fixed(paste0('(',image,')'))))) return(character())
        c(paste0('![',label,'](',dirname(rows$path[[i]]),'/',image,')'),'',caption,'')
    }
    c(panel('comparison_report.md','haplotype_pcoa.png','Haplotype PCoA',
            'Nearby haplotypes share more graph sequence in this two-axis view. Assembly fragmentation and missing sequence can also affect separation.'),
      panel('swave_pilot_report.md','sv_density.png','Swave sites per Mb',density_note))
}
graph_measurement <- function(measurements,name) {
        x <- measurements |> filter(basename(path)==name)
        if(nrow(x)) read_tsv(I(x$content[[1]]),show_col_types=FALSE) else tibble()
    }
graph_overview <- function(measurements,members,sources,flagged) {
    stats <- graph_measurement(measurements,'graph_qc_summary.tsv')
    metric <- function(name) {
        if(!nrow(stats)) return('Unavailable')
        values <- as.numeric(stats$value[stats$metric==name])
        if(length(values)!=1 || !is.finite(values)) return('Unavailable')
        if(name=='length') sprintf('%.1f',values/1e6) else format(values,big.mark=',',scientific=FALSE,trim=TRUE)
    }
    reads <- graph_measurement(measurements,'read_qc_cohort.tsv')
    eligible <- if('chromosome_scale' %in% names(sources)) filter(sources,chromosome_scale=='yes') else tibble()
    c(
        md_table(tibble(Individuals=n_distinct(members$sample),Haplotypes=nrow(members),
            'Distinct CLIP sequence (Mb)'=metric('length'),Components=metric('components'),
            'Paths for review'=if(nrow(eligible)) sprintf('%d of %d',nrow(flagged),nrow(eligible)) else 'Unavailable',
            'Matching HiFi bases'=if(nrow(reads)) paste0(paste(sprintf('%.2f',100*range(reads$matching_query_fraction)),collapse='–'),'%') else 'Unavailable')),'',
        if(nrow(reads)) sprintf('%s sampled HiFi reads across %d individuals.',format(sum(reads$reads),big.mark=',',scientific=FALSE),nrow(reads)),'')
}
graph_qc_hub <- function(rows,flagged,sources,measurements,members,taxid,audit=NULL,
                         overview=graph_overview(measurements,members,sources,flagged)) {
    target <- function(name) {
        match <- rows$path[basename(rows$path)==name]
        if(length(match)) link(report_label(match[[1]]),paste0('../../',match[[1]])) else 'Not available in this run'
    }
    available <- function(name) name %in% basename(rows$path)
    figures <- function(name,select=NULL,exclude=character()) {
        selected <- rows[basename(rows$path)==name,]
        if(!nrow(selected) || !'content' %in% names(selected)) return(character())
        text <- selected$content[[1]]
        if(is.na(text) || !nzchar(text)) return(character())
        matches <- str_match_all(text,'!?\\[[^\\]]*\\]\\(([^)]+\\.png)\\)')[[1]]
        if(!nrow(matches)) return(character())
        urls <- unique(matches[,2])
        urls <- urls[!str_detect(urls,'^(?:[A-Za-z][A-Za-z0-9+.-]*:|/)')]
        if(!is.null(select)) urls <- urls[basename(urls) %in% select]
        urls <- urls[!basename(urls) %in% exclude]
        unlist(lapply(urls,function(url) c(paste0('![',report_label(selected$path[[1]]),'](../../',dirname(selected$path[[1]]),'/',url,')'),'')),use.names=FALSE)
    }
    details <- function(title,body) if(length(body)) c(paste0('<details><summary>',title,'</summary>'),'',body,'','</details>','') else character()
    prov <- graph_measurement(measurements,'graph_qc_provenance.tsv')
    status <- tibble(Analysis=c('Source representation','Intrinsic graph structure','Group comparisons (Gretl)',
        'Relationships (PCoA/tree)','Sharing and accumulation',
        'Component / chromosome correspondence','Read-to-graph consistency','Interpreted structural variation',
        'Private/accessory support','Pangrowth'),
        Status=c(if(!nrow(sources)) 'Unavailable' else if(nrow(flagged)) paste(nrow(flagged),'review entries') else 'Completed; no review entries',
            if(available('graph_qc_report.md')) 'Completed; descriptive metrics' else 'Unavailable',
            if(available('gretl_report.md')) 'Completed' else if(isFALSE(spec$run$gretl_enabled)) 'Disabled' else 'Unavailable',
            if(available('comparison_report.md')) 'Completed' else if(isFALSE(spec$run$relationships_enabled)) 'Disabled' else 'Unavailable',
            if(available('sharing_figures.md')) 'Completed' else if(isFALSE(spec$run$sharing_enabled)) 'Disabled' else 'Unavailable',
            if(available('component_report.md')) 'Completed; descriptive correspondence' else 'Unavailable',
            if(available('read_qc_report.md')) {
                text <- rows$content[basename(rows$path)=='read_qc_report.md'][[1]]
                state <- str_match(text,'Status: (completed|partial|skipped)')[,2]
                if(is.na(state)) 'Unavailable; missing status' else switch(state,completed='Completed; sampled HiFi',partial='Partial; some HiFi inputs unavailable',skipped='Skipped; no eligible HiFi')
            } else if(isFALSE(spec$run$read_qc_enabled)) 'Disabled' else 'Unavailable',
            if(available('swave_pilot_report.md')) 'Completed; all eligible top-level sites' else if(isTRUE(spec$run$swave_enabled)) 'Unavailable' else 'Disabled (optional)',
            if(available('private_evidence_report.md')) 'Completed for sampled windows' else if(isTRUE(spec$run$private_enabled)) 'Unavailable' else 'Disabled (optional)',
            if(available('pilot_report.md')) 'Completed; whole-CLIP k-mers' else if(isTRUE(spec$run$pangrowth_enabled)) 'Unavailable' else 'Disabled (optional; default off)'))
    reads <- graph_measurement(measurements,'read_qc_cohort.tsv')
    eligible <- if('chromosome_scale' %in% names(sources)) filter(sources,chromosome_scale=='yes') else tibble()
    result <- c('## Overview','',overview,
        details('Analysis scope and availability',md_table(status)),
        details('Contributing haplotypes by individual',md_table(members |> group_by(sample) |>
            summarise(Haplotypes=paste(sort(haplotype),collapse=', '),.groups='drop') |> rename(Individual=sample))),

        '[QC and input representation](#graph-qc-and-input-representation) · [Composition, relationships and variation](#pangenome-composition-relationships-and-variation)','',
        'Completion indicates that the analysis produced measurements. Biological validation requires independent evidence.','',
        '## Graph QC and input representation','','### Assembly-to-graph accounting','')
    complete_source <- !is.null(audit$input_sequences) && nrow(sources)==audit$input_sequences
    required <- c('assembly','sequence','source_bp','clip_retained_path_bp')
    if(complete_source && all(required %in% names(sources))) {
        if(anyDuplicated(sources[c('assembly','sequence')])) stop('Duplicate source-accounting identity')
        for(name in c('full_W_coordinate_span_bp','gaf_query_covered_bp','paf_query_covered_bp'))
            if(!name %in% names(sources)) sources[[name]] <- NA_real_
        sources <- sources |> mutate(across(all_of(c('source_bp','clip_retained_path_bp','full_W_coordinate_span_bp',
            'gaf_query_covered_bp','paf_query_covered_bp')),as.numeric))
        complete_sum <- function(x) if(anyNA(x)) NA_real_ else sum(x)
        accounting <- sources |> group_by(assembly) |> summarise(input_bp=sum(source_bp),clip_path_bp=complete_sum(clip_retained_path_bp),
            full_w_span_bp=if(all(is.na(full_W_coordinate_span_bp))) NA_real_ else sum(full_W_coordinate_span_bp,na.rm=TRUE),
            full_w_measured_sequences=sum(!is.na(full_W_coordinate_span_bp)),source_sequences=n(),
            gaf_covered_bp=if(all(is.na(gaf_query_covered_bp))) NA_real_ else sum(gaf_query_covered_bp,na.rm=TRUE),
            gaf_assessed_source_bp=sum(source_bp[!is.na(gaf_query_covered_bp)]),
            paf_covered_bp=if(all(is.na(paf_query_covered_bp))) NA_real_ else sum(paf_query_covered_bp,na.rm=TRUE),
            paf_assessed_source_bp=sum(source_bp[!is.na(paf_query_covered_bp)]),.groups='drop')
        filename <- paste0('pangenome_accounting_',taxid,'.tsv')
        write_tsv(accounting,file.path(out,filename))
        result <- c(result,md_table(accounting |> transmute(Assembly=assembly,`Input (Mb)`=sprintf('%.1f',input_bp/1e6),
            `CLIP path traversal (Mb)`=if_else(is.na(clip_path_bp),NA_character_,sprintf('%.1f',clip_path_bp/1e6)))),'',
            'Input is the assembly length before graph construction. CLIP path traversal sums the graph sequence visited by each retained path, counting each visit. The difference cannot isolate how many bases clipping removed.','',
            details('Source-coordinate coverage and FULL coordinate spans',c(link('Accounting table and assessed denominators',filename),'',
                'FULL is the graph before clipping. For each source sequence, overlapping walk coordinates (GFA W records) are counted once. GAF and PAF coverage likewise count overlapping query intervals once. Each total covers only the sequences assessed by that method.',
                '',md_table(accounting |> transmute(Assembly=assembly,`Recorded FULL coordinate span (Mb)`=if_else(is.na(full_w_span_bp),NA_character_,sprintf('%.1f',full_w_span_bp/1e6)),
                    `Source sequences with FULL coordinates`=paste(full_w_measured_sequences,source_sequences,sep=' / '),
                    `GAF covered / assessed input (Mb)`=if_else(is.na(gaf_covered_bp),NA_character_,sprintf('%.1f / %.1f',gaf_covered_bp/1e6,gaf_assessed_source_bp/1e6)),
                    `PAF covered / assessed input (Mb)`=if_else(is.na(paf_covered_bp),NA_character_,sprintf('%.1f / %.1f',paf_covered_bp/1e6,paf_assessed_source_bp/1e6)))))))
        if('status' %in% names(sources) && !anyNA(sources$status)) {
            status_names <- c(represented_in_clip='CLIP path present',full_only='FULL path only',
                mapped_but_absent_from_full_and_clip='Mapped, no path in either graph',
                gaf_present_but_no_paf_query_records='GAF only, no path',
                paf_present_but_absent_from_full_and_clip='PAF only, no path',
                reference_path_missing_mapping_not_diagnostic='Reference path absent',
                missing_path_mapping_unavailable='No path, mappings unavailable',
                no_query_records_in_available_mappings='No path or mapping records')
            spans <- sources |> group_by(assembly,status) |>
                summarise(sequences=n(),input_bp=sum(source_bp),.groups='drop')
            filename <- paste0('source_status_',taxid,'.tsv')
            write_tsv(spans,file.path(out,filename))
            totals <- spans |> group_by(status) |> summarise(sequences=sum(sequences),input_bp=sum(input_bp),.groups='drop') |>
                arrange(desc(input_bp)) |> transmute('Source status'=coalesce(unname(status_names[status]),str_replace_all(status,'_',' ')),
                    Sequences=sequences,'Input (Mb)'=sprintf('%.2f',input_bp/1e6),'Input (%)'=if_else(input_bp>0 & input_bp/sum(input_bp)<.0001,'<0.01',sprintf('%.2f',100*input_bp/sum(input_bp))))
            per_assembly <- sources |> group_by(assembly) |>
                summarise(Sequences=n(),'With CLIP path'=sum(status=='represented_in_clip'),
                    'With path (Mb)'=sprintf('%.2f',sum(source_bp[status=='represented_in_clip'])/1e6),
                    'Without CLIP path'=sum(status!='represented_in_clip'),
                    'Without path (Mb)'=sprintf('%.2f',sum(source_bp[status!='represented_in_clip'])/1e6),.groups='drop')
            result <- c(result,'### All source sequences','',md_table(totals),'',
                'Each record contributes its full input length, even when its path is partial. A missing path name does not establish that the DNA is absent from other paths.','',
                details('Sequence counts and input span by assembly',c(md_table(rename(per_assembly,Assembly=assembly)),'',
                    link('Counts and input bases by assembly and status',filename))))
        }
    } else result <- c(result,'Complete source-accounting rows are unavailable in this report; aggregate input/graph totals are not inferred from the review subset.','')
    review <- flagged
    if(nrow(eligible) && complete_source && all(required %in% names(sources))) {
        x <- filter(sources,chromosome_scale=='yes') |>
            mutate(ratio=100*clip_retained_path_bp/source_bp,alert=retention_review=='yes',
                   group=sub('_[0-9]+$','',sequence),group=if_else(str_detect(sequence,fixed('+')),sequence,group))
        labels <- str_sort(unique(x$sequence),numeric=TRUE)
        excluded <- setdiff(unique(sources$assembly),x$assembly)
        x <- mutate(x,label=factor(sub('^chr','',sequence),sub('^chr','',labels)),
                    id=factor(assembly,rev(sort(unique(assembly)))))
        for(page in seq_len(ceiling(length(labels)/26))) {
            block <- x |> filter(ceiling(as.integer(label)/26)==page)
            chart <- ggplot(block,aes(label,id))+
                geom_tile(aes(fill=ratio),colour='white')+
                scale_fill_gradient(low='#e0efed',high='#005c61',limits=c(80,100),oob=scales::squish,na.value='#eeeeee')+
                geom_tile(data=filter(block,alert),fill='#b44718',colour='white')+
                geom_text(aes(label=if_else(is.na(ratio),'NA',sprintf('%.1f%%',ratio)),colour=alert|coalesce(ratio>=90,FALSE)),nudge_y=.14,size=3,fontface='bold')+
                geom_text(aes(label=sprintf('%.1f',source_bp/1e6),colour=alert|coalesce(ratio>=90,FALSE)),nudge_y=-.17,size=2.8)+
                scale_colour_manual(values=c('FALSE'='#18344a','TRUE'='white'))+guides(fill='none',colour='none')+
                scale_y_discrete(drop=FALSE)+theme_minimal(base_size=12)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1))+
                labs(title='Chromosome-scale paths in the retained graph',subtitle='Top   CLIP path / input (%)        Bottom   Input length (Mb)        Orange   Flagged for review',x=NULL,y=NULL)
            img <- sprintf('source_paths_%s_%d.png',taxid,page)
            ggsave(file.path(out,img),chart,width=max(10,3+.54*n_distinct(block$label)),height=2.6+.52*n_distinct(x$id),dpi=150,bg='white',limitsize=FALSE)
            result <- c(result,paste0('![Chromosome-scale path lengths](',img,')'),'')
        }
        result <- c(result,'Blank cells have no eligible record. NA means the path length was unavailable.','',
            'The chromosome panel uses the chromosome set designated by the final assembly eligibility audit. A chromosome label alone does not qualify a fragment.',
            if(length(excluded)) paste0('No chromosome-scale records for ',paste(excluded,collapse=', '),'. Their input sequences remain in the accounting above.'),'')
        review <- x |> semi_join(filter(x,alert),by=c('assembly','group')) |>
            arrange(assembly,group,label) |> group_by(assembly,group) |>
            group_modify(function(z,key) {
                if(nrow(z)==1) return(z)
                bind_rows(z,tibble(sequence=paste(key$group,'total'),source_bp=sum(z$source_bp),
                    clip_retained_path_bp=sum(z$clip_retained_path_bp)))
            }) |> ungroup()
    }
    if(nrow(flagged)) result <- c(result,'**Source-representation review entries**','',
        paste0('Filtered list: chromosome-scale paths retained in CLIP but shorter than ',
            if(!is.null(audit$min_retained_fraction_screen)) sprintf('%.0f%%',100*audit$min_retained_fraction_screen) else 'the configured fraction',
            ' of their input sequence length. Related chromosome-scale fragments are included for context. Totals divide summed path lengths by summed input lengths. Composite records remain separate.'),'',
        if(all(required %in% names(review))) md_table(review |> transmute(Assembly=assembly,Sequence=sequence,
            'Input (Mb)'=sprintf('%.1f',as.numeric(source_bp)/1e6),'CLIP path (Mb)'=sprintf('%.1f',as.numeric(clip_retained_path_bp)/1e6),
            'Path / input'=sprintf('%.1f%%',100*as.numeric(clip_retained_path_bp)/as.numeric(source_bp)))) else md_table(flagged |> select(assembly,sequence,retained_path_fraction)),'',
        'Retained-path ratios are review screens, not measurements of missing DNA. Other source-status findings remain in the full audit.','',
        link('All checked source sequences',paste0('../../pangenome/',taxid,'/representation/source_sequences.tsv')),'')
    result <- c(result,target('source_report.md'),'')
    if(available('component_report.md')) result <- c(result,'### Component/chromosome correspondence','',
        figures('component_report.md','component_chromosome.png'),
        'Cells show distinct graph bp visited by paths with each chromosome label; labels can overlap. Component sizes and original path segments are retained in the evidence. Correspondence is descriptive, not an automatic error call.','',target('component_report.md'),'')
    if(available('read_qc_report.md')) result <- c(result,'### Sampled read-to-graph consistency','',
        figures('read_qc_report.md','read_qc_bases.png'),
        if(nrow(reads)) md_table(reads |> transmute(Individual=sample,'Sampled reads'=reads,'Reads mapped'=sprintf('%.2f%%',100*mapped_reads/reads),'Matching bases'=sprintf('%.2f%%',100*matching_query_fraction))),'',
        'Mapping counts reads with any alignment. Matching bases, substitutions and unpaired bases partition all sampled bases. Unpaired bases include insertions and unaligned sequence. The contributing reads measure consistency with the graph.','',target('read_qc_report.md'),'')
    result <- c(result,'### Group comparisons','',
        figures('gretl_report.md','gretl_groups.png'),
        if(available('gretl_report.md')) 'Distinct graph bp are deduplicated within each group. Individual repeated traversal includes shared homologous sequence; graph orientation alone does not call inversions.' else character(),'',
        target('gretl_report.md'),'',details('Additional Gretl metrics and relative heatmap',figures('gretl_report.md','gretl_heatmap.png')),
        details('Topology, carrier depth and technical QC',c(target('graph_qc_report.md'),'',target('node_degree_report.md'),'',
            figures('node_degree_report.md'),target('graph_evidence_report.md'),'',figures('graph_evidence_report.md'))),
        '## Pangenome composition, relationships and variation','')
    if(available('comparison_report.md')) result <- c(result,'### Relationships among assemblies','',
        figures('comparison_report.md','haplotype_comparison.png'),
        'PCoA and the descriptive tree use graph sequence-sharing distances; they are not a validated species-tree analysis.','',
        target('comparison_report.md'),'',details('Similarity heatmap and downloadable matrices',figures('comparison_report.md','haplotype_similarity.png')))
    if(available('sharing_figures.md')) {
        result <- c(result,'### Sequence sharing','',figures('sharing_figures.md','sharing_partition.png'),
            'Distinct graph bp; individual presence means represented in either included haplotype. Categories describe the observed cohort, not proven biological novelty.','',target('sharing_report.md'),'')
        use_band <- length(figures('variability_report.md'))>0
        result <- c(result,'### Accumulation','',if(use_band) figures('variability_report.md') else figures('sharing_figures.md','growth.png'),
            if(use_band) 'The band describes subsets of the observed cohort, not a population or fitted-model confidence interval. Marginal growth is the difference in expected sequence span between consecutive cohort sizes.' else 'Observed accumulation across the supplied biological units.','',
            target(if(use_band) 'variability_report.md' else 'sharing_figures.md'),'')
        result <- c(result,details('Additional sharing curves and descriptive growth fits',c(
            figures('sharing_figures.md','sharing_histogram.png'),
            target('growth_model_report.md'),'',target('sharing_figures.md'))))
    }
    regional <- rows |> filter(basename(path) %in% c('regional_report.md','regional_figures.md'))
    if(nrow(regional)) result <- c(result,details('Chromosome and haplotype sharing',c(
        'Regional chromosome unions can overlap and must not be summed as a partition.','',
        paste0('- ',map_chr(regional$path,function(p) link(report_label(p),paste0('../../',p)))))))
    if(available('pilot_report.md')) result <- c(result,'### Canonical k-mer accumulation','',
        figures('pilot_report.md'),
        'Whole-CLIP sequence with the same haplotype and individual groupings. Canonical k-mer counts and distinct graph bp are different measurements; k values and counting policies are retained in the detailed report.','',target('pilot_report.md'),'')
    if(available('private_evidence_report.md')) result <- c(result,'### Private/accessory sequence support','',
        figures('private_evidence_report.md','cohort_support.png'),
        'Each window is compared with each other individual’s assemblies and available read set. Bars show the percentage of comparisons in each five-point interval. Individual-private windows occur in multiple haplotypes of one individual. Missing measurements are excluded. Similar sequences can occur at different locations.','',
        target('private_evidence_report.md'),'',details('Recovery and constituent read k-mer measurements by focal individual',figures('private_evidence_report.md',exclude='cohort_support.png')))
    if(available('swave_pilot_report.md')) result <- c(result,'### Structural variation across the graph','',
        str_subset(str_split(rows$content[basename(rows$path)=='swave_pilot_report.md'][[1]],'\n')[[1]],'^Scope |^Call types '),'',
        figures('swave_pilot_report.md',c('native_calls.png','sv_lengths.png','sv_density.png')),density_note,'',
        'Swave can emit multiple allele records per source site. Counts describe records rather than independent events. Original path alleles, source sites with no split call and unique record/genotype join keys are retained. Exact breakpoints, complete cohort frequencies and read validation remain unassessed.','',target('swave_pilot_report.md'),'')
    already_linked <- c('private_evidence_report.md','swave_pilot_report.md','pilot_report.md','source_report.md','component_report.md','read_qc_report.md','gretl_report.md','graph_qc_report.md','node_degree_report.md',
        'graph_evidence_report.md','comparison_report.md','sharing_report.md','sharing_figures.md',
        'variability_report.md','growth_model_report.md','regional_report.md','regional_figures.md')
    technical <- rows |> filter(!basename(path) %in% already_linked)
    result <- c(result,details('Technical validation and provenance',c(
        if(nrow(prov)) paste0('CLIP OG SHA-256: `',prov$sha256[[1]],'`.') else 'Graph identity unavailable in this report.','',
        rows$note[!is.na(rows$note) & nzchar(rows$note)],'',
        paste0('- ',map_chr(technical$path,function(p) link(report_label(p),paste0('../../',p)))))))
    result
}
artifact_rows <- if(length(spec$artifacts)) bind_rows(lapply(spec$artifacts,as_tibble)) else tibble(type=character(),id=character(),path=character(),note=character())
if(!'content' %in% names(artifact_rows)) artifact_rows$content <- rep(NA_character_,nrow(artifact_rows))
if(!'note' %in% names(artifact_rows)) artifact_rows$note <- ''
artifacts <- artifact_rows |> distinct(type,id,path,.keep_all=TRUE) |> arrange(type,id,path)
write_tsv(artifacts |> select(type,id,path,note),file.path(out,'artifact_registry.tsv'))
elig <- fromJSON(spec$eligibility,simplifyVector=FALSE)
assemblies <- map_dfr(elig$assemblies,function(x) tibble(id=x$id,sample=x$sample,taxid=as.character(x$taxid),
    species=if(is.null(x$species)) '' else x$species,
    haplotype=x$haplotype,completion=x$completion,graph_member=isTRUE(x$graph_member),fasta=x$fasta)) |>
    filter(completion=='finalized') |> arrange(taxid,sample,haplotype)
if(anyDuplicated(assemblies$id)) stop('Duplicate finalized identity in report')
species_label <- function(taxid) {
    labels <- unique(assemblies$species[assemblies$taxid==taxid & nzchar(assemblies$species)])
    paste0(if(length(labels)>0) paste0(paste(labels,collapse=' / '),' · ') else '', 'taxid ',taxid)
}
names_data <- map_dfr(chars(spec$name_maps),function(path) optional_tsv(path) |>
    mutate(assembly=sub('\\.name_map\\.tsv$','',basename(path)),length=as.numeric(length)))
if(anyDuplicated(names_data[c('assembly','new_name')])) stop('Duplicate final scaffold identity')
if(!all(names_data$assembly %in% assemblies$id) || any(!is.finite(names_data$length) | names_data$length<=0)) stop('Invalid final name-map inventory')
write_tsv(names_data,file.path(out,'scaffold_inventory.tsv'))
assembly_lengths <- names_data |> group_by(assembly) |>
    summarise(assembly_bp=sum(length),chromosome_assigned_bp=sum(length[str_detect(new_name,'^chr')]),.groups='drop') |>
    left_join(assemblies |> select(assembly=id,sample,haplotype),by='assembly') |>
    mutate(chromosome_assigned_percent=100*chromosome_assigned_bp/assembly_bp)
write_tsv(assembly_lengths,file.path(out,'assembly_lengths.tsv'))

md <- c('# Genome assembly results','',paste0(nrow(assemblies),if(nrow(assemblies)==1) ' finalized assembly from ' else ' finalized assemblies from ',n_distinct(assemblies$sample),if(n_distinct(assemblies$sample)==1) ' individual.' else ' individuals.'),'')
graph_records <- list()
attention <- tibble(Assembly=character(),Area=character(),Item=character(),Issue=character(),Details=character())
sample_capabilities <- if(length(spec$run$samples)) bind_rows(lapply(spec$run$samples,as_tibble)) else tibble(sample=character(),hifi=logical(),hic=logical(),shortread=logical())
if (!'ont' %in% names(sample_capabilities)) sample_capabilities$ont <- rep(FALSE,nrow(sample_capabilities))
has_hic_data <- any(sample_capabilities$hic %in% TRUE)
has_names <- any(startsWith(names_data$new_name,'chr'))
has_pairs <- any(assemblies$haplotype != 'primary')
single_sample <- n_distinct(assemblies$sample)==1
qc_link_title <- if(single_sample) 'Assembly QC details' else 'Interactive QC rankings'
if (any(sample_capabilities$ont)) {
    md <- c(md,'## Oxford Nanopore reads','',
        'Read depth uses ONT alignments. GenomeScope and Merqury use matched shotgun reads where supplied. Without those reads the k-mer measurements are unavailable.','')
    if (any(sample_capabilities$ont_qc)) md <- c(md,link('ONT read quality by sample','qc/ont/read_qc.md'),'')
}
qc <- optional_tsv(spec$qc)
if(nrow(qc)>0) {
    hap_columns <- grep('^hap[0-9]+$',names(qc),value=TRUE)
    roles <- assemblies |> transmute(sample_id=sample,
        qc_haplotype=if_else(haplotype=='primary','hap1',haplotype),haplotype)
    kmer_title <- 'K-mer completeness (%)'
    q <- qc |> filter(stage=='final') |>
        pivot_longer(all_of(hap_columns),names_to='qc_haplotype',values_to='value') |>
        mutate(value=as.numeric(value)) |>
        inner_join(roles,by=c('sample_id','qc_haplotype'))
    if(anyDuplicated(q[c('sample_id','haplotype','analysis','metric')])) stop('Duplicate final QC measurement')
    totals <- q |> filter(analysis=='busco',metric=='total_busco') |> select(sample_id,haplotype,total=value)
    q <- q |> filter((analysis=='busco' & metric=='complete') |
        (analysis=='merqury' & metric %in% c('qv','kmer_completeness')) |
        (analysis=='quast' & metric=='N50')) |>
        left_join(totals,by=c('sample_id','haplotype')) |>
        mutate(measurement=case_when(metric=='complete' & !is.na(total) & total>0 ~ 100*value/total,
                                    metric=='complete' ~ NA_real_,metric=='N50' ~ value/1e6,TRUE ~ value),
               title=case_when(metric=='complete' ~ 'BUSCO complete (%)',metric=='qv' ~ 'QV',
                              metric=='kmer_completeness' ~ kmer_title,TRUE ~ 'N50 (Mb)'),
               display=if_else(is.na(measurement),'Not measured',sprintf('%.1f',measurement)))
    write_tsv(q,file.path(out,'quality_values.tsv'))
    grid <- crossing(assemblies |> select(sample_id=sample,haplotype),
                     title=c('BUSCO complete (%)','QV',kmer_title,'N50 (Mb)')) |>
        left_join(q |> select(sample_id,haplotype,title,display),by=c('sample_id','haplotype','title')) |>
        mutate(display=replace_na(display,'Not measured')) |> arrange(sample_id,haplotype) |>
        group_by(sample_id,title) |> summarise(value=paste(display,collapse=' / '),.groups='drop') |>
        pivot_wider(names_from=title,values_from=value) |>
        select(Individual=sample_id,all_of(c('BUSCO complete (%)','QV',kmer_title,'N50 (Mb)')))
    length_display <- assembly_lengths |> arrange(sample,haplotype) |> group_by(sample) |>
        summarise(`Assembly length (Mb)`=paste(sprintf('%.1f',assembly_bp/1e6),collapse=' / '),
                  `Chromosome-assigned (%)`=paste(sprintf('%.1f',chromosome_assigned_percent),collapse=' / '),.groups='drop')
    grid <- grid |> left_join(length_display,by=c('Individual'='sample'))
    combined <- if('both' %in% names(qc)) qc |> filter(stage=='final',analysis=='merqury',metric=='kmer_completeness') |>
        transmute(sample_id,combined=as.numeric(both)) else tibble(sample_id=character(),combined=numeric())
    if(anyDuplicated(combined$sample_id)) stop('Duplicate combined k-mer completeness measurement')
    combined <- assemblies |> group_by(sample) |> summarise(copies=n(),primary=all(haplotype=='primary'),.groups='drop') |>
        left_join(combined,by=c('sample'='sample_id'))
    write_tsv(combined,file.path(out,'combined_kmer_values.tsv'))
    grid <- grid |> left_join(combined,by=c('Individual'='sample')) |>
        mutate(!!kmer_title:=if_else(copies>1,
            paste0(if_else(is.na(combined),'Not measured',sprintf('%.1f',combined)),' (',.data[[kmer_title]],')'),.data[[kmer_title]])) |>
        select(-copies,-primary,-combined)
    if(!has_names) grid <- grid |> select(-`Chromosome-assigned (%)`)
    md <- c(md,'## Assembly quality','',
        if(has_pairs) 'Paired values show hap1 / hap2. K-mer completeness shows the combined diploid percentage followed by the two individual percentages.',
        if(any(assemblies$haplotype=='primary') && any(q$metric=='kmer_completeness'))
            'For a primary assembly, a diploid read set can contain alternative alleles absent from the assembly. K-mer completeness measures the fraction of reliable read k-mers represented, not the fraction of genomic bases recovered.',
        if(has_names) 'Chromosome-assigned percentage uses final chromosome names.',
        if(!has_pairs) 'Each primary assembly has one set of measurements. N50 uses the final sequence lengths reported by QUAST.',
        '',md_table(grid),'',
        link('All QC measurements','qc/assembly/assembly_qc_metrics.csv'))
    interactive <- artifacts |> filter(type=='interactive_qc')
    if(nrow(interactive)>0) md <- c(md,paste0(' · ',link(qc_link_title,interactive$path[[1]])))
    md <- c(md,'')
}

read_values <- tibble()
if(nrow(qc)>0) {
    read_values <- qc |> filter(stage=='final',
        (analysis=='mapped_reads' & metric=='coverage') |
        (analysis=='hic_contact' & metric %in% c('retention_pct','trans_to_cis'))) |>
        pivot_longer(all_of(hap_columns),names_to='qc_haplotype',values_to='value') |>
        inner_join(roles,by=c('sample_id','qc_haplotype')) |> mutate(value=as.numeric(value))
    if(anyDuplicated(read_values[c('sample_id','haplotype','analysis','metric')])) stop('Duplicate final read-support measurement')
    write_tsv(read_values,file.path(out,'final_read_support.tsv'))
    if(any(is.finite(read_values$value))) {
        metrics <- read_values |> filter(is.finite(value)) |> distinct(metric) |> pull(metric)
        labels <- c(coverage='Mean mapped-read depth (×)',retention_pct='Hi-C retention (%)',trans_to_cis='Hi-C trans:cis')
        read_display <- crossing(assemblies |> select(sample_id=sample,haplotype),metric=metrics) |>
            left_join(read_values |> select(sample_id,haplotype,metric,value),by=c('sample_id','haplotype','metric')) |>
            mutate(display=if_else(is.na(value),'Not measured',if_else(metric=='trans_to_cis',sprintf('%.3f',value),sprintf('%.1f',value)))) |>
            arrange(sample_id,haplotype) |> group_by(sample_id,metric) |>
            summarise(value=paste(display,collapse=' / '),.groups='drop') |>
            mutate(metric=unname(labels[metric])) |> pivot_wider(names_from=metric,values_from=value) |> rename(Individual=sample_id)
        if(nrow(sample_capabilities)>0) {
            read_display <- read_display |> left_join(sample_capabilities |> transmute(Individual=sample,
                `QC reads`=case_when(hifi ~ 'HiFi',ont ~ 'ONT',shortread ~ 'Shotgun',TRUE ~ 'Not specified')),by='Individual') |> relocate(`QC reads`,.after=Individual)
        }
        if(any(artifacts$type=='contact_map')) read_display <- read_display |> mutate(`Contact maps`=map_chr(Individual,function(s) {
            ids <- assemblies$id[assemblies$sample==s]
            maps <- artifacts |> filter(type=='contact_map',id %in% ids) |> mutate(resolution=as.numeric(str_match(path,'_([0-9]+)bp_')[,2])) |> arrange(id,desc(resolution),path) |> group_by(id) |> slice_head(n=1) |> ungroup()
            if(nrow(maps)==0) return('Not available')
            paste(link(assemblies$haplotype[match(maps$id,assemblies$id)],maps$path),collapse=' · ')
        }))
        md <- c(md,'## Final read support','',md_table(read_display),'',
            'Mean mapped depth is weighted by final sequence length.',
            if(has_pairs) 'Paired values show hap1 / hap2.',
            if(has_hic_data) 'Hi-C retention is the retained fraction of mapped pairs. Trans/cis divides retained trans pairs by cis pairs. Fragmentation affects this ratio.',
            '',
            link('Source measurements','reports/main/final_read_support.tsv'),'')
    }
}

# Consecutive available measurements, with explicit stages and units, not causal claims.
stage_changes_present <- nrow(qc)>0 && n_distinct(qc$stage)>1
if(stage_changes_present) {
    stage_order <- c('ctg.base','ctg.org','ctg.purged','ctg.polished','ctg.cor','ctg.deco',
        'scaf.base','scaf.cor','scaf2','chim.brk','gap_fill','teloclip','final')
    measurements <- qc |> pivot_longer(all_of(hap_columns),names_to='qc_haplotype',values_to='raw') |>
        inner_join(roles,by=c('sample_id','qc_haplotype')) |> mutate(raw=as.numeric(raw)) |>
        group_by(sample_id,haplotype,stage,analysis) |>
        filter(!(analysis=='quast' & metric=='Total length' & any(metric=='Total length (>= 0 bp)'))) |> ungroup()
    busco_totals <- measurements |> filter(analysis=='busco',metric=='total_busco') |>
        select(sample_id,haplotype,stage,busco_total=raw)
    measurements <- measurements |> left_join(busco_totals,by=c('sample_id','haplotype','stage')) |>
        mutate(measure=case_when(analysis=='quast' & metric %in% c('Total length','Total length (>= 0 bp)') ~ 'Length (Mb)',
            analysis=='quast' & metric=='N50' ~ 'N50 (Mb)', analysis=='busco' & metric=='complete' ~ 'BUSCO (pp)',
            analysis=='merqury' & metric=='qv' ~ 'QV',analysis=='merqury' & metric=='kmer_completeness' ~ 'K-mer completeness (pp)',
            analysis=='hic_contact' & metric=='retention_pct' ~ 'Hi-C retention (pp)',
            analysis=='hic_contact' & metric=='trans_to_cis' ~ 'Hi-C trans:cis',TRUE ~ NA_character_),
            value=case_when(measure %in% c('Length (Mb)','N50 (Mb)') ~ raw/1e6,
                measure=='BUSCO (pp)' & busco_total>0 ~ 100*raw/busco_total,
                measure=='BUSCO (pp)' ~ NA_real_,TRUE ~ raw)) |>
        filter(!is.na(measure),is.finite(value))
    if(anyDuplicated(measurements[c('sample_id','haplotype','stage','measure')])) stop('Duplicate stage-change measurement')
    changes <- measurements |> mutate(stage_rank=match(stage,c(stage_order,sort(setdiff(unique(stage),stage_order))))) |>
        arrange(sample_id,haplotype,measure,stage_rank) |> group_by(sample_id,haplotype,measure) |>
        mutate(previous_stage=lag(stage),previous_metric=lag(metric),previous_value=lag(value),change=value-previous_value) |>
        ungroup() |> filter(!is.na(previous_stage))
    write_tsv(changes |> select(sample_id,haplotype,previous_stage,stage,analysis,previous_metric,metric,measure,previous_value,value,change),file.path(out,'stage_changes.tsv'))
    stage_md <- c('# Changes across assembly stages','',
        '[Main report](../../assembly_report.md) · [All QC measurements](../../qc/assembly/assembly_qc_metrics.csv)','',
        'Values below are signed differences between consecutive available measurements for each metric. Missing stages are not imputed. Changes describe the measured outputs and do not establish their biological cause. pp means percentage points. N50 measures scaffold contiguity and may rise after a poor join; interpret it with completeness and read support.','',
        'Length changes use the recorded QUAST total-length metric and its sequence filters. Exact all-scaffold final lengths are provided in the main report inventory. Hi-C retention and trans:cis changes may also reflect different mapping/filtering contexts between stages; these are not pure measures of assembly improvement.','',
        'Stage keys: ctg.base = initial contigs; ctg.org = organelle-filtered; ctg.purged = duplicate-purged; ctg.polished = polished; ctg.cor = corrected contigs; ctg.deco = decontaminated contigs; scaf.base = first scaffolding; scaf.cor = corrected scaffolds; scaf2 = second scaffolding; chim.brk = post-cut; gap_fill = gap-filled; teloclip = telomere extension; final = finalized. Unknown stage keys are retained verbatim.','')
    for(sample in unique(changes$sample_id)) {
        display <- changes |> filter(sample_id==.env$sample) |> arrange(haplotype,stage_rank,measure) |>
            transmute(Haplotype=haplotype,Comparison=paste(previous_stage,'→',stage),measure,
                value=sprintf('%+.2f',change)) |> pivot_wider(names_from=measure,values_from=value,values_fill='Not measured')
        stage_md <- c(stage_md,paste0('## ',sample),'',md_table(display),'')
    }
    plots <- artifacts |> filter(type=='stage_qc')
    if(nrow(plots)>0) stage_md <- c(stage_md,'## Trend plots','',map_chr(plots$path,function(p) paste0('![',basename(p),'](../../',p,')')),'')
    writeLines(stage_md,file.path(out,'assembly_stage_changes.md'))
}

# Combined scaffold-length and chromosome-assignment view, per species.
paint_files <- chars(spec$paintings)
painting <- map_dfr(paint_files[grepl('\\.tsv$',paint_files)],function(path) optional_tsv(path) |>
    mutate(assembly=sub('\\.painting\\.tsv$','',basename(path)),
           length=as.numeric(length),start_0based=as.numeric(start_0based),end_exclusive=as.numeric(end_exclusive)))
expected_painting <- assemblies$id[assemblies$taxid %in% map_chr(elig$linear_references,function(x) as.character(x$taxid))]
if(isTRUE(spec$run$painting_enabled) &&
   !setequal(expected_painting,if(nrow(painting)>0) unique(painting$assembly) else character()))
    stop('Missing or unexpected final assembly painting outputs')
if(nrow(painting)>0) {
    checked <- painting |> distinct(assembly,sequence,length) |>
        full_join(names_data |> select(assembly,sequence=new_name,map_length=length),by=c('assembly','sequence'))
    painted_ids <- unique(painting$assembly)
    if(any(is.na(checked$length[checked$assembly %in% painted_ids])) ||
       any(is.na(checked$map_length[checked$assembly %in% painted_ids])) ||
       any(checked$length != checked$map_length,na.rm=TRUE)) stop('Painting and final name-map dictionaries differ')
    if(any(!is.finite(painting$start_0based) | painting$start_0based<0 |
           painting$end_exclusive>painting$length | painting$end_exclusive<=painting$start_0based)) stop('Invalid painting coordinates')
    write_tsv(painting,file.path(out,'painting_blocks.tsv'))
    chromosome_labels <- unique(painting$chromosome)
    chromosome_labels <- chromosome_labels[!chromosome_labels %in% c('Unassigned','Ambiguous')]
    chromosome_labels <- chromosome_labels[order(suppressWarnings(as.numeric(str_remove(chromosome_labels,'^chr'))),chromosome_labels,na.last=TRUE)]
    palette <- c(setNames(grDevices::hcl.colors(max(1,length(chromosome_labels)),'Dark 3')[seq_along(chromosome_labels)],chromosome_labels),
                 Unassigned='#D9D9D9',Ambiguous='#666666')
    scope <- tibble()
    md <- c(md,if(has_names) '## Chromosome structure' else '## Sequence lengths','',
        if(has_names)
        'Bar length shows scaffold size. Scaffold labels come from the final harmonized name maps; colours come from alignment to one selected final assembly per species, rather than a combined cross-assembly consensus. Grey is unassigned and dark grey is conflicting assignment. Colours summarize qualifying mapping-chain spans, not base-level coverage or proof that a join is supported.','')
    for(taxid in unique(assemblies$taxid)) {
        members <- assemblies |> filter(.data$taxid==.env$taxid,id %in% painted_ids)
        if(nrow(members)==0) next
        inventory <- names_data |> filter(assembly %in% members$id)
        # Use ranked lengths when neither names nor alignments assign a chromosome.
        assignments <- painting |> filter(assembly %in% members$id, !chromosome %in% c('Unassigned','Ambiguous'))
        if(!any(startsWith(inventory$new_name,'chr')) && !nrow(assignments)) {
            ranked <- inventory |> arrange(assembly,desc(length),new_name) |>
                group_by(assembly) |> mutate(position=row_number(),running_bp=cumsum(length),
                    cumulative_share=100*running_bp/sum(length)) |> ungroup()
            top <- ranked |> filter(position <= as.integer(spec$run$top_scaffolds))
            totals <- ranked |> group_by(assembly) |> summarise(total_scaffolds=n(),total_bp=sum(length),.groups='drop')
            summary <- top |> group_by(assembly) |> summarise(shown_scaffolds=n(),shown_bp=sum(length),.groups='drop') |>
                left_join(totals,by='assembly') |>
                mutate(unplaced_pieces=total_scaffolds,unplaced_bp=total_bp,taxid=.env$taxid)
            scope <- bind_rows(scope,summary)
            write_tsv(top |> transmute(assembly,new_name,length,row=paste(assembly,new_name,sep='|')),
                      file.path(out,paste0('display_rows_',taxid,'.tsv')))
            write_tsv(ranked |> select(assembly,new_name,length,position,cumulative_share),
                      file.path(out,paste0('sequence_lengths_',taxid,'.tsv')))
            panels <- min(2,nrow(members))
            bars <- top |> mutate(key=paste(assembly,new_name,sep='|'),key=factor(key,levels=rev(unique(key))))
            p <- ggplot(bars,aes(length/1e6,key)) +
                geom_col(width=.74,fill='#176B86') +
                facet_wrap(~assembly,ncol=panels,scales='free_y') +
                scale_y_discrete(labels=function(x) sub('^[^|]+[|]','',x)) +
                scale_x_continuous(expand=expansion(mult=c(0,.05))) +
                labs(title=paste('Longest sequences ·',species_label(taxid)),x='Sequence length (Mb)',y=NULL) +
                theme_minimal(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank())
            origin <- ranked |> filter(position==1) |> mutate(cumulative_share=0)
            curve <- ggplot(bind_rows(origin,ranked),aes(cumulative_share,length,colour=assembly)) +
                geom_step(direction='vh',linewidth=.7)+scale_y_log10(labels=scales::label_number(scale_cut=scales::cut_short_scale()))+
                scale_x_continuous(breaks=c(0,25,50,75,100),limits=c(0,100),oob=scales::squish)+
                labs(title='All sequences in descending length order',x='Cumulative assembly span (%)',y='Length (bp)',colour=NULL)+
                theme_minimal(base_size=11)+theme(legend.position=if(nrow(members)==1)'none' else 'bottom')
            height <- max(4,1+max(top$position)*.23)*ceiling(nrow(members)/panels)
            combined <- p / curve + plot_layout(heights=c(height,3.2))
            filename <- paste0('sequence_lengths_',taxid)
            for(ext in c('.png','.pdf')) ggsave(file.path(out,paste0(filename,ext)),combined,
                width=if(panels==1)10 else 14,height=height+3.2,dpi=160,bg='white',limitsize=FALSE)
            md <- c(md,paste0('**',species_label(taxid),'**'),'',
                'No chromosome assignments are available. The bars show individual sequences. The curve includes every sequence.','',
                paste0('![Sequence lengths](reports/main/',filename,'.png)'),'',
                md_table(summary |> transmute(Assembly=assembly,`Longest sequences`=shown_scaffolds,
                    `Share of span (%)`=sprintf('%.2f',100*shown_bp/total_bp),
                    `Remaining sequences`=total_scaffolds-shown_scaffolds,
                    `Remaining span (Mb)`=sprintf('%.2f',(total_bp-shown_bp)/1e6))),'',
                link('PDF',paste0('reports/main/',filename,'.pdf')),' · ',
                link('All ranked lengths',paste0('reports/main/',filename,'.tsv')),'')
            next
        }
        # Named chromosomes first; unnamed-only assemblies retain an individual-scaffold view.
        top <- inventory |> group_by(assembly) |>
            filter(if(any(str_detect(new_name,'^chr'))) str_detect(new_name,'^chr') else TRUE) |>
            slice_max(length,n=as.integer(spec$run$top_scaffolds),with_ties=FALSE) |> ungroup() |>
            mutate(first_chrom=str_remove(str_split_i(new_name,fixed('+'),1),'_[0-9]+$'),
                   chrom_number=suppressWarnings(as.numeric(str_extract(first_chrom,'[0-9]+$'))),
                   piece=suppressWarnings(as.numeric(str_extract(str_split_i(new_name,fixed('+'),1),'(?<=_)[0-9]+$')))) |>
            arrange(assembly,desc(chrom_number),desc(first_chrom),desc(piece),desc(new_name)) |>
            mutate(row=paste(assembly,new_name,sep='|'),row=factor(row,levels=unique(row)))
        unplaced <- inventory |> group_by(assembly) |>
            summarise(unplaced_pieces=sum(!str_detect(new_name,'^chr')),
                      unplaced_bp=sum(length[!str_detect(new_name,'^chr')]),.groups='drop') |>
            mutate(assembly=factor(assembly,levels=rev(members$id)),
                   text=paste0(sprintf('%.1f Mb',unplaced_bp/1e6),' · ',format(unplaced_pieces,big.mark=','),' pieces'))
        blocks <- painting |> inner_join(top |> select(assembly,new_name,row),by=c('assembly','sequence'='new_name'))
        refs <- keep(elig$linear_references,function(x) as.character(x$taxid)==taxid)
        reference <- if(length(refs)>0) refs[[1]]$id else 'Unavailable'
        panel_labels <- top |> group_by(assembly) |> summarise(shown=sum(length),.groups='drop') |>
            left_join(assembly_lengths |> select(assembly,assembly_bp),by='assembly') |>
            mutate(label=paste0(assembly,'\nIndividual bars: ',sprintf('%.1f%%',100*shown/assembly_bp),' of assembly'))
        panel_labels <- setNames(panel_labels$label,panel_labels$assembly)
        blocks <- blocks |> mutate(panel=factor(assembly,levels=members$id))
        ncols <- max(1,min(4,n_distinct(members$haplotype)))
        p <- ggplot(blocks,aes(x=(start_0based+end_exclusive)/2e6,y=row,
                              width=(end_exclusive-start_0based)/1e6,fill=chromosome)) +
            geom_tile(height=.7) + facet_wrap(~panel,ncol=ncols,scales='free_y',labeller=labeller(panel=as_labeller(panel_labels))) +
            scale_y_discrete(labels=function(x) sub('^[^|]+\\|','',x)) +
            scale_x_continuous(limits=c(0,max(top$length)/1e6),expand=expansion(mult=c(0,.02))) +
            scale_fill_manual(values=palette,breaks=c(chromosome_labels,'Unassigned','Ambiguous'),name='Reference chromosome',drop=FALSE) +
            labs(title=paste0('Scaffold lengths and chromosome assignments · ',species_label(taxid)),
                 subtitle=paste0('Up to ',spec$run$top_scaffolds,' longest chromosome-named scaffolds per assembly, in chromosome order'),
                 x='Position along scaffold (Mb)',y=NULL,
                 caption=paste0('Painting source: ',reference,' (single final assembly). Scaffold labels: final harmonized name maps.\n',
                     'Reference panel uses identity labels, not independent alignment evidence. Unnamed-only assemblies show their longest pieces.')) +
            theme_minimal(base_size=10) + theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
                 plot.background=element_rect(fill='white',colour=NA),legend.position='bottom',axis.text.y=element_text(size=7),
                 strip.text=element_text(size=9)) + guides(fill=guide_legend(nrow=2,byrow=TRUE))
        summary_plot <- ggplot(unplaced,aes(unplaced_bp/1e6,assembly)) +
            geom_col(fill='#44546A',width=.55) + geom_text(aes(label=text),hjust=-.05,size=2.7) +
            scale_x_continuous(expand=expansion(mult=c(0,.4))) +
            labs(title='All unplaced sequence · separate length scale',
                 subtitle='Each bar sums independent pieces; it is not a joined scaffold',
                 x='Summed unplaced length (Mb)',y=NULL) +
            theme_minimal(base_size=10) + theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
                plot.background=element_rect(fill='white',colour=NA),axis.text.y=element_text(size=8))
        panel_height <- max(4,ceiling(nrow(members)/ncols)*3)
        summary_height <- max(2,1.2+nrow(members)*.26)
        combined <- p / summary_plot + plot_layout(heights=c(panel_height,summary_height))
        filename <- paste0('chromosome_structure_',taxid)
        ggsave(file.path(out,paste0(filename,'.png')),combined,width=14,height=panel_height+summary_height,dpi=160,bg='white')
        ggsave(file.path(out,paste0(filename,'.pdf')),combined,width=14,height=panel_height+summary_height,bg='white',device=cairo_pdf)
        md <- c(md,paste0('**',species_label(taxid),' · Painting reference: ',reference,'.** Other assemblies are aligned to this final assembly. ',
                    'Its own panel uses identity labels, not independent alignment evidence. This painting does not summarize the multi-assembly evidence used to assess chimeras.'),'',
                paste0('![Scaffold lengths, chromosome assignments and unplaced totals](reports/main/',filename,'.png)'),'',
                link('PDF',paste0('reports/main/',filename,'.pdf')),'',
                'The lower bars sum **all unplaced pieces** on a separate scale. Unplaced is a final naming category; unassigned (grey above) means no painting label passed the filters. The views are not additive: in unnamed-only assemblies the lower total includes the individual pieces shown above.','')
        total <- inventory |> group_by(assembly) |>
            summarise(total_scaffolds=n(),total_bp=sum(length),.groups='drop')
        scope <- bind_rows(scope,top |> group_by(assembly) |> summarise(shown_scaffolds=n(),shown_bp=sum(length),.groups='drop') |>
            left_join(total,by='assembly') |> left_join(unplaced |> mutate(assembly=as.character(assembly)) |>
                select(assembly,unplaced_pieces,unplaced_bp),by='assembly') |> mutate(taxid=.env$taxid))
        write_tsv(top |> select(assembly,new_name,length,row),file.path(out,paste0('display_rows_',taxid,'.tsv')))
    }
    if(anyDuplicated(scope$assembly)) stop('Assembly displayed in multiple species panels')
    write_tsv(scope,file.path(out,'display_scope.tsv'))
    scope_display <- scope |> transmute(Assembly=assembly,`Sequences shown / total`=paste(shown_scaffolds,total_scaffolds,sep=' / '),
                                      `Sequence shown (%)`=sprintf('%.1f',100*shown_bp/total_bp))
    md <- c(md,'<details><summary>Figure scope and underlying evidence</summary>','',md_table(scope_display),'',
        link('Complete sequence inventory','reports/main/scaffold_inventory.tsv'),if(has_names) ' · ',
        if(has_names) link('Painting blocks','reports/main/painting_blocks.tsv'),'',
        if(has_names) 'Raw mapping chains, filters, coordinate metadata and software versions are retained under reports/chromosome_painting/. These display assignments do not alter assembly names or chimera decisions.','','</details>','')
}

# Reconcile a detected event with recorded choices and verified applied actions.
review <- optional_tsv(spec$decisions)
events <- tibble()
if(nrow(review)>0) {
    review <- review |> mutate(event_id=if_else(is.na(event_id) | event_id=='',id,event_id))
    verified <- map_dfr(chars(spec$verifications),function(path) {
        if(grepl('^NO_',basename(path))) return(tibble())
        v <- fromJSON(path)
        if(!isTRUE(v$exact_parent_reconstruction) || length(v$selected_actions)==0) return(tibble())
        as_tibble(v$selected_actions) |> select(assembly,id,cut_bp,assessment_sha256)
    })
    if(nrow(verified)>0) review <- review |> left_join(verified |> distinct() |> mutate(verified=TRUE),by=c('assembly','id','cut_bp','assessment_sha256'))
    else review$verified <- FALSE
    events <- review |> group_by(assembly,event_id) |> group_modify(function(rows,key) {
        cuts <- rows |> filter(selected=='YES',review_disposition=='CUT')
        retained <- rows |> filter(review_disposition=='RETAIN')
        deferred <- rows |> filter(review_disposition=='DEFER')
        selected <- if(nrow(cuts)>0) cuts[1,] else if(nrow(retained)>0) retained[1,] else if(nrow(deferred)>0) deferred[1,] else rows[1,]
        state <- if(nrow(cuts)>0) {
            if(all(cuts$verified %in% TRUE)) 'Cut applied and verified' else 'Cut selected; verification needed'
        } else if(nrow(retained)>0) 'Retained by review' else if(nrow(deferred)>0) 'Review deferred' else 'Review pending'
        tibble(chromosomes=selected$chromosomes,scaffold=selected$scaffold,status=state,
               cut_bp=if(nrow(cuts)>0) paste(cuts$cut_bp,collapse=', ') else '',reason=selected$reason)
    }) |> ungroup()
    write_tsv(events,file.path(out,'assembly_decisions.tsv'))
    pending <- events |> filter(!status %in% c('Cut applied and verified','Retained by review'))
    if(nrow(pending)>0) attention <- bind_rows(attention,pending |> transmute(Assembly=assembly,Area='Assembly join decisions',Item=paste(assembly,event_id),Issue=status,
        Details=link(chromosomes,'reports/main/decisions.md')))
    md <- c(md,'## Assembly decisions and changes','',
        'These decisions describe joins in the original pre-finishing assemblies. A retained join is a recorded review choice, not proof of a biological rearrangement.','',
        md_table(events |> transmute(Assembly=assembly,Event=event_id,Transition=chromosomes,Outcome=status,
                                     `Original cut location`=if_else(cut_bp=='','—',paste0(scaffold,':',
                                         map_chr(str_split(cut_bp,', '),function(x) paste(format(as.numeric(x),big.mark=',',scientific=FALSE,trim=TRUE),collapse='; ')))))),'',
        link('Decision reasons and evidence','reports/main/decisions.md'),' · ',
        link('Chimera assessment across all assemblies','assembly/chimeras/README.md'),'')
    details <- c('# Assembly decisions','',md_table(events |> select(Assembly=assembly,Event=event_id,Status=status)),'')
    for(i in seq_len(nrow(events))) {
        e <- events[i,]
        details <- c(details,paste0('## ',e$assembly,' · ',e$event_id),'',paste0('**',e$status,'** · ',e$chromosomes),'',
            e$reason,'',link('Original evidence',paste0('../../assembly/chimeras/assemblies/',e$assembly,'/report.md#',tolower(e$event_id))),'')
    }
    writeLines(details,file.path(out,'decisions.md'))
} else if(isTRUE(spec$run$chimera_enabled)) {
    md <- c(md,'## Chimera evidence','',link('Assessment and manual review','assembly/chimeras/README.md'),'')
}

expected <- bind_rows(lapply(spec$expected,as_tibble))
if(nrow(expected)>0) {
    observed <- assemblies |> count(sample,name='observed')
    outcomes <- expected |> left_join(observed,by='sample') |> mutate(observed=replace_na(observed,0L),
        outcome=case_when(status!='accepted' ~ status,observed==as.integer(expected) ~ 'Finalized',TRUE ~ 'Incomplete'))
    outcomes <- outcomes |> arrange(sample)
    exceptions <- outcomes |> filter(outcome!='Finalized')
    incomplete <- exceptions |> filter(status=='accepted')
    if(nrow(incomplete)>0) attention <- bind_rows(attention,incomplete |> transmute(Area='Assembly completion',Item=sample,Issue=paste(observed,'of',expected,'assemblies finalized'),Details=link('Check assembly outcomes','#assembly-outcomes-and-files')))
    md <- c(md,'## Assembly outcomes and files','',
        paste0(nrow(outcomes),' supplied individuals: ',sum(outcomes$outcome=='Finalized'),' finalized',
               if(nrow(exceptions)>0) paste0('; ',nrow(exceptions),' skipped or incomplete') else '', '.'),'')
    if(nrow(exceptions)>0) md <- c(md,md_table(exceptions |> transmute(Individual=sample,Outcome=outcome,
        Reason=if_else(str_detect(reason,'Hi-C-only'),'Hi-C reads only; no assembly reads supplied.',reason))),'')
    md <- c(md,'<details><summary>All sample outcomes</summary>','',md_table(outcomes |> transmute(Individual=sample,Outcome=outcome,
        `Finalized / expected`=if_else(as.integer(expected)>0,paste(observed,expected,sep=' / '),'Not applicable'))),'','</details>','')
}
downloads <- assemblies |> mutate(files=paste0(link('FASTA',paste0('assembly/final/',basename(fasta))), ' · ',
    link('Name map',paste0('assembly/final/',id,'.name_map.tsv')))) |>
    select(Individual=sample,haplotype,files) |> pivot_wider(names_from=haplotype,values_from=files,values_fill='—')
mitogenomes <- artifacts |> filter(type=='organelle_annotation',str_detect(path,'\\.(gb|gbk|genbank)$')) |>
    group_by(id) |> summarise(Mitogenome=paste(link('GenBank',path),collapse=' · '),.groups='drop')
if(nrow(mitogenomes)>0) downloads <- downloads |> left_join(mitogenomes,by=c('Individual'='id')) |>
    mutate(Mitogenome=replace_na(Mitogenome,'Not available'))
downloads_md <- c('## Final assemblies and name maps','',md_table(downloads),'')

# Embed existing final figures directly; their evidence and renderers are unchanged.
snails <- artifacts |> filter(type=='snail') |> inner_join(assemblies |> select(id,sample,haplotype),by='id')
plants <- artifacts |> filter(type=='plant_organelles')
if(nrow(plants)) {
    plant_rows <- map2_dfr(plants$content,plants$path,function(text,report_path) {
        x <- read_tsv(I(text),col_types=cols(.default=col_character()),show_col_types=FALSE)
        if(nrow(x)!=2 || !setequal(x$organelle,c('mitogenome','plastome'))) stop('Incomplete plant organelle summary')
        x |> mutate(report=report_path,base=paste0(dirname(report_path),'/',organelle,'/',sample,'_',organelle),
                    map_path=paste0(base,'_circular.png'))
    })
}
organelle_maps <- artifacts |> filter(type=='organelle',str_detect(path,'_mito_circular\\.png$')) |>
    transmute(id,kind='mitogenome',path)
if(nrow(plants)) {
    organelle_maps <- bind_rows(organelle_maps,plant_rows |> filter(choice!='unresolved') |>
        transmute(id=sample,kind=organelle,path=map_path))
}
thumbnail <- function(path,label) paste0('[<img src="',str_replace_all(path,' ','%20'),'" width="220" alt="',label,'" />](',str_replace_all(path,' ','%20'),')')
if(nrow(snails)>0 || nrow(organelle_maps)>0) {
    figures <- tibble(Individual=sort(unique(c(snails$sample,organelle_maps$id))))
    if(nrow(snails)>0) {
        if(anyDuplicated(snails$id)) stop('Multiple final snail plots for an assembly')
        figure_snails <- snails |> transmute(Individual=sample,haplotype,
            Figure=thumbnail(path,paste0(id,' final snail plot'))) |>
            pivot_wider(names_from=haplotype,values_from=Figure,names_glue='{haplotype} snail',values_fill='Not available')
        figures <- figures |> left_join(figure_snails,by='Individual')
    }
    if(nrow(organelle_maps)>0) {
        figure_maps <- organelle_maps |> distinct(id,kind,path) |> group_by(id,kind) |>
            summarise(Figure=paste(thumbnail(path,paste(id,kind,'map')),collapse=' '),.groups='drop') |>
            arrange(kind,id) |>
            mutate(kind=if_else(kind=='mitogenome','Mitogenome map','Plastome map')) |>
            pivot_wider(names_from=kind,values_from=Figure)
        figures <- figures |> left_join(figure_maps,by=c('Individual'='id'))
    }
    figures <- figures |> mutate(across(everything(),function(x) replace_na(x,'Not available')))
    md <- c(md,'## Assembly plots','',
        if(nrow(snails)) 'Snail plots summarize sequence lengths, base composition and BUSCO results.',
        if(nrow(organelle_maps)) 'Organelle maps show annotated features. A circular drawing alone does not establish circularity.',
        'Select a figure to open it at full size.','',md_table(figures),'')
}
graph <- artifacts |> filter(type=='pangenome')
if(nrow(graph)>0) {
    md <- c(md,'## Pangenome','')
    for(taxid in unique(graph$id)) {
        rows <- graph |> filter(id==.env$taxid)
        review_notes <- rows |> filter(!is.na(note),str_detect(note,'REVIEW|FAIL|ERROR'))
        review_rows <- artifacts |> filter(type=='graph_review_rows',id==.env$taxid)
        review_audit <- artifacts |> filter(type=='graph_review_audit',id==.env$taxid)
        sources <- if(nrow(review_rows)>0) read_tsv(I(review_rows$content[[1]]),show_col_types=FALSE) else tibble()
        flagged <- sources
        graph_records[[as.character(taxid)]] <- sources
        if(nrow(flagged)>0) {
            flagged <- flagged |> filter(retention_review=='yes')
            cutoff <- if(nrow(review_audit)>0) fromJSON(review_audit$content[[1]])$min_retained_fraction_screen else NULL
            cutoff_text <- if(length(cutoff)==1) paste0(' (review screen: <',sprintf('%.0f%%',100*cutoff),')') else ' (flagged by source audit)'
            attention <- bind_rows(attention,flagged |> transmute(Assembly=assembly,Sequence=sequence,Cohort=as.character(.env$taxid),Area='Pangenome graph',Item=paste(assembly,sequence,sep=' / '),
                Issue=paste0('Graph path-length screen: ',if_else(is.na(retained_path_fraction),'length unavailable',sprintf('%.1f%% of input sequence length',100*retained_path_fraction)),cutoff_text),
                Details=link('Review graph representation and mapping evidence',paste0('pangenome/',taxid,'/representation/source_report.md'))))
        } else if(nrow(review_notes)>0) attention <- bind_rows(attention,tibble(Area='Pangenome graph',Item=species_label(taxid),
            Issue='Graph source audit reports a finding requiring review',Details=paste0('Inspect the listed source/graph representation discrepancies. ',
                link('Source-audit findings',review_notes$path[[1]]))))
        ref <- keep(elig$linear_references,function(x) as.character(x$taxid)==taxid)
        ref_name <- if(length(ref)) ref[[1]]$id else 'Not selected'
        measurements <- artifacts |> filter(type=='pangenome_measurements',id==.env$taxid)
        members <- assemblies |> filter(taxid==.env$taxid,graph_member)
        overview <- graph_overview(measurements,members,sources,flagged)
        md <- c(md,paste0('**',species_label(taxid),'** · Reference: ',ref_name),'',overview)
        gbz <- artifacts |> filter(type=='pangenome_gbz',id==.env$taxid)
        if(nrow(gbz)>0) {
            md <- c(md,link('Download the pangenome graph (CLIP GBZ)',gbz$path[[1]]),'',
                'For short-read mapping with vg Giraffe, use this graph with matching mapping indexes. [Giraffe indexing and mapping guide](https://github.com/vgteam/vg/wiki/Mapping-short-reads-with-Giraffe)','')
        }
        summaries <- artifacts |> filter(type=='pangenome_summary',id==.env$taxid)
        sharing <- tibble()
        if(nrow(summaries)>0) {
            sharing <- read_tsv(I(summaries$content[[1]]),show_col_types=FALSE)
            sharing <- sharing |> filter(unit=='individual',class %in% c('core','softcore','shell','cloud')) |>
                mutate(class=factor(class,levels=c('core','softcore','shell','cloud')),
                    lower=case_when(class=='core' ~ core_min,class=='softcore' ~ softcore_min,class=='shell' ~ shell_min,TRUE ~ 1),
                    upper=case_when(class=='core' ~ denominator,class=='softcore' ~ core_min-1,
                        class=='shell' ~ pmin(softcore_min,core_min)-1,TRUE ~ pmin(shell_min,softcore_min,core_min)-1),
                    frequency=pmap_chr(list(lower,upper,denominator),function(lo,hi,n) {
                        if(lo>hi) return('No separate frequency tier')
                        if(lo==n && hi==n) return(paste0('All ',n,' individuals'))
                        paste0(if(lo==hi) lo else paste0(lo,'–',hi),' of ',n,' individuals')
                    })) |> arrange(class)
            if(nrow(sharing)>0) {
                write_tsv(sharing,file.path(out,paste0('pangenome_sharing_',taxid,'.tsv')))
                md <- c(md,md_table(sharing |> transmute(`Sharing across individuals`=frequency,
                    `Distinct graph sequence (Mb)`=sprintf('%.1f',bp/1e6),
                    `Graph sequence (%)`=sprintf('%.1f',percent_represented_graph_bp))),'',
                    'Presence means found in at least one included haplotype per individual. These are distinct represented graph sequences, not assembly lengths or proven biological novelty; assembly quality and graph representation affect apparent absence.','')
            }
        }
        # A single entry point retains every enabled biological and technical report.
        hub <- c(paste0('# Pangenome report · ',species_label(taxid)),'',
            paste0('Reference: **',ref_name,'**. See the linked analyses for their measurement definitions and limitations.'),'')
        audit <- if(nrow(review_audit)) fromJSON(review_audit$content[[1]]) else NULL
        hub <- c(hub,graph_qc_hub(rows,flagged,sources,measurements,members,taxid,audit,overview))
        hub_name <- paste0('pangenome_',taxid,'.md')
        writeLines(hub,file.path(out,hub_name))
        md <- c(md,graph_highlights(rows),link('Complete pangenome report: biological results and technical validation',paste0('reports/main/',hub_name)),'')
    }
}
contamination <- artifacts |> filter(type=='contamination')
if(nrow(contamination)>0) {
    md <- c(md,'## Contamination evidence','',
        'FCS actions and optional post-FCS BlobTools evidence are collected across assemblies. Each report identifies checks that were not run and links to the evidence and decision sheets.','')
    for(i in seq_len(nrow(contamination))) md <- c(md,link(paste(contamination$id[[i]],'contamination report'),contamination$path[[i]]),'')
}
psmc <- artifacts |> filter(type=='psmc', basename(path)=='README.md')
if(nrow(psmc)>0) {
    md <- c(md,'## Demographic history (PSMC)','',link('PSMC histories, input scope and callable-region evidence',psmc$path[[1]]),'')
    cohort_figure <- artifacts |> filter(type=='psmc', basename(path)=='combined_history.png')
    if(nrow(cohort_figure)>0) {
        md <- c(md,paste0('![PSMC demographic histories for fitted individuals](',cohort_figure$path[[1]],')'),'')
    }
    records <- artifacts |> filter(type=='psmc_summary')
    if(nrow(records)!=1) stop('PSMC report requires exactly one current-run summary')
    tab <- read_tsv(I(records$content[[1]]),col_types=cols(.default=col_character()),show_col_types=FALSE)
    if(!'scope_bp' %in% names(tab)) tab$scope_bp <- rep(NA_character_,nrow(tab))
    retained_bp <- as.numeric(tab$retained_callable_bp)
    scope_bp <- as.numeric(tab$scope_bp)
    retained_pct <- rep(NA_real_,nrow(tab))
    measurable <- !is.na(retained_bp) & !is.na(scope_bp) & scope_bp>0
    retained_pct[measurable] <- 100 * retained_bp[measurable] / scope_bp[measurable]
    md <- c(md,md_table(tab |> transmute(Individual=sample,Mode=mode,Result=status,
        `Callable sequence retained (Mb)`=if_else(is.na(retained_bp),NA_character_,sprintf('%.2f',retained_bp/1e6)),
        `Retained (% of PSMC scope)`=if_else(is.na(retained_pct),NA_character_,sprintf('%.2f%%',retained_pct)),
        `Retained scaffolds`=retained_scaffolds,
        Scaling=scaling,Details=if_else(!is.na(report) & nzchar(report),link('Report',report),reason))),
        '', 'Retention is callable bases on sequences retained for fitting divided by the selected non-gap reference bases before callability filtering.',
        '', 'Scaling values are explicit inputs. Unscaled histories do not assume a mutation rate or generation time. Long-scaffold scope may include sex-linked sequence.','')
}
md <- c(md,'## Detailed evidence','',link('All available figures and reports','reports/main/evidence_index.md'),'')
if(any(artifacts$type=='chimera_registry')) md <- c(md,link('Chimera screening scope and coverage','reports/main/assessment_coverage.md'),'')
if(stage_changes_present) md <- c(md,link('What changed across assembly stages','reports/main/assembly_stage_changes.md'),'')
for(type in c('stage_qc','contact_map','telomere_extension')) {
    rows <- artifacts |> filter(.data$type==.env$type)
    if(nrow(rows)>0) {
        title <- c(stage_qc='QC across assembly stages',contact_map='Final Hi-C contact maps',telomere_extension='Telomere extension results')[[type]]
        md <- c(md,paste0('- ',link(title,paste0('reports/main/evidence_index.md#',str_replace_all(type,'_','-')))))
    }
}
organelle <- artifacts |> filter(type=='organelle_stats')
recovery <- artifacts |> filter(type=='organelle_recovery')
if(nrow(organelle)>0 || nrow(recovery)>0 || nrow(plants)>0) md <- c(md,'','## Organelle results','')
if(nrow(plants)) {
    plant_table <- plant_rows |> transmute(Individual=sample,Organelle=organelle,
        `Length (bp)`=bp,`Supported windows`=if_else(choice=='unresolved','Unresolved',windows),
        `Closure reads`=closing_reads,CDS,tRNA,rRNA,
        Files=if_else(choice=='unresolved',link('Review',report),
            paste(link('FASTA',paste0(base,'.fasta')),link('GenBank',paste0(base,'.gb')),
                  link('GFF3',paste0(base,'.gff3')),link('Map',map_path),link('QC',report),sep=' · ')))
    md <- c(md,'### Plant organelles from ONT reads','',md_table(plant_table),'',
        'Each selected path has exclusive read support at every tested window. Multiple joins can share a window. Closure reads span the final join. Counts include repeated features.','')
}
if(nrow(organelle)>0) {
    org_table <- map_dfr(organelle$content,function(text) read_tsv(I(text),col_types=cols(.default=col_character()),show_col_types=FALSE))
    for(column in c('sample_id','mitogenome_length','circular')) if(!column %in% names(org_table)) org_table[[column]] <- NA_character_
    org_display <- org_table |> transmute(Individual=sample_id,`Length (bp)`=mitogenome_length,
        Recovery=case_when(tolower(circular) %in% c('yes','true') ~ 'Circular',
                           tolower(circular) %in% c('no','false') ~ 'Not circular',TRUE ~ 'Not measured'))
    md <- c(md,md_table(org_display),'',
        link('Organelle measurements','reports/main/evidence_index.md#organelle-stats'),'')
    for(kind in c('organelle','organelle_annotation')) {
        if(any(artifacts$type==kind)) md <- c(md,link(if(kind=='organelle') 'Organelle maps' else 'Organelle annotations',
            paste0('reports/main/evidence_index.md#',str_replace_all(kind,'_','-'))),'')
    }
}
annotation_counts <- artifacts |> filter(type=='annotation_counts')
if(nrow(annotation_counts)>0) {
    counts <- map_dfr(annotation_counts$content,function(text) read_tsv(I(text),show_col_types=FALSE))
    write_tsv(counts,file.path(out,'annotation_counts.tsv'))
    audit_md <- c('# Mitogenome annotation feature counts','',
        '[Main report](../../assembly_report.md)','',
        'Counts use unique annotated locations within each GenBank record. A gene feature and a CDS/tRNA/rRNA feature at the same location count as one locus. Protein-coding, tRNA and rRNA columns count their own feature types. These are annotation counts, not a completeness assessment; unusual or missing features remain visible rather than being forced to an expected total.','',
        md_table(counts |> transmute(Individual=sample_id,`Annotation length (bp)`=annotation_length_bp,
            `Annotated loci`=annotated_loci,`Protein-coding loci`=protein_coding_loci,`tRNA loci`=trna_loci,`rRNA loci`=rrna_loci,`Other gene loci`=other_gene_loci)),'',
        'Older source summary fields named gene_count/trna_count/rrna_count were text-occurrence tallies. They are not used for the biological feature counts above. The GenBank annotations themselves are unchanged.','',
        '## Source annotations and locus audit','')
    audit_rows <- artifacts |> filter(type %in% c('organelle_annotation','annotation_loci')) |>
        transmute(Individual=id,File=link(if_else(type=='annotation_loci','Locus audit','GenBank'),paste0('../../',path)))
    audit_md <- c(audit_md,md_table(audit_rows),'')
    writeLines(audit_md,file.path(out,'organelle_annotations.md'))
    md <- c(md,link('Audited mitochondrial feature counts','reports/main/organelle_annotations.md'),'')
}
if(nrow(recovery)>0) {
    recovery_table <- map_dfr(seq_len(nrow(recovery)),function(i) {
        record <- recovery[i,]
        values <- read_tsv(I(record$content),col_types=cols(.default=col_character()),show_col_types=FALSE)
        if(!'status' %in% names(values)) stop('Organelle recovery record has no status')
        tibble(Individual=record$id,Organelle=record$organelle,Status=str_replace_all(values$status,'_',' '))
    })
    if(nrow(organelle)==0 || any(recovery_table$Status=='no recovery')) md <- c(md,md_table(recovery_table),'')
    md <- c(md,link('All recovery outcomes','reports/main/evidence_index.md#organelle-recovery'),'')
}
# Current task summaries are available even with final-only QC.
refinement <- function(kind) {
    entries <- artifacts |> filter(type==kind)
    map2_dfr(entries$content,entries$path,function(text,path) {
        row <- read_tsv(I(text),col_types=cols(.default=col_character()),show_col_types=FALSE)
        if(nrow(row)!=1) stop('Expected one assembly summary in ',path)
        row |> mutate(source_path=path)
    })
}
purge_rows <- refinement('purge_summary')
filter_rows <- refinement('organelle_filter')
if(nrow(purge_rows) || nrow(filter_rows)) md <- c(md,'## Contig filtering','')
if(nrow(filter_rows)) {
    filter_table <- filter_rows |> transmute(Assembly=haplotype_id,
        'Contigs removed'=organelle_contigs_removed,'Removed bp'=organelle_total_bp,
        'Unaligned bp'=unaligned_bp, Evidence=link('Alignments',source_path))
    md <- c(md,'### Organelle filtering','',md_table(filter_table),'',
        'Removal requires a single qualifying alignment. Unaligned bp counts bases on removed contigs outside the union of all reported organelle alignments meeting the identity cutoff. Overlaps count once. Repeats and reference boundaries can leave organelle sequence unaligned.','')
}
if(nrow(purge_rows)) {
    purge_table <- purge_rows |> transmute(Assembly=assembly,Mapping=preset,
        'Input sequences'=input_records,'Retained sequences'=retained_records,
        'Net bp removed'=net_removed_bp,'Haplotig bp'=haplotig_bp,
        Evidence=paste(link('Summary',source_path),
            link('Depth',sub('purge_summary.tsv$','PB.stat',source_path)),
            link('Cutoffs',sub('purge_summary.tsv$','cutoffs',source_path)),
            if_else(as.numeric(candidate_intervals)>0,link('Candidates',sub('purge_summary.tsv$','dups.bed',source_path)),'No candidates'),
            sep=' · '))
    md <- c(md,'### External haplotig purging','',md_table(purge_table),'',
        'Candidate intervals come from purge_dups. Net bp removed compares FASTA lengths before and after end trimming with get_seqs. Compare stage QC for changes in completeness and duplication.','')
}
legacy <- artifacts |> filter(type=='assembly_details')
if(nrow(legacy)>0) md <- c(md,link('Detailed assembly, organelle, telomere and stage QC report',legacy$path[[1]]),'')
index <- c('# Evidence and detailed reports','',
    'Only artifacts supplied by this invocation are listed. Coordinate stages and measurement definitions remain with their evidence reports.','')
themes <- list('Assembly quality'=c('interactive_qc','snail','stage_qc','organelle_filter','purge_summary'),
    'Chromosome structure and comparisons'=c('dotplot','ribbon','contact_map','telomere_extension','chimera_registry'),
    'Organelle assemblies'=c('organelle','plant_organelles','organelle_annotation','annotation_counts','annotation_loci','organelle_stats','organelle_recovery'),
    'Pangenome'=c('pangenome','pangenome_summary','pangenome_measurements','graph_review_rows','graph_review_audit'),
    'Demographic history'=c('psmc','psmc_summary'),
    'Methods and provenance'=c('provenance'),'Additional reports'=c('assembly_details'))
themes[['Additional reports']] <- c(themes[['Additional reports']],setdiff(unique(artifacts$type),unlist(themes)))
for(theme in names(themes)) {
    types <- themes[[theme]][themes[[theme]] %in% artifacts$type]
    if(!length(types)) next
    index <- c(index,paste0('## ',theme),'')
    for(type in types) {
    rows <- artifacts |> filter(.data$type==.env$type)
    heading <- c(stage_qc='QC across assembly stages',contact_map='Hi-C contact maps',organelle='Organelle maps',
        organelle_annotation='Organelle annotations',organelle_stats='Organelle measurements',organelle_recovery='Organelle recovery',
        telomere_extension='Telomere extension',pangenome='Pangenome analyses',pangenome_summary='Pangenome source measurements',
        annotation_counts='Annotation feature counts',annotation_loci='Annotation locus audit',chimera_registry='Chimera assessment coverage',provenance='Software and run provenance',
        graph_review_rows='Source sequence representation measurements',graph_review_audit='Graph source-audit settings and outcome',
        interactive_qc=qc_link_title,snail='Final assembly snail plots',dotplot='Dotplots',ribbon='Ribbon plots',assembly_details='Detailed assembly report')
    title <- if(type %in% names(heading)) heading[[type]] else str_to_sentence(str_replace_all(type,'_',' '))
    index <- c(index,paste0('<a id="',str_replace_all(type,'_','-'),'"></a>'),'',paste0('### ',title),'')
    if(type=='contact_map') {
        grouped <- rows |> mutate(resolution=suppressWarnings(as.numeric(str_match(basename(path),'_([0-9]+)bp_')[,2]))) |>
            arrange(id,resolution,path) |> group_by(id) |> summarise(Reports=paste(link(
                if_else(is.na(resolution),basename(path),paste0(format(resolution/1000,trim=TRUE),' kb')),paste0('../../',path)),collapse=' · '),.groups='drop')
        index <- c(index,md_table(grouped |> rename(Assembly=id)),'')
    } else index <- c(index,md_table(rows |> transmute(Item=id,Report=link(report_label(path),paste0('../../',path)))),'')
    }
}
writeLines(index,file.path(out,'evidence_index.md'))
md <- c(md,'## Methods and reproducibility','',
    paste0('Run: **',spec$run$run_name,'** · Nextflow ',spec$run$nextflow,' · Profile ',spec$run$profile,'.'),'',
    if(is.character(spec$run$commit) && length(spec$run$commit)==1 && !is.na(spec$run$commit) && nzchar(spec$run$commit)) paste0('Pipeline commit: `',spec$run$commit,'`.') else
        'Pipeline executed from a working tree; source fingerprints are recorded in run provenance.','',
    link('Software versions','provenance/software_versions.tsv'),' · ',link('Version metadata issues','provenance/software_version_issues.tsv'),' · ',
    link('Run parameters and source fingerprints','provenance/run_provenance.json'),' · ',link('Environment snapshots','provenance/runtime_environments.json'),' · ',
    link('Report renderer versions','reports/main/reporting_versions.tsv'),'')
# Report expectations use the enabled controls AND the sample's actual inputs.
checks <- tibble(Feature=character(),Entity=character(),Status=character(),Reason=character())
check_output <- function(feature,entity,enabled,present,applicable=TRUE,reason='') {
    checks <<- bind_rows(checks,tibble(Feature=feature,Entity=entity,
        Status=if(!enabled) 'DISABLED' else if(!applicable) 'NOT_APPLICABLE' else if(present) 'PRESENT' else 'MISSING',Reason=reason))
}
has_artifact <- function(type,id) any(artifacts$type==type & artifacts$id==id)
registry <- artifacts |> filter(type=='chimera_registry')
if(nrow(registry)>0) {
    coverage <- read_tsv(I(registry$content[[1]]),col_types=cols(.default=col_character()),show_col_types=FALSE)
    coverage_display <- coverage |> transmute(Assembly=assembly,
        Screen=case_when(assessment_status=='assessed' ~ 'Assessed',assessment_status=='no_chromosome_scope' ~ 'Not applied: no confirmed chromosome-scale scope',TRUE ~ 'Assessment unavailable'),
        Explanation=if_else(assessment_status=='no_chromosome_scope',
            'No confirmed chromosome-scale scaffold set was available. This screen limitation does not identify a misjoin or require a cut.',result))
    writeLines(c('# Chimera screening scope and coverage','',
        'Chromosome names can identify sequence associations in fragments without establishing chromosome-scale scaffolds. Assemblies without confirmed chromosome-scale scope remain here as a screen limitation, rather than an actionable warning. Original detection summaries below are distinct from completed review decisions.','',
        md_table(coverage_display),'',link('Recorded decisions','../../assembly_report.md#assembly-decisions-and-changes')),
        file.path(out,'assessment_coverage.md'))
    # Absence of chromosome-scale scope is a screen limitation, not a repair request.
    unresolved <- coverage |> filter(!assessment_status %in% c('assessed','no_chromosome_scope'))
    if(nrow(unresolved)>0) attention <- bind_rows(attention,unresolved |> transmute(Assembly=assembly,Area='Chimera assessment',Item=assembly,
        Issue=paste0('Chimera assessment incomplete: ',result),Details=link('Assessment scope','assembly/chimeras/README.md')))
}
if(isTRUE(spec$run$contract_enabled)) {
    qc_enabled <- !is.null(spec$run$qc_mode) && spec$run$qc_mode!='none'
    if('pmat' %in% names(sample_capabilities)) {
        for(id in sample_capabilities$sample[which(sample_capabilities$pmat)])
            check_output('Plant organelle report',id,TRUE,has_artifact('plant_organelles',id))
    }
    for(i in seq_len(nrow(assemblies))) {
        a <- assemblies[i,];cap <- sample_capabilities |> filter(sample==a$sample)
        has_hifi <- nrow(cap)>0 && isTRUE(cap$hifi[[1]])
        has_hic <- nrow(cap)>0 && isTRUE(cap$hic[[1]])
        has_kmers <- has_hifi || (nrow(cap)>0 && isTRUE(cap$shortread[[1]]))
        has_reads <- has_kmers || (nrow(cap)>0 && isTRUE(cap$ont[[1]]))
        final_qc <- if(nrow(qc)>0) qc |> filter(sample_id==a$sample,stage=='final') else tibble()
        slot <- if(a$haplotype=='primary') 'hap1' else a$haplotype
        measured <- function(analysis_name,metric_name,allow_na=FALSE) {
            if(nrow(final_qc)==0 || !slot %in% names(final_qc)) return(FALSE)
            values <- final_qc[[slot]][final_qc$analysis==analysis_name & final_qc$metric==metric_name]
            length(values)>0 && (allow_na || any(!is.na(suppressWarnings(as.numeric(values)))))
        }
        check_output('Final QC',a$id,qc_enabled,measured('quast','N50'))
        check_output('Final BUSCO',a$id,qc_enabled,measured('busco','complete') && measured('busco','total_busco'))
        check_output('Final k-mer QC',a$id,qc_enabled,measured('merqury','qv') && measured('merqury','kmer_completeness'),has_kmers,'Requires HiFi or matched shotgun reads')
        check_output('Final snail plot',a$id,qc_enabled,has_artifact('snail',a$id))
        check_output('Final mapped-read depth',a$id,qc_enabled,measured('mapped_reads','coverage'),has_reads,'Requires QC reads')
        check_output('Final Hi-C metrics',a$id,qc_enabled,all(map_lgl(c('retention_pct','trans_to_cis','cis_pairs','trans_pairs'),function(m) measured('hic_contact',m,allow_na=m %in% c('retention_pct','trans_to_cis')))),has_hic,'Requires Hi-C reads; undefined ratios are not treated as missing output files')
        for(resolution in chars(str_split(spec$run$contact_resolutions %||% '1000000,500000,250000,100000',','))) {
            found <- any(artifacts$type=='contact_map' & artifacts$id==a$id & str_detect(artifacts$path,fixed(paste0('_',resolution,'bp_'))))
            check_output(paste0('Contact map ',resolution,' bp'),a$id,qc_enabled && isTRUE(spec$run$contact_maps_enabled),found,has_hic,'Requires final QC and Hi-C reads')
        }
        check_output('Chimera assessment',a$id,isTRUE(spec$run$chimera_enabled),nrow(registry)>0 && a$id %in% coverage$assembly)
    }
    pairs <- crossing(left=assemblies$id,right=assemblies$id) |> filter(left<right) |>
        filter(assemblies$taxid[match(left,assemblies$id)]==assemblies$taxid[match(right,assemblies$id)])
    if((spec$run$comparison_mode %||% 'within_sample')=='within_sample') pairs <- pairs |>
        filter(assemblies$sample[match(left,assemblies$id)]==assemblies$sample[match(right,assemblies$id)])
    if(nrow(pairs)==0) check_output('Pairwise figures','cohort',isTRUE(spec$run$comparisons_enabled),FALSE,FALSE,'No eligible pairs')
    for(i in seq_len(nrow(pairs))) for(type in c('dotplot','ribbon')) {
        id <- paste(pairs$left[i],pairs$right[i],sep=' / ')
        check_output(type,id,isTRUE(spec$run$comparisons_enabled),has_artifact(type,id))
    }
    for(id in unique(artifacts$id[artifacts$type=='organelle_annotation'])) {
        check_output('Annotation feature audit',id,TRUE,has_artifact('annotation_counts',id) && has_artifact('annotation_loci',id))
    }
    for(i in which(artifacts$type=='organelle_recovery')) {
        recovery_status <- read_tsv(I(artifacts$content[[i]]),show_col_types=FALSE)
        recovered <- any(recovery_status$status %in% c('recovered','circular','linear'))
        check_output('Recovered mitogenome GenBank',artifacts$id[[i]],TRUE,has_artifact('organelle_annotation',artifacts$id[[i]]),
            recovered,'Requires a recovered mitogenome; no recovery remains an explicit outcome')
    }
    for(cohort in elig$cohorts) {
        id <- as.character(cohort$taxid)
        for(name in c('pangenome_build_report.md','pangenome_input_report.md',if(!isTRUE(spec$run$graph_validate_only)) 'source_report.md'))
            check_output(name,id,isTRUE(spec$run$graph_enabled),any(artifacts$type=='pangenome' & artifacts$id==id & basename(artifacts$path)==name),isTRUE(cohort$ready),'Requires an admitted graph cohort')
    }
} else check_output('Run-control contract','run',TRUE,FALSE,FALSE,'Original run controls unavailable; output expectations not inferred')
check_output('PSMC report','run',isTRUE(spec$run$psmc_enabled),nrow(psmc)>0)
write_tsv(checks,file.path(out,'report_completeness.tsv'))
missing <- checks |> filter(Status=='MISSING')
if(nrow(missing)>0) attention <- bind_rows(attention,missing |> transmute(Assembly=if_else(Entity %in% assemblies$id,Entity,NA_character_),Area='Report completeness',Item=Entity,Issue=paste('Expected output missing:',Feature),Details=link('Completeness checks','reports/main/report_completeness.md')))
writeLines(c('# Report completeness','',
    'Expected outputs are evaluated using run controls, eligible assemblies and available read types. Disabled and inapplicable analyses are distinguished from missing expected outputs. This checks report inputs; published files and local links are checked after Nextflow finishes publishing.','',md_table(checks)),file.path(out,'report_completeness.md'))
md <- c(md,link('Report completeness checks','reports/main/report_completeness.md'),'')
# Keep the individual evidence rows separate from the compact review groups.
priorities <- c('Action required','Review recommended','Observation')
attention <- attention |> mutate(Priority=case_when(
    Area=='Pangenome graph' & !is.na(Assembly) ~ priorities[3],
    Area %in% c('Chimera assessment','Pangenome graph') ~ priorities[2],
    TRUE ~ priorities[1]))
finding <- function(area,item,issue,details,assembly=NA_character_,priority=priorities[2]) {
    attention <<- bind_rows(attention,tibble(Area=area,Item=item,Issue=issue,
        Details=details,Assembly=assembly,Priority=priority))
}
# Reuse the detailed verdict including combined diploid k-mer metrics.
quality_reviews <- tibble(sample_id=character(),flags=character())
if(nrow(legacy) && !is.na(legacy$content[[1]]) && nzchar(legacy$content[[1]])) {
    quality_reviews <- read_tsv(I(legacy$content[[1]]),col_types=cols(.default=col_character()),show_col_types=FALSE)
    for(i in seq_len(nrow(quality_reviews))) {
        finding('Assembly quality',quality_reviews$sample_id[i],quality_reviews$flags[i],
                link('Review thresholds',legacy$path[[1]]))
    }
}
if(isTRUE(spec$run$graph_enabled)) for(cohort in elig$cohorts) {
    reasons <- chars(cohort$reasons)
    # A single individual below the cohort minimum is outside graph scope.
    if(isFALSE(cohort$ready) && length(chars(cohort$individuals))>1 &&
       any(reasons!='fewer_than_minimum_eligible_individuals'))
        finding('Graph eligibility',species_label(as.character(cohort$taxid)),
            paste('Graph withheld.',paste(str_replace_all(reasons,'_',' '),collapse=', ')),
            link('Check eligibility','reports/main/report_completeness.md'))
}
if(nrow(plants)) for(i in seq_len(nrow(plant_rows))) {
    x <- plant_rows[i,]
    if(!is.na(x$review) && nzchar(x$review))
        finding(if(x$choice=='unresolved') 'Organelle recovery' else 'Annotation',
                paste(x$sample,x$organelle),x$review,link('Review plant organelles',x$report))
}
if(nrow(recovery)) for(i in seq_len(nrow(recovery_table))) {
    x <- recovery_table[i,]
    if(!x$Status %in% c('circular','recovered'))
        finding('Organelle recovery',x$Individual,paste(x$Organelle,x$Status),
                link('Inspect recovery','#organelle-results'))
}
if(nrow(organelle)) for(id in unique(org_display$Individual[org_display$Recovery=='Not circular']))
    if(!any(attention$Area=='Organelle recovery' & attention$Item==id))
        finding('Organelle recovery',id,'Mitogenome reported as non-circular',link('Inspect recovery','#organelle-results'))
if(nrow(annotation_counts)) for(id in counts$sample_id[which(counts$annotated_loci==0)])
    finding('Annotation',id,'No annotated loci',link('Inspect annotation','reports/main/organelle_annotations.md'))
if(nrow(painting)) {
    conflicts <- painting |> filter(chromosome=='Ambiguous',startsWith(sequence,'chr')) |>
        group_by(assembly) |> summarise(n=n_distinct(sequence),bp=sum(end_exclusive-start_0based),.groups='drop')
    for(i in seq_len(nrow(conflicts))) {
        x <- conflicts[i,]
        finding('Chromosomes',x$assembly,sprintf('Ambiguous painting spans %s bp on %d named sequence(s)',x$bp,x$n),
                link('Compare mapping blocks','reports/main/painting_blocks.tsv'),x$assembly,priorities[3])
    }
}
if(nrow(read_values)) for(id in (read_values |> filter(metric=='coverage',value==0) |>
    inner_join(assemblies,by=c('sample_id'='sample','haplotype')) |> pull(id)))
    finding('Read support',id,'Mean mapped depth is zero',link('Check read inputs and mapping','#final-read-support'),id)
if('unassessed' %in% names(artifacts)) for(i in which(artifacts$unassessed>0)) {
    x <- artifacts[i,]
    finding('Structural variation',species_label(x$id),paste('Sites unassessed after projection errors',x$unassessed),
        link('Check site coordinates',x$path),priority=priorities[3])
}
# Check final coverage in its own coordinate frame, including runs without FCS.
zero_records <- map_dfr(spec$coverage,function(entry) {
    key <- entry$assembly
    ref <- names_data |> filter(assembly==key)
    cov <- optional_tsv(entry$path) |>
        transmute(new_name=`#rname`,from=as.numeric(startpos),to=as.numeric(endpos),depth=as.numeric(meandepth)) |>
        filter(new_name!='*')
    if(!nrow(ref) || anyDuplicated(cov$new_name) || !setequal(cov$new_name,ref$new_name) ||
       any(cov$from!=1 | cov$to!=ref$length[match(cov$new_name,ref$new_name)]) ||
       any(!is.finite(cov$depth) | cov$depth<0)) stop('Invalid final coverage for ',key)
    cov |> filter(depth==0) |> inner_join(ref,by='new_name') |>
        select(assembly,new_name,old_name,length,depth) |> arrange(desc(length))
})
if(nrow(zero_records)) {
    write_tsv(zero_records,file.path(out,'zero_depth.tsv'))
    heading <- match('## Final read support',md)
    if(!is.na(heading)) md <- append(md,c('',link('Sequences with zero mapped read depth','reports/main/zero_depth.tsv')),after=heading)
    for(key in unique(zero_records$assembly)) {
        z <- zero_records |> filter(assembly==key)
        bp <- sum(z$length)
        finding('Read support',key,sprintf('%d sequences with zero mapped depth, %s bp (%.4f%%). Largest %s (%s bp).',
            nrow(z),scales::comma(bp,accuracy=1),100*bp/assembly_lengths$assembly_bp[match(key,assembly_lengths$assembly)],
            z$new_name[1],scales::comma(z$length[1],accuracy=1)),
            link('Inspect zero-depth sequences','reports/main/zero_depth.tsv'),key)
    }
}
fcs <- tibble(assembly=character(),stage=character(),fcs_status=character(),adaptor_status=character())
for(i in which(contamination$id!='overview' & !is.na(contamination$content))) {
    entry <- contamination[i,]
    if(!nzchar(entry$content)) next
    tab <- read_tsv(I(entry$content),col_types=cols(.default=col_character()),show_col_types=FALSE)
    if(any(tab$stage!=entry$id) || anyDuplicated(tab$assembly)) stop('Inconsistent contamination summary')
    fcs <- bind_rows(fcs,tab)
    for(j in seq_len(nrow(tab))) {
        x <- tab[j,]
        if(x$stage=='final' && isTRUE(x$audit_status=='REVIEW / CLEANUP REQUIRED'))
            finding('Final FCS',x$assembly,sprintf('GX actions %s (review %s), adaptor actions %s',x$fcs_actions,x$fcs_review_actions,x$adaptor_actions),
                    link('Inspect final recommendations',entry$path),x$assembly)
        if(x$stage!='final' && isTRUE(as.numeric(x$internal_adaptor_intervals)>0))
            finding('Earlier FCS',x$assembly,paste(x$internal_adaptor_intervals,if(x$internal_adaptor_intervals==1)'internal adaptor interval' else 'internal adaptor intervals','at the',x$stage,'stage'),
                    link('Review split coordinates',paste0(entry$path,'#internal-adaptor-intervals')),x$assembly,priorities[3])
        if(x$stage!='final' && isTRUE(as.numeric(x$fcs_review_actions)>0))
            finding('Earlier FCS',x$assembly,paste(x$stage,x$fcs_review_actions,'GX review entries before cleanup'),
                    link('Compare with final audit',entry$path),x$assembly,priorities[3])
        if(isTRUE(x$blobtools_status=='completed') && isTRUE(as.numeric(x$whole_contig_candidates)>0))
            finding('BlobTools',x$assembly,paste(x$stage,x$whole_contig_candidates,'whole-contig candidates'),
                    link('Check review decisions',entry$path),x$assembly)
    }
}
audited <- fcs |> filter(stage=='final',fcs_status=='completed',adaptor_status=='completed') |> pull(assembly)
if(isTRUE(spec$run$final_fcs_enabled)) for(id in setdiff(assemblies$id,audited))
    finding('Final FCS',id,'Expected GX or adaptor audit unavailable',link('Check supplied evidence','reports/main/evidence_index.md'),id,priorities[1])
if(!'Sequence' %in% names(attention)) attention <- mutate(attention,Sequence=NA_character_,Cohort=NA_character_)
attention <- attention |> select(Area,Item,Issue,Details,Priority,Assembly,Cohort,Sequence) |>
    distinct() |> arrange(match(Priority,priorities),Area,Item)
write_tsv(attention,file.path(out,'needs_attention.tsv'))
compact <- attention |> filter(is.na(Sequence),Area!='Chromosomes') |> transmute(Priority,Area,Item,Issue,Details)
if(any(attention$Area=='Chromosomes')) {
    grouped <- conflicts |> left_join(assemblies,by=c('assembly'='id')) |> group_by(taxid) |>
        summarise(Item=species_label(first(taxid)),Issue=sprintf('Assemblies with ambiguous painting %d. Total span %s bp across %d named sequences',
            n(),format(sum(bp),big.mark=',',scientific=FALSE),sum(n)),.groups='drop') |>
        transmute(Priority=priorities[3],Area='Chromosomes',Item,Issue,Details=link('Inspect blocks','reports/main/painting_blocks.tsv'))
    compact <- bind_rows(compact,grouped)
}
for(k in names(graph_records)) {
    paths <- graph_records[[k]]
    selected <- attention |> filter(Cohort==k,!is.na(Sequence))
    for(seq_id in unique(selected$Sequence)) {
        hits <- selected |> filter(Sequence==seq_id)
        h <- paths |> filter(sequence==seq_id,assembly %in% hits$Assembly)
        ratios <- 100*h$retained_path_fraction
        label <- if(nrow(h)==1) paste(h$assembly,seq_id) else paste(species_label(k),seq_id)
        issue <- if(nrow(h)>1 && all(is.finite(ratios))) sprintf('%d assemblies from %d individuals, %.1f to %.1f%% path / input',
            nrow(h),n_distinct(assemblies$sample[match(h$assembly,assemblies$id)]),min(ratios),max(ratios)) else hits$Issue[1]
        if(nrow(h)==1 && grepl('^chr[^+]+_[0-9]+$',seq_id) && all(c('source_bp','clip_retained_path_bp') %in% names(paths))) {
            pieces <- paths |> filter(assembly==h$assembly,sub('_[0-9]+$','',sequence)==sub('_[0-9]+$','',seq_id))
            if(nrow(pieces)>1 && all(is.finite(pieces$clip_retained_path_bp)) && all(is.finite(pieces$source_bp) & pieces$source_bp>0))
                issue <- paste0(paste(sprintf('%s (%.1f Mb) %.1f%%',pieces$sequence,pieces$source_bp/1e6,
                    100*pieces$clip_retained_path_bp/pieces$source_bp),collapse=', '),
                    sprintf('. Combined %.1f%%',100*sum(pieces$clip_retained_path_bp)/sum(pieces$source_bp)))
        }
        compact <- bind_rows(compact,tibble(Priority=priorities[3],Area='Pangenome graph',Item=label,
            Issue=issue,Details=link('Compare paths',paste0('reports/main/pangenome_',k,'.md'))))
    }
}
# A complete output check measures availability, never biological quality.
domains <- list(Quality='^Final (QC|BUSCO|k-mer QC|snail plot)$',Reads='^Final mapped',`Hi-C`='^(Final Hi-C|Contact map)',Chimeras='^Chimera assessment')
matrix_rows <- map_dfr(seq_len(nrow(assemblies)),function(i) {
    a <- assemblies[i,]
    id <- a$id
    check <- function(pattern) {
        states <- checks$Status[checks$Entity==id & grepl(pattern,checks$Feature)]
        if(!length(states)) return('?')
        if('MISSING' %in% states) return('Action')
        if('PRESENT' %in% states) return('OK')
        if('NOT_APPLICABLE' %in% states) return('N/A')
        'Off'
    }
    cells <- map_chr(domains,check)
    if(cells['Quality']=='OK') {
        cells['Quality'] <- if(a$sample %in% quality_reviews$sample_id) 'Review' else 'Present'
    }
    if(isFALSE(spec$run$chimera_enabled)) cells['Chimeras'] <- 'Off'
    if(nrow(registry) && !isFALSE(spec$run$chimera_enabled) && id %in% coverage$assembly[coverage$assessment_status=='no_chromosome_scope']) cells['Chimeras'] <- 'N/A'
    paths <- graph_records[[as.character(a$taxid)]]
    cells['Painting'] <- if(nrow(painting) && id %in% painting$assembly) 'OK' else if(isFALSE(spec$run$painting_enabled)) 'Off' else if(!id %in% expected_painting) 'N/A' else '?'
    cells['Final FCS'] <- if(id %in% audited) 'OK' else if(isFALSE(spec$run$final_fcs_enabled)) 'Off' else '?'
    cells['Graph'] <- if(isFALSE(spec$run$graph_enabled)) 'Off' else if(!a$graph_member || isTRUE(spec$run$graph_validate_only)) 'N/A' else if(!is.null(paths) && id %in% paths$assembly) 'OK' else '?'
    if(a$graph_member && any(missing$Entity==a$taxid & missing$Feature %in% c('source_report.md','pangenome_build_report.md','pangenome_input_report.md')))
        cells['Graph'] <- 'Action'
    for(j in rev(which(attention$Assembly==id))) {
        x <- attention[j,]
        column <- switch(x$Area,'Assembly join decisions'='Chimeras','Chimera assessment'='Chimeras',
            'Pangenome graph'='Graph','Chromosomes'='Painting','Final FCS'='Final FCS','Read support'='Reads',NULL)
        if(!is.null(column) && cells[column]!='Action') cells[column] <- c('Action','Review','Note')[match(x$Priority,priorities)]
    }
    as_tibble_row(c(Assembly=id,cells))
})
write_tsv(matrix_rows,file.path(out,'review_matrix.tsv'))
targets <- c(Quality='reports/main/report_completeness.md',Reads='#final-read-support',`Hi-C`='reports/main/report_completeness.md',
    Chimeras='#assembly-decisions-and-changes',Painting='#chromosome-structure',`Final FCS`='#contamination-evidence',Graph='#pangenome')
display <- matrix_rows
if(!has_hic_data) display[['Hi-C']] <- NULL
if(!has_names && !any(matrix_rows$Painting %in% c('Action','Review','Note','?'))) display$Painting <- NULL
section_targets <- paste0('#',str_replace_all(tolower(sub('^## ','',md[startsWith(md,'## ')])),' ','-'))
for(column in intersect(names(targets),names(display))) for(i in which(display[[column]] %in% c('Action','Review','Note'))) {
    target <- targets[[column]]
    if(column=='Quality' && display[[column]][i]=='Review') target <- legacy$path[[1]]
    if(column=='Chimeras' && display[[column]][i]=='Review') target <- 'reports/main/assessment_coverage.md'
    if(display[[column]][i]=='Action' && column!='Chimeras') target <- 'reports/main/report_completeness.md'
    if(column=='Final FCS' && display[[column]][i]=='Action') target <- 'reports/main/evidence_index.md'
    if(startsWith(target,'#') && !target %in% section_targets)
        target <- 'reports/main/report_completeness.md'
    display[[column]][i] <- link(display[[column]][i],target)
}
totals <- map_int(priorities,function(p) sum(compact$Priority==p))
section <- c('## Needs attention','',sprintf('**Action required %d · Review recommended %d · Observations %d**',totals[1],totals[2],totals[3]),'',
    if(!nrow(compact)) 'No outstanding findings in the available checks.' else 'Counts refer to the findings below. Repeated graph flags are grouped within each species.','')
for(p in priorities) {
    group <- compact |> filter(Priority==p) |> select(-Priority)
    if(nrow(group)) section <- c(section,paste('###',if(p=='Observation') 'Observations' else p),'',md_table(head(group,10)),'',
        if(nrow(group)>10) c(sprintf('Showing 10 of %d findings in this category. See all individual findings below.',nrow(group)),''))
}
if(any(attention$Area=='Pangenome graph')) section <- c(section,
    'Graph ratios compare CLIP path traversal with input length. They do not measure missing DNA or imply an assembly edit.','')
section <- c(section,link('All individual findings','reports/main/needs_attention.tsv'),'',
    '### Assembly checks','',md_table(display),'',
    'Quality shows Present when required outputs are available and Review when a configured sample threshold is flagged. Paired assemblies share the sample verdict. OK means the other available checks raised no flag. Off means disabled, N/A means outside scope and ? means unavailable. Read support includes zero-depth records.','',
    link('Assembly checks table','reports/main/review_matrix.tsv'),'')
# Describe measurements without treating within-cohort variation as failure.
comparison <- assemblies |> select(Assembly=id,sample_id=sample,haplotype) |>
    left_join(assembly_lengths |> select(Assembly=assembly,assembly_bp),by='Assembly') |>
    left_join(names_data |> group_by(Assembly=assembly) |> summarise(
        Named=sum(startsWith(new_name,'chr')),
        unplaced=sum(length[!startsWith(new_name,'chr')]),
        Split=sum(table(sub('_[0-9]+$','',new_name[grepl('^chr[^+]+_[0-9]+$',new_name)]))>1),.groups='drop'),by='Assembly')
metric_values <- function(tab,key,field) {
    if(!nrow(tab)) return(rep(NA_real_,nrow(comparison)))
    lookup <- tab |> filter(metric==key) |> select(sample_id,haplotype,all_of(field))
    left_join(comparison,lookup,by=c('sample_id','haplotype'))[[field]]
}
quality <- if(nrow(qc)) q else tibble()
measures <- comparison |> transmute(Assembly,`Size (Mb)`=round(assembly_bp/1e6,2),
    `BUSCO (%)`=round(metric_values(quality,'complete','measurement'),1),
    QV=round(metric_values(quality,'qv','measurement'),1),
    `Depth (×)`=round(metric_values(read_values,'coverage','value'),1),
    `Hi-C retained (%)`=round(metric_values(read_values,'retention_pct','value'),1),
    Named,Split,`Unplaced (Mb)`=round(unplaced/1e6,2))
if(!has_hic_data) measures[['Hi-C retained (%)']] <- NULL
if(!has_names) measures <- measures |> select(-Named,-Split,-`Unplaced (Mb)`)
if(nrow(assemblies)>1) section <- c(section,'<details><summary>Compare final assembly measurements</summary>','',
    md_table(measures),'',if(has_names) 'Named counts chromosome-labelled sequences. Split counts chromosome names with multiple numbered pieces. Unplaced uses the final name map. Compare measurements within species and read types. No universal quality or chromosome-count cutoff is applied.','','</details>','')
if(nrow(events)) section <- c(section,sprintf('**Resolved joins** · %d cut and verified · %d retained by review.',
    sum(events$status=='Cut applied and verified'),sum(events$status=='Retained by review')),'')
earlier <- fcs |> filter(stage!='final',fcs_status=='completed')
if(nrow(earlier)) {
    action_count <- function(x) if(anyNA(x)) 'unavailable' else as.character(sum(as.numeric(x)))
    section <- c(section,sprintf('Earlier screens · GX actions %s · Adaptor actions %s. Counts are recommendations, not verified removals.',
        action_count(earlier$fcs_actions),action_count(earlier$adaptor_actions)),'')
}
md <- append(md,section,after=4)
first_section <- which(str_detect(md,'^## ') & md!='## Needs attention')[1]
md <- append(md,downloads_md,after=if(is.na(first_section)) length(md) else first_section-1)
sections <- md[str_detect(md,'^## ')]
anchor <- function(h) h |> str_remove('^## ') |> str_to_lower() |> str_remove_all('[^a-z0-9 -]') |> str_replace_all(' +','-')
toc <- c('## Contents','',map_chr(sections,function(h) paste0('- ',link(str_remove(h,'^## '),paste0('#',anchor(h))))),'')
md <- append(md,toc,after=4)
writeLines(md,'assembly_report.md')
write_json(list(format_version=1,run=spec$run,assemblies=assemblies,
    qc_present=nrow(qc)>0,painting_required=isTRUE(spec$run$painting_enabled),
    expected_painting=as.list(expected_painting),painted_assemblies=as.list(if(nrow(painting)>0) unique(painting$assembly) else character()),
    events=events),file.path(out,'report_manifest.json'),pretty=TRUE,auto_unbox=TRUE,na='null')
writeLines(capture.output(sessionInfo()),file.path(out,'R_session.txt'))
write_tsv(tibble(tool=c('R','ggplot2','tidyverse','jsonlite','patchwork'),version=c(as.character(getRversion()),
    map_chr(c('ggplot2','tidyverse','jsonlite','patchwork'),function(x) as.character(packageVersion(x))))),file.path(out,'reporting_versions.tsv'))
