args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({library(ggplot2);library(readr)})
out <- args[[1]]
labels <- c(haplotype_private="Haplotype-private", individual_private_multi_haplotype="Individual-private\nmultiple haplotypes", shared_accessory="Shared accessory", shared_control="Core comparison")
theme_set(theme_bw(base_size=12) + theme(panel.grid.minor=element_blank(),axis.text.x=element_text(angle=20,hjust=1)))
prepare <- function(d) { d$category <- factor(d$category,levels=names(labels),labels=labels);d }
a <- prepare(read_tsv(file.path(out,"assembly_evidence.tsv"),show_col_types=FALSE))
p <- ggplot(a,aes(category,matching_query_fraction)) + geom_boxplot(outlier.shape=NA,fill="#dce8ef") +
  geom_point(position=position_jitter(width=.12,height=0,seed=17),size=.7,alpha=.25) +
  facet_wrap(~relation,nrow=1,labeller=as_labeller(c(other_individual="Other individual",same_individual_other_assembly="Other haplotype of focal individual",source_assembly="Source assembly"))) + scale_y_continuous(limits=c(0,1)) +
  labs(x=NULL,y="Matching query bases / window length",title="Sequence recovery in full cohort assemblies",subtitle="Each point: one window and target assembly; no absence/novelty threshold")
ggsave(file.path(out,"assembly_recovery.png"),p,width=13,height=5,dpi=160)
if (file.exists(file.path(out,"read_kmer_evidence.tsv"))) {
  r <- prepare(read_tsv(file.path(out,"read_kmer_evidence.tsv"),show_col_types=FALSE))
  r$category <- factor(r$category,levels=unname(labels),labels=c("Haplotype-\nprivate","Individual-private\nmultiple haplotypes","Shared\naccessory","Core\ncomparison"))
  p <- ggplot(r,aes(category,fraction_observed)) + geom_boxplot(outlier.shape=NA,fill="#e0eddf",na.rm=TRUE) +
    geom_point(position=position_jitter(width=.12,height=0,seed=17),size=.9,alpha=.35,na.rm=TRUE) +
    facet_wrap(~read_individual,ncol=2) + scale_y_continuous(limits=c(0,1)) +
    labs(x=NULL,y="Fraction of valid distinct query k-mers detected",title="Constituent sequence support in full-read databases",subtitle="Unphased k-mer presence; missing databases are not plotted as zero") +
    theme(axis.text.x=element_text(angle=0,hjust=.5,size=10),axis.title.y=element_text(size=11))
  ggsave(file.path(out,"read_kmers.png"),p,width=12,height=8,dpi=160)
}
writeLines(capture.output(sessionInfo()),file.path(out,"plot_session.txt"))
