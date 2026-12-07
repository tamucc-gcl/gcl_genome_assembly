args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({library(ggplot2);library(readr)})
out <- args[[1]]
calls <- read_tsv(file.path(out,"native_events.tsv"),show_col_types=FALSE)
theme_set(theme_bw(base_size=12)+theme(panel.grid.minor=element_blank()))
if(nrow(calls)>0) {
  p <- ggplot(calls,aes(native_type,abs(native_svlen),colour=native_filter)) +
    geom_point(position=position_jitter(width=.12,height=0,seed=16),size=2,alpha=.8) +
    scale_y_log10() + labs(x="Native Swave type",y="Absolute native SVLEN (bp; log scale)",colour="Native filter",
      title="Structural variant records by type",subtitle="Native caller measurements; affected length is not net sequence gain") +
    theme(axis.text.x=element_text(angle=20,hjust=1))
} else { p <- ggplot()+annotate("text",x=0,y=0,label="No native calls at eligible sites")+theme_void() }
ggsave(file.path(out,"native_calls.png"),p,width=10,height=5,dpi=160)
writeLines(capture.output(sessionInfo()),file.path(out,"plot_session.txt"))
