library(ggplot2)
library(readr)
root <- commandArgs(TRUE)[1]
load_table <- function(name) read_tsv(file.path(root,paste0("sv_",name,".tsv")),
    col_types=cols(.default=col_character(),records=col_double()),na=character(),progress=FALSE)
fmt <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
theme_set(theme_minimal(base_size=13)+theme(panel.grid.minor=element_blank(),
    plot.title=element_text(face="bold"),legend.position="bottom",
    strip.text=element_text(face="bold"),plot.margin=margin(15,18,14,16)))
save_plot <- function(name,p,h=5,w=11) ggsave(file.path(root,paste0(name,".png")),p,
    width=w,height=h,dpi=150,bg="white",limitsize=FALSE)
empty <- function(title) ggplot()+theme_void()+labs(title=title,subtitle="No qualifying records")
pal <- c(INS="#007873",DEL="#345980",Compound="#D88833",DUP="#8561a6",
         hyperCPX="#ad4859",invDUP="#699729",INV="#695554")
d <- load_table("counts")
den <- read_tsv(file.path(root,"sv_density.tsv"),col_types=cols(chromosome=col_character(),.default=col_double()))
ch <- union(den$chromosome,d$chromosome)
ch <- ch[order(suppressWarnings(as.numeric(sub("^([0-9]+).*","\\1",sub("^chr","",ch)))),ch)]
if(nrow(d)){
    totals <- sort(tapply(d$records,d$category,sum),decreasing=TRUE)
    cats <- names(totals)
    extra <- setdiff(cats,names(pal))
    if(length(extra)) pal[extra] <- hcl.colors(length(extra),"Dark 3")
    d$category <- factor(d$category,cats)
    d$chromosome <- factor(d$chromosome,rev(ch))
    a <- data.frame(category=factor(cats,cats),records=as.numeric(totals))
    left <- ggplot(a,aes(records,category,fill=category))+geom_col(width=.68)+
        geom_text(aes(label=fmt(records)),hjust=-.1,size=4)+
        scale_y_discrete(limits=rev(cats))+scale_x_continuous(expand=expansion(mult=c(0,.48)),labels=fmt)+
        scale_fill_manual(values=pal)+guides(fill="none")+labs(title="Split allele records",x="Records",y=NULL)+
        theme(panel.grid.major.y=element_blank())
    right <- ggplot(d,aes(records,chromosome,fill=category))+geom_col(width=.74)+
        scale_y_discrete(drop=FALSE)+scale_fill_manual(values=pal)+
        scale_x_continuous(labels=fmt,expand=expansion(mult=c(0,.05)))+
        labs(title="By reference sequence",x="Records",y=NULL,fill=NULL)+
        theme(panel.grid.major.y=element_blank())+guides(fill=guide_legend(nrow=2))
    png(file.path(root,"native_calls.png"),width=1950,height=max(940,340+42*length(ch)),res=150)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout=grid::grid.layout(1,2,widths=c(.44,.56))))
    print(left,vp=grid::viewport(layout.pos.col=1))
    print(right,vp=grid::viewport(layout.pos.col=2))
    dev.off()
} else save_plot("native_calls",empty("Split allele records"))
b <- load_table("lengths")
p <- empty("Affected length")
if(nrow(b)){
    b$category <- factor(b$category,cats)
    b$pct <- 100*b$records/ave(b$records,b$category,FUN=sum)
    p <- ggplot(b,aes(as.numeric(log10_lower)+.05,pct,fill=category))+
        geom_col(width=.098)+facet_wrap(~category,ncol=3)+scale_fill_manual(values=pal)+
        scale_x_continuous(breaks=0:10,labels=function(x) paste(fmt(10^(x%%3)),c("bp","kb","Mb","Gb")[1+x%/%3]),guide=guide_axis(check.overlap=TRUE))+
        guides(fill="none")+labs(title="Affected length by call type",x="Absolute SVLEN (bp, log scale)",y="Measured records within type (%)")
}
save_plot("sv_lengths",p,max(4,1.95*ceiling(length(unique(b$category))/3)+1),13)
p <- empty("Sites with split records")
if(nrow(den)){
    den$i <- match(den$chromosome,rev(ch))
    p <- ggplot(den,aes(xmin=start0/1e6,xmax=end_exclusive/1e6,ymin=i-.43,ymax=i+.43,fill=sites_per_mb))+
        geom_rect()+scale_y_continuous(breaks=seq_along(ch),labels=rev(ch))+
        scale_fill_viridis_c(option="C",trans="sqrt",limits=c(0,NA))+
        labs(title="Sites with split records",x="Reference position (Mb)",y=NULL,fill="Sites / Mb")+
        theme(panel.grid=element_blank(),legend.key.width=grid::unit(1.2,"cm"))
}
save_plot("sv_density",p,max(4,2+.3*length(ch)))
f <- load_table("filters")
p <- empty("Swave filters")
if(nrow(f)){
    f <- merge(expand.grid(category=cats,filter=unique(f$filter),stringsAsFactors=FALSE),
               f,by=c("category","filter"),all.x=TRUE)
    f$records[is.na(f$records)] <- 0
    f$category <- factor(f$category,rev(cats))
    f$pct <- 100*f$records/ave(f$records,f$category,FUN=sum)
    p <- ggplot(f,aes(filter,category,fill=pct))+geom_tile(color="white")+
        geom_text(aes(label=paste0(fmt(records),"  (",ifelse(records==0,"0",ifelse(pct<.01,"<0.01",sprintf("%.2f",pct))),"%)"),color=pct>52))+
        scale_color_manual(values=c("FALSE"="#173147","TRUE"="white"))+
        scale_fill_gradient(low="#edf5f4",high="#005c60",limits=c(0,100))+guides(color="none",fill="none")+
        labs(title="Swave filters by type",subtitle="Record count and percentage within each type",x=NULL,y=NULL)+theme(panel.grid=element_blank())
}
save_plot("sv_filters",p,w=max(10,length(unique(f$filter))*2.5))
x <- head(load_table("compounds"),10)
p <- empty("Compound records")
if(nrow(x)){
    x$rank <- seq_len(nrow(x))
    p <- ggplot(x,aes(records,factor(rank,rev(rank))))+geom_col(fill="#bd6820",width=.68)+
        scale_y_discrete(labels=rev(ifelse(nchar(x$label)>43,paste0(substr(x$label,1,40),"..."),x$label)))+
        geom_text(aes(label=fmt(records)),hjust=-.15)+scale_x_continuous(labels=fmt,expand=expansion(mult=c(0,.2)))+
        labs(title="Most frequent compound labels",x="Split allele records",y=NULL)
}
save_plot("sv_compounds",p)
