# ggplot figures from the same evidence tables as the Markdown review.
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
setwd(commandArgs(trailingOnly=TRUE)[1])
tab <- function(name) read.delim(paste0(name, ".tsv"), quote="", comment.char="",
                                 colClasses="character", na.strings=character())
scope <- readLines("scope.txt")[1]
nodes <- tab("nodes")
links <- tab("edges")
links$reads <- as.numeric(links$reads)
links$max_triplet_reads <- as.numeric(links$max_triplet_reads)
routes <- subset(tab("routes"), segments=="3" & type=="variable")
hm <- tab("heatmap")
ink <- "#193449"
teal <- "#007972"
rust <- "#C35520"
gray <- "#667889"
pale <- "#D8E0E6"
tags <- c(mt="Mitochondrion",pt="Plastid")
fmt <- function(x) format(as.numeric(x),big.mark=",",trim=TRUE,scientific=FALSE)
style <- theme_minimal(base_size=12) + theme(
  text=element_text(colour=ink), plot.title=element_text(face="bold",size=15),
  plot.subtitle=element_text(colour=gray,margin=margin(b=9)),
  plot.caption=element_text(size=10.5,colour=gray,hjust=0,margin=margin(t=10)),
  plot.title.position="plot", plot.caption.position="plot",
  plot.margin=margin(12,18,10,18), axis.text=element_text(colour=ink),
  panel.grid.minor=element_blank(), legend.position="bottom")
header <- function(title,sub,caption) plot_annotation(
  title=title,subtitle=paste(scope,sub,sep="    /    "),caption=caption,
  theme=style + theme(plot.title=element_text(size=20)))
save_plot <- function(p,stem,w,h) {
  ggsave(paste0(stem,".png"),p,width=w,height=h,device=ragg::agg_png,bg="white",dpi=175,limitsize=FALSE)
  ggsave(paste0(stem,".pdf"),p,width=w,height=h,device=grDevices::cairo_pdf,bg="white",limitsize=FALSE)
}
blank <- function(label) ggplot()+theme_void()+annotate("text",x=1,y=1,label=label,colour=ink)

# Place parallel oriented links on separate arcs. Segment locations are schematic.
position_nodes <- function(d,e) {
  g <- igraph::graph_from_data_frame(e[c("source","dest")],directed=FALSE,vertices=d["node"])
  active <- which(igraph::degree(g)>0)
  isolated <- setdiff(seq_len(nrow(d)), active)
  sub <- igraph::simplify(igraph::induced_subgraph(g,active))
  active <- match(igraph::V(sub)$name,d$node)
  scale01 <- function(x) if (diff(range(x))<1e-6) rep(.5,length(x)) else (x-min(x))/diff(range(x))
  d$x <- d$y <- 0
  if (length(active)<=3) {
    ord <- order(-igraph::degree(sub))
    if (length(ord)==3) ord <- ord[c(2,1,3)]
    d$x[active[ord]] <- scale01(seq_along(ord))
    d$y[active] <- .5
  } else {
    set.seed(31)
    # Look for a projection with clearance around nodes and the count labels.
    indices <- igraph::as_edgelist(sub,names=FALSE)
    best <- -Inf
    for (j in seq_len(35)) {
      xy <- if (j<=10) igraph::layout_with_kk(sub,coords=matrix(rnorm(length(active)*2),ncol=2)) else
        igraph::layout_with_fr(sub,niter=800)
      # Give degree-two nodes on parallel paths space on either side of the direct line.
      pair <- vapply(seq_len(nrow(xy)),function(i) paste(sort(as.integer(igraph::neighbors(sub,i))),collapse=","),"")
      for (key in unique(pair[duplicated(pair) & igraph::degree(sub)==2])) {
        ix <- which(pair==key)
        nb <- as.integer(igraph::neighbors(sub,ix[1]))
        vec <- xy[nb[1],]-xy[nb[2],]
        for (i in seq_along(ix))
          xy[ix[i],] <- colMeans(xy[nb,])+c(-vec[2],vec[1])*(i-(length(ix)+1)/2)*.55
      }
      side <- function(i) {
        start <- xy[indices[,1],,drop=FALSE]
        ends <- xy[indices[,2],,drop=FALSE] - start
        outer(ends[,1],xy[indices[,i],2], "*") - ends[,1]*start[,2] -
          outer(ends[,2],xy[indices[,i],1], "*") + ends[,2]*start[,1]
      }
      split <- side(1)*side(2) < -1e-9
      crossings <- sum(split & t(split))/2
      for (a in seq(0,pi,length.out=17)) {
        x <- scale01(xy[,1]*cos(a)+xy[,2]*sin(a))
        y <- scale01(xy[,2]*cos(a)-xy[,1]*sin(a))
        xy2 <- cbind(x*1.8,y)
        mids <- (xy2[indices[,1],,drop=FALSE]+xy2[indices[,2],,drop=FALSE])/2
        ds <- as.vector(dist(rbind(xy2,mids)))
        # Penalise labels near unrelated edges, including crossings away from midpoints.
        line_samples <- do.call(rbind,lapply(c(.2,.35,.65,.8),function(f)
          f*xy2[indices[,1],,drop=FALSE]+(1-f)*xy2[indices[,2],,drop=FALSE]))
        proximity <- as.matrix(dist(rbind(xy2,line_samples)))[seq_along(x),-seq_along(x)]
        score <- min(ds) - crossings - sum(pmax(0,.046-proximity)) - sum(pmax(0,.105-ds))
        if (score>best) {
          best <- score
          d$x[active] <- x
          d$y[active] <- y
        }
      }
    }
  }
  if (length(isolated)) {
    d$x[isolated] <- seq(.05,.95,length.out=length(isolated))
    d$y[isolated] <- -.16
  }
  d
}

direct <- all(links$measure=="link")
graph_panel <- function(tag) {
  d <- nodes[nodes$target==tag,]
  e <- links[links$target==tag,]
  d <- position_nodes(d,e)
  d$fill <- ifelse(d$node %in% routes$central[routes$target==tag],ink, "#E6F0F3")
  d$text <- ifelse(d$fill==ink,"white",ink)
  pair <- paste(pmin(e$source,e$dest),pmax(e$source,e$dest))
  bends <- ave(seq_along(pair),pair,FUN=function(i) seq_along(i)-(length(i)+1)/2)
  paths <- do.call(rbind,lapply(seq_len(nrow(e)),function(i) {
    u <- match(e$source[i],d$node)
    v <- match(e$dest[i],d$node)
    t <- seq(0,1,length.out=51)
    x <- d$x[u]+t*(d$x[v]-d$x[u])
    y <- d$y[u]+t*(d$y[v]-d$y[u])
    offset <- (.16*ifelse(nrow(d)<=3,4,1))*bends[i]*4*t*(1-t)
    if (u==v) {
      x <- x+.06*sin(2*pi*t)
      y <- y+.07*(1-cos(2*pi*t))
    } else if (abs(d$x[u]-d$x[v])>abs(d$y[u]-d$y[v])) y <- y+offset else x <- x+offset
    data.frame(x,y,id=i,mid=t==.5,reads=e$reads[i],triplet=e$max_triplet_reads[i],status=e$status[i])
  }))
  paths$colour <- ifelse(paths$reads>0,teal,ifelse(paths$status=="Unassessable",gray,rust))
  paths$value <- ifelse(paths$status=="Unassessable","NA",fmt(paths$reads))
  indirect <- direct & paths$reads==0 & paths$triplet>0
  paths$value[indirect] <- paste0(paths$value[indirect]," (",fmt(paths$triplet[indirect]),")")
  paths$colour[indirect] <- "#63539C"
  ggplot() +
    geom_path(data=paths,aes(x,y,group=id,colour=colour,linewidth=reads,linetype=reads>0)) +
    scale_linewidth_continuous(limits=c(0,max(1,links$reads)),range=c(.65,2.1),transform="sqrt",guide="none") +
    scale_linetype_manual(values=c("TRUE"="solid","FALSE"="dashed"),guide="none") +
    geom_label(data=subset(paths,mid),aes(x,y,label=value,colour=colour),
               size=3.4,fontface="bold",label.size=0,label.padding=unit(.09,"lines")) +
    geom_label(data=d,aes(x,y,label=node,fill=fill,colour=text),size=3.5,fontface="bold",
               label.size=0,label.padding=unit(.32,"lines")) +
    scale_fill_identity()+scale_colour_identity()+
    scale_x_continuous(expand=expansion(add=if(nrow(d)<=3) .09 else .05))+
    scale_y_continuous(expand=expansion(add=if(nrow(d)<=3) .16 else .06))+
    labs(title=sprintf("%s    /    %d segments, %d links",tags[tag],nrow(d),nrow(e)))+
    theme_void()+theme(plot.title=element_text(colour=ink,face="bold",size=13,margin=margin(b=6)),
                       plot.margin=margin(6,0,3,0))
}
graph <- wrap_plots(lapply(names(tags),graph_panel),ncol=1,
                    heights=vapply(names(tags),function(t) max(5,sum(nodes$target==t)),numeric(1)))+
  header("Read support across graph connections",
         if (direct) "Distinct reads crossing each link" else "Strongest three-segment route per link",
         paste("Dark labels mark central segments with alternative routes. Parallel arcs distinguish oriented links. Layout is schematic.",
          if (direct) "Dashed links have no direct support (0) or lack a unique flank (NA). Purple labels give the strongest spanning triplet count in parentheses."
          else "Dashed links lack an observed triplet. Labels show the largest single triplet count on each link. The sample lacks direct link counts.",sep="\n"))
save_plot(graph,"graph",12,9)

repeat_bars <- function(r) {
  if (!nrow(r)) return(blank("No variable three-segment routes"))
  r <- r[order(r$target,r$central,r$configuration,r$route_id),]
  r$n <- as.numeric(r$spanning_reads)
  r$panel <- paste0(tags[r$target],"   ",r$central,"\n",fmt(r$bp)," bp")
  r$panel <- factor(r$panel,levels=unique(r$panel))
  r$id <- factor(r$route_id,levels=rev(r$route_id))
  r$colour <- ifelse(r$status=="Unassessable", gray, ifelse(r$configuration=="A",teal,
                     ifelse(r$configuration=="B",rust,"#67538D")))
  lim <- max(1,r$n)
  ticks <- setNames(paste0(r$configuration,"     ",r$left,"   /   ",r$right),r$route_id)
  ggplot(r,aes(y=id,colour=colour)) +
    geom_segment(aes(x=0,xend=n,yend=id),linewidth=2.7,lineend="butt") +
    geom_point(data=subset(r,status=="Zero"),x=0,shape=21,size=2,fill="white") +
    geom_text(aes(x=n+.021*lim,label=ifelse(status=="Unassessable","NA",fmt(n))),
              hjust=0,fontface="bold",size=3.45)+
    facet_grid(panel~.,scales="free_y",space="free_y",switch="y") +
    scale_y_discrete(labels=ticks)+scale_colour_identity()+
    scale_x_continuous(limits=c(-.01*lim,1.12*lim),breaks=function(z) {
      b <- pretty(c(0,lim)); b[b>=0 & b<=lim & b==floor(b)]
    },labels=fmt,expand=expansion(mult=0))+
    labs(x="Distinct spanning reads per route",y=NULL)+style+
    theme(panel.grid.major.y=element_blank(),strip.placement="outside",
          strip.text.y.left=element_text(angle=0,colour=ink,face="bold",size=10),
          strip.background=element_rect(fill="#EAF1F4",colour=NA),axis.text.y=element_text(size=10),
          panel.spacing.y=unit(5,"pt"),plot.margin=margin(0,0,0,0))
}
bars <- wrap_plots(repeat_bars(routes))+
  header("Which routes cross each repeat?", "One row per flank pair",
         paste("A and B label configurations within a repeat. Signed IDs give left / right flanks with the central segment oriented forward.",
               "Open circles mark zero spanning reads. NA means the graph lacks a qualifying flank. One read can support more than one route.",sep="\n"))
save_plot(bars,"repeats",12,max(5,2.3+.32*nrow(routes)))

matrix_panel <- function(data,title) {
  if (!nrow(data)) return(blank("No variable configurations"))
  ids <- unique(data$group)
  data$y <- factor(data$group,levels=rev(ids))
  data$x <- factor(data$central,levels=sort(unique(data$central)))
  labels <- setNames(paste0(data$group,"   (",data$files,")"),data$group)
  pal <- c(All=teal, Partial="#EDAB47", Zero="#F3D8CB", Unassessable=pale, Absent="#F5F6FA")
  data$text <- ifelse(data$status=="All","white",ink)
  data$letter <- ifelse(data$status=="Absent","–",paste0(data$configuration,
                      ifelse(data$unassessable!="0" & data$tested!="0","*","")))
  ggplot(data,aes(x,y)) +
    geom_tile(aes(fill=status),colour="white",linewidth=.45,show.legend=TRUE)+
    geom_text(aes(label=letter,colour=text),size=3.2,fontface="bold")+
    scale_colour_identity()+scale_fill_manual(values=pal,breaks=names(pal),limits=names(pal),
       labels=c("All observed","Some observed","Zero observed","Unassessable","Absent"),name=NULL)+
    scale_x_discrete(position="top",expand=expansion(add=.5))+
    scale_y_discrete(labels=labels,expand=expansion(add=.5))+
    labs(title=title,x=NULL,y=NULL)+style+
    theme(plot.title=element_text(size=11),axis.text=element_text(size=9),panel.grid=element_blank(),
          legend.text=element_text(size=10),plot.margin=margin(4,7,3,7))
}
mat <- function(hm) {
  if (!nrow(hm)) return(blank("No variable configurations"))
  ids <- unique(hm$group)
  blocks <- min(3,ceiling(length(ids)/40))
  parts <- split(ids,ceiling(seq_along(ids)/ceiling(length(ids)/blocks)))
  panels <- lapply(parts,function(g) {
    data <- hm[hm$group %in% g,]
    title <- paste0("Mitochondrion    /    groups ",match(g[1],ids),"–",match(tail(g,1),ids)," of ",length(ids))
    matrix_panel(data,title)
  })
  wrap_plots(panels,nrow=1)
}
mt <- subset(hm,target=="mt")
pt <- subset(hm,target=="pt")
# Use a compact plastid strip, separate from the wider mitochondrial matrix.
mp <- mat(mt)
pp <- matrix_panel(pt, "Plastid")
ng <- length(unique(mt$group))
nrowmt <- ceiling(ng/min(3,max(1,ceiling(ng/40))))
nrowpt <- length(unique(pt$group))
matrix_plot <- wrap_plots(mp,pp,ncol=1,heights=c(max(4,nrowmt),max(2,nrowpt)),guides="collect")+
  header("Which local configurations match the reads?", "Group ID (files) by central segment",
         paste("M = mitochondrial group, P = plastid group. Each letter refers to one configuration in the repeat plot. Colour shows support across its assessable routes.",
               "Groups are ordered by the number of assessable routes with no reads. An asterisk marks a partially assessable configuration.",sep="\n")) &
  theme(legend.position="bottom")
save_plot(matrix_plot,"compatibility",14,max(6,3.7+.235*(nrowmt+nrowpt)))
