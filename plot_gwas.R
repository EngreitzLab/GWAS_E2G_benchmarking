# Usage: Rscript plot_gwas.R OUTPUT_DIR aggregate.tsv [other.tsv ...]
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
dest <- args[1]
if (!dir.create(dest, recursive=TRUE)) stop("Choose a fresh output directory")
columns <- c("panel","kind","method","x","y","xl","xh","yl","yh","n","threshold")
data <- do.call(rbind, lapply(args[-1], function(p)
  read.delim(p, header=FALSE, col.names=columns, quote="", comment.char="")))
stopifnot(all(is.finite(data$x)), all(is.finite(data$y)),
          all(data$x >= 0 & data$x <= 1))
data$method[data$method == "ENCODE-E2G"] <- "ENCODE-rE2G"
fixed <- subset(data, kind != "curve")
stopifnot(!anyDuplicated(fixed[c("panel","kind","method")]))
# Cell-line runs draw different score grids. Keep one complete curve per method
# after verifying shared operating points and their uncertainty intervals.
if(all(c("single","lines") %in% data$panel)) {
  bulk <- subset(data, panel=="lines")
  single <- subset(data, panel=="single")
  shared <- intersect(bulk$method,single$method)
  operating <- function(d) {
    z <- subset(d,method %in% shared & kind != "curve")
    z[order(z$method,z$kind),-1]
  }
  stopifnot("scE2G_multiome" %in% shared,
            isTRUE(all.equal(operating(bulk),operating(single),check.attributes=FALSE)))
  both <- rbind(bulk,subset(single,!method %in% shared))
  both$panel <- "combined"
  data <- rbind(data,both)
}
write.table(data, file.path(dest, "source.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
labels <- c(AG2_release="AG2 release", scE2G_multiome="scE2G Multiome", scE2G_ATAC="scE2G ATAC",
    scABC="scABC", DNase_ENCODE_rE2G="ENCODE-rE2G", ENCODE_rE2G_extended="ENCODE-rE2G extended",
    DNase_ABC="ABC (DNase)", DNase_ABC_distanceToTSS="DNase + distance",
    ABC_distanceToTSS="Element + distance", ScenicPlus="SCENIC+",
    "ENCODE-E2G_Extended"="ENCODE-rE2G extended", "ENCODE-rE2G"="ENCODE-rE2G",
    "In element (DHS) & distance to TSS"="DHS + distance",
    "In element (DHS) & closest expr. gene"="DHS + closest expressed gene",
    "ABC_A=DNase x H3K27ac, C=ENCODE Hi-C"="ABC (DNase x H3K27ac)",
    "ABC_A=DNase, C=Average ENCODE Hi-C"="ABC (DNase)",
    "In element and all expr. genes (<500kb)"="All expressed genes within 500 kb")
colors <- setNames(c("#D64215","#762376","#006699","#008C73","#C34958","#782638",
                     "#518BCE","#405673","#758592","#A06629","#782638","#C34958",
                     "#758592","#675D9B","#288976","#518BCE","#9B7120"), names(labels))
extra <- c("Kendall","ArchR","Cicero","DIRECTNET","FigR","Signac","SnapATAC","SCENT","STARE","GraphReg","EpiMap")
colors[extra] <- c("#748849","#C37B37","#7769A4","#CE7194","#49777B","#6489B2","#BC423E","#693F29","#958311","#774592","#2D729A")
new <- setdiff(unique(data$method), names(colors))
if(length(new)) colors[new] <- hcl.colors(length(new), "Dark 3")
ink <- "#172836"
draw <- function(panel, title, subtitle, letters, note) {
  d <- data[data$panel == panel, ]
  if (!nrow(d)) return(invisible(NULL))
  enc <- panel == "encode"
  types <- if(enc) c("overlap","link") else c("curve","link","pops")
  if (!enc) d <- subset(d, kind != "overlap")
  models <- intersect(names(colors), unique(d$method))
  names <- unname(labels[models])
  names[is.na(names)] <- models[is.na(names)]
  shapes <- setNames(rep(c(16,17,15,18), length.out=length(models)), models)
  if ("AG2_release" %in% models) {
    shapes[] <- c(23,rep(c(16,17,15,18), length.out=length(models)-1))
    subtitle <- paste(subtitle, " /  AG2 release added")
    note <- "AG2 shows one operating point from 22 conditions mapped to 23 clusters, including proxies. Bars show 95% intervals."
  }
  w <- if(enc) 7.1 else 9.3
  h <- 4.5
  for (ext in c("pdf","png")) {
    path <- file.path(dest, paste0(panel, ".",ext))
    if (ext=="pdf") pdf(path,w,h,useDingbats=FALSE) else
      png(path,width=w,height=h,units="in",res=320,type="cairo")
    par(family="sans",fg=ink,col=ink,col.axis=ink,col.lab=ink,mar=rep(0,4),xaxs="i",yaxs="i")
    plot.new()
    plot.window(c(0,1),c(0,1))
    text(.024,.95,title,adj=0,font=2,cex=1.03)
    text(.024,.89,subtitle,adj=0,col="#455867",cex=.73)
    ncol <- if(enc) 3 else 5
    for (k in seq_along(models)) {
      xx <- .035+((k-1) %% ncol)*.96/ncol
      yy <- .213-floor((k-1)/ncol)*min(.052,.137/max(1,ceiling(length(models)/ncol)-1))
      points(xx,yy,pch=shapes[k],col=colors[models[k]],bg=colors[models[k]],cex=.86)
      text(xx+.013,yy,names[k],adj=0,cex=.63)
    }
    text(.024,.032,note,adj=0,col="#455867",cex=.61)
    for (i in seq_along(types)) {
      t <- types[i]
      p <- if(t=="curve") subset(d,kind %in% c("chosen","binary","curve")) else subset(d,kind==t)
      stopifnot(nrow(p)>0)
      pr <- i>1
      left <- (i-1)/length(types)
      par(fig=c(left+if(enc) .086 else .067,left+1/length(types)-.019,.375,.75),new=TRUE)
      xrange <- if(pr) d$xh[d$kind %in% c("link","pops")] else p$xh
      xmax <- min(1, ceiling(max(xrange,na.rm=TRUE)*20)/20)
      ymax <- if(pr) 1 else ceiling(max(p$y,p$yh[p$kind!="curve"],na.rm=TRUE)/2)*2
      plot.new()
      plot.window(c(0,xmax*1.025), c(0,ymax*1.035))
      ticks <- pretty(c(0,ymax),4)
      abline(h=ticks,col="#E2E8EA",lwd=.65)
      if(!pr) abline(h=1,lty=3,col="#899BA5")
      axis(1,at=pretty(c(0,xmax),4),cex.axis=.65,mgp=c(0,.35,0),tck=-.027,lwd=.7)
      axis(2,at=ticks,las=1,cex.axis=.65,mgp=c(0,.4,0),tck=-.027,lwd=.7)
      mtext("Recall",1,1.45,cex=.72)
      mtext(if(pr) "Precision" else "Enrichment (fold)",2,1.85,cex=.72)
      mtext(paste(letters[i],c("  Variant overlap","  Gene linking","  Gene linking with PoPS")[i]),
            3,.6,adj=0,font=2,cex=.78)
      if(t=="curve") for(m in rev(models)) {
        z <- subset(p,method==m & kind %in% c("curve","chosen"))
        if(nrow(z)>1) lines(z[order(z$x),c("x","y")],col=colors[m],lwd=1.15)
      }
      z <- subset(p,kind!="curve")
      z <- z[order(match(z$method,models),decreasing=TRUE),]
      cc <- colors[z$method]
      if(t!="curve") segments(z$xl,z$y,z$xh,z$y,col=cc,lwd=.8)
      segments(z$x,z$yl,z$x,z$yh,col=cc,lwd=.8)
      points(z$x,z$y,pch=shapes[z$method],col=cc,bg=cc,cex=ifelse(z$method=="AG2_release",1.22,.92))
      ag <- subset(z,method=="AG2_release")
      if (nrow(ag)) {
        right <- ag$xh < .8*xmax
        anchor <- if (!pr) ag$x else if (right) ag$xh else ag$xl
        text(anchor,ag$y,"AG2",pos=if(right) 4 else 2,
             offset=if(pr) .25 else .65,font=2,cex=.6,col=colors["AG2_release"])
      }
    }
    dev.off()
  }
}
ci <- "Points show model thresholds. Bars show 95% intervals. Gene linking uses the two highest-ranked genes per credible set."
draw("matched","Blood traits matched to cell lineages","11 traits across five lineages  /  scE2G Fig. 2g-i",c("g","h","i"),
     "Bars show 95% intervals. Coverage differs by method. Some points coincide. Curves use the archived matched comparisons.")
draw("coarse","Blood traits across cell groups","10 PBMC and BMMC groups  /  scE2G Extended Data Fig. 6a-c",letters[1:3],ci)
draw("single","Single-cell methods in K562 and GM12878","Five traits for overlap and 11 for linking  /  scE2G Extended Data Fig. 6d-f",letters[4:6],ci)
draw("lines","Single-cell and bulk methods in K562 and GM12878","Five traits for overlap and 11 for linking  /  scE2G supplementary comparison",letters[5:7],ci)
draw("combined","GWAS benchmarks in K562 and GM12878","Combined cell-line comparisons  /  Five traits for overlap and 11 for gene linking",letters[1:3],
     "Shared models agree at their operating points. Curves retain each model's original threshold grid. Bars show 95% intervals.")
draw("encode","ENCODE-rE2G benchmarks","K562 and GM12878 for overlap, up to 473 blood biosamples for linking  /  Fig. 2f-g",c("f","g"),
     "Supplementary Table 7 reports bars as 1.96 times the standard deviation. Biosample coverage varies by model.")
