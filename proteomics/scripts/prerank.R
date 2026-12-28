suppressPackageStartupMessages(library(fgsea))
a <- commandArgs(TRUE)
setwd(a[1])
set.seed(301)
r <- read.csv("gsea_ranking.csv",colClasses=c("character","numeric"),na.strings="")
stats <- setNames(r$statistic,r$gene)
if (!any(stats>0) || !any(stats<0)) stop("GSEA requires both signs here")
lines <- strsplit(readLines(a[2],warn=FALSE),"\t",fixed=TRUE)
if (any(lengths(lines)<3)) stop("Invalid GMT")
ids <- vapply(lines,'[',"",1)
if (anyDuplicated(ids)) stop("Duplicate GMT names")
sets <- setNames(lapply(lines,function(z) unique(z[-(1:2)])),ids)
terms <- setNames(vapply(lines,'[',"",2),ids)
res <- as.data.frame(fgseaMultilevel(sets,stats,minSize=10,maxSize=min(500,length(stats)-1),
    BPPARAM=BiocParallel::SerialParam(),nPermSimple=100000,eps=0))
if (!nrow(res)) stop("No eligible GMT pathways. Check organism and gene IDs")
res <- res[order(res$padj,res$pval),]
res$description <- terms[res$pathway]
res$leadingEdge <- vapply(res$leadingEdge,paste,collapse=";","")
write.csv(res,"gsea.csv",row.names=FALSE,na="")
for (i in seq_len(min(3,nrow(res)))) {
    p <- plotEnrichment(sets[[res$pathway[i]]],stats)+ggplot2::ggtitle(res$pathway[i])
    ggplot2::ggsave(sprintf("../figures/gsea_%d.png",i),p,width=7,height=4,dpi=150)
}
capture.output(sessionInfo(),file="gsea_session.txt")
