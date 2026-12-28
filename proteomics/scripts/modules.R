# Signed coexpression, using detection and variability only for feature selection.
p <- commandArgs(TRUE)[1]
setwd(p)
d <- read.csv("tables/design_input.csv",check.names=FALSE)
save_tab <- function(x,name) write.csv(x,paste0("tables/",name,".csv"),row.names=FALSE,na="")
skip <- function(reason) {
  save_tab(data.frame(status="skipped",reason=reason,n=nrow(d)),"network_status")
  quit(status=0)
}
if(nrow(d)<20) skip("fewer_than_20_samples")
if(file.exists("tables/pair_order.csv") || ncol(d)>2) skip("paired_or_adjusted_design")
suppressPackageStartupMessages(library(WGCNA))
x <- t(as.matrix(read.csv("tables/expression_input.csv",row.names=1,check.names=FALSE)))
stopifnot(identical(rownames(x),d$sample_id))
x <- x[,colMeans(is.finite(x))>=.85,drop=FALSE]
v <- apply(x,2,mad,na.rm=TRUE)
keep <- head(order(v,decreasing=TRUE),1200)
x <- x[,keep[v[keep]>0],drop=FALSE]
if(ncol(x)<60) skip("insufficient_variable_proteins")
for(i in seq_len(ncol(x))) x[is.na(x[,i]),i] <- median(x[,i],na.rm=TRUE)
set.seed(501)
pw <- pickSoftThreshold(x,powerVector=c(1:10,12,14,16,18,20),networkType="signed",verbose=0)$fitIndices
save_tab(pw,"soft_power")
ok <- which(pw$SFT.R.sq>=.8 & pw$slope<0 & pw$mean.k.>1)
power <- if(length(ok)) pw$Power[ok[1]] else 12
net <- blockwiseModules(x,power=power,networkType="signed",TOMType="signed",
    maxBlockSize=1500,minModuleSize=25,mergeCutHeight=.2,randomSeed=501,
    numericLabels=TRUE,verbose=0,nThreads=1)
labs <- net$colors
codes <- sort(unique(labs[labs>0]))
if(!length(codes)) skip("no_modules")
save_tab(data.frame(id=colnames(x),module=labs),"network_universe")
M <- net$MEs[,paste0("ME",codes),drop=FALSE]
r <- as.vector(cor(M,d$arm))
q <- p.adjust(corPvalueStudent(r,nrow(x)),"BH")
out <- list()
for(k in seq_along(codes)) {
    idx <- which(labs==codes[k])
    z <- x[,idx,drop=FALSE]
    mm <- as.vector(cor(z,M[,k]))
    # Resample within arms and recompute PC1 with sign alignment, keeping memberships fixed.
    reps <- replicate(30,{
        take <- unlist(lapply(split(seq_len(nrow(z)),d$arm),function(g) sample(g,ceiling(.8*length(g)))))
        b <- z[take,,drop=FALSE]
        b <- b[,apply(b,2,sd)>0,drop=FALSE]
        me <- prcomp(b,scale.=TRUE,rank.=1)$x[,1]
        as.vector(cor(z[take,,drop=FALSE],me))*sign(as.numeric(cor(me,M[take,k])))
    })
    out[[k]] <- data.frame(id=colnames(z),module=codes[k],kME=mm,GS=as.vector(cor(z,d$arm)),
        stability=rowSums(sign(reps)==sign(mm) & abs(reps)>=.6,na.rm=TRUE)/30)
}
members <- do.call(rbind,out)
save_tab(members,"membership")
save_tab(data.frame(sample=d$sample_id,M),"eigengenes")
save_tab(data.frame(module=codes,size=sapply(codes,function(k)sum(labs==k)),r=r,q=q),"modules")
save_tab(data.frame(status="run",n=nrow(x),features=ncol(x),power=power,fallback=!length(ok),
                     version=as.character(packageVersion("WGCNA"))),"network_status")
png("figures/modules.png",width=1600,height=1050,res=160)
par(mfrow=c(2,2),mar=c(4,4,3,1))
plot(pw$Power,pw$SFT.R.sq,type="b",xlab="Power",ylab="Scale-free fit",main="Signed network")
abline(v=power,lty=2,col="tomato")
plot(net$dendrograms[[1]],labels=FALSE,main="Protein clustering",ylab="TOM dissimilarity")
barplot(r,names.arg=paste0("M",codes),col=ifelse(r>0,"#BB513D","#215A77"),ylim=c(-1,1),main="Module vs group",ylab="Pearson r")
plot(members$kME,members$GS,pch=16,cex=.55,col=labels2colors(members$module),main="Membership vs group",xlab="kME",ylab="GS")
dev.off()
