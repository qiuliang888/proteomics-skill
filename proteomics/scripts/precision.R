# limma fits use a fixed protein family. Missing values are not replaced in primary models.
suppressPackageStartupMessages(library(limma))
args <- commandArgs(TRUE)
setwd(args[1])
readin <- function(f) read.csv(f,check.names=FALSE,colClasses="character",na.strings="")
out <- function(d,f) write.csv(d,paste0(f,".csv"),row.names=FALSE,na="")
matrix_file <- function(f,d) {
  a <- readin(f)
  stopifnot(identical(names(a)[-1],d$sample_id),!anyDuplicated(a[[1]]))
  x <- as.matrix(a[,-1,drop=FALSE]);storage.mode(x) <- 'double';rownames(x) <- a[[1]]
  x
}
check <- function(X) {
  if(any(!is.finite(X)) || qr(X)$rank!=ncol(X) || nrow(X)<=ncol(X)+1)
    stop("Confounded model or insufficient residual degrees of freedom")
}
fit <- function(x,X,target,block=NULL) {
  check(X)
  stopifnot(ncol(x)==nrow(X))
  if(is.null(block)){
    f <- lmFit(x,X)
  } else {
    cor <- duplicateCorrelation(x,X,block=block)$consensus.correlation
    if(!is.finite(cor)) stop("Unestimable repeated-measure correlation")
    out(data.frame(consensus=cor,subjects=length(unique(block))),"block_correlation")
    f <- lmFit(x,X,block=block,correlation=cor)
  }
  f <- eBayes(f)
  do.call(rbind,lapply(target,function(k){
    pv <- f$p.value[,k]
    data.frame(id=rownames(x),term=k,effect=f$coefficients[,k],
      se=f$stdev.unscaled[,k]*sqrt(f$s2.post),p=pv,q=p.adjust(pv,"BH"),
      partial=rowSums(is.na(f$coefficients))>0,row.names=NULL)
  }))
}
if(args[2]=="multi"){
  d <- readin("multi_design.csv")
  y <- matrix_file("multi_matrix.csv",d)
  d$group <- factor(d$group,levels=unique(d$group))
  X <- model.matrix(~group,d)
  target <- colnames(X)[-1]
  for(k in grep("^adjust_",names(d),value=TRUE)) {
    X <- cbind(X,as.numeric(scale(as.numeric(d[[k]]))))
    colnames(X)[ncol(X)] <- k
  }
  if("block" %in% names(d) && (!anyDuplicated(d$block)||length(unique(d$block))<4)) stop("Invalid subject block")
  z <- fit(y,X,target,d$block)
  z$contrast <- paste(levels(d$group)[match(z$term,target)+1],"vs",levels(d$group)[1])
  z$global_q <- p.adjust(z$p,"BH")
  out(z,"multi_results")
  out(data.frame(sample=d$sample_id,X),"multi_model")
} else {
  d <- readin("design.csv")
  x <- matrix_file("input.csv",d)
  arm <- as.numeric(d$arm)
  paired <- args[3]=="paired"
  simple <- cbind(intercept=1,arm=arm)
  # Reuse the upstream model matrix for both imputation stress tests.
  original <- readin("upstream.csv")
  Z <- as.matrix(original[,-1,drop=FALSE]);storage.mode(Z) <- "double"
  stopifnot(paired || identical(original[[1]],d$sample_id))
  stress <- function(y) {
    if(paired) y <- y[,arm==1,drop=FALSE]-y[,arm==0,drop=FALSE]
    fit(y,Z,colnames(Z)[if(paired) 1 else 2])
  }
  med <- apply(x,1,median,na.rm=TRUE)
  a <- x
  a[is.na(x)] <- med[row(x)[is.na(x)]]
  low <- apply(x,2,quantile,probs=.01,na.rm=TRUE)
  b <- x
  b[is.na(x)] <- low[col(x)[is.na(x)]]
  stopifnot(all(is.finite(a)),all(is.finite(b)))
  out(stress(a),"median_fill")
  out(stress(b),"low_fill")
  block <- NULL
  if("batch" %in% names(d) && length(unique(d$batch))>1){
    batch <- factor(d$batch)
    block <- model.matrix(~batch)[,-1,drop=FALSE]
    out(fit(x,cbind(simple,block),"arm"),"batch_refit")
    # Only PCA uses a row-median filled matrix, never the inference fit.
    pc <- function(y,stage){
      pr <- prcomp(t(y),rank.=min(ncol(y)-1,5))
      u <- pr$x
      var <- pr$sdev^2/sum(pr$sdev^2)
      out(data.frame(sample_id=d$sample_id,group=d$arm,batch=batch,u),paste0("scores_",stage))
      do.call(rbind,lapply(seq_len(ncol(u)),function(j){
        a <- lm(u[,j]~arm)
        b <- lm(u[,j]~arm+batch)
        data.frame(stage=stage,PC=j,variance=var[j],partial_batch_R2=1-deviance(b)/deviance(a))
      }))
    }
    corrected <- removeBatchEffect(a,batch=batch,design=simple)
    out(rbind(pc(a,"before"),pc(corrected,"after")),"batch_pca")
  }
  vars <- grep("^cov_",names(d),value=TRUE)
  if(length(vars)){
    good <- complete.cases(d[vars])
    stopifnot(length(unique(arm[good]))==2,min(table(arm[good]))>=3)
    u <- simple[good,,drop=FALSE]
    if(!is.null(block)) u <- cbind(u,model.matrix(~factor(d$batch[good]))[,-1,drop=FALSE])
    cov <- scale(sapply(d[vars],as.numeric)[good,,drop=FALSE])
    X <- cbind(u,cov)
    yy <- x[,good,drop=FALSE]
    out(fit(yy,u,"arm"),"clinical_reference")
    out(fit(yy,X,c("arm",vars)),"clinical_effects")
    out(data.frame(sample=d$sample_id[good],X),"clinical_design")
    if(length(args)>=4 && args[4]!="none"){
      k <- args[4];stopifnot(k %in% vars)
      X <- cbind(X,interaction=arm[good]*cov[,k])
      out(fit(yy,X,"interaction"),"interaction")
    }
  }
}
writeLines(capture.output(sessionInfo()),paste0("session_",args[2],".txt"))
