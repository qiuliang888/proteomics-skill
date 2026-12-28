# Internal bridge. Inputs are already log2 transformed and aligned by the Python CLI.
suppressPackageStartupMessages(library(limma))
a <- commandArgs(TRUE)
setwd(a[1])
readin <- function(f) read.csv(f, check.names=FALSE, colClasses="character", na.strings="")
saveout <- function(x,f) write.csv(x,f,row.names=FALSE,na="")
meta <- readin("design_input.csv")
tab <- readin("expression_input.csv")
x <- as.matrix(tab[,-1,drop=FALSE])
storage.mode(x) <- "double"
stopifnot(identical(colnames(x),meta$sample_id))
case <- meta$arm=="1"
paired <- a[2]=="paired"
alpha <- as.numeric(a[3])
cut <- as.numeric(a[4])
limits <- as.numeric(a[5:6])
if (paired) {
    y <- x[,case,drop=FALSE]-x[,!case,drop=FALSE]
    design <- matrix(1,ncol(y),1,dimnames=list(NULL,"difference"))
    coef <- 1
} else {
    y <- x
    design <- cbind(intercept=1,case=as.integer(case))
    for (k in names(meta)[-(1:2)]) {
        z <- meta[[k]]
        if (startsWith(k,"factor_")) {
            m <- model.matrix(~factor(z))[,-1,drop=FALSE]
            colnames(m) <- paste0(k,"_",levels(factor(z))[-1])
        } else {
            m <- matrix(as.numeric(z),ncol=1,dimnames=list(NULL,k))
        }
        design <- cbind(design,m)
    }
    coef <- 2
}
if (any(!is.finite(design)) || qr(design)$rank<ncol(design) || nrow(design)<=ncol(design))
    stop("Confounded design or no residual degrees of freedom")
saveout(data.frame(unit=colnames(y),design),"model_design.csv")
nc <- rowSums(!is.na(x[,case,drop=FALSE]))
nt <- rowSums(!is.na(x[,!case,drop=FALSE]))
if (paired) nc <- nt <- rowSums(!is.na(y))
fitset <- function(lim) {
    keep <- which(nc>=lim[1] & nt>=lim[2])
    if (!length(keep)) return(NULL)
    f <- lmFit(y[keep,,drop=FALSE],design)
    ok <- f$df.residual>0 & is.finite(f$sigma) & is.finite(f$coefficients[,coef]) &
          is.finite(f$stdev.unscaled[,coef])
    if (!any(ok)) return(NULL)
    f <- eBayes(f[ok,])
    p <- f$p.value[,coef]
    b <- f$coefficients[,coef]
    q <- p.adjust(p,"BH")
    data.frame(id=tab$id[keep[ok]],effect=b,se=f$stdev.unscaled[,coef]*sqrt(f$s2.post),
               statistic=f$t[,coef],p=p,q=q,strict=q<alpha & abs(b)>=cut,
               complete_units=rowSums(!is.na(y))[keep[ok]])
}
main <- fitset(limits)
if (!nrow(as.data.frame(main)) || any(!is.finite(main$p))) stop("No valid primary limma fit")
saveout(main,"primary_fit.csv")
sens <- list()
summary <- list()
stable <- rep(TRUE,nrow(main))
for (pct in c(50,70,90)) {
    lim <- pmax(2,ceiling(c(sum(case),sum(!case))*pct/100))
    z <- fitset(lim)
    summary[[as.character(pct)]] <- data.frame(percent=pct,case_min=lim[1],control_min=lim[2],
        tested=NROW(z),strict=sum(z$strict))
    if (is.null(z)) { stable[] <- FALSE; next }
    idx <- match(main$id,z$id)
    stable <- stable & !is.na(idx) & z$strict[idx] & sign(z$effect[idx])==sign(main$effect)
    sens[[as.character(pct)]] <- data.frame(percent=pct,z)
}
saveout(do.call(rbind,summary),"sensitivity_summary.csv")
saveout(do.call(rbind,sens),"sensitivity_proteins.csv")
# Hold the primary set fixed. Refit coefficients omitting one independent unit at a time.
sel <- match(main$id,tab$id)
loo <- matrix(NA_real_,nrow(main),ncol(y))
for (i in seq_len(ncol(y))) {
    d <- design[-i,,drop=FALSE]
    if (qr(d)$rank<ncol(d)) next
    fit <- lmFit(y[sel,-i,drop=FALSE],d)
    loo[,i] <- ifelse(fit$df.residual>0,fit$coefficients[,coef],NA_real_)
}
valid <- rowSums(is.finite(loo))
same <- rowSums(sign(loo)==sign(main$effect),na.rm=TRUE)
# Low-tail stress scenario only. No imputed values enter inference.
stress <- x[sel,,drop=FALSE]
for (i in seq_len(ncol(x))) {
    floor_i <- quantile(x[,i],0.01,na.rm=TRUE)
    stress[is.na(stress[,i]),i] <- floor_i
}
if (paired) stress <- stress[,case,drop=FALSE]-stress[,!case,drop=FALSE]
low_tail_effect <- lmFit(stress,design)$coefficients[,coef]
low_tail_same <- is.finite(low_tail_effect) & sign(low_tail_effect)==sign(main$effect)
grade <- ifelse(main$strict,ifelse(stable & low_tail_same & same==ncol(y),"A","B"),ifelse(main$q<alpha,"C","D"))
loo[!is.finite(loo)] <- NA_real_
loo[valid==0,] <- NA_real_
bounds <- function(z,fn) if (all(is.na(z))) NA_real_ else fn(z,na.rm=TRUE)
saveout(data.frame(id=main$id,grade,valid,total=ncol(y),same,stable,low_tail_effect,low_tail_same,
    loo_min=apply(loo,1,bounds,min),loo_max=apply(loo,1,bounds,max)),"stability.csv")
capture.output(sessionInfo(),file="model_session.txt")
