suppressPackageStartupMessages(library(org.Hs.eg.db))
p <- commandArgs(TRUE)[1]
if(file.info(file.path(p,"candidate_validation_priorities.csv"))$size<10) {writeLines("SYMBOL,GENENAME,ALIAS,release",file.path(p,"aliases.csv"));quit(status=0)}
genes <- read.csv(file.path(p,"candidate_validation_priorities.csv"),colClasses="character")$gene
x <- AnnotationDbi::select(org.Hs.eg.db,unique(genes),c("GENENAME","ALIAS"),"SYMBOL")
x$release <- as.character(packageVersion("org.Hs.eg.db"))
write.csv(x,file.path(p,"aliases.csv"),row.names=FALSE,na="")
