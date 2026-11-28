# Extract workload sizes from archived trees and CNV matrices.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
a <- commandArgs(TRUE); n <- a[1]; out <- a[2]
rows <- lapply(1:2,function(i) {
  geno <- fread(file.path(n,sprintf("geno_%d.tsv",i)))
  tree <- readRDS(file.path(n,sprintf("treeML_%d.rds",i)))
  saved <- readRDS(file.path(n,sprintf("tree_list_%d.rds",i)))
  post <- fread(file.path(n,sprintf("joint_post_%d.tsv",i)),select="cell")
  stopifnot(setequal(tree$tip.label,geno$cell))
  data.table(round=i,rooted_tree_tips=length(tree$tip.label),geno_cells=nrow(geno),geno_events=ncol(geno)-1L,
    distance_tips=nrow(geno)+1L,joint_records=nrow(post),saved_nni_trees=length(saved))
})
fwrite(rbindlist(rows),out,sep="\t")
