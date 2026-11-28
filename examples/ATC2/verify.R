# Check barcodes, classifications, clone partitions and complete trees from both rounds.
suppressPackageStartupMessages({library(data.table); library(digest); library(jsonlite)})
root <- "results/ATC2_example"
n <- file.path(root,"numbat")
cells <- readLines("data/ATC2_example/cells.tsv")
stopifnot(length(cells)==173L,!anyDuplicated(cells),setequal(cells,colnames(readRDS("data/ATC2_example/counts.rds"))),
          setequal(cells,readRDS("data/ATC2_example/alleles.rds")$cell))
hash_lines <- function(lines) digest(paste0(paste(lines,collapse="\n"),"\n"),algo="sha256",serialize=FALSE)
Sys.setlocale("LC_COLLATE","C")
class_ref <- "040bb24b3245f3bcc110c7a093971596ad5a0758ff4191928736b53970dc02a6"
partition_ref <- c("fae28bc869017ed77075161b5526252fa9a35ce1a849f658ad2ecfec78b69ad2",
                   "aac43ae6c2434dcbd76a51c43704826a3dc9cbe02eae6ec0e87aecf10c6b9d93")
for(i in 1:2) {
  z <- fread(file.path(n,sprintf("clone_post_%d.tsv",i)),select=c("cell","compartment_opt","clone_opt"))
  stopifnot(nrow(z)==length(cells),setequal(cells,z$cell),!anyDuplicated(z$cell))
  classes <- sort(paste(z$cell,z$compartment_opt,sep="\t"))
  clones <- sort(vapply(split(z$cell,z$clone_opt),function(v) paste(sort(v),collapse="\t"),""))
  tree <- readRDS(file.path(n,sprintf("treeML_%d.rds",i)))
  stopifnot(hash_lines(classes)==class_ref, hash_lines(clones)==partition_ref[i],
            inherits(tree,"phylo"),length(tree$tip.label)==173L,setequal(tree$tip.label,cells))
}
seg <- fread(file.path(n,"segs_consensus_2.tsv"))
stopifnot(nrow(seg[CHROM==1 & seg_start==826206 & seg_end==248916897 & cnv_state=="del"])>0)
m <- read_json(file.path(root,"package/run/manifest.json"),simplifyVector=TRUE)
stopifnot(m$sample_status=="SUCCESS",isTRUE(m$table_export_complete),m$n_evaluated_cells==173L,
          isTRUE(m$delivery_complete),m$plot_status=="success")
if (!is.null(m$inference)) {
  stopifnot(m$inference$engine=="optimized",m$inference$implementation=="fixed_v02",
            nzchar(m$inference$haploswift_version),m$inference$numbat_version=="1.5.2")
}
ff <- m$artifacts$files[startsWith(m$artifacts$files$path,"figures/"),]
stopifnot(nrow(ff)==6, all(vapply(file.path(root,"package",ff$path),digest,"",file=TRUE,algo="sha256")==ff$sha256))
cat("Verified 173 cells, both rounds of classifications and clone partitions, tree tips, chr1 loss, the manifest and six figures.\n")
