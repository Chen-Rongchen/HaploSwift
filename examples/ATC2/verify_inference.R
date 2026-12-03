verify_atc2_inference <- function(n) {
  cells <- readLines("data/ATC2_example/cells.tsv")
  stopifnot(length(cells)==173L,!anyDuplicated(cells),setequal(cells,colnames(readRDS("data/ATC2_example/counts.rds"))),
            setequal(cells,readRDS("data/ATC2_example/alleles.rds")$cell))
  hash_lines <- function(lines) digest(paste0(paste(lines,collapse="\n"),"\n"),algo="sha256",serialize=FALSE)
  previous_locale <- Sys.getlocale("LC_COLLATE")
  Sys.setlocale("LC_COLLATE","C")
  on.exit(Sys.setlocale("LC_COLLATE", previous_locale))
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
}
