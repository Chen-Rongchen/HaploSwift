# 从仓库根目录执行。只读取归档结果，输出用于重绘的精简 TSV。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
base <- "data/derived/server_runs/official_numbat_152_v02_20261122"
formal <- file.path(base,"formal")
mel <- "data/derived/server_runs/melanoma_nextgem"
out <- "figures/v02_paper/source"
save_tab <- function(name, x) fwrite(x,file.path(out,paste0(name,".tsv")),sep="\t")
get <- function(dir,name) fread(file.path(dir,paste0(name,".tsv")),integer64="double")
run <- get(formal,"summary")
stopifnot(nrow(run)==18,all(run$exit_code==0),all(table(run$sample,run$method)==3))
extension <- file.path(base,"tnbc1_extension")
save_tab("three_pair_results",get(formal,"three_pair_results"))
# 追加队列完成且四臂输出复核后才发布此标记。未验收时留用冻结三对。
acceptance <- file.path(extension,"accepted.sha256")
plot_runs <- run
medians <- get(formal,"three_pair_results")
if (file.exists(acceptance)) {
  signed_paths <- c("../formal/summary.tsv","summary.tsv","final_results.tsv")
  signed_hashes <- vapply(file.path(extension,signed_paths),
                         function(path) digest::digest(file=path,algo="sha256"),"")
  stopifnot(identical(readLines(acceptance),paste(signed_hashes,signed_paths,sep="  ")))
  plot_runs <- get(extension,"summary")
  medians <- get(extension,"final_results")
  counts <- c(TNBC1=5L,SNU601=3L,Melanoma_10K=3L)
  expected <- rbindlist(lapply(names(counts),function(sample_id) {
    CJ(sample=sample_id,pair=seq_len(counts[[sample_id]]),method=c("official","fixed"))
  }))
  keys <- plot_runs[,.(sample,pair,method)]
  stopifnot(nrow(keys)==nrow(expected),!anyDuplicated(keys),fsetequal(keys,expected),
            all(plot_runs$exit_code==0L),identical(plot_runs[sequence<=18],run))
}
save_tab("runs",plot_runs[,.(sample,pair,method,sequence,wall_min=wall_sec/60,
                             pss_gib=peak_pss_kib/2^20,cgroup_gb=cgroup_peak_bytes/1e9)])
save_tab("medians",medians)
precision <- get(file.path(mel,"preflight/pln_precision"),"comparison")
save_tab("precision",precision[,.(j,phi,stratum,reference,agh40,kronrod,tanh_sinh)])
dnj <- file.path(mel,"dnj_review")
save_tab("worker",get(file.path(dnj,"pln_integral_reuse_20261121/b1"),"summary"))
save_tab("fit",get(file.path(dnj,"pln_integral_reuse_20261121/b1"),"fit_summary"))
seed <- rbindlist(lapply(1:2,function(i){
  ape <- get(file.path(mel,"seed_tree_profile",paste0("10000_",i)),"timing")
  dn <- get(file.path(dnj,paste0("melanoma10_",i)),"metrics")
  data.table(round=i,engine=c("Numbat","HaploSwift"),construction=c(ape[stage=="nj",wall],dn$dnj_s),
             handoff=c(ape[stage=="copy_distance",wall],dn$export_s),root_score=c(sum(ape[stage %in% c("nj_root","score_nj"),wall]),dn$read_root_score_s))
}))
save_tab("seed",seed)
dna <- file.path(formal,"pairs/SNU601_1/dna")
for(n in c("metrics","coverage","confusion")) save_tab(paste0("dna_",n),get(dna,n)[rule=="strict_majority"])
save_tab("selection",get(file.path(formal,"window_tree_review"),"selection"))
for(n in c("endpoints","event_graph","event_ordering","margins","events","event_placements","16b_cells")) {
  x <- get("figures/v02_reliability/source",n)
  # 绘图仅需 16b 的配对概率与集合标签。
  if(n=="16b_cells") x <- x[group=="fixed_only",.(abs_delta=sort(abs(delta)))]
  save_tab(if(n=="16b_cells") "16b_probability_difference" else n,x)
}
get_run <- function(sample_id,arm) {
  r <- run[sample==sample_id & method==arm & pair==1]
  file.path(formal,"runs",sprintf("%02d_%s_%s",r$sequence,sample_id,arm),"numbat")
}
# 前一对冻结输入足以描述推断一致性；技术重复不增加生物学分母。
segs <- list(); calls <- list(); clones <- list()
for (s in unique(run$sample)) {
  p <- file.path(formal,"pairs",paste0(s,"_1"))
  segs[[s]] <- get(p,"segments")[,sample:=s]
  calls[[s]] <- get(p,"classification")[,sample:=s]
  clones[[s]] <- rbindlist(lapply(1:2,function(i){
    read_clone <- function(m) fread(file.path(get_run(s,m),sprintf("clone_post_%d.tsv",i)),select=c("cell","clone_opt"))
    z <- merge(read_clone("official"),read_clone("fixed"),by="cell",suffixes=c("_off","_hs"))
    z[, .(cells=.N),by=.(clone_opt_off,clone_opt_hs)][, `:=`(sample=s,round=i)]
  }))
}
save_tab("segments",rbindlist(segs)); save_tab("classes",rbindlist(calls)); save_tab("clones",rbindlist(clones))
# 以总拷贝数三类表示图谱；同一细胞区段出现矛盾候选时标为不可判定。
states <- c(amp="Gain",bamp="Gain",del="Loss",bdel="Loss",neu="Baseline",loh="Baseline")
heat <- function(method) {
  x <- fread(file.path(get_run("SNU601",method),"joint_post_2.tsv"),
             select=c("cell","CHROM","seg_start","seg_end","cnv_state_map"))
  x[,state:=unname(states[cnv_state_map])]
  x[,.(state=if(uniqueN(state)==1L) state[1] else NA_character_),by=.(cell,CHROM,seg_start,seg_end)]
}
h <- merge(heat("official"),heat("fixed"),by=c("cell","CHROM","seg_start","seg_end"),all=TRUE,suffixes=c("_off","_hs"))
idx <- unique(h[,.(CHROM,seg_start,seg_end)])[order(as.integer(CHROM),seg_start,seg_end)][,segment:=.I]
co <- fread(file.path(get_run("SNU601","official"),"clone_post_2.tsv"),select=c("cell","clone_opt"))[order(clone_opt,cell)][,cell_index:=.I]
h <- merge(merge(h,co,by="cell"),idx,by=c("CHROM","seg_start","seg_end"))
save_tab("heat_segments",idx)
fwrite(h[,.(cell_index,segment,state_off,state_hs)][order(cell_index,segment)],
       file.path(out,"heat_cells.tsv.gz"),sep="\t")
# 规模结果随串行队列发布，部分结果保留实际观察数。
scale <- file.path(base,"nested_scaling")
for(n in c("arms","stages")) if(file.exists(file.path(scale,paste0(n,".tsv")))) save_tab(paste0("scaling_",n),get(scale,n))
