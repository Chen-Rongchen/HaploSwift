# Build figure sources from the complete archive and replace outputs after validating the inputs.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)

# Use original clone IDs and cell identifiers to order the rows in Fig. 4B.
heat_clone_index <- function(official, fixed) {
  co <- fread(official,select=c("cell","clone_opt"))
  cf <- fread(fixed,select=c("cell","clone_opt"))
  stopifnot(!anyDuplicated(co$cell),!anyDuplicated(cf$cell),setequal(co$cell,cf$cell))
  idx <- merge(co,cf,by="cell",suffixes=c("_off","_hs"))[order(clone_opt_off,cell)]
  idx[,.(cell,cell_index=.I,clone_off=clone_opt_off,clone_hs=clone_opt_hs)]
}

clone_overlap_source <- function(counts) {
  counts[, {
    ids <- CJ(clone_opt_off=clone_opt_off,clone_opt_hs=clone_opt_hs,unique=TRUE)
    cells_by_pair <- .SD[ids,on=.(clone_opt_off,clone_opt_hs)]
    cells_by_pair[is.na(cells),cells:=0L]
    cells_by_pair[,n_numbat:=sum(cells),by=clone_opt_off]
    cells_by_pair[,n_haploswift:=sum(cells),by=clone_opt_hs]
    cells_by_pair[,jaccard:=cells/(n_numbat+n_haploswift-cells)]
    cells_by_pair
  },by=.(sample,round)]
}

fig4b_discordance_source <- function(heat) {
  matched <- heat[complete.cases(state_off,state_hs)]
  denom <- matched[,.(matched_cells=.N,discordant_cells=sum(state_off!=state_hs)),by=segment]
  calls <- matched[state_off!=state_hs][order(cell_index,segment)]
  calls <- denom[calls,on="segment"]
  calls[,.(marker=.I,dataset="SNU601",pair=1L,round=2L,cell_index,cell,
           segment,chromosome=CHROM,start=seg_start,end=seg_end,
           numbat_state=state_off,haploswift_state=state_hs,
           discordant_cells,matched_cells)]
}

figs3_16b_probabilities <- function(cells) {
  cells[group=="fixed_only",.(cell,numbat_probability=official,
                              haploswift_probability=fixed,abs_delta=abs(delta))][order(abs_delta,cell)]
}

prepare <- function(archive, reliability, destination) {
  base <- file.path(archive, "official_numbat_152_v02_20261122")
  formal <- file.path(base, "formal")
  mel <- file.path(archive, "melanoma_nextgem")
  extension <- file.path(base, "tnbc1_extension")
  scale <- file.path(base, "nested_scaling")
  get <- function(dir, name) {
    fread(file.path(dir, paste0(name, ".tsv")), integer64="double")
  }

  signed_paths <- c("../formal/summary.tsv", "summary.tsv", "final_results.tsv")
  accepted <- file.path(extension, "accepted.sha256")
  required <- c(accepted, file.path(extension, signed_paths),
                file.path(scale, c("arms.tsv", "stages.tsv")))
  missing <- required[!file.exists(required)]
  if (length(missing)) stop("Missing required archive files: ", paste(missing, collapse=", "))
  hashes <- vapply(file.path(extension, signed_paths),
                   function(path) digest::digest(file=path, algo="sha256"), "")
  stopifnot(identical(readLines(accepted), paste(hashes, signed_paths, sep="  ")))

  run <- get(formal, "summary")
  plot_runs <- get(extension, "summary")
  medians <- get(extension, "final_results")
  stopifnot("exit_code" %in% names(run), "exit_code" %in% names(plot_runs))
  counts <- c(TNBC1=5L, SNU601=3L, Melanoma_10K=3L)
  expected <- rbindlist(lapply(names(counts), function(sample_id) {
    CJ(sample=sample_id, pair=seq_len(counts[[sample_id]]), method=c("official","fixed"))
  }))
  keys <- plot_runs[, .(sample, pair, method)]
  stopifnot(nrow(run)==18L, identical(plot_runs$sequence, 1:22),
            nrow(keys)==nrow(expected), !anyDuplicated(keys), fsetequal(keys, expected),
            all(plot_runs$exit_code %in% 0L), identical(plot_runs[sequence<=18], run))
  stopifnot(!anyDuplicated(medians$sample),
            identical(as.integer(medians$n_pairs[match(names(counts),medians$sample)]),
                      unname(counts)))

  arms <- get(scale, "arms")
  stages <- get(scale, "stages")
  stopifnot("complete" %in% names(arms))
  expected_arms <- rbindlist(list(
    CJ(cells=c(2500L,5000L,7500L), pair=1L, method=c("official","fixed")),
    CJ(cells=10000L, pair=1:3, method=c("official","fixed"))
  ))
  expected_stages <- expected_arms[, .(round=1:2), by=.(cells,pair,method)]
  arm_keys <- arms[, .(cells,pair,method)]
  stage_keys <- stages[, .(cells,pair,method,round)]
  measurements <- c("wall_s","peak_pss_gib","cgroup_peak_gb")
  stage_metrics <- c("rooted_tree_tips","geno_cells","geno_events","distance_tips",
                     "joint_records","saved_nni_trees","expression_window_s",
                     "seed_window_s","seed_selection_to_normal_calls_s")
  stopifnot(!anyDuplicated(arm_keys), fsetequal(arm_keys,expected_arms),
            all(arms$complete %in% TRUE), all(vapply(arms[, ..measurements],
                                            function(x) all(is.finite(x) & x>0), TRUE)),
            !anyDuplicated(stage_keys), fsetequal(stage_keys,expected_stages),
            all(vapply(stages[, ..stage_metrics],
                       function(x) all(is.finite(x) & x>=0), TRUE)))

  dir.create(dirname(destination), recursive=TRUE, showWarnings=FALSE)
  out <- tempfile(".figure-source-", tmpdir=dirname(destination))
  dir.create(out)
  on.exit(unlink(out, recursive=TRUE))
  save_tab <- function(name,x) fwrite(x, file.path(out,paste0(name,".tsv")), sep="\t")
  save_tab("three_pair_results", get(formal,"three_pair_results"))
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
    x <- get(reliability,n)
    if(n=="16b_cells") {
      paired <- figs3_16b_probabilities(x)
      save_tab("figs3_16b_probabilities",paired)
      save_tab("16b_probability_difference",paired[,.(abs_delta)])
    } else save_tab(n,x)
  }
  get_run <- function(sample_id,arm) {
    r <- run[sample==sample_id & method==arm & pair==1]
    file.path(formal,"runs",sprintf("%02d_%s_%s",r$sequence,sample_id,arm),"numbat")
  }
  # Compare inference outputs from the first frozen pair per dataset.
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
  save_tab("figs2_clone_overlap",clone_overlap_source(rbindlist(clones)))
  # Plot three total copy-number states. Mark conflicting calls for a cell–interval as indeterminate.
  states <- c(amp="Gain",bamp="Gain",del="Loss",bdel="Loss",neu="Baseline",loh="Baseline")
  heat <- function(method) {
    x <- fread(file.path(get_run("SNU601",method),"joint_post_2.tsv"),
               select=c("cell","CHROM","seg_start","seg_end","cnv_state_map"))
    x[,state:=unname(states[cnv_state_map])]
    x[,.(state=if(uniqueN(state)==1L) state[1] else NA_character_),by=.(cell,CHROM,seg_start,seg_end)]
  }
  h <- merge(heat("official"),heat("fixed"),by=c("cell","CHROM","seg_start","seg_end"),all=TRUE,suffixes=c("_off","_hs"))
  idx <- unique(h[,.(CHROM,seg_start,seg_end)])[order(as.integer(CHROM),seg_start,seg_end)][,segment:=.I]
  co <- heat_clone_index(file.path(get_run("SNU601","official"),"clone_post_2.tsv"),
                         file.path(get_run("SNU601","fixed"),"clone_post_2.tsv"))
  h <- merge(merge(h,co[,.(cell,cell_index)],by="cell"),idx,by=c("CHROM","seg_start","seg_end"))
  save_tab("heat_clones",co[,.(cell_index,clone_off,clone_hs)])
  save_tab("heat_segments",idx)
  save_tab("fig4b_discordant_calls",fig4b_discordance_source(h))
  fwrite(h[,.(cell_index,segment,state_off,state_hs)][order(cell_index,segment)],
         file.path(out,"heat_cells.tsv.gz"),sep="\t")

  save_tab("scaling_arms", arms)
  save_tab("scaling_stages", stages)
  # Read upstream timings from the separate measurements distributed with the source.
  file.copy("paper/benchmarks/records/upstream_performance.tsv", out) |> stopifnot()

  backup <- tempfile(".figure-source-backup-", tmpdir=dirname(destination))
  existed <- file.exists(destination)
  if (existed && !file.rename(destination, backup)) stop("Cannot back up ", destination)
  if (!file.rename(out, destination)) {
    if (existed && !file.rename(backup, destination)) stop("Prior figure source is at ", backup)
    stop("Cannot replace ", destination)
  }
  if (existed) unlink(backup, recursive=TRUE)
}

args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(0L,3L))
if (!length(args)) {
  args <- c("data/derived/server_runs", "figures/v02_reliability/source", "paper/figures/source")
}
do.call(prepare, as.list(args))
