# 分别在 joint 和 indexed 的新 R 进程中运行，核对入口绑定及压缩距离。
source(file.path(Sys.getenv("HAPLOSWIFT_ROOT"),"analysis/research/phase2/engineering/load.R"))
stopifnot(as.character(packageVersion("haploswiftCore"))=="0.3.2",
          identical(haploswiftCore:::exp_hclust,initial_clustering),
          identical(scistreer:::nni_cpp_parallel,scorer))
x <- matrix(seq_len(45),nrow=5)
stopifnot(isTRUE(all.equal(as.numeric(blocked_distance(x,3L)),as.numeric(dist(t(x))))))
if(profile=="indexed"){
    stopifnot("indexed_final" %in% all.names(body(haploswiftCore::run_haploswift)))
    observed <- site_totals(1:3,c(1L,2L,1L),c(2L,1L,0L),c(2L,1L,3L),2L)
    stopifnot(identical(observed$DP,c(5L,1L)))
}
