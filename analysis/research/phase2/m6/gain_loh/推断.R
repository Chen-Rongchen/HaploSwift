suppressPackageStartupMessages({library(haploswiftCore);library(Matrix);library(data.table)})
args=commandArgs(TRUE)
arm=args[1]; out=normalizePath(args[2]); scripts=file.path(Sys.getenv("HAPLOSWIFT_ROOT"),"analysis/research/phase2/m6/gain_loh")
inputs=fread(args[3])
matrices=lapply(inputs$expression_rds,readRDS)
genes=sort(unique(unlist(lapply(matrices,rownames))))
counts=do.call(cbind,lapply(matrices,function(m){
    nz=summary(m)
    sparseMatrix(i=match(rownames(m)[nz$i],genes),j=nz$j,x=nz$x,
                 dims=c(length(genes),1L),dimnames=list(genes,colnames(m)))
}))
alleles=as.data.frame(rbindlist(lapply(inputs$allele_rds,readRDS)))
stopifnot(as.character(packageVersion("haploswiftCore"))=="0.3.2",identical(colnames(counts),inputs$cell))
RhpcBLASctl::blas_set_num_threads(1);RhpcBLASctl::omp_set_num_threads(1);setDTthreads(1)
runner=haploswiftCore::run_haploswift
if(arm=="B") {
    integration=new.env(parent=environment(runner))
    sys.source(file.path(scripts,"竞争.R"),integration)
    sys.source(file.path(scripts,"余段.R"),integration)
    runner=integration$integrate(runner)
}
set.seed(1)
ans=runner(count_mat=counts,df_allele=alleles,lambdas_ref=haploswiftCore::ref_hca[,args[5],drop=FALSE],
    genome=args[4],min_cells=0,init_k=3,ncores=1,ncores_hmm=1,ncores_exp=1,
    max_iter=2,plot=FALSE,check_convergence=FALSE,out_dir=out)
dput(ans,file=file.path(out,"return.txt"))
stopifnot(identical(ans,"Success"))
