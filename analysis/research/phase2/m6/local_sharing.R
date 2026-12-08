# RNA 局部信息共享。先用交错基因定义邻域，再以其余基因的原始计数挑选有限数量的区段。
suppressPackageStartupMessages({library(haploswiftCore);library(Matrix);library(data.table);library(dplyr)})
args=commandArgs(TRUE)
src=args[1]; out=args[2]
fn=function(n)getFromNamespace(n,"haploswiftCore")
RhpcBLASctl::blas_set_num_threads(1);RhpcBLASctl::omp_set_num_threads(1);setDTthreads(1)
gtf=haploswiftCore::gtf_hg38
inp=file.path(src,"稳定基线/inputs")
mat=fn("check_matrix")(readRDS(file.path(inp,"count_mat.rds")))
ref=fn("check_exp_ref")(readRDS(file.path(src,"共同HCA参照.rds")))
genes=Reduce(intersect,list(as.character(gtf$gene),rownames(mat),rownames(ref)))
mat=mat[genes,,drop=FALSE];ref=ref[genes,,drop=FALSE]
sc=readRDS(file.path(src,"稳定基线/numbat/sc_refs.rds"))[colnames(mat)]
ref_col=match(sc,colnames(ref)); lib=as.numeric(Matrix::colSums(mat))
parents=fread(file.path(src,"区域候选首版/A_初测共识.tsv"))
eligible=genes[Matrix::rowSums(mat)>0 & rowMeans(ref)>0.000002]
coords=as.data.table(gtf)[gene %in% eligible,.(gene=as.character(gene),CHROM=as.integer(as.character(CHROM)),gene_start,gene_end)]
setorder(coords,CHROM,gene_start,gene)
lib_by_ref=function(ix)vapply(seq_len(ncol(ref)),function(j)sum(lib[ix][ref_col[ix]==j]),numeric(1))
scan=list(); memberships=list()
for(p in which(parents$cnv_state=="neu")){
    parent=parents[p]
    region=coords[CHROM==parent$CHROM & gene_start>=parent$seg_start & gene_end<=parent$seg_end]
    for(width in c(24L,72L)){
        if(nrow(region)<width)next
        for(i in unique(c(seq(1L,nrow(region)-width+1L,by=width/2L),nrow(region)-width+1L))){
            window=region[i:(i+width-1L)]
            halves=split(window$gene,rep(1:2,each=width/2))
            residual=lapply(halves,function(g){
                discovery=g[seq(1,length(g),2)]
                obs=as.numeric(Matrix::colSums(mat[discovery,,drop=FALSE]))
                expected=lib*colSums(ref[discovery,,drop=FALSE])[ref_col]
                (obs-expected)/sqrt(expected+1)
            })
            valid=window$gene[seq(2,width,2)]
            for(direction in c(1,-1)){
                ix=which(direction*residual[[1]]>=1 & direction*residual[[2]]>=1)
                if(length(ix)<2 || length(ix)==ncol(mat))next
                # 留出的交错基因在邻域内相对参考及其余核均需呈现同向剂量偏移。
                obs=Matrix::rowSums(mat[valid,ix,drop=FALSE])
                expected=as.numeric(ref[valid,,drop=FALSE] %*% lib_by_ref(ix))
                outside=Matrix::rowSums(mat[valid,,drop=FALSE])-obs
                rest=as.numeric(ref[valid,,drop=FALSE] %*% lib_by_ref(-ix))
                effect=log2((obs+0.5)/(expected+0.5))
                score=min(median(direction*effect),median(direction*(effect-log2((outside+0.5)/(rest+0.5)))))
                if(score<=0)next
                k=length(scan)+1L
                scan[[k]]=data.table(k,CHROM=parent$CHROM,parent=parent$seg_cons,start=min(window$gene_start),end=max(window$gene_end),width,direction,size=length(ix),score)
                memberships[[k]]=colnames(mat)[ix]
            }
        }
    }
}
candidates=rbindlist(scan)
setorder(candidates,-score,CHROM,start)
picks=candidates[0]
for(i in seq_len(nrow(candidates))){
    r=candidates[i]
    if(sum(picks$direction==r$direction)>=4)next
    if(any(picks$CHROM==r$CHROM & picks$start<=r$end & picks$end>=r$start))next
    picks=rbind(picks,r)
    if(nrow(picks)==8)break
}
picks[,sample:=sprintf("L%02d",seq_len(.N))]
fwrite(candidates,file.path(out,"扫描.tsv.gz"),sep="\t")
fwrite(picks,file.path(out,"提名.tsv"),sep="\t")
groups=setNames(lapply(seq_len(nrow(picks)),function(i){
    s=picks$sample[i];cells=memberships[[picks$k[i]]]
    list(sample=s,cells=cells,members=s,size=length(cells))
}),picks$sample)
fwrite(rbindlist(lapply(groups,function(g)data.table(sample=g$sample,cell=g$cells))),file.path(out,"成员.tsv.gz"),sep="\t")
al=fn("check_allele_df")(fn("annotate_genes")(readRDS(file.path(inp,"df_allele.rds")),gtf))
b=fn("make_group_bulks")(groups,mat,al,ref,gtf,min_depth=0,nu=1,ncores=3)
h=fn("run_group_hmms")(b,t=1e-5,min_genes=10,ncores=3)
rm(b,al);gc()
ret=list();audit=list()
for(i in seq_len(nrow(picks))){
    prop=picks[i]; s=prop$sample
    bulk=h[h$sample==s,]
    # 新边界用于重测；整基因组 HMM 提供原始单倍型定向和群体拟合上下文。
    segs=parents[,.(CHROM,seg_cons,seg_start,seg_end,cnv_state)]
    anchor=segs[seg_cons==prop$parent]
    cuts=rbind(copy(anchor)[,seg_end:=prop$start-1L],
               copy(anchor)[,`:=`(seg_cons=s,seg_start=prop$start,seg_end=prop$end,cnv_state=if(prop$direction==1)"amp" else "del")],
               copy(anchor)[,`:=`(seg_cons=paste0(seg_cons,"R"),seg_start=prop$end+1L)])
    segs=rbind(segs[seg_cons!=prop$parent],cuts[seg_end>=seg_start])
    segs[,CHROM:=factor(CHROM,levels=1:22)]
    rt=as.data.table(fn("retest_bulks")(bulk,as_tibble(segs),ncores=1))
    target=rt[as.character(seg)==s]
    stopifnot(nrow(target)>0)
    audit[[i]]=unique(target[,.(sample,CHROM,seg,cnv_state,cnv_state_post,LLR,LLR_x,LLR_y,n_genes,n_snps,phi_mle)])
    if(target$cnv_state_post[1] %in% (if(prop$direction==1)c("amp","bamp") else c("del","bdel"))){
        ret[[s]]=target[,.(sample,CHROM,POS,seg=as.character(seg),snp_id,pAD,haplo_post,cnv_state,cnv_state_post,theta_mle,theta_sigma,phi_mle,phi_sigma,p_loh,p_del,p_amp,p_bamp,p_bdel,LLR,LLR_y,LLR_x,n_genes,n_snps)]
    }
}
fwrite(rbindlist(audit),file.path(out,"重测.tsv"),sep="\t")
saveRDS(rbindlist(ret),file.path(out,"入选标记.rds"))
