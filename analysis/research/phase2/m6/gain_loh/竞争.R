# 在私有调用环境中挂接三个核心入口，冻结包及其命名空间均保持原样。
library(data.table)
core = asNamespace("haploswiftCore")
integrate = function(runner) {
    environment(runner) = environment(integrate)
    body(runner)=tree_filter_hook(body(runner))
    runner
}

discover = function(f) {
    g = as.data.table(f$gtf)[as.character(CHROM) %in% as.character(1:22) & gene %in% rownames(f$count_mat)]
    out = f$out_dir
    fwrite(cbind(g[,.(gene,CHROM,gene_start)],as.data.table(f$lambdas_ref[as.character(g$gene),,drop=FALSE])),file.path(out,"gene.tsv"),sep="\t")
    Matrix::writeMM(f$count_mat[as.character(g$gene),,drop=FALSE],file.path(out,"Y.mtx"))
    cells = colnames(f$count_mat)
    fwrite(data.table(cell=cells,ref=unname(f$sc_refs[cells])),file.path(out,"cells.tsv"),sep="\t")
    s = as.data.table(f$df_allele)[GT %in% c("0|1","1|0") & DP>0 & !is.na(AD),
                                    .(cell,CHROM,POS,AD,DP,GT)]
    setorder(s,cell,CHROM,POS)
    s[,gap:=POS-shift(POS),by=.(cell,CHROM)]
    fwrite(s[is.na(gap)|gap>250,.(cell,CHROM,POS,AD,DP,GT)],file.path(out,"allele.tsv.gz"),sep="\t")
    # 这些输入已按核和 RNA 参照固定，两轮共用扫描及局部群体原始 HMM。
    rc = system2(Sys.getenv("HS_PYTHON"),shQuote(c(Sys.getenv("HS_SCAN"),out,out)))
    stopifnot(rc==0)
    props = fread(file.path(out,"并集.tsv")); members=fread(file.path(out,"成员.tsv.gz"))
    groups = setNames(lapply(props$sample,function(id){
        v=members[sample==id,cell]
        list(sample=id,cells=v,members=id,size=length(v))
    }),props$sample)
    b = core$make_group_bulks(groups,f$count_mat,f$df_allele,f$lambdas_ref,f$gtf,
                            min_depth=f$min_depth,nu=f$nu,ncores=f$workers$subtree_bulk)
    h = core$run_group_hmms(b,t=f$t,min_genes=f$min_genes,ncores=f$workers$hmm)
    list(props=props,h=h)
}

# 按当前共识边界重新进行 RNA 重测。提名组身份只参与群体提名。
select_events = function(cache,parents,f) {
    audit=list(); events=list()
    for(j in seq_len(nrow(cache$props))) {
        p=cache$props[j]; id=p$sample
        old=parents[,.(CHROM,seg_start,seg_end,seg_cons,cnv_state)]
        cut=as.character(old$CHROM)==as.character(p$CHROM) & old$seg_start<=p$end & old$seg_end>=p$start
        hit=old[cut]
        ret=rbind(old[!cut],hit[seg_start<p$start][,seg_end:=p$start-1L],
                  hit[seg_end>p$end][,`:=`(seg_start=p$end+1L,seg_cons=paste0(seg_cons,"R"))],
                  data.table(CHROM=as.character(p$CHROM),seg_start=p$start,seg_end=p$end,seg_cons=id,cnv_state="amp"))
        ret[,seg_length:=seg_end-seg_start]
        ret[,CHROM:=factor(as.character(CHROM),levels=as.character(1:22))]
        z=as.data.table(core$retest_bulks(cache$h[cache$h$sample==id,],tibble::as_tibble(ret),
                                         use_loh=NULL,ncores=1,min_LLR=f$min_LLR))
        result=z[as.character(seg)==id]
        passed=nrow(result)>0 && result$cnv_state_post[1] %in% c("amp","bamp") && result$LLR[1]>=f$min_LLR
        audit[[j]]=data.table(id,CHROM=p$CHROM,start=p$start,end=p$end,
                              state=result$cnv_state_post[1],LLR=result$LLR[1],passed)
        if(passed) events[[id]]=parents[cut & cnv_state_post=="loh",.(parent=as.character(seg_cons),id=id,
                                    start=pmax(seg_start,p$start),end=pmin(seg_end,p$end),CHROM)]
    }
    fwrite(rbindlist(audit),file.path(f$out_dir,sprintf("提名重测_%s.tsv",f$i)),sep="\t")
    rbindlist(events)
}

test_multi_allelic = function(bulks,segs_consensus,min_LLR,p_min) {
    f=parent.frame()
    original=core$test_multi_allelic(bulks,segs_consensus,min_LLR,p_min)
    parents=as.data.table(original)
    if(f$i==1L) f$hs_cache=discover(f)
    events=select_events(f$hs_cache,parents,f)
    f$hs_original=original
    f$hs_views=list(drop=character())
    pieces=list()
    for(i in seq_len(nrow(parents))) {
        r=parents[i]; pid=as.character(r$seg_cons)
        e=if(nrow(events)) events[parent==pid] else NULL
        if(!NROW(e)) {
            pieces[[length(pieces)+1L]]=copy(r)[,`:=`(source_parent=pid,competition=FALSE)]
            next
        }
        edges=sort(unique(c(r$seg_start,e$start,e$end+1L,r$seg_end+1L)))
        for(j in seq_len(length(edges)-1L)) {
            l=edges[j]; u=edges[j+1L]-1L
            selected=e[start<=l & end>=u]
            child=copy(r)[,`:=`(seg_start=l,seg_end=u,seg_length=u-l,source_parent=pid,
                            competition=nrow(selected)>0,seg_cons=paste0(pid,"x",j))]
            if(nrow(selected)) child[,`:=`(seg_cons=paste0(pid,"x",selected$id),n_states=1L,cnv_states="amp")]
            pieces[[length(pieces)+1L]]=child
        }
    }
    ans=rbindlist(pieces)
    f$hs_pieces=ans
    fwrite(ans[competition==TRUE,.(CHROM,source_parent,seg_cons,seg_start,seg_end)],
           file.path(f$out_dir,sprintf("触发_%s.tsv",f$i)),sep="\t")
    tibble::as_tibble(ans)
}

get_haplotype_post = function(bulks,segs_consensus) {
    f=parent.frame()
    original=dplyr::mutate(f$hs_original,cnv_state=ifelse(cnv_state=="neu",cnv_state,cnv_state_post))
    h=as.data.table(core$get_haplotype_post(bulks,original))
    h[,seg:=as.character(seg)]
    pos=unique(as.data.table(bulks)[,.(snp_id,POS)])
    h[pos,on="snp_id",position:=i.POS]
    for(r in seq_len(nrow(f$hs_pieces))) {
        p=f$hs_pieces[r]
        if(p$source_parent!=p$seg_cons)
            h[seg==p$source_parent & position>=p$seg_start & position<=p$seg_end,seg:=p$seg_cons]
    }
    tibble::as_tibble(h[,position:=NULL])
}

# 留一积分。去除每核公共似然因子后，边际似然在份额上为一次函数。
shares = function(z,r) {
    g=c("11","20","10","21","31","22","00")
    ll=as.matrix(z[,paste0("l",g),with=FALSE])
    lh=exp(ll-apply(ll,1,max))
    mass=(r$p_loh+r$p_amp)/2
    fixed=lh[,1]/2+lh[,3]*r$p_del/2+lh[,6]*r$p_bamp/2+lh[,7]*r$p_bdel/2
    # 对 n 个核，留一乘积和一阶矩最多为 n 次多项式。
    order=ceiling((nrow(z)+1)/2)
    jacobi=matrix(0,order,order)
    k=seq_len(order-1L)
    jacobi[cbind(k,k+1L)]=k/sqrt(4*k*k-1)
    eigenpairs=eigen(jacobi+t(jacobi),symmetric=TRUE)
    x=(eigenpairs$values+1)/2
    quad_weights=eigenpairs$vectors[1,]^2
    left=fixed+mass*lh[,2]
    right=fixed+mass*(lh[,4]+lh[,5])/2
    mat=log(outer(1-x,left)+outer(x,right))
    marginal=rowSums(mat)-mat+log(quad_weights)
    weights=exp(sweep(marginal,2,apply(marginal,2,max)))
    as.vector(crossprod(x,weights)/colSums(weights))
}

# 树和克隆用一个二元 Gain 事件。所有竞争状态的剂量概率仍保存于科学后验表。
project_event = function(z,pri) {
    if(!nrow(z)) return(z)
    z=as.data.table(z)
    z[pri,on="cell",`:=`(prior_amp=i.pa,prior_loh=i.pl,prior_del=i.pd,prior_bamp=i.pb,prior_bdel=i.pz)]
    z=as.data.table(core$compute_posterior(tibble::as_tibble(z)))
    ladd=function(a,b) pmax(a,b)+log1p(exp(-abs(a-b)))
    z[,Z_cnv:=ladd(Z_amp,Z_bamp)]
    # Z_neu 原为正常基因型的证据，二元树事件的负类还包括 LOH、del、bdel。
    z[,Z_n:=apply(as.matrix(.SD),1,logSumExp),.SDcols=c("Z_n","Z_loh","Z_del","Z_bdel")]
    z[,`:=`(p_cnv=p_amp+p_bamp,p_n=p_neu+p_loh+p_del+p_bdel,logBF=Z_cnv-Z_n)]
    z
}

get_joint_post = function(exp_post,allele_post,segs_consensus) {
    f=parent.frame()
    combined=as.data.table(core$get_joint_post(exp_post,allele_post,segs_consensus))
    ids=f$hs_pieces[competition==TRUE,seg_cons]
    if(!length(ids)) return(tibble::as_tibble(combined))
    ex=as.data.table(exp_post); ay=as.data.table(allele_post)
    replace_rows=function(tab,id,z) rbindlist(list(tab[as.character(seg)!=id],z),use.names=TRUE,fill=TRUE)
    for(id in ids) {
        r=f$hs_pieces[seg_cons==id]
        j=combined[as.character(seg)==id]
        f1=shares(j,r); mass=r$p_amp+r$p_loh
        pr=data.table(cell=j$cell,pa=f1*mass,pl=(1-f1)*mass,pd=r$p_del,pb=r$p_bamp,pz=r$p_bdel)
        e=project_event(ex[as.character(seg)==id],pr)
        a=project_event(ay[as.character(seg)==id],pr)
        j=project_event(j,pr)
        j[,`:=`(relative_baseline=p_neu+p_loh,relative_loss=p_del+p_bdel,relative_gain=p_amp+p_bamp)]
        j[,direction_map:=c("relative_baseline","relative_loss","relative_gain")[max.col(as.matrix(.SD),ties.method="first")],
          .SDcols=c("relative_baseline","relative_loss","relative_gain")]
        j[,cnv_state_map:=c("neu","loh","del","amp","bamp","bdel")[max.col(as.matrix(.SD),ties.method="first")],
          .SDcols=c("p_neu","p_loh","p_del","p_amp","p_bamp","p_bdel")]
        for(mod in c("x","y")){
            part=if(mod=="x") e else a
            ix=match(j$cell,part$cell)
            for(column in c("Z","Z_n","Z_cnv","logBF")) set(j,j=paste0(column,"_",mod),value=data.table::fcoalesce(part[[column]][ix],0))
            set(j,j=paste0("p_cnv_",mod),value=plogis(j[[paste0("logBF_",mod)]]))
        }
        ex=replace_rows(ex,id,e); ay=replace_rows(ay,id,a);combined=replace_rows(combined,id,j)
    }
    physical=preserve_flanks(f,exp_post,allele_post,combined,ex,ay)
    combined=physical$joint;ex=physical$exp;ay=physical$allele
    f$exp_post=tibble::as_tibble(ex)
    f$allele_post=tibble::as_tibble(ay)
    tibble::as_tibble(combined)
}

get_clone_post = function(gtree,exp_post,allele_post) {
    f=parent.frame()
    ids=f$hs_pieces[competition==TRUE,seg_cons]
    exp_post=tree_view(exp_post,f$hs_views,"x")
    allele_post=tree_view(allele_post,f$hs_views,"y")
    ordinary=core$get_clone_post(gtree,exp_post,allele_post)
    if(!length(ids)) return(ordinary)
    # 仅替换竞争事件的二元证据。联合边缘必须先在同一基因型相加再求和。
    # 核心以两路对数证据相加归约克隆，故将整份联合证据放入第一路，第二路加零。
    joint=as.data.table(f$joint_post)[as.character(seg) %in% ids,.(cell,seg,cnv_state,Z_cnv,Z_n)]
    x=rbindlist(list(as.data.table(exp_post)[!as.character(seg) %in% ids],joint),fill=TRUE)
    y=as.data.table(allele_post)[!as.character(seg) %in% ids]
    combined=core$get_clone_post(gtree,x,y)
    cols=grep("^p_[xy]_|^p_cnv_[xy]$",names(ordinary),value=TRUE)
    combined[,cols]=ordinary[match(combined$cell,ordinary$cell),cols,drop=FALSE]
    combined
}
