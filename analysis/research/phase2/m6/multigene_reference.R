# 研究接口 0.1.0。单细胞的零计数与非零计数一同进入 PLN。
chrom_id <- function(x) as.integer(as.character(x))
core_ns <- asNamespace("haploswiftCore")
block_counts <- function(x, cell) {
    x <- data.table::as.data.table(x)
    x[!is.na(Y_obs) & lambda_ref>0 & !loh,
      .(y=sum(Y_obs), ref=sum(lambda_ref)),by=.(chrom=chrom_id(CHROM))][,cell:=cell]
}
dense_half <- function(logratio, id) {
    valid <- is.finite(logratio)
    ord <- order(logratio[valid], id[valid])
    x <- logratio[valid][ord]
    ids <- id[valid][ord]
    n <- ceiling(length(ids)/2)
    if (n<2L) return(integer())
    start <- seq_len(length(ids)-n+1L)
    i <- which.min(x[start+n-1L]-x[start])
    ids[i:(i+n-1L)]
}
choose_blocks <- function(blocks, out, iteration) {
    # 交错划分细胞，只保留两个 pseudobulk 各自最密集半数区间共有的染色体。
    blocks <- data.table::copy(blocks)
    blocks[, half:=(match(cell,sort(unique(cell)))-1L)%%2L]
    lapply(0:1,function(target){
        training <- blocks[chrom%%2L!=target]
        training[,depth:=sum(y),by=cell]
        agg <- training[,.(ratio=log(sum(y)/sum(depth*ref))),by=.(half,chrom)]
        agg[,stable:=chrom %in% dense_half(ratio,chrom),by=half]
        ids <- agg[,.(keep=.N==2L && all(stable)),by=chrom][keep==TRUE,chrom]
        agg[,selected:=chrom %in% ids]
        data.table::fwrite(agg,file.path(out,sprintf("选择_%d_%d.tsv",iteration,target)),sep="\t")
        ids
    })
}
fit_cell <- function(x, cell, cons, selected, out, iteration, diploid_chroms=NULL) {
    x <- data.table::as.data.table(x)[!is.na(Y_obs) & lambda_ref>0]
    depth <- sum(x$Y_obs)
    supported <- cons$seg_cons[cons$cnv_state=="neu" & !is.na(cons$sample) &
                                  !is.na(cons$component) & cons$n_genes>0 & !is.na(cons$n_genes)]
    records <- list()
    parts <- list()
    for (target in 0:1) {
        other <- x[chrom_id(CHROM)%%2L!=target & !loh]
        test <- x[chrom_id(CHROM)%%2L==target & cnv_state!="neu"]
        if (!nrow(test)) next
        a <- if (is.null(diploid_chroms)) other[seg %in% supported] else other[CHROM %in% diploid_chroms]
        tier <- "实测中性"
        if (nrow(a)<2 || sum(a$Y_obs>0)<2) {
            tier <- "RNA相对主水平"
            ids <- selected[[target+1L]]
            a <- other[chrom_id(CHROM) %in% ids]
            if (length(ids)<2L || sum(a$Y_obs>0)<2L) tier <- "不可识别"
        }
        pars <- c(NA_real_,NA_real_)
        if (tier!="不可识别") {
            pars <- as.numeric(core_ns$core_fit(a$Y_obs,a$lambda_ref,depth))
            if (!all(is.finite(pars)) || pars[2]<=0) tier <- "不可识别"
        }
        if (tier!="不可识别") {
            parts[[target+1L]] <- core_ns$get_exp_likelihoods(as.data.frame(test),depth_obs=depth,mu=pars[1],sigma=pars[2])
        }
        records[[target+1L]] <- data.table::data.table(cell=cell,target=target,tier=tier,genes=nrow(a),
                positive=sum(a$Y_obs>0),counts=sum(a$Y_obs),expected=depth*sum(a$lambda_ref),
                anchor_chr=paste(sort(unique(chrom_id(a$CHROM))),collapse=","),mu=pars[1],sigma=pars[2])
        if (endsWith(out,"组件") && tier!="不可识别") {
            nll <- function(m,s) -sum(hahmmr::dpoilog(a$Y_obs,m+log(depth*a$lambda_ref),rep(s,nrow(a)),log=TRUE))
            mu <- pars[1]; sig <- pars[2]; f <- nll(mu,sig)
            records[[target+1L]][,`:=`(nll=f,mu_minus=nll(mu-.25,sig)-f,mu_plus=nll(mu+.25,sig)-f,
                                     sig_minus=nll(mu,sig*exp(-.25))-f,sig_plus=nll(mu,sig*exp(.25))-f)]
        }
    }
    data.table::fwrite(data.table::rbindlist(records,fill=TRUE),file.path(out,sprintf("拟合_%d_%s.tsv",iteration,cell)),sep="\t")
    if (!length(parts)) return(data.frame(CHROM=x$CHROM[0],seg=character(),cnv_state=character(),n=integer(),
            phi_mle=numeric(),l11=numeric(),l20=numeric(),l10=numeric(),l21=numeric(),l31=numeric(),
            l22=numeric(),l32=numeric(),l00=numeric(),mu=numeric(),sigma=numeric()))
    as.data.frame(data.table::rbindlist(parts))
}
