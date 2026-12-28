# Identify flat likelihoods from the likelihood range and numerical precision before point estimation.
dose_fit <- function(y,ref,d,mu,sigma,lower=.1,upper=10) {
    if (!length(y)) return(list(phi=1,status="no_data",span=NA_real_))
    f <- function(eta) l_lnpois(y,ref,d,mu,sigma,exp(eta))
    bounds <- log(c(lower,upper))
    opt <- optimize(f,bounds,maximum=TRUE,tol=1e-7)
    v <- c(f(bounds[1]),opt$objective,f(bounds[2]))
    k <- which.max(v)
    spread <- max(v)-min(v)
    status <- if(spread<=sqrt(.Machine$double.eps)*max(1,abs(max(v)))) "flat" else c("lower","interior","upper")[k]
    list(phi=c(lower,exp(opt$maximum),upper)[k],status=status,span=spread)
}
blocked_clone_scores <- function(gtree,exp_post,allele_post) {
    cl <- data.table::as.data.table(as.data.frame(tidygraph::activate(gtree,nodes)))[,.(size=sum(leaf)),by=.(GT,clone,compartment)]
    if(min(cl$clone)>1L) cl <- data.table::rbindlist(list(cl,data.table::data.table(GT="",clone=1,compartment="normal",size=0)))
    data.table::setorder(cl,clone)
    parts <- strsplit(as.character(cl$GT),",",fixed=TRUE)
    events <- unique(unlist(parts)); events <- events[nzchar(events)]
    if (!length(events)) return(original_clone_scores(gtree,exp_post,allele_post))
    mask <- matrix(unlist(lapply(parts,function(p)events %in% p)),nrow=length(events))
    extract <- function(t) data.table::as.data.table(t)[as.character(cnv_state)!="neu" & seg %in% events,
                              .(cell=as.character(cell),eid=match(seg,events),Z_cnv,Z_n)]
    x <- extract(exp_post); y <- extract(allele_post)
    ids <- sort(union(x$cell,y$cell))
    if(!length(ids)) return(original_clone_scores(gtree,exp_post,allele_post))
    for (t in list(x,y)) {t[,cid:=match(cell,ids)];data.table::setkey(t,cid)}
    prior <- log(ifelse(cl$GT=="",.5,.5/(data.table::uniqueN(cl$GT)-1)))
    norm <- function(scores){
        z<-sweep(scores,2,prior,"+"); z<-exp(z-apply(z,1,max));z/rowSums(z)
    }
    blocks <- lapply(seq(1L,length(ids),by=256L),function(first){
        ix <- first:min(first+255L,length(ids))
        reduce <- function(t) {
            a<-t[.(ix),nomatch=0L]
            z<-clone_block(a$cid-first+1L,a$eid,a$Z_cnv,a$Z_n,mask,length(ix))
            # Preserve missing modalities. Observations without counts were removed before scoring.
            z[is.na(z)]<-0;z
        }
        sx<-reduce(x);sy<-reduce(y); ps<-list(norm(sx+sy),norm(sx),norm(sy))
        winner<-max.col(ps[[1]],ties.method="first")
        tab<-data.table::data.table(cell=ids[ix],clone_opt=cl$clone[winner],GT_opt=cl$GT[winner],p_opt=ps[[1]][cbind(seq_along(ix),winner)])
        for (i in 1:3){
            tab[,paste0(c("p_","p_x_","p_y_")[i],cl$clone):=data.table::as.data.table(ps[[i]])]
        }
        for(i in 1:3) tab[,(c("p_cnv","p_cnv_x","p_cnv_y")[i]):=rowSums(ps[[i]][,cl$compartment=="tumor",drop=FALSE])]
        tab[,compartment_opt:=ifelse(p_cnv>.5,"tumor","normal")]
        tab
    })
    as.data.frame(data.table::rbindlist(blocks))
}
