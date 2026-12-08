# 对同父段的互不重叠观测合并各基因型对数似然。等位二项式常数对所有状态相同。
pooled_modality = function(tab,ids,new_id) {
    z=copy(as.data.table(tab)[as.character(seg) %in% ids])
    z[,seg:=new_id]
    if(!nrow(z)) return(z)
    ll=paste0("l",c("11","20","10","21","31","22","00"))
    additive=intersect(c(ll,"l32","l01","l02","l12","l13","n","total","major","minor"),names(z))
    sums=z[,lapply(.SD,sum),by=cell,.SDcols=additive]
    z=unique(z,by="cell")
    for(k in additive) set(z,j=k,value=sums[[k]][match(z$cell,sums$cell)])
    if("MAF" %in% names(z)) z[,MAF:=major/total]
    as.data.table(core$compute_posterior(tibble::as_tibble(z)))
}

# 用父段原始后验填充余段读出；树只保留合并余段的一个事件，且只用余段的数据。
preserve_flanks = function(f,orig_x,orig_y,joint,exp,allele) {
    map=f$hs_pieces
    view=list(x=list(),y=list(),joint=list(),drop=character())
    for(pid in unique(map[competition==TRUE,source_parent])) {
        all=map[source_parent==pid]
        flanks=all[competition==FALSE]
        if(!nrow(flanks)) next
        rid=flanks$seg_cons[1]
        view$drop=c(view$drop,as.character(flanks$seg_cons))
        for(which in c("tree","parent")){
            ids=if(which=="tree") flanks$seg_cons else all$seg_cons
            x=pooled_modality(orig_x,ids,rid); y=pooled_modality(orig_y,ids,rid)
            cons=tibble::as_tibble(flanks[1])
            z=as.data.table(core$get_joint_post(tibble::as_tibble(x),tibble::as_tibble(y),cons))
            if(which=="tree"){
                z[,avg_entropy:=mean(core$binary_entropy(p_cnv),na.rm=TRUE)]
                view$x[[pid]]=core$expand_states(tibble::as_tibble(x),cons)
                view$y[[pid]]=core$expand_states(tibble::as_tibble(y),cons)
                view$joint[[pid]]=core$expand_states(tibble::as_tibble(z),cons)
            }else{
                joint=joint[!as.character(seg) %in% flanks$seg_cons]
                exp=exp[!as.character(seg) %in% flanks$seg_cons]
                allele=allele[!as.character(seg) %in% flanks$seg_cons]
                for(k in seq_len(nrow(flanks))){
                    p=flanks[k]
                    remap=function(t){
                        t=copy(t);if(!nrow(t)) return(t);t[,seg:=p$seg_cons]
                        if("seg_start" %in% names(t)) t[,`:=`(seg_start=p$seg_start,seg_end=p$seg_end)]
                        t[,seg_label:=paste0(seg,"(",cnv_state,")")]
                        t
                    }
                    joint=rbindlist(list(joint,remap(z)),fill=TRUE)
                    exp=rbindlist(list(exp,remap(x)),fill=TRUE)
                    allele=rbindlist(list(allele,remap(y)),fill=TRUE)
                }
            }
        }
    }
    f$hs_views=view
    list(joint=joint,exp=exp,allele=allele)
}

tree_view = function(tab,v,key) {
    if(!length(v$drop)) return(tab)
    keep=!sub("_.*$","",as.character(tab$seg)) %in% v$drop
    tibble::as_tibble(rbindlist(c(list(tab[keep,,drop=FALSE]),v[[key]]),fill=TRUE))
}

tree_filter_hook = function(expr) {
    if(!is.call(expr)) return(expr)
    if(as.character(expr[[1L]])[1L] %in% c("=","<-") && identical(expr[[2L]],as.name("joint_post_filtered"))) {
        expr[[3L]]=do.call(substitute,list(expr[[3L]],list(joint_post=quote(tree_view(joint_post,hs_views,"joint")))))
    } else if(identical(expr[[1L]],as.name("{")) || identical(expr[[1L]],as.name("for"))) {
        # 该赋值在原生 for 循环的顶层。
        for(j in seq_along(expr)[-1L]) expr[[j]]=tree_filter_hook(expr[[j]])
    }
    expr
}
