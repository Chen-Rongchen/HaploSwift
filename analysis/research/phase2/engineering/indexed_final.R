indexed_final <- function(groups,count_mat,df_allele,lambdas_ref,gtf,min_depth,nu,segs_loh,ncores) {
    driver <- haploswiftCore:::make_group_bulks
    keys <- c("snp_id","CHROM","POS","cM","REF","ALT","GT","gene")
    al <- df_allele
    # 用完整原生分组键建立共享位点索引；每个克隆只遍历自己的原始行号。
    indexed <- as.data.table(as.list(al)[keys])
    indexed[, site := .GRP, by=keys]
    site <- indexed$site
    sites <- as.data.frame(indexed[!duplicated(site), ..keys])
    stopifnot(identical(unique(site), seq_len(nrow(sites))))
    members <- unlist(lapply(groups, "[[", "cells"),use.names=FALSE)
    stopifnot(!anyDuplicated(members))
    member_group <- rep(seq_along(groups), lengths(lapply(groups,"[[","cells")))
    rows <- split(seq_len(nrow(al)), factor(member_group[match(al$cell,members)],levels=seq_along(groups)))
    rm(indexed)
    ad <- al$AD
    dp <- al$DP
    stopifnot(!anyNA(ad),!anyNA(dp),all(ad==as.integer(ad)),all(dp==as.integer(dp)))
    indexed_bulk <- function(count_mat,df_allele,subset,lambdas_ref,gtf,min_depth,nu,segs_loh) {
        k <- which(vapply(groups,function(g) identical(g$cells,subset),logical(1)))
        sums <- site_totals(rows[[k]],site,ad,dp,nrow(sites))
        obs <- sites[sums$site,,drop=FALSE]
        obs$AD <- if(is.double(ad)) as.double(sums$AD) else sums$AD
        obs$DP <- if(is.double(dp)) as.double(sums$DP) else sums$DP
        one <- matrix(sum_group_columns(count_mat,match(subset,colnames(count_mat))),ncol=1,dimnames=list(rownames(count_mat),"group"))
        haploswiftCore:::get_bulk(one,lambdas_ref,obs,gtf,subset=NULL,min_depth=min_depth,nu=nu,segs_loh=segs_loh)
    }
    scope <- new.env(parent=environment(driver))
    scope$get_bulk <- indexed_bulk
    environment(driver) <- scope
    driver(groups,count_mat,df_allele,lambdas_ref,gtf,min_depth,nu,segs_loh,ncores)
}
