# 同一群体的初测参数随其原始行进入共识重测。跳过没有初测参数的入口。
adjust_fit <- function(bulk, anchors, fit, run_hmm, refit_location=TRUE) {
    if (run_hmm || !"sig" %in% names(bulk) || length(unique(anchors$gene))!=1L ||
        abs(fit[2]-.01)>sqrt(.Machine$double.eps)) return(fit)
    old <- unique(na.omit(bulk$sig))
    if (length(old)!=1L || old<=.01) return(fit)
    mu <- unname(fit[1])
    n <- sum(anchors$Y_obs)
    # 全零计数时位置参数没有有限内部最大值。显式登记，保留原拟合。
    status <- if(n==0) "zero_no_finite_location" else "sigma_only"
    if (refit_location && n>0) {
        ll <- function(m) haploswiftCore:::l_lnpois(anchors$Y_obs,anchors$lambda_ref,
                                   unique(anchors$d_obs),m,old,phi=1)
        center <- log(n/sum(anchors$d_obs*anchors$lambda_ref))
        width <- 1
        mid <- ll(center)
        while (ll(center-width)>=mid || ll(center+width)>=mid) width <- width*2
        mu <- optimize(ll,c(center-width,center+width),maximum=TRUE,tol=1e-9)$maximum
        status <- "conditional_location"
    }
    res <- if(n>0) c(mu,old) else fit
    log <- Sys.getenv("HS_DISP_LOG")
    data.table::fwrite(data.frame(sample=as.character(bulk$sample[1]),members=as.character(bulk$members[1]),
        gene=as.character(anchors$gene[1]),counts=n,original_mu=fit[1],original_sigma=fit[2],
        initial_mu=unique(na.omit(bulk$mu)),initial_sigma=old,mu=res[1],sigma=res[2],status),
        log,sep="\t",append=file.exists(log))
    res
}
