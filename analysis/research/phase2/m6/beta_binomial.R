# 区段的潜在等位比例在同一细胞、同一区段内共享。浓度的单位是区段。
gt <- c("11","20","10","21","31","22","00")
prob <- c(.5,.9,.9,.66,.75,.5,.5)
emission <- function(a,d,p,k) {
    if (is.infinite(k)) return(dbinom(a,d,p,log=TRUE))
    lchoose(d,a)+lbeta(a+k*p,d-a+k*(1-p))-lbeta(k*p,k*(1-p))
}
emit_matrix <- function(a,d,k) vapply(prob,function(p) emission(a,d,p,k),numeric(length(a)))
lse <- function(m) {
    peak <- apply(m,1,max)
    peak+log(rowSums(exp(m-peak)))
}
expression_prior <- function(j) {
    w <- with(j,cbind(1,prior_loh,prior_del,prior_amp/2,prior_amp/2,prior_bamp,prior_bdel))
    z <- as.matrix(j[,paste0("l",gt,"_x"),with=FALSE])+log(w)
    z-lse(z)
}
fit_k <- function(a,d,z) {
    objective <- function(k) sum(lse(z+emit_matrix(a,d,k)))
    fit <- optimize(function(t) objective(exp(t)),c(-12,14),maximum=TRUE,tol=1e-7)
    null <- objective(Inf)
    k <- if (fit$objective>null) exp(fit$maximum) else Inf
    c(k=k,loglik=objective(k),binomial=null)
}
