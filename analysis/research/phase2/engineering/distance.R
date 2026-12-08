# 按细胞块读取连续的基因向量，距离直接写入 Ward.D2 使用的压缩下三角。
blocked_distance <- function(x, block_size=128L) {
    n <- ncol(x)
    square_norm <- vapply(seq_len(n),function(i) sum(x[,i]^2),numeric(1))
    result <- numeric(n * (n-1)/2)
    for (j in seq.int(1L,n,by=block_size)) {
        left <- seq.int(j,min(n,j+block_size-1L))
        x_left <- x[,left,drop=FALSE]
        for (i in seq.int(j,n,by=block_size)) {
            right <- seq.int(i,min(n,i+block_size-1L))
            dot <- crossprod(x[,right,drop=FALSE],x_left)
            squared <- outer(square_norm[right],square_norm[left],"+") - 2*dot
            for (k in seq_along(left)) {
                column <- left[k]
                below <- which(right > column)
                pos <- (column-1) * (n-column/2) + right[below] - column
                result[pos] <- sqrt(pmax(0,squared[below,k]))
            }
        }
    }
    structure(result, Size=n,Labels=colnames(x),Diag=FALSE,Upper=FALSE,method="euclidean",class="dist")
}
