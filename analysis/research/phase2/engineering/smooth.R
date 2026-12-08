smooth_sparse_columns <- function(counts, ref, gtf, window=101, verbose=FALSE) {
    genes <- haploswiftCore:::filter_genes(counts,ref,gtf,verbose=verbose)
    scaled <- haploswiftCore:::scale_counts(counts[genes,,drop=FALSE])
    ref_log <- unname(log2(ref[genes]*1e6 + 1))
    zero_values <- -ref_log
    result <- matrix(0,nrow=length(genes),ncol=ncol(counts),dimnames=list(genes,colnames(counts)))
    for (j in seq_len(ncol(scaled))) {
        # dgCMatrix 的 p 是零基偏移；用长度读取可自然保留空列。
        offset <- scaled@p[j]
        entries <- offset + seq_len(scaled@p[j+1L]-offset)
        rows <- scaled@i[entries]+1L
        values <- zero_values
        values[rows] <- log2(scaled@x[entries]*1e6+1) - ref_log[rows]
        values[values > 3] <- 3
        values[values < -3] <- -3
        result[,j] <- caTools::runmean(values-mean(values,na.rm=TRUE),k=window,align="center")
    }
    result
}
