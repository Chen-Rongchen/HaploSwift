# 研究原型 0.1.0。在原始共识区段 ID 上收集通过准入的群体状态。
open_states <- function(cons,bulks,round,out) {
    states <- c("loh","del","amp","bamp","bdel")
    weights <- paste0("p_",states)
    evidence <- data.table::as.data.table(bulks)
    evidence <- unique(evidence[is.finite(LLR) & LLR>=5 & cnv_state_post %in% states,
        .(chrom=as.character(CHROM),source=as.character(seg),group=sample,
          state=cnv_state_post,start=seg_start,end=seg_end,logBF=LLR,rank_score=LLR_x+LLR_y)])
    data.table::fwrite(evidence,file.path(out,sprintf("提名_%d.tsv",round)),sep="\t")
    prior <- list()
    for (j in which(as.character(cons$cnv_state_post) %in% states)) {
        source_id <- as.character(cons$seg[j]); ch <- as.character(cons$CHROM[j])
        hits <- evidence[chrom==ch & source==source_id]
        q <- setNames(vapply(weights,function(k) cons[[k]][j],numeric(1)),states)
        nominated <- intersect(states,unique(as.character(hits$state)))
        expanded <- setdiff(nominated[q[nominated]<0.05],as.character(cons$cnv_state_post[j]))
        w <- q
        if (length(expanded)) {
            # 原重测 G 的五个异常类别各占条件质量 0.2，amp 再平分给 21、31。
            w[expanded] <- 0.2
            w <- w/sum(w)
            for (s in states) cons[[paste0("p_",s)]][j] <- w[s]
        }
        prior[[length(prior)+1L]] <- data.table::data.table(seg=cons$seg_cons[j],source=source_id,
            CHROM=ch,winner=cons$cnv_state_post[j],state=states,nominated=states %in% nominated,
            opened=states %in% expanded,old=q,new=w)
    }
    data.table::fwrite(data.table::rbindlist(prior),file.path(out,sprintf("候选资格_%d.tsv",round)),sep="\t")
    cons
}
