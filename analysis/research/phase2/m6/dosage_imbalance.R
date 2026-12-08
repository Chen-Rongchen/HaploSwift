# 潜在拷贝状态决定总剂量。等位发射在父段共享比例与基因局部失衡之间边缘化。
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args<-commandArgs(TRUE);root<-args[1];out<-args[2]
m<-file.path(root,"results/m6_accuracy/多场景冻结基线")
portable<-length(args)==3L
if(!portable) w<-readLines(file.path(m,"工作目录.txt"),n=1)
g<-file.path(root,"results/m6_accuracy/GSE97693")
p<-file.path(g,"CRC02_ML1")
source(file.path(Sys.getenv("HAPLOSWIFT_ROOT"), "analysis/research/phase2/m6/beta_binomial.R"))
id<-function(t) paste(t$cell,t$seg,sep="/")
# 均匀的幅度先验，非平衡幅度的两个相位方向平分其概率，沿用原模型比例。
magnitudes<-unique(prob)
rates<-c(.5,magnitudes[magnitudes!=.5],1-magnitudes[magnitudes!=.5])
weights<-ifelse(rates==.5,1,0.5)/length(magnitudes)
read_units<-function(inputs,sites){
    h<-fread(sites)
    annot<-rbindlist(lapply(fread(inputs)$allele_rds,function(f) as.data.table(readRDS(f))[,.(cell,snp_id,gene)]))
    stopifnot(!anyDuplicated(annot[,.(cell,snp_id)]))
    h<-merge(h,annot,by=c("cell","snp_id"),all.x=TRUE)
    # 未注释位点在同一细胞父段合为一组，避免逐位点自由拟合。
    h[is.na(gene)|gene=="",gene:="(未注释)"]
    h[,.(a=sum(major),n=sum(DP)),by=.(cell,seg,gene)]
}
prepare<-function(patient,inputs=NULL,run=NULL,sites=NULL){
    if(portable){
        j<-fread(file.path(args[3],patient,"joint_post_2.tsv"))
        units<-fread(file.path(args[3],patient,"基因计数.tsv.gz"))
    } else {
        j<-fread(file.path(run,"joint_post_2.tsv"))
        units<-read_units(inputs,sites)
        fwrite(units,file.path(out,paste0(patient,"基因计数.tsv.gz")),sep="\t")
    }
    z<-expression_prior(j)
    units[,idx:=match(id(units),id(j))]
    stopifnot(!anyNA(units$idx))
    # 两支在相同的逐基因计数样本空间取似然，保留相同的组合数。
    linked<-vapply(prob,function(v) dbinom(units$a,units$n,v,log=TRUE),numeric(nrow(units)))
    local<-vapply(seq_along(rates),function(i) log(weights[i])+dbinom(units$a,units$n,rates[i],log=TRUE),numeric(nrow(units)))
    local_z<-lse(local)
    units[,imbalance:=1-exp(local[,1]-local_z)]
    summarize<-function(values){
        sums<-rowsum(values,units$idx)
        result<-matrix(0,nrow(j),ncol(sums))
        result[as.integer(rownames(sums)),]<-sums
        result
    }
    counts<-summarize(cbind(units$a,units$n))
    stopifnot(all(counts[,2]==fcoalesce(as.numeric(j$n_snp),0)),
              all(counts[,1]==fcoalesce(as.numeric(j$major),0)))
    joint<-z+summarize(linked)
    L<-lse(joint)
    PP<-exp(joint-L)
    original_gain<-rowSums(PP[,4:6,drop=FALSE])
    stopifnot(max(abs(original_gain-j$relative_gain))<1e-8)
    list(j=j,z=z,linked=PP,local=exp(z),L=L,U=drop(summarize(local_z)),counts=counts,
         local_imb=drop(summarize(units$n*units$imbalance))/counts[,2],units=nrow(units))
}
datasets<-if(portable) list(CRC01=prepare("CRC01"),CRC02=prepare("CRC02")) else list(CRC01=prepare("CRC01",file.path(g,"PT3_16细胞留出/留出输入.tsv"),file.path(w,"CRC01/多基因"),file.path(m,"CRC01/位点.tsv.gz")),
               CRC02=prepare("CRC02",file.path(p,"推断输入.tsv"),file.path(p,"多基因相对基线/整程"),file.path(p,"等位发射/位点.tsv.gz")))
mix_ll<-function(s,t,L,U){
    peak<-pmax(L,U)
    if(s==0) return(U)
    if(s==1) return(L)
    peak+log(s*exp(L-peak)+t*exp(U-peak))
}
fit<-list()
for(patient in names(datasets)){
    other<-setdiff(names(datasets),patient)
    tr<-datasets[[other]]; x<-datasets[[patient]];j<-x$j
    fn<-function(s) sum(mix_ll(s,1-s,tr$L,tr$U))
    opt<-optimize(fn,c(0,1),maximum=TRUE,tol=1e-10)
    trial<-c(0,opt$maximum,1)
    s<-trial[which.max(vapply(trial,fn,numeric(1)))]
    ev<-mix_ll(s,1-s,x$L,x$U)
    posterior_linked<-if(s==0) rep(0,nrow(j)) else exp(log(s)+x$L-ev)
    pp<-posterior_linked*x$linked+(1-posterior_linked)*x$local
    # 局部失衡支下仍保留全部合法拷贝状态，其状态由表达与冻结先验决定。
    six<-cbind(pp[,1:3],pp[,4]+pp[,5],pp[,6:7])
    dir<-cbind(six[,1]+six[,2],six[,3]+six[,6],six[,4]+six[,5])
    tab<-j[,.(cell,CHROM,seg,seg_start,seg_end)]
    tab[,paste0("g",gt):=as.data.table(pp)]
    tab[,paste0("p_",c("neu","loh","del","amp","bamp","bdel")):=as.data.table(six)]
    tab[,c("relative_baseline","relative_loss","relative_gain"):=as.data.table(dir)]
    tab[,direction_map:=c("relative_baseline","relative_loss","relative_gain")[max.col(dir,ties.method="first")]]
    tab[x$counts[,2]==0,direction_map:=j$direction_map[x$counts[,2]==0]]
    tab[,p_copy_imbalance:=rowSums(pp[,c(2,3,4,5),drop=FALSE])]
    tab[,p_RNA_imbalance:=posterior_linked*rowSums(x$linked[,c(2,3,4,5),drop=FALSE])+(1-posterior_linked)*x$local_imb]
    tab[,p_linked:=posterior_linked]
    stopifnot(max(abs(rowSums(pp)-1))<1e-10)
    fwrite(tab,file.path(out,paste0(patient,".tsv.gz")),sep="\t")
    fit[[patient]]<-data.table(test=patient,train=other,linked_prior=s,records=nrow(j),gene_units=x$units,
                      observed=sum(x$counts[,2]>0),test_RNA_loglik_change=sum(ev-x$L))
}
fwrite(rbindlist(fit),file.path(out,"跨患者拟合.tsv"),sep="\t")
