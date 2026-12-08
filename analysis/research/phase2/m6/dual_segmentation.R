# 0.1.0：只读 RNA，固定互斥克隆、父段状态和先验。每条轨在每个父段最多提出一个边界。
library(data.table)
setDTthreads(1L)
args<-commandArgs(TRUE)
d<-args[1]; src<-args[2]; sitefile<-args[3]
genes<-fread(file.path(d,"逐基因PLN.tsv.gz")); sites<-fread(sitefile)
cl<-fread(file.path(src,"clone_post_1.tsv"),select=c("cell","clone_opt"))
j<-fread(file.path(src,"joint_post_2.tsv")); cs<-fread(file.path(src,"segs_consensus_2.tsv"))
setnames(cl,"clone_opt","grp")
genes<-merge(genes,cl,by="cell"); sites<-merge(sites,cl,by="cell")
xcols<-paste0("x",1:5); ps<-c(.5,.66,.75,.9)
ycols<-paste0("y",seq_along(ps))
for(i in seq_along(ps)) sites[,(ycols[i]):=major*log(ps[i])+(DP-major)*log1p(-ps[i])]
# 每个物理位置、每个互斥群体先加总 log 似然。两折按不同位置交替分配。
scan_track<-function(tab,cols) {
    a<-tab[,lapply(.SD,sum),by=.(POS,grp),.SDcols=cols]
    pos<-sort(unique(a$POS)); n<-length(pos)
    if(n<4) return(data.table(npos=n,cut=NA_real_,gain=NA_real_,penalty=NA_real_,
                               check1=NA_real_,check2=NA_real_,accepted=FALSE))
    scores<-numeric(n-1L); validation<-matrix(0,n-1L,2)
    for(k in unique(a$grp)){
        g<-a[grp==k]; ix<-match(g$POS,pos)
        m<-matrix(0,n,length(cols)); m[ix,]<-as.matrix(g[,..cols])
        prefix<-apply(m,2,cumsum); left<-prefix[-n,,drop=FALSE]
        right<-matrix(prefix[n,],n-1L,ncol(m),byrow=TRUE)-left
        best<-function(z) z[cbind(seq_len(nrow(z)),max.col(z,ties.method="first"))]
        scores<-scores+best(left)+best(right)-max(prefix[n,])
        for(f in 0:1){
            train<-m; train[seq_len(n)%%2==f,]<-0
            pre<-apply(train,2,cumsum)
            l<-pre[-n,,drop=FALSE]; r<-matrix(pre[n,],n-1L,ncol(m),byrow=TRUE)-l
            at<-seq_len(n-1L)
            validation[,f+1L]<-validation[,f+1L]+(left-l)[cbind(at,max.col(l,ties.method="first"))]+
                (right-r)[cbind(at,max.col(r,ties.method="first"))]-sum((m-train)[,which.max(pre[n,])])
        }
    }
    valid<-2L:(n-2L)
    i<-valid[which.max(scores[valid])]
    # 每个群体允许增加一个水平，另惩罚搜索的切点数。两侧都要能交替留出位置。
    penalty<-uniqueN(a$grp)*log(n)/2+log(length(valid))
    data.table(npos=n,cut=floor((pos[i]+pos[i+1L])/2),gain=scores[i],penalty=penalty,
               check1=validation[i,1],check2=validation[i,2],
               accepted=scores[i]>penalty && all(validation[i,]>0))
}
active<-unique(j$seg)
tests<-rbindlist(lapply(active,function(s) {
    rbind(cbind(track="PLN",scan_track(genes[seg==s],xcols)),
          cbind(track="Binomial",scan_track(sites[seg==s],ycols)))[,seg:=s]
}))
fwrite(tests,file.path(d,"切点评分.tsv"),sep="\t")
geometry<-rbindlist(lapply(seq_len(nrow(cs)),function(i){
    r<-cs[i]; s<-r$seg_cons
    cuts<-sort(unique(tests[seg==s & accepted==TRUE,cut]))
    data.table(CHROM=r$CHROM,parent=s,child=seq_len(length(cuts)+1L),
               lo=c(r$seg_start,cuts+1),hi=c(cuts,r$seg_end),state=r$cnv_state)
}))
fwrite(geometry,file.path(d,"边界.tsv"),sep="\t")
# 同一基因和同一位点只归入一个子段；保留父段定向，记录局部方向反转。
child_id<-function(s,pos) findInterval(pos,geometry[parent==s,lo])
genes[,child:=child_id(.BY$seg,POS),by=seg]; sites[,child:=child_id(.BY$seg,POS),by=seg]
ex<-genes[,c(list(ng=.N),lapply(.SD,sum)),by=.(cell,seg,child),.SDcols=xcols]
al<-sites[,.(ns=.N,major=sum(major),depth=sum(DP)),by=.(cell,seg,child)]
loc<-unique(j[,.(cell,seg,prior_loh,prior_del,prior_amp,prior_bamp,prior_bdel)])
sc<-merge(loc,geometry[,.(seg=parent,child,lo,hi,CHROM)],by="seg",allow.cartesian=TRUE)
sc<-merge(merge(sc,ex,all.x=TRUE,by=c("cell","seg","child")),al,all.x=TRUE,by=c("cell","seg","child"))
observed<-!is.na(sc$ng)|!is.na(sc$ns)
for(col in c(xcols,"ng","ns","major","depth")) set(sc,which(is.na(sc[[col]])),col,0)
gt<-c("11","20","10","21","31","22","00")
w<-with(sc,cbind(1,prior_loh,prior_del,prior_amp/2,prior_amp/2,prior_bamp,prior_bdel))
x<-as.matrix(sc[,.(x1,x1,x2,x3,x4,x4,x5)])
y<-vapply(c(.5,.9,.9,.66,.75,.5,.5),function(p)dbinom(sc$major,sc$depth,p,log=TRUE),numeric(nrow(sc)))
for(i in seq_along(gt)){sc[, (paste0("l",gt[i],"_x")):=x[,i]];sc[,(paste0("l",gt[i],"_y")):=y[,i]]}
z<-log(w)+x+y; mass<-exp(z-apply(z,1,max)); mass<-mass/rowSums(mass)
six<-cbind(mass[,1:3],mass[,4]+mass[,5],mass[,6:7]); states<-c("neu","loh","del","amp","bamp","bdel")
sc[,paste0("p_",states):=as.data.table(six)]
dir<-cbind(six[,1]+six[,2],six[,3]+six[,6],six[,4]+six[,5])
dirs<-c("relative_baseline","relative_loss","relative_gain")
sc[,(dirs):=as.data.table(dir)];sc[,cnv_state_map:=states[max.col(six,ties.method="first")]]
sc[,direction_map:=dirs[max.col(dir,ties.method="first")]]
sc[!observed,c("cnv_state_map","direction_map"):=list(NA_character_,"unresolved")]
sc[!observed,c(dirs,paste0("p_",states)):=NA_real_]
fwrite(sc,file.path(d,"子段后验.tsv.gz"),sep="\t")
# 未拆父段必须还原原生方向；逐子段观测量合计须复现父段。
tot<-sc[,.(ng=sum(ng),major=sum(major),depth=sum(depth),x=sum(x1)),by=.(cell,seg)]
q<-merge(tot,j,by=c("cell","seg"));stopifnot(nrow(q)==nrow(j),all(q$major.x==fcoalesce(as.numeric(q$major.y),0)),all(q$depth==fcoalesce(as.numeric(q$n_snp),0)),max(abs(q$x-q$l11_x))<1e-7)
unsplit<-geometry[parent %in% active,.N,by=parent][N==1,parent]
u<-merge(sc[seg %in% unsplit],j,by=c("cell","seg"))
err<-max(c(0,abs(u$relative_gain.x-u$relative_gain.y)))
stopifnot(err<1e-8,all(u$direction_map.x==u$direction_map.y))
phase<-merge(sc[,.(cell,seg,child,ns,major,depth)],tot[,.(cell,seg,parent_major=major,parent_depth=depth)],by=c("cell","seg"))
phase<-phase[ns>0][,.(cell,seg,child,ns,depth,child_fraction=major/depth,parent_fraction=parent_major/parent_depth,
    orientation_changed=(major*2>=depth)!=(parent_major*2>=parent_depth))]
fwrite(phase,file.path(d,"局部相位方向.tsv"),sep="\t")
print(tests[,.(tested=.N,accepted=sum(accepted)),by=track])
print(list(unchanged_cells=nrow(u),max_unsplit_gain_delta=err,no_evidence=sum(!observed)))
