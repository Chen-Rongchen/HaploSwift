# 从本目录读取冻结的 TSV，使用 Pixi 锁中的 R、ggplot2 和 patchwork。
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
setDTthreads(1)
read_tab <- function(n) fread(file.path("source",paste0(n,".tsv")),integer64="double")
ink <- "#193247"; gray <- "#526571"; light <- "#DFE7EB"
off <- "#A34624"; hs <- "#006E73"; navy <- "#355D7B"
engines <- c("Numbat"=off,"HaploSwift"=hs)
samples <- c("TNBC1","SNU601","Melanoma_10K")
labels <- c("TNBC1","SNU601","Melanoma 10K")
sample_id <- function(x) factor(x,samples,labels)
method <- function(x) factor(x,c("official","fixed"),names(engines))
th <- theme_minimal(base_size=9,base_family="Liberation Sans")+
  theme(text=element_text(colour=ink),axis.text=element_text(colour=gray,size=8.2),
        axis.title=element_text(size=8.5),plot.title=element_text(face="bold",size=10.5),
        plot.subtitle=element_text(size=8.3,colour=gray),panel.grid.minor=element_blank(),
        panel.grid.major=element_line(colour=light,linewidth=.25),
        strip.text=element_text(size=8.7,face="bold"),legend.position="bottom",
        legend.title=element_blank(),plot.margin=margin(5,7,5,7))
theme_set(th)
save_fig <- function(name,p,h) ggsave(paste0(name,".pdf"),p,device=cairo_pdf,family="Liberation Sans",
                                     width=180,height=h,units="mm",bg="white")
note <- function(x) plot_annotation(caption=x,theme=theme(plot.caption=element_text(size=8,hjust=0,colour=gray)))
void <- function() theme_void(base_family="Liberation Sans")+theme(plot.title=element_text(size=10.5,face="bold",colour=ink),plot.subtitle=element_text(size=8.4,colour=gray),plot.margin=margin(5,7,5,7))
precision <- read_tab("precision")
errors <- melt(precision,id.vars=c("j","phi","stratum","kronrod"),measure.vars=c("reference","agh40"),
               variable.name="backend",value.name="estimate")
errors[,error:=abs(estimate-kronrod)]
errors[,engine:=ifelse(backend=="agh40","AGH40","Original")]
ink_error <- c(Original=off,AGH40=hs)

# Fig. 1：框内文字描述数据、执行及推断结果；箭头只表示数据流。
flow <- ggplot()+annotate("segment",x=c(.29,.67),xend=c(.34,.72),y=.54,yend=.54,colour=gray,
 arrow=grid::arrow(length=grid::unit(1.4,"mm")))+
 annotate("rect",xmin=c(0,.35,.73),xmax=c(.28,.66,1),ymin=.18,ymax=.9,fill=c("#EDF2F4","#D7EFED","#EDF2F4"),colour=NA)+
 annotate("text",x=c(.14,.505,.865),y=.73,label=c("Optional preparation","Timed inference","Reported outputs"),size=3.3,fontface="bold",colour=ink)+
 annotate("text",x=c(.14,.505,.865),y=.41,label=c("FASTQ → STARsolo\ncellsnp-lite → Eagle2","Frozen counts and phased alleles\nhaploswift infer","CNV states and cell classes\nClones and cell trees"),size=3.0,colour=ink)+
 coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE)+void()+labs(title="A   From sequencing reads to allele-aware CNV calls")
modules <- data.table(y=3:1,group=c("Numerical computation","Memory and data transfer","Tree construction and representation"),
                      desc=c("C1 executes HMM calculations; AGH40 evaluates fixed-state likelihoods.\nPLN reuse removes duplicate Rdqags calls during parameter fitting.",
                             "Sparse expression access limits materialization.\nA short-lived process writes the DNJ distance file.",
                             "DNJ builds the NJ candidate; NJ and UPGMA retain their score comparison.\nNNI remaps inherited edge lengths after edge reordering."))
arch <- ggplot(modules)+geom_segment(aes(x=0,xend=1,y=y-.43,yend=y-.43),colour=light)+
 geom_text(aes(x=0,y=y+.22,label=group),hjust=0,fontface="bold",colour=hs,size=3.2)+
 geom_text(aes(x=0,y=y-.12,label=desc),hjust=0,size=3.0,colour=ink,lineheight=1.04)+
 coord_cartesian(xlim=c(0,1),ylim=c(.54,3.5),expand=FALSE)+void()+labs(title="B   Implementation changes in the fixed engine")
ep <- ggplot(errors,aes(error,colour=engine))+stat_ecdf(linewidth=.75)+scale_x_log10()+scale_colour_manual(values=ink_error)+
 labs(title="C   Fixed-state PLN likelihood accuracy",subtitle="372 evaluations • 62 selected records × 6 states • independent quadrature reference",
      x="Absolute log-likelihood error (log scale)",y="Cumulative fraction")
save_fig("Fig1",(flow/arch/ep)+plot_layout(heights=c(.8,1.52,1.35)),190)

# Fig. 2：展示所有技术配对和两臂中位数之比。
r <- read_tab("runs"); r[, `:=`(arm=method(method),sample=sample_id(sample))]
med <- read_tab("medians"); med[,sample:=sample_id(sample)]
tnbc_pairs <- uniqueN(r[sample=="TNBC1",pair])
pair_shapes <- c(16,17,15,18,8)
paired <- function(field,title,axis,annotation) {
  ggplot(r,aes(arm,.data[[field]]))+geom_line(aes(group=pair),colour="#9AA9B1",linewidth=.6)+
    geom_point(aes(colour=arm,shape=factor(pair)),size=2.3)+scale_shape_manual(values=pair_shapes)+
    geom_text(data=med,aes(x=1.5,y=Inf,label=annotation),inherit.aes=FALSE,vjust=1.15,fontface="bold",size=3,colour=ink)+
    scale_colour_manual(values=engines,guide="none")+scale_y_continuous(expand=expansion(mult=c(.15,.27)))+
    facet_wrap(~sample,scales="free_y",nrow=1)+labs(title=title,x=NULL,y=axis,shape="Pair")
}
pa <- paired("wall_min","A   Complete inference time","Wall (min)",sprintf("%.3f×",med$median_speedup))
pb <- paired("pss_gib","B   Peak process-tree memory","Peak PSS (GiB)",sprintf("−%.1f%%",100*med$median_pss_reduction))
w <- dcast(r,sample+pair~method,value.var=c("wall_min","pss_gib"))
w[, `:=`(speed=wall_min_official/wall_min_fixed,red=100*(1-pss_gib_fixed/pss_gib_official))]
pc <- ggplot(w,aes(speed,red,colour=sample,shape=factor(pair)))+
 geom_hline(yintercept=0,colour=gray)+geom_vline(xintercept=1,colour=gray)+geom_point(size=3)+
 scale_colour_manual(values=c(navy,hs,off))+scale_shape_manual(values=pair_shapes)+
 expand_limits(x=1,y=0)+labs(title="C   Time and memory gains within each pair",x="End-to-end speedup (Numbat / HaploSwift)",y="Peak PSS reduction (%)",shape="Pair")
save_fig("Fig2",(pa/pb/pc)+plot_layout(heights=c(1,1,1.2),guides="collect")+
 note(if (tnbc_pairs==5L) {
   "Five TNBC1 pairs under the prespecified extension rule; three pairs each for SNU601 and Melanoma. A–B use dataset-specific y scales."
 } else {
   "First three pairs per dataset; A–B use dataset-specific y scales. TNBC1 met the protocol criterion for further repeats."
 }),185)

# Fig. S1：按原误差分层，分开标明局部实测的比较范围。
s1a <- ggplot(errors,aes(factor(phi),error,fill=engine))+geom_boxplot(outlier.size=.5)+scale_y_log10()+
 scale_fill_manual(values=ink_error)+labs(title="A   Numerical error by copy-state multiplier",x="Multiplier (φ)",y="Absolute log-likelihood error")
wk <- read_tab("worker"); fit <- read_tab("fit")
wc <- data.table(engine=rep(names(engines),2),measure=rep(c("PLN calls (millions)","Worker wall (s)"),each=2),
                 value=c(fit$integrals_reference/1e6,fit$integrals_reuse/1e6,wk$wall_s))
s1b <- ggplot(wc,aes(engine,value,fill=engine))+geom_col(width=.55)+geom_text(aes(label=sprintf("%.1f",value)),vjust=-.3,size=3)+
 scale_y_continuous(expand=expansion(mult=c(0,.17)))+scale_fill_manual(values=engines,guide="none")+
 facet_wrap(~measure,scales="free_y")+labs(title="B   Integral reuse in the same 625-cell worker replay",subtitle="Original vs. reuse • all 625 fits and likelihood tables matched",x=NULL,y=NULL)+
 scale_x_discrete(labels=c(Numbat="Original",HaploSwift="Reuse"))
seed <- melt(read_tab("seed"),id.vars=c("engine","round"),variable.name="component")
s1c <- ggplot(seed,aes(value,engine,fill=component))+geom_col(width=.55)+facet_wrap(~round,labeller=label_both)+
 scale_fill_manual(values=c(construction=navy,handoff=off,root_score=hs),labels=c("Construction","Copy / export","Read, root, score¹"))+
 labs(title="C   NJ candidate replay on frozen 10K distances",x="Wall (s)",y=NULL)
save_fig("FigS1",(s1a/s1b/s1c)+plot_layout(heights=c(1.2,1,1))+note("¹ Numbat has no tree-file read. Logged stages are from candidate replays, separate from the full-engine comparison."),180)

# Fig. S2：每个真实样本首对结果。克隆标签保留各自引擎的原始编号。
sg <- read_tab("segments"); sg[,sample:=sample_id(sample)]
sa <- ggplot(sg,aes(factor(round),sample,fill=jaccard))+geom_tile(colour="white")+geom_text(aes(label=paste0(exact_common," / ",official," / ",fixed)),colour="white",size=3)+
 scale_fill_gradient(low=light,high=navy,limits=c(0,1),guide="none")+labs(title="A   Consensus intervals",subtitle="Exact shared / Numbat / HaploSwift",x="Round",y=NULL)
cl <- read_tab("classes"); cl[,sample:=sample_id(sample)]
cl <- merge(CJ(sample=levels(cl$sample),round=1:2,official=c("normal","tumor"),fixed=c("normal","tumor")),cl,all.x=TRUE)
cl[is.na(N),N:=0];cl[,sample:=factor(as.character(sample),levels=labels)]
sb <- ggplot(cl,aes(fixed,official,fill=log10(N+1)))+geom_tile(colour="white")+
 geom_text(aes(label=N,colour=N>100),size=2.9)+scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
 scale_fill_gradient(low="#F0F4F5",high=hs,guide="none")+facet_grid(round~sample,labeller=label_value)+
 labs(title="B   Cell-class concordance",subtitle="Counts per class • rows of panels: rounds 1 and 2",x="HaploSwift",y="Numbat")
cc <- read_tab("clones"); cc[,sample:=sample_id(sample)]
sc <- ggplot(cc,aes(factor(clone_opt_hs),factor(clone_opt_off),size=cells))+
 geom_point(colour=navy,alpha=.82)+scale_size_area(max_size=5)+facet_wrap(vars(round,sample),ncol=3,scales="free")+
 labs(title="C   Overlap of clone memberships",x="HaploSwift clone ID",y="Numbat clone ID",size="Shared cells")+
 theme(axis.text.x=element_text(size=8,angle=35,hjust=1),axis.text.y=element_text(size=8))
save_fig("FigS2",(sa/sb/sc)+plot_layout(heights=c(.68,1,1.65)),202)

# Fig. S3：集合覆盖与概率 ECDF 并列；第二个面板保留逐事件似然取舍。
pl <- read_tab("event_placements")[pair==1 & round==1 & mode=="events" & event=="16b"]
z <- read_tab("16b_probability_difference")
mem <- data.table(group=factor(c("Numbat only","Shared","HaploSwift only"),levels=c("HaploSwift only","Shared","Numbat only")),
                  N=c(pl$official_only,pl$intersect,pl$fixed_only))
a1 <- ggplot(mem,aes(N,group,fill=group))+geom_col(width=.53)+geom_text(aes(label=format(N,big.mark=",")),hjust=-.12,size=3)+
 scale_fill_manual(values=c("Numbat only"=off,Shared=navy,"HaploSwift only"=hs),guide="none")+expand_limits(x=1900)+
 labs(title="A   16b deletion descendants",subtitle=sprintf("Melanoma 10K • Numbat %s • HaploSwift %s\nJaccard %.3f",format(pl$official,big.mark=","),format(pl$fixed,big.mark=","),pl$jaccard),x="Cells",y=NULL)
p95 <- quantile(z$abs_delta,.95)
a2 <- ggplot(z,aes(abs_delta))+stat_ecdf(colour=hs,linewidth=.7)+geom_vline(xintercept=p95,linetype=2,colour=off)+
 labs(title="Cell-level input evidence",subtitle=sprintf("HaploSwift-only cells (n = %s)\n95th percentile = %.5f",format(nrow(z),big.mark=","),p95),
      x="Absolute probability difference",y="Cumulative fraction")
ev <- read_tab("events")[pair==1 & round==1 & input=="official"]
ev[,fav:=ifelse(fixed_minus_official>0,"HaploSwift","Numbat")]
s3b <- ggplot(ev,aes(fixed_minus_official,reorder(seg,fixed_minus_official),colour=fav))+
 geom_vline(xintercept=0,colour=gray)+geom_segment(aes(x=0,xend=fixed_minus_official,yend=reorder(seg,fixed_minus_official)))+geom_point(size=2)+
 geom_text(data=ev[seg %in% c("16b","19b_del")],aes(label=sprintf("%+.2f",fixed_minus_official),hjust=ifelse(fixed_minus_official<0,1.1,-.1)),size=3)+
 scale_colour_manual(values=engines)+scale_x_continuous(limits=c(-4700,4400))+
 labs(title="B   Individual CNV events favour different trees",subtitle="Melanoma 10K • Round 1 • common Numbat input matrix",x="Log-likelihood difference (HaploSwift − Numbat)",y=NULL)
save_fig("FigS3",((a1|a2)/s3b)+plot_layout(heights=c(1,1.35)),145)

sel <- read_tab("selection")
cov <- read_tab("dna_coverage")
den <- data.table(group=factor(c("All DNA windows","Strict DNA majority","Three-way intersection"),levels=rev(c("All DNA windows","Strict DNA majority","Three-way intersection"))),n=c(cov$N_total,cov$N_DNA,cov$N_common))
s4a <- ggplot(den,aes(n,group))+geom_col(fill=navy,width=.55)+geom_text(aes(label=format(n,big.mark=",")),hjust=-.1,size=3)+
 expand_limits(x=33000)+labs(title="A   How many windows are evaluable?",x="Autosomal windows",y=NULL)
chr <- sel[field=="chr"];chr[,chrom:=factor(as.integer(group),1:22)]
s4b <- ggplot(chr,aes(chrom,included_rate*100))+geom_col(fill=hs)+scale_y_continuous(limits=c(0,100))+
 labs(title="B   Fraction of DNA-majority windows retained",x="Chromosome",y="Included (%)")
mix <- melt(sel[field=="dna" & group!="unresolved"],id.vars="group",measure.vars=c("dna_strict","common"))
mix[,pct:=value/sum(value)*100,by=variable]
s4c <- ggplot(mix,aes(group,pct,fill=variable))+geom_col(position="dodge",width=.7)+
 geom_text(aes(label=sprintf("%.1f%%",pct)),position=position_dodge(.7),vjust=-.3,size=3)+
 scale_fill_manual(values=c(dna_strict=navy,common=hs),labels=c("All DNA-majority windows","Three-way intersection"))+
 expand_limits(y=77)+labs(title="C   DNA class composition shifts after intersection",x=NULL,y="Windows (%)")
save_fig("FigS4",(s4a/s4b/s4c)+plot_layout(heights=c(.85,1,1)),160)

# Fig. 4：相同细胞顺序、区段坐标及总拷贝数映射，缺失单独编码。
h <- fread(cmd="gzip -dc source/heat_cells.tsv.gz")
matched_calls <- h[complete.cases(state_off,state_hs)]
fmt_count <- function(x) format(x,big.mark=",",trim=TRUE)
heat_subtitle <- sprintf("Round 2 • %s cells × %s joint-posterior segments\n%s differences in %s matched calls • same clone order for both engines",
                         fmt_count(uniqueN(h$cell_index)),uniqueN(h$segment),
                         sum(matched_calls$state_off!=matched_calls$state_hs),fmt_count(nrow(matched_calls)))
hp <- melt(h,id.vars=c("cell_index","segment"),variable.name="arm",value.name="state")
hp[,arm:=factor(arm,c("state_off","state_hs"),names(engines))]
states <- c(Gain="#AE4E36",Loss="#426E9E",Baseline="#F4F3EC")
hm <- ggplot(hp,aes(segment,cell_index,fill=state))+geom_raster()+facet_wrap(~arm)+
 scale_fill_manual(values=states,na.value="#B9B9B9")+scale_x_continuous(breaks=c(1,5,9,13,17))+
 labs(title="A   SNU601 cell-by-segment CNV profiles",subtitle=heat_subtitle,
      x=NULL,y="Cell index")+theme(panel.grid=element_blank(),legend.position="none")
hd <- matched_calls[,.(pct=100*mean(state_off!=state_hs)),by=segment]
hdp <- ggplot(hd,aes(segment,pct))+geom_col(fill=navy,width=.7)+scale_x_continuous(breaks=c(1,5,9,13,17))+
 labs(x="Segment index",y="Different (%)",subtitle="Matched calls • gain (red), loss (blue), baseline (ivory), unresolved (grey)")+
 theme(plot.margin=margin(0,7,2,7))
rel <- read_tab("endpoints")
graph <- read_tab("event_graph")[pair==1 & round==2]
stopifnot(setequal(graph[arm=="official",transition],graph[arm=="fixed",transition]))
downstream <- sort(sub("^19b -> ","",grep("^19b -> ",graph[arm=="official",transition],value=TRUE)))
b <- ggplot()+annotate("segment",x=.17,xend=.43,y=.60,yend=c(.84,.36),colour=navy)+
 annotate("point",x=c(.17,.43,.43),y=c(.60,.84,.36),colour=hs,size=2)+
 annotate("text",x=.01,y=.60,label="19b",hjust=0,size=2.9)+
 annotate("text",x=.46,y=c(.84,.36),label=downstream,hjust=0,size=2.7)+
 coord_cartesian(xlim=c(0,1.12),ylim=c(.12,1),expand=FALSE)+void()+
 labs(title="B   Melanoma 10K shared events",subtitle="Events 11/11, 8/8 • simplified relations 55/55, 28/28\nRound 2 topology • within-node order unresolved")
metric <- function(v,title,axis,fmt,maximum) {
 ggplot(rel,aes(factor(round),.data[[v]]))+geom_col(fill=navy,width=.5)+
 geom_text(aes(label=sprintf(fmt,.data[[v]])),vjust=-.4,size=2.9)+scale_y_continuous(limits=c(0,maximum),n.breaks=3)+
 labs(title=title,subtitle="Melanoma 10K",y=axis,x="Round")+theme(plot.title=element_text(size=9),plot.margin=margin(5,5,5,5))
}
c1 <- metric("ARI","C   Clone ARI","ARI","%.4f",1.22)
c2 <- metric("normalized_rf","Cell-tree RF","Normalized RF","%.4f",.62)
m <- read_tab("margins")[pair==1]
m[,matrix:=factor(input,c("official","fixed"),names(engines))]
d <- ggplot(m,aes(fixed_minus_official,matrix,fill=fixed_minus_official>0))+geom_vline(xintercept=0,colour=gray)+
 geom_col(width=.52)+geom_text(aes(label=sprintf("%+.1f",fixed_minus_official),hjust=ifelse(fixed_minus_official<0,1.05,-.05)),size=3)+
 facet_wrap(~round,ncol=1,labeller=label_both)+scale_fill_manual(values=c("FALSE"=off,"TRUE"=hs),guide="none")+
 scale_x_continuous(limits=c(-1150,500),breaks=c(-800,-400,0,400))+
 labs(title="D   Cross-scored final trees",subtitle="Melanoma 10K • common scorer within each input matrix",x="Log-likelihood (HaploSwift − Numbat)",y="Input matrix")
cn <- read_tab("dna_confusion")[engine=="official"]; cn[,pct:=100*windows/sum(windows),by=DNA]
e <- ggplot(cn,aes(RNA,DNA,fill=pct))+geom_tile(colour="white")+geom_text(aes(label=windows,colour=pct>60),size=3.4)+
 scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+scale_fill_gradient(low="#F1F5F4",high=hs,guide="none")+
 labs(title="E   SNU601 DNA comparison",subtitle="8,755 shared windows • identical RNA calls\nAgreement 75.41% • balanced accuracy 55.55%",x="RNA majority state",y="DNA majority state")
save_fig("Fig4",wrap_plots(hm,hdp,wrap_plots(b,c1,c2,widths=c(1.9,1,1)),d|e,ncol=1,heights=c(1.4,.65,.95,1.52)),222)

# Fig. 3：仅纳入两臂完成、各有第一及第二轮有效阶段记录的配对。
scaling_inputs <- file.path("source",c("scaling_arms.tsv","scaling_stages.tsv"))
file_sha <- function(path) digest::digest(file=path,algo="sha256")
input_hashes <- vapply(scaling_inputs,file_sha,"")
arms <- read_tab("scaling_arms"); stages <- read_tab("scaling_stages")
arm_fields <- c("wall_s","peak_pss_gib","cgroup_peak_gb")
stage_fields <- c("rooted_tree_tips","geno_cells","geno_events","distance_tips","joint_records",
                  "saved_nni_trees","expression_window_s","seed_window_s","seed_selection_to_normal_calls_s")
valid_values <- function(tab) all(is.finite(as.matrix(tab)) & as.matrix(tab)>=0)
valid_arms <- arms[,.(valid=.N==2L && setequal(method,c("official","fixed")) &&
                        all(complete %in% TRUE) && valid_values(.SD)),by=.(cells,pair),.SDcols=arm_fields]
valid_stages <- stages[,.(valid=.N==4L && setequal(paste(method,round),
                           c("official 1","official 2","fixed 1","fixed 2")) && valid_values(.SD)),
                        by=.(cells,pair),.SDcols=stage_fields]
accepted <- valid_arms[valid==TRUE,.(cells,pair)][valid_stages[valid==TRUE,.(cells,pair)],on=c("cells","pair"),nomatch=0]
pa <- arms[accepted,on=c("cells","pair"),nomatch=0]
pa[,arm:=method(method)]
st <- stages[accepted,on=c("cells","pair"),nomatch=0]
sizes <- c(2500,5000,7500,10000)
xa <- scale_x_continuous(breaks=sizes,labels=c("2.5K","5K","7.5K","10K"),limits=c(2200,10300))
work <- unique(st[,.(cells,method,round,rooted_tree_tips,geno_events)])
work[,cell_label:=factor(cells,sizes,c("2.5K","5K","7.5K","10K"))]
wa <- ggplot(work,aes(cell_label,interaction(method,round,sep=" · ")))+geom_tile(fill="#E0EFED",colour="white")+
 geom_text(aes(label=sprintf("%s / %s",rooted_tree_tips,geno_events)),size=2.8)+scale_x_discrete(drop=FALSE)+
 labs(title="A   Observed workload in nested Melanoma subsets",subtitle="Each tile shows rooted tips / input CNV events • blank positions have no observation",x=NULL,y="Engine · round")
curve <- function(field,title,label,divider=1) {
 p <- ggplot(pa,aes(cells,.data[[field]]/divider,colour=arm))+geom_point(size=2,alpha=.75)+xa+scale_colour_manual(values=engines)+
  labs(title=title,x="Cells in nested subset",y=label)
 if(uniqueN(pa$cells)>1) p <- p+stat_summary(aes(group=arm),fun=median,geom="line",linewidth=.65)
 p
}
wb <- curve("wall_s","B   Complete inference time","Wall (min)",60)
wc <- curve("peak_pss_gib","C   Peak process-tree memory","Peak PSS (GiB)")
tim <- merge(pa[,.(cells,pair,method,wall_s)],st[,.(seed=sum(seed_window_s),expr=sum(expression_window_s)),by=.(cells,pair,method)])
tim[, `:=`(seed=as.double(seed),expr=as.double(expr),other=wall_s-seed-expr)]
tm <- melt(tim,id.vars=c("cells","pair","method"),measure.vars=c("seed","expr","other"))
diff <- dcast(tm,cells+pair+variable~method,value.var="value");diff[,minutes:=(official-fixed)/60]
wd <- ggplot(diff,aes(factor(cells,levels=sizes),minutes,colour=variable,shape=factor(pair)))+
 geom_hline(yintercept=0,colour=gray)+geom_point(position=position_dodge(width=.48),size=2.3)+scale_x_discrete(drop=FALSE)+
 scale_colour_manual(values=c(seed=navy,expr=hs,other=off),labels=c(seed="Seed tree",expr="Per-cell CNV",other="Remaining wall"))+
 labs(title="D   Signed time savings by stage",subtitle="Positive values favour HaploSwift • remaining wall includes all unassigned time",x="Cells in nested subset",y="Numbat − HaploSwift (min)",shape="Pair")
expected <- data.table(cells=c(sizes[1:3],rep(10000,3)),pair=c(1L,1L,1L,1:3))
finished <- nrow(fsetdiff(expected,accepted))==0L
name <- if(finished) "Fig3" else "Fig3_provisional"
caption <- if(finished) "Measured subsets; the 10K point reuses the three formal pairs." else
  "INTERIM • Only pairs with two complete rounds and stage records are shown. The 10K point reuses the three formal pairs."
tmp <- tempfile(pattern=".scaling-",tmpdir=".")
save_fig(tmp,(wa/(wb|wc)/wd)+plot_layout(heights=c(.8,1.2,1.1))+note(caption),183)
stopifnot(identical(vapply(scaling_inputs,file_sha,""),input_hashes))
pdf <- paste0(name,".pdf")
stopifnot(file.rename(paste0(tmp,".pdf"),pdf))
unlink(setdiff(c("Fig3.pdf","Fig3_provisional.pdf"),pdf))
stamp <- paste0(tmp,".sha256")
writeLines(paste(c(input_hashes,file_sha(pdf)),c(scaling_inputs,pdf),sep="  "),stamp)
stopifnot(file.rename(stamp,"scaling-render.sha256"))
