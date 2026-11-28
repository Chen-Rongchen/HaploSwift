# Read frozen TSVs here and render with R, ggplot2 and patchwork from the Pixi lock.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
setDTthreads(1)
options(device=function(...) grDevices::cairo_pdf(tempfile(fileext=".pdf"),...))
read_tab <- function(n) fread(file.path("source",paste0(n,".tsv")),integer64="double")
fmt_count <- function(x) format(x,big.mark=",",trim=TRUE,scientific=FALSE)
fmt_signed_ticks <- function(x) sub("^-","−",fmt_count(x))
fmt_decimal <- function(x,digits) formatC(x,format="f",digits=digits,big.mark=",",decimal.mark=".")
font <- "Arial"
ink <- "#263746"; gray <- "#687784"; light <- "#E4E9ED"
off <- "#7A8B99"; hs <- "#0E7C7B"; navy <- "#435767"
pale <- "#F2F5F7"; blue_light <- "#CBD5DD"; neutral <- "#C4CCD2"
stage_cols <- c("Seed tree"="#405A70","Per-cell CNV"="#D4A449",Other="#DCE3E8")
engines <- c(Numbat=off,HaploSwift=hs)
engine_symbols <- c(Numbat=16,HaploSwift=17)
engine_lines <- c(Numbat="dashed",HaploSwift="solid")
states <- c(Gain="#C8524A",Loss="#4A7AB5",Baseline="#F0EDE5",Unresolved="#A0AFBD")
datasets <- c(TNBC1="#7C62A3",SNU601="#C38D48","Melanoma 10K"="#528B6F")
figure_width_mm <- 180
panel_head <- theme(plot.title.position="plot",plot.tag.position=c(0,1),
                    plot.tag.location="plot",
                    plot.tag=element_text(size=14,face="bold",hjust=0,vjust=1,colour=ink,
                                          margin=margin(t=-1.55,l=-.33)),
                    plot.title=element_text(size=9.6,colour=ink,
                                            margin=margin(t=1.6,b=3,l=19.87)))
samples <- c("TNBC1","SNU601","Melanoma_10K")
labels <- c("TNBC1","SNU601","Melanoma 10K")
sample_id <- function(x) factor(x,samples,labels)
method <- function(x) factor(x,c("official","fixed"),names(engines))
th <- theme_minimal(base_size=8,base_family=font)+
  theme(text=element_text(colour=ink,face="plain"),axis.text=element_text(colour=gray,size=7.7),
        axis.title=element_text(size=7.6),
        panel.grid.minor=element_blank(),
        panel.grid.major=element_line(colour=light,linewidth=.14),
        strip.text=element_text(size=7.7),legend.position="bottom",legend.text=element_text(size=8),
        legend.title=element_blank(),legend.key.size=grid::unit(3.4,"mm"),
        plot.margin=margin(4,5,4,5))+panel_head
theme_set(th)
update_geom_defaults("text",list(family=font,colour=ink))
figure_formats <- c("pdf","svg","png")
save_fig <- function(name,p,h) {
  write_figure(name,figure_width_mm,h,function() print(p,newpage=FALSE),formats=figure_formats)
}
note <- function(x) plot_annotation(caption=x,theme=theme(plot.caption=element_text(size=8,hjust=0,colour=gray)))
void <- function() theme_void(base_family=font)+
 theme(plot.margin=margin(4,6,4,6))+panel_head
precision <- read_tab("precision")
errors <- melt(precision,id.vars=c("j","phi","stratum","kronrod"),measure.vars=c("reference","agh40"),
               variable.name="backend",value.name="estimate")
errors[,error:=abs(estimate-kronrod)]
errors[,engine:=factor(ifelse(backend=="agh40","AGH40","Original"),c("Original","AGH40"))]
ink_error <- c(Original=off,AGH40=hs)

# Fig. 1 gives the methods overview. Fig. 3 reports numerical errors.
source("architecture.R")
source("mechanisms.R")
write_fig1(figure_formats)
write_figure("Fig1b",180,heights[2],panels$b,formats=figure_formats)
write_figure("Fig1c",180,heights[3],panels$c,formats=figure_formats)
write_figure("Fig1d",180,heights[4],panels$d,formats=figure_formats)
h <- fread(cmd="gzip -dc source/heat_cells.tsv.gz")

error_medians <- errors[,.(median_error=median(error)),by=engine]
# Use one baseline string for spacing around the multiplication sign. Superscripts share a height.
error_medians[, direct:=ifelse(engine=="Original",'"0.0321"^phantom("−6")','"3.88 × 10"^"−6"')]
error_medians[, lab_x:=median_error/.8]
error_ratio <- error_medians[engine=="Original",median_error]/error_medians[engine=="AGH40",median_error]
median_span <- range(error_medians$median_error)
effect_size <- 8.6
sci_ticks <- expression(10^"−9",10^"−6",10^"−3",10^"0")
ep <- ggplot(errors,aes(error,colour=engine,linetype=engine))+
 stat_ecdf(linewidth=.43)+
 scale_x_log10(breaks=10^c(-9,-6,-3,0),labels=sci_ticks)+
 geom_vline(data=error_medians,aes(xintercept=median_error,colour=engine),
            linetype=3,linewidth=.27,show.legend=FALSE)+
 geom_text(data=error_medians,aes(lab_x,.16,label=direct,colour=engine),
           inherit.aes=FALSE,hjust=0,size=2.65,parse=TRUE,show.legend=FALSE)+
 annotate("segment",x=median_span[1],xend=median_span[2],y=.5,yend=.5,colour=hs,
          linewidth=.34,arrow=arrow(length=mm(1.35),ends="both",type="open"))+
 annotate("text",x=sqrt(prod(median_span)),y=.55,
          label=sprintf("≈%s×",fmt_count(signif(error_ratio,2))),size=effect_size/.pt,colour=hs)+
 scale_colour_manual(values=ink_error)+
 scale_linetype_manual(values=c(Original="dashed",AGH40="solid"))+
 labs(tag="a",title="Fixed-state PLN error",
      x="Absolute log-likelihood error",y="Cumulative fraction")+
 theme(legend.position="bottom",legend.key.width=mm(6.5),plot.margin=margin(4,6,3,5))
# Fig. 2 shows raw technical replicates on the two median bars for each dataset.
r <- read_tab("runs")
r[, `:=`(arm=method(method),sample=sample_id(sample))]
med <- read_tab("medians")
med[,sample:=sample_id(sample)]
med <- med[match(labels,as.character(sample))]
axis_frame <- theme(panel.border=element_rect(fill=NA,colour="#82919D",linewidth=.28),
                    panel.grid.major.x=element_line(colour=light,linewidth=.22),
                    panel.grid.major.y=element_blank())
resource_labels <- c("Wall time (min)","Peak PSS (GiB)")
bar_offsets <- c(Numbat=.21,HaploSwift=-.045)
pair_centers <- 3:1+mean(bar_offsets)
resource_y_limits <- c(.53,3.56)
perf <- melt(r[,.(sample,arm,pair,wall_min,pss_gib)],id.vars=c("sample","arm","pair"),
             measure.vars=c("wall_min","pss_gib"),variable.factor=FALSE)
perf[,measure:=factor(variable,c("wall_min","pss_gib"),resource_labels)]
perf[,row:=4-as.integer(sample)+bar_offsets[as.character(arm)]]
perf[,point_row:=row+(pair-mean(pair))*.043,by=.(sample,arm,measure)]
bars <- perf[,.(value=median(value),largest=max(value),row=row[1]),by=.(sample,arm,measure)]
bars[,label_x:=largest+.022*max(largest),by=measure]
resource_effects <- list(sprintf("%.2f×",med$median_speedup),
                         sprintf("−%.1f%%",100*med$median_pss_reduction))
ranges <- perf[,.(lo=0,hi=1.26*max(value)),by=measure]
samples_for_plot <- read_tab("classes")[round==1,.(cells=sum(N)),by=sample]
y_labels <- sprintf("%s\n(%s cells, %d pairs)",labels,
                    format(samples_for_plot$cells[match(samples,samples_for_plot$sample)],big.mark=",",trim=TRUE),med$n_pairs)
resource_symbols <- c(Numbat=21,HaploSwift=24)
resource_key <- function(data,params,size) {
  symbol <- resource_symbols[match(data$fill,engines)]
  grobTree(ggplot2::draw_key_rect(data,params,size),
           pointsGrob(.5,.5,pch=symbol,size=mm(1.85),gp=gpar(col=ink,fill="white",lwd=.7)))
}
resources <- ggplot()+
 geom_blank(data=ranges,aes(hi,1))+geom_blank(data=ranges,aes(lo,1))+
 geom_col(data=bars,aes(value,row,fill=arm),orientation="y",width=.18,colour="#647783",linewidth=.18,
          key_glyph=resource_key)+
 geom_point(data=perf,aes(value,point_row,shape=arm),size=1.05,stroke=.24,fill="white",colour=ink,show.legend=FALSE)+
 geom_text(data=bars,aes(label_x,row,label=sprintf("%.1f",value)),hjust=0,size=2.64)+
 facet_grid(.~measure,scales="free_x")+
 scale_y_continuous(breaks=rev(pair_centers),labels=rev(y_labels),
                    limits=resource_y_limits,expand=expansion(mult=0))+
 scale_x_continuous(breaks=scales::breaks_pretty(n=3),expand=expansion(mult=c(0,0)))+
 scale_fill_manual(values=engines)+scale_shape_manual(values=resource_symbols)+
 labs(tag="a",title="Complete inference performance",x=NULL,y=NULL)+axis_frame+
 theme(legend.position="top",legend.box.spacing=mm(1.15),
       strip.background=element_blank(),strip.text=element_text(size=8.25),
       axis.text.y=element_text(size=7.6,colour=ink,lineheight=1.12),
       plot.margin=margin(8,10,5,10),panel.spacing.x=grid::unit(5.5,"mm"))

add_effect_column <- function(table,panel,labels,y,width,name) {
  effect <- textGrob(labels,x=unit(.5,"npc"),y=unit(y,"npc"),
                     gp=gpar(fontfamily=font,fontsize=effect_size,col=hs))
  table <- gtable::gtable_add_cols(table,mm(width),pos=panel$r)
  gtable::gtable_add_grob(table,effect,t=panel$t,b=panel$b,l=panel$r+1L,name=name)
}
draw_resource_comparison <- function(draft=FALSE) {
  comparison <- ggplotGrob(resources)
  panels <- comparison$layout[grepl("^panel-",comparison$layout$name),]
  panels <- panels[order(panels$l),]
  y <- scales::rescale(pair_centers,from=resource_y_limits)
  # Insert equal-width label columns from right to left to preserve the plot positions.
  for(i in rev(seq_len(nrow(panels)))) {
    comparison <- add_effect_column(comparison,panels[i,],resource_effects[[i]],y,13,
                                    paste0("resource-effect-",i))
  }
  grid.draw(comparison)
}
# Fig. S1 shows complete technical pairs followed by fixed-state errors by multiplier.
s1_error_ticks <- seq(-8,0,by=2)
s1_error_labels <- expression(10^"−8",10^"−6",10^"−4",10^"−2",10^"0")
s1c <- ggplot(errors,aes(factor(phi),error,fill=engine))+
 geom_vline(xintercept=seq(1.5,uniqueN(errors$phi)-.5,by=1),
            colour=light,linewidth=.16)+
 geom_boxplot(outlier.size=.53,linewidth=.27)+
 scale_y_log10(breaks=10^s1_error_ticks,labels=s1_error_labels,
               expand=expansion(mult=.04))+
 scale_fill_manual(values=ink_error,labels=c("Original evaluator","AGH40"))+
 labs(tag="c",title="Numerical error by copy-state multiplier",
      x="Copy-state multiplier (φ)",y="Absolute log-likelihood error")+
 axis_frame+theme(panel.grid.major.x=element_blank(),
                  panel.grid.major.y=element_line(colour=light,linewidth=.19),
                  legend.box.spacing=mm(1.1),plot.margin=margin(2,5,1,5))
pairs_plot <- function(field,tag,title,axis,x_scale,show_rows=TRUE) {
  p <- ggplot(r,aes(.data[[field]],-pair))+
    geom_line(aes(group=pair),colour="#A4B4BE",linewidth=.32)+
    geom_point(aes(colour=arm,shape=arm),size=1.38)+
    scale_colour_manual(values=engines)+scale_shape_manual(values=engine_symbols)+x_scale+
    facet_grid(sample~.,scales="free_y",space="free_y",switch="y")+
    scale_y_continuous(breaks=-sort(unique(r$pair)),labels=function(pos) paste("Pair",-pos),
                       expand=expansion(add=.28))+
    labs(tag=tag,title=title,x=axis,y=NULL)+
    theme(strip.text.y.left=element_text(angle=0,hjust=0,size=8,
                                        margin=margin(3.2,8.2,3.2,3.2)),
          strip.placement="outside",strip.background=element_blank(),panel.spacing.y=mm(6),
          axis.text.y=element_text(size=8),
          axis.text.x=element_text(margin=margin(t=4.1)),
          plot.title=element_text(margin=margin(t=1.6,b=8,l=19.87)),
          panel.grid.major.y=element_blank())
  if(!show_rows) p <- p+theme(strip.text.y.left=element_blank(),axis.text.y=element_blank(),
                              axis.ticks.y=element_blank(),axis.title.y=element_blank())
  p
}
s1p <- (pairs_plot("wall_min","a","Paired inference runtime","Runtime (min, log scale)",
                   scale_x_log10(breaks=c(5,10,20,50,100)))|
        pairs_plot("pss_gib","b","Paired peak PSS","Peak PSS (GiB)",
                   scale_x_continuous(breaks=c(15,20,30,40,50)),show_rows=FALSE))+
       plot_layout(guides="collect") & theme(legend.position="bottom",legend.box.spacing=mm(1.15),
                                            axis.title=element_text(size=8))
save_fig("FigS1",(s1p/free(s1c,side="l"))+plot_layout(heights=c(1.12,.87)),140)

# Fig. 3 distinguishes the timing boundaries of controlled replays and full inference.
wk <- read_tab("worker")[match(c("reference","reuse"),arm)]
fit <- read_tab("fit")
wc_replay <- data.table(setting=rep(c("No reuse","Reuse"),2),metric=rep(c("counts","seconds"),each=2),
                        value=c(fit$integrals_reference,fit$integrals_reuse,wk$wall_s))
wc_replay[metric=="counts",value:=value/1e6]
worker_labels <- c("Quadrature calls (×10⁶)","Worker time (s)")
worker_levels <- c("Reuse","No reuse")
wc_replay[,setting:=factor(setting,worker_levels)]
wc_replay[,display:=factor(metric,c("counts","seconds"),worker_labels)]
worker_effects <- c(sprintf("−%.1f%%",100*(1-fit$integrals_reuse/fit$integrals_reference)),
                    sprintf("%.2f×",wk$wall_s[1]/wk$wall_s[2]))
worker_limits <- data.table(display=factor(worker_labels,worker_labels),
                            value=c(575,1825),setting=factor("No reuse",worker_levels))
worker_block <- ggplot(wc_replay,aes(value,setting,fill=setting))+
  geom_blank(data=worker_limits,aes(value,setting),inherit.aes=FALSE)+
  geom_col(width=.48)+
  geom_text(aes(label=fmt_decimal(value,1)),hjust=-.08,size=2.5)+
  facet_grid(.~display,scales="free_x")+
  scale_y_discrete(limits=worker_levels)+
  scale_x_continuous(breaks=function(limits) if(limits[2]<1000) c(0,250,500) else c(0,800,1600),
                     labels=fmt_count,expand=expansion(mult=0))+
  scale_fill_manual(values=c("No reuse"=off,Reuse=hs),guide="none")+
  labs(tag="b",title="PLN integral reuse",x=NULL,y=NULL)+
  axis_frame+
  theme(strip.background=element_blank(),strip.clip="off",panel.spacing.x=mm(5),
        strip.text.x=element_text(size=7.15),
        axis.text.y.left=element_text(margin=margin(l=4.3,r=3.6)))
seed_times <- read_tab("seed")[order(round,match(engine,names(engines)))]
seed_stages <- c("construction","handoff","root_score")
seed_times[, total:=rowSums(.SD), .SDcols=seed_stages]
seed_times[, ratio:=total[engine=="Numbat"]/total[engine=="HaploSwift"],by=round]
seed_times[, row:=factor(sprintf("R%d %s",round,engine),levels=rev(sprintf("R%d %s",round,engine)))]
seed_times[, total_label:=fmt_decimal(total,1)]
seed <- melt(seed_times,id.vars="row",measure.vars=seed_stages,variable.name="component")
replay <- ggplot(seed,aes(value,row,fill=component))+
 geom_col(width=.54,position=position_stack(reverse=TRUE))+
 geom_text(data=seed_times,aes(total,row,label=total_label),inherit.aes=FALSE,hjust=-.12,size=2.6)+
 scale_y_discrete(expand=expansion(add=.5))+
 scale_x_continuous(breaks=c(0,400,800,1200),labels=fmt_count,expand=expansion(mult=c(0,.24)))+
 scale_fill_manual(values=c(construction="#405A70",handoff="#8977A8",root_score="#DCE3E8"),
                   labels=c("Construction","Copy / export","Read, root and score"))+
 labs(tag="c",title="NJ replay",x="Wall time (s)",y=NULL)+axis_frame
zoom_seed <- seed_times[engine=="HaploSwift"]
zoom_seed[, short:=factor(paste("Round",round),rev(paste("Round",round)))]
zoom <- melt(zoom_seed,id.vars="short",measure.vars=seed_stages,variable.name="component")
zoom_mark <- zoom_seed[,.(short,value=construction+handoff/2,label=sprintf("%.1f%%",100*handoff/total))]
zoom_total <- zoom_seed[,.(short,value=total,label=total_label)]
zoom_figure <- ggplot(zoom,aes(value,short,fill=component))+
 geom_col(width=.52,position=position_stack(reverse=TRUE))+
 geom_text(data=zoom_mark,aes(value,short,label=label),inherit.aes=FALSE,colour="white",size=effect_size/.pt)+
 geom_text(data=zoom_total,aes(value,short,label=label),inherit.aes=FALSE,hjust=-.12,size=2.5)+
 scale_y_discrete(expand=expansion(add=.5))+
 scale_x_continuous(breaks=c(0,20,40,60,80),limits=c(0,92),expand=expansion(mult=0))+
 scale_fill_manual(values=c(construction="#405A70",handoff="#8977A8",root_score="#DCE3E8"),
                   labels=c("Construction","Copy / export","Read, root and score"))+
 labs(title="HaploSwift runtime breakdown",x="Wall time (s)",y=NULL)+axis_frame+
 theme(plot.title=element_text(margin=margin(1.6,0,3,0)))
replays <- (replay|zoom_figure)+plot_layout(widths=c(1.18,1),guides="collect") &
          theme(legend.position="bottom")
# Share the three column centers and widths. Order each engine's original clone IDs numerically.
sg <- read_tab("segments"); sg[,sample:=sample_id(sample)]
cl <- read_tab("classes"); cl[,sample:=sample_id(sample)]
classes <- c("normal","tumor")
cl <- merge(CJ(sample=levels(cl$sample),round=1:2,official=classes,fixed=classes),cl,all.x=TRUE)
cl[is.na(N),N:=0];cl[,sample:=factor(as.character(sample),levels=labels)]
cc <- read_tab("clones"); cc[,sample:=sample_id(sample)]
s2_overlap <- read_tab("figs2_clone_overlap"); s2_overlap[,sample:=sample_id(sample)]
s2_centers <- c(49,100,151)
s2_width <- 43
s2_header <- 17.6
s2a_row_height <- s2_width/2.45
s2a_row_gap <- 3.4
s2b_row_gap <- 6.65
s2a_height <- s2_header+2*s2a_row_height+s2a_row_gap+6.7
s2b_height <- s2_header+2*s2_width+s2b_row_gap+10
label_widths <- function(labels) {
  vapply(labels,function(label) convertWidth(grobWidth(textGrob(label,
    gp=gpar(fontfamily=family,fontsize=8))),"mm",valueOnly=TRUE),0)
}
draw_s2_axes <- function(height,tops,row_height) {
  txt(mean(s2_centers),height-7.2,"HaploSwift",8.2,align="center")
  txt(s2_centers,height-12.2,labels,8.5,align="center")
  grid.text("Numbat",mm(4),mm(mean(tops)-row_height/2),rot=90,
            gp=gpar(fontfamily=family,fontsize=8.2,col=ink))
  txt(10.5,tops-row_height/2,c("R1","R2"),8.2)
}
draw_s2_classification <- function() {
  title_at("a","Cell classification agreement",s2a_height)
  row_height <- s2a_row_height
  tops <- s2a_height-s2_header-c(0,row_height+s2a_row_gap)
  fills <- c(Agreement="#DDE8EE",Disagreement="#F0C9C2","Zero cells"="#FFFFFF")
  draw_s2_axes(s2a_height,tops,row_height)
  for(j in seq_along(labels)) {
    xs <- s2_centers[j]+c(-1,1)*s2_width/4
    txt(xs,rep(tops[1]+2.4,2),c("Normal","Tumor"),8,muted,align="center")
    for(rnd in 1:2) {
      ys <- tops[rnd]-c(.25,.75)*row_height
      z <- cl[sample==labels[j] & round==rnd]
      category <- fifelse(z$N==0,"Zero cells",fifelse(z$official==z$fixed,"Agreement","Disagreement"))
      xx <- xs[match(z$fixed,classes)]
      yy <- ys[match(z$official,classes)]
      rect_at(xx,yy,s2_width/2,row_height/2,fills[category],"#CCCCCC",.48)
      txt(xx,yy,fmt_count(z$N),8.5,align="center")
      if(j==1) txt(s2_centers[1]-s2_width/2-1.8,ys,c("Normal","Tumor"),8,muted,align="right")
    }
  }
  widths <- label_widths(names(fills))+5.1
  start <- (180-sum(widths)-2*6)/2
  xs <- start+cumsum(c(0,head(widths,-1)+6))
  rect_at(xs+1.5,3.1,3,3,unname(fills),"#CCCCCC",.48)
  txt(xs+5.1,3.1,names(fills),8)
}
# Compute relative luminance in linear sRGB and choose the text color with higher contrast.
s2_luminance <- function(fill) {
  rgb <- grDevices::col2rgb(fill)/255
  linear <- ifelse(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)^2.4)
  colSums(linear*c(.2126,.7152,.0722))
}
draw_s2_overlap <- function() {
  title_at("b","Clone membership overlap",s2b_height)
  tops <- s2b_height-s2_header-c(0,s2_width+s2b_row_gap)
  draw_s2_axes(s2b_height,tops,s2_width)
  palette <- grDevices::colorRampPalette(c("#F3F6F7",navy))(101)
  ink_count <- "#263238"
  for(j in seq_along(labels)) {
    left <- s2_centers[j]-s2_width/2
    for(rnd in 1:2) {
      z <- s2_overlap[sample==labels[j] & round==rnd]
      ids_y <- sort(unique(z$clone_opt_off))
      ids_x <- sort(unique(z$clone_opt_hs))
      w <- s2_width/length(ids_x)
      h <- s2_width/length(ids_y)
      xs <- left+(seq_along(ids_x)-.5)*w
      ys <- tops[rnd]-(seq_along(ids_y)-.5)*h
      xx <- xs[match(z$clone_opt_hs,ids_x)]
      yy <- ys[match(z$clone_opt_off,ids_y)]
      fill <- palette[1+round(100*z$jaccard)]
      rect_at(xx,yy,w,h,fill,"#DCE4E8",.38)
      if(j!=1) {
        keep <- z$cells>0
        lum <- s2_luminance(fill[keep])
        col <- ifelse(1.05/(lum+.05)>(lum+.05)/(s2_luminance(ink_count)+.05),"#FFFFFF",ink_count)
        count_size <- if(length(ids_x)==6) ifelse(z$cells[keep]>=1000,6.8,7.5) else 8
        txt(xx[keep],yy[keep],fmt_count(z$cells[keep]),count_size,col,align="center")
      }
      tick_size <- if(length(ids_x)>12) 7 else 8
      tick_y <- tops[rnd]+2.5
      # Stagger TNBC1 round 2 labels and use short ticks to indicate cell centers.
      if(length(ids_x)>12) tick_y <- tick_y+1.9*((seq_along(xs)-1)%%2)
      line_at(xs,tops[rnd]+.35,xs,tops[rnd]+1.05,col="#82919D",lwd=.5)
      txt(xs,tick_y,ids_x,tick_size,muted,align="center")
      txt(left-1.6,ys,ids_y,tick_size,muted,align="right")
    }
  }
  key <- c("Jaccard similarity","Numbers: shared cells")
  key_width <- label_widths(key)
  ramp_width <- 42
  start <- (180-sum(key_width)-ramp_width-9)/2
  ramp_left <- start+key_width[1]+3
  step <- ramp_width/length(palette)
  xs <- ramp_left+(seq_along(palette)-.5)*step
  txt(start,6,key[1],8)
  rect_at(xs,6,step,2,palette)
  txt(ramp_left+c(0,.5,1)*ramp_width,2.7,c("0","0.5","1"),7.5,muted,align="center")
  txt(ramp_left+ramp_width+6,6,key[2],8)
}
sel <- read_tab("selection")
cov <- read_tab("dna_coverage")
dna_scopes <- c("All DNA windows","Strict-majority DNA windows","Jointly evaluable windows")
s4_counts <- c(cov$N_total,cov$N_DNA,cov$N_common)
s4_retention <- 100*cov$N_common/cov$N_DNA
s4_bar_left <- 61
s4_bar_width <- 96
s4_states <- c("Baseline","Gain","Loss")
s4_chromosomes <- sel[field=="chr"][order(as.integer(group))]
s4_composition <- sel[field=="dna"][match(tolower(s4_states),group)]

draw_dna_selection <- function(height) {
  title_at("a","DNA window selection",height)
  ys <- height-c(13,19.3,25.6)
  plot_x <- function(n) s4_bar_left+s4_bar_width*n/30000
  ticks <- seq(0,30000,10000)
  line_at(plot_x(ticks),9,plot_x(ticks),height-10,light,.68)
  line_at(s4_bar_left,9,s4_bar_left,height-10,line,.58)
  line_at(s4_bar_left,9,plot_x(30000),9,line,.58)
  width <- plot_x(s4_counts)-s4_bar_left
  rect_at(s4_bar_left+width/2,ys,width,5,navy)
  txt(s4_bar_left-2,ys,dna_scopes,8.2,align="right")
  labels <- fmt_count(s4_counts)
  labels[3] <- sprintf("%s (%.1f%% retained)",labels[3],s4_retention)
  label_x <- plot_x(s4_counts)+2
  label_width <- label_widths(labels[3])*8.2/8
  rect_at(label_x[3]+label_width/2,ys[3],label_width+1,3.8,"#FFFFFF")
  txt(label_x,ys,labels,8.2)
  txt(plot_x(ticks),6.25,fmt_count(ticks),8,muted,align="center")
  txt(plot_x(15000),2.25,"Autosomal windows",8.3,align="center")
}

draw_dna_retention <- function(height) {
  title_at("b","Retention by chromosome",height)
  left <- 16.5; right <- 175
  plot_y <- function(percent) 11+(height-22)*percent/100
  xs <- 19.3+seq(0,149,length.out=nrow(s4_chromosomes))
  ys <- plot_y(100*s4_chromosomes$included_rate)
  ticks <- seq(0,100,25)
  line_at(left,plot_y(ticks[-1]),right,plot_y(ticks[-1]),"#E6E6E6",.68)
  line_at(left,plot_y(0),left,plot_y(100)+.9,line,.67)
  line_at(left,plot_y(0),right,plot_y(0),line,.67)
  ref <- plot_y(s4_retention)
  line_at(left,ref,right,ref,"#929BA2",.84,lty=2)
  line_at(xs,plot_y(0),xs,ys,navy,.92)
  dot(xs,ys,.78,navy)
  txt(right,ref+2.45,sprintf("Overall: %.1f%%",s4_retention),8,muted,align="right")
  txt(left-1.9,plot_y(ticks),ticks,8,muted,align="right")
  txt(xs,8.35,s4_chromosomes$group,8,muted,align="center")
  txt(mean(c(left,right)),3.8,"Chromosome",8.3,align="center")
  grid.text("Windows retained (%)",mm(4.4),mm(plot_y(50)),rot=90,
            gp=gpar(fontfamily=family,fontsize=8.3,col=ink))
}

draw_dna_composition <- function(height) {
  title_at("c","DNA state composition",height)
  plot_x <- function(pct) s4_bar_left+s4_bar_width*pct/100
  ys <- height-c(14,23)
  counts <- s4_composition[,.(dna_strict,common)]
  for(i in 1:2) {
    pct <- 100*counts[[i]]/s4_counts[i+1]
    centers <- cumsum(pct)-pct/2
    y <- ys[i]
    rect_at(plot_x(centers),y,s4_bar_width*pct/100,7,states[s4_states],"white",.65)
    txt(s4_bar_left-2,y+1.7,dna_scopes[i+1],8.2,align="right")
    txt(s4_bar_left-2,y-2.2,sprintf("(n = %s)",fmt_count(s4_counts[i+1])),7.8,muted,align="right")
    inside <- pct>=7
    txt(plot_x(centers[inside]),y,sprintf("%.1f%%",pct[inside]),8.2,
        c(ink,"#FFFFFF","#FFFFFF")[inside],align="center")
    if(any(!inside)) {
      line_at(plot_x(100)+.25,y,plot_x(100)+3,y,line,.62)
      txt(plot_x(100)+3.9,y,sprintf("%.1f%%",pct[!inside]),8.2)
    }
  }
  ticks <- seq(0,100,25)
  line_at(plot_x(0),14.6,plot_x(100),14.6,line,.65)
  txt(plot_x(ticks),11.85,ticks,8,muted,align="center")
  txt(plot_x(50),7.8,"Windows (%)",8.3,align="center")
  widths <- label_widths(s4_states)+5.1
  start <- (180-sum(widths)-2*7)/2
  xs <- start+cumsum(c(0,head(widths,-1)+7))
  rect_at(xs+1.5,2.8,3,3,states[s4_states],"#CCCCCC",.48)
  txt(xs+5.1,2.8,s4_states,8)
}

s4_heights <- c(38,49,43)
s4_gaps <- c(.7,-1.3)
s4_bottom_pad <- 2
write_figure("FigS4",180,sum(s4_heights)+sum(s4_gaps)+s4_bottom_pad,function() {
  in_panel(s4_bottom_pad+sum(s4_heights[2:3])+sum(s4_gaps),180,s4_heights[1],function(draft) draw_dna_selection(s4_heights[1]))
  in_panel(s4_bottom_pad+s4_heights[3]+s4_gaps[2],180,s4_heights[2],function(draft) draw_dna_retention(s4_heights[2]))
  in_panel(s4_bottom_pad,180,s4_heights[3],function(draft) draw_dna_composition(s4_heights[3]))
},formats=figure_formats)

# Both Fig. 4 maps share SNU601 cell and segment indices. Clone strips show matching members.
matched_calls <- h[complete.cases(state_off,state_hs)]
discord <- matched_calls[state_off!=state_hs][order(cell_index,segment)][,marker:=.I]
clone_map <- read_tab("heat_clones")
clone_bands <- clone_map[,.(lo=min(cell_index)-.5,hi=max(cell_index)+.5,cells=.N),by=clone_off][order(lo)]
clone_cols <- setNames(c("#C8D0D5","#A7B3BA","#7F8C96","#435767"),clone_bands$clone_off)
n_seg <- uniqueN(h$segment)
n_cell <- uniqueN(h$cell_index)
segments <- read_tab("heat_segments")
chr_blocks <- segments[,.(lo=min(segment),hi=max(segment)),by=CHROM][order(lo)]
draw_snu601_profiles <- function() {
  title_at("b","SNU601 copy-number profiles (R2)",85)
  starts <- c(15,96)
  width <- 76
  center <- mean(c(starts[1],starts[2]+width))
  summary_x <- 10.5
  summary_y <- 74.1
  txt(summary_x,summary_y,sprintf("%.3f%% agreement (%d/%s discordant calls)",
      100*(1-nrow(discord)/nrow(matched_calls)),nrow(discord),fmt_count(nrow(matched_calls))),
      8.15,muted)

  names_states <- c("Gain","Loss","Baseline")
  sx <- c(102,122,142)
  rect_at(sx,rep(summary_y,3),2.65,2.65,states[names_states],"#CCCCCC",.43)
  txt(sx+2,summary_y,names_states,7.55,muted)
  low <- 11.3
  tall <- 54.8
  setorder(h,cell_index,segment)
  bounds <- head(chr_blocks$hi,-1L)
  multi_segment <- chr_blocks[lo<hi]
  for(i in 1:2) {
    start <- starts[i]
    colors <- states[h[[c("state_off","state_hs")[i]]]]
    image <- matrix(colors,nrow=n_cell,ncol=n_seg,byrow=TRUE)[n_cell:1,]
    grid.raster(as.raster(image),x=mm(start),y=mm(low),width=mm(width),height=mm(tall),
                just=c("left","bottom"),interpolate=FALSE)
    txt(start+width/2,69.3,c("Numbat","HaploSwift")[i],8.25,c(off,hs)[i],align="center")
    x_sep <- start+width*bounds/n_seg
    line_at(x_sep,low,x_sep,low+tall,"#B2BBC3",.47)
    x_marks <- start+width*(discord$segment-.5)/n_seg
    y_marks <- low+tall*(discord$cell_index-.5)/n_cell
    dot(x_marks,y_marks,1.28,"white",navy)
    txt(x_marks,y_marks,discord$marker,7.2,navy,align="center")
    line_at(start+width*(multi_segment$lo-1)/n_seg+.55,low-1.05,
            start+width*multi_segment$hi/n_seg-.55,low-1.05,muted,.52)
    txt(start+width*(chr_blocks$lo+chr_blocks$hi-1)/(2*n_seg),low-3,chr_blocks$CHROM,7.0,muted,align="center")
  }
  y_clone <- low+tall*((clone_bands$lo+clone_bands$hi)/2-.5)/n_cell
  rect_at(93.5,y_clone,3.0,tall*(clone_bands$hi-clone_bands$lo)/n_cell,clone_cols[as.character(clone_bands$clone_off)])
  txt(93.5,69.3,"Shared clones",7.1,muted,align="center")
  y_ticks <- c(1000,3000,5000)
  txt(13.3,low+tall*(y_ticks-.5)/n_cell,fmt_count(y_ticks),7.3,muted,align="right")
  grid.text("Cell index",mm(3.7),mm(low+tall/2),rot=90,gp=gpar(fontfamily=family,fontsize=7.45,col=muted))
  txt(center,low-6.7,"CNV segments by chromosome",7.6,muted,align="center")
}

ari_from_overlap <- function(counts) {
  total <- choose(sum(counts$cells),2)
  sum_pair <- sum(choose(counts$cells,2))
  by_off <- counts[,.(n=sum(cells)),by=clone_opt_off]
  by_hs <- counts[,.(n=sum(cells)),by=clone_opt_hs]
  a <- sum(choose(by_off$n,2)); b <- sum(choose(by_hs$n,2))
  expected <- a*b/total
  (sum_pair-expected)/((a+b)/2-expected)
}
ari <- cc[,.(ARI=ari_from_overlap(.SD)),by=.(sample,round)]
class_stats <- cl[,.(changed=sum(N[official!=fixed]),matched=sum(N)),by=.(sample,round)]
overview <- Reduce(function(x,y) merge(x,y,by=c("sample","round")),
                     list(sg[,.(sample,round,intervals=sprintf("%d/%d",exact_common,official))],
                          class_stats,ari))
setorder(overview,sample,round)
fmt_ari <- function(x) ifelse(abs(1-x)<1e-12,"1",sprintf("%.4f",x))
draw_summary_panel <- function() {
  title_at("a","Cross-dataset concordance",25)
  txt(156,20.8,"Numbat",7.6,off,align="right")
  txt(159,20.8,"vs.",7.6,muted,align="center")
  txt(175,20.8,"HaploSwift",7.6,hs,align="right")
  xx <- c(44,70,91,107,126,146,168)
  groups <- c(mean(xx[1:2]),mean(xx[3:4]),xx[5],mean(xx[6:7]))
  line_at(4,17.6,175,17.6,"#AFBFC9",lwd=.53)
  txt(5,15.3,"Dataset",8.0,ink)
  txt(groups,15.3,c("Matched consensus intervals","Discordant cells (n)","Matched cells","Clone ARI"),
      8.0,ink,align="center")
  txt(xx[c(1:4,6:7)],12.2,rep(c("R1","R2"),3),7.35,muted,align="center")
  line_at(4,10.5,175,10.5,"#AFBFC9",lwd=.53)
  for(i in seq_along(labels)) {
    z <- overview[sample==labels[i]]
    y <- c(8.75,5.55,2.35)[i]
    txt(5,y,labels[i],8.2)
    txt(xx,y,c(z$intervals,z$changed,fmt_count(z$matched[1]),fmt_ari(z$ARI)),8.2,align="center")
  }
  line_at(4,.6,175,.6,"#AFBFC9",lwd=.53)
}
rel <- read_tab("endpoints")[pair==1]
graph <- read_tab("event_graph")[pair==1]
graph_agreement <- graph[,.(matched=setequal(transition[arm=="official"],transition[arm=="fixed"])),by=round]
stopifnot(all(graph_agreement$matched))
graph <- graph[arm=="official"]
graph[,c("parent","child"):=tstrsplit(transition,"->",fixed=TRUE)]
graph[, `:=`(parent=trimws(parent),child=trimws(child))]
tree_layout <- function(edges) {
  nodes <- list()
  leaves <- 0L
  place <- function(node,depth) {
    children <- edges[parent==node,child]
    if (length(children)) {
      y <- mean(vapply(children,place,0,depth=depth+1))
    } else {
      leaves <<- leaves+1L
      y <- leaves
    }
    nodes[[length(nodes)+1L]] <<- data.table(node=node,depth=depth,row=y,internal=length(children)>0)
    y
  }
  place(edges[parent=="",child],0)
  rbindlist(nodes)[,.(node,depth,y=(leaves-row+.5)/leaves,internal)]
}
tree_nodes <- graph[,tree_layout(.SD),by=round]
tree_branches <- merge(graph[parent!="",.(round,parent,child)],tree_nodes[,.(round,parent=node,x=depth,y)],
                       by=c("round","parent"))
tree_branches <- merge(tree_branches,tree_nodes[,.(round,child=node,xend=depth,yend=y)],by=c("round","child"))
shared <- read_tab("event_ordering")[pair==1 & mode=="events",
  .(events=uniqueN(c(first,second)),matched=sum(official==fixed),total=.N),by=round][order(round)]

event_types <- unique(read_tab("events")[pair==1 & input=="official",.(round,seg,cnv_state)])
event_palette <- c(amp=gain,del=loss,loh="#B3833F",bdel="#6F589A")
draw_engine_join <- function(center,span) {
  ends <- center+c(-span,span)
  txt(ends,65.3,c("Numbat","HaploSwift"),8.25,c(off,hs),align="center")
  line_at(ends,63.4,ends,61.9,line,.72)
  line_at(ends[1],61.9,ends[2],61.9,line,.72)
  line_at(center,61.9,center,60.1,line,.72)
}
draw_tree_panel <- function(height) {
  title_at("c","Melanoma phylogenetic concordance",height)
  draw_engine_join(25,15)
  txt(25,57.8,"Shared simplified event trees",7.6,ink,align="center")
  key_x <- c(56,75,56,75)
  key_y <- c(65.3,65.3,60.2,60.2)
  dot(key_x,key_y,.72,event_palette)
  txt(key_x+1.9,key_y,c("Gain","Deletion","LOH","Biallelic deletion"),7.2,muted)
  track_width <- 20
  for(rnd in 1:2) {
    heading_y <- c(54,32)[rnd]
    heading <- textGrob(sprintf("R%d",rnd),mm(5),mm(heading_y),just="left",
                        gp=gpar(fontfamily=family,fontsize=8.5,fontface="bold",col="#000000"))
    grid.draw(heading)
    heading_width <- convertWidth(grobWidth(heading),"mm",valueOnly=TRUE)
    txt(5+heading_width+.8,heading_y,sprintf("(%d/%d shared events, %d/%d concordant relations)",
        shared$events[rnd],shared$events[rnd],shared$matched[rnd],shared$total[rnd]),8.5,muted)
    e <- tree_branches[round==rnd]
    nodes <- tree_nodes[round==rnd]
    tree_base <- c(32.5,11.5)[rnd]
    scale_y <- function(y) tree_base+17*y
    x_tree <- function(x) 9+23*x
    line_at(x_tree(e$x),scale_y(e$y),x_tree(e$x),scale_y(e$yend),navy,.73)
    line_at(x_tree(e$x),scale_y(e$yend),x_tree(e$xend),scale_y(e$yend),navy,.73)
    dot(x_tree(nodes$depth),scale_y(nodes$y),.58,navy)
    for(i in seq_len(nrow(nodes))) {
      id <- strsplit(nodes$node[i],",",fixed=TRUE)[[1]]
      tp <- event_types[round==rnd][match(id,seg),cnv_state]
      k <- seq_along(id)-1L
      node_x <- x_tree(nodes$depth[i])
      node_y <- scale_y(nodes$y[i])
      if (length(id)>1) {
        # Up to seven events share a node. Draw them on two rows and connect them to the same node.
        line_at(node_x+.65,node_y,node_x+2.1,node_y,navy,.56)
        grid.rect(mm(node_x+27.35),mm(node_y+.65),mm(50.5),mm(6.5),
                  gp=gpar(fill=NA,col="#A5B3BC",lwd=.54,lty=2))
      }
      x <- node_x+ifelse(length(id)>1,4.45,2.1)+(k%%4)*12
      y <- node_y+ifelse(length(id)>1,2.2,1.6)-(k%/%4)*3.4
      dot(x,y,.69,event_palette[tp])
      txt(x+1.45,y,id,7.3)
    }
    start <- c(29,65)[rnd]
    txt(start+15,12.2,sprintf("R%d",rnd),7.35,muted,align="center")
    vals <- c(rel$ARI[rnd],rel$normalized_rf[rnd])
    for(i in 1:2) {
      y <- c(7.7,2.8)[i]
      width <- track_width*vals[i]
      rect_at(start+track_width/2,y,track_width,2.2,"#E2E8EC")
      rect_at(start+width/2,y,width,2.2,navy)
      txt(start+track_width+2,y,sprintf("%.4f",vals[i]),7.65)
    }
  }
  line_at(5,14.3,98,14.3,"#AABBC5",lwd=.54)
  txt(5,12.2,"Pairwise metrics",7.35,muted)
  txt(5,7.7,"Clone ARI ↑",7.65,ink)
  txt(5,2.8,"Cell-tree RF ↓",7.65,ink)
}
cn <- read_tab("dna_confusion")[engine=="official"]
cn[, `:=`(pct=100*windows/sum(windows),den=sum(windows)),by=DNA]
cnv_levels <- c("baseline","gain","loss")
cnv_labels <- c("Baseline","Gain","Loss")
dna_metrics <- read_tab("dna_metrics")[engine=="official"]
draw_dna <- function(height) {
  title_at("d","SNU601 RNA–DNA concordance",height)
  palette <- grDevices::colorRampPalette(c("#F1F8F7",hs))(101)
  xs <- c(25.6,43.2,60.8)
  ys <- c(45.2,35.7,26.2)
  draw_engine_join(mean(xs),16)
  txt(mean(xs),58.4,"Identical RNA majority calls",7.65,muted,align="center")
  txt(xs,rep(52.1,3),cnv_labels,8.1,muted,align="center")
  grid.text("DNA reference",mm(1.8),mm(mean(ys)),rot=90,
            gp=gpar(fontfamily=family,fontsize=8.05,col=muted))
  for(i in 1:3) {
    z <- cn[DNA==cnv_levels[i]][match(cnv_levels,RNA)]
    txt(15.4,ys[i]+1.4,cnv_labels[i],8.05,muted,align="right")
    txt(15.4,ys[i]-1.8,sprintf("n = %s",fmt_count(z$den[1])),7.3,muted,align="right")
    rect_at(xs,rep(ys[i],3),17.25,9.2,palette[round(z$pct)+1L])
    fg <- ifelse(z$pct>65,"white",ink)
    txt(xs,rep(ys[i]+1.53,3),sprintf("%.1f%%",z$pct),7.85,fg,align="center")
    txt(xs,rep(ys[i]-1.61,3),fmt_count(z$windows),7.55,fg,align="center")
  }
  rect_at(xs,ys,16.4,8.35,NA,navy,.66)
  metric_x <- 10.5
  txt(metric_x,17.1,"Agreement",7.65,ink)
  txt(69.4,17.1,sprintf("%.2f%%",100*dna_metrics$agreement),8.8,ink,align="right")
  txt(metric_x,12.9,"Balanced accuracy",7.65,ink)
  txt(69.4,12.9,sprintf("%.2f%%",100*dna_metrics$balanced_accuracy),8.8,ink,align="right")
  txt(metric_x,8.65,"Within DNA class (%)",7.6,muted)
  bar_width <- .62
  bar_x <- metric_x+bar_width/2+seq(0,58.25,length.out=101)
  rect_at(bar_x,rep(5.5,101),bar_width,1.65,palette)
  txt(bar_x[c(1,51,101)],rep(2.45,3),c(0,50,100),7.2,muted,align="center")
}
draw_plot_at <- function(plot,x,y,w,h) {
  print(plot,newpage=FALSE,vp=viewport(x=mm(x),y=mm(y),width=mm(w),height=mm(h),
                                     just=c("left","bottom")))
}
s2_gap <- .4
write_figure("FigS2",180,s2a_height+s2b_height+s2_gap,function() {
  in_panel(s2b_height+s2_gap,180,s2a_height,function(draft) draw_s2_classification())
  in_panel(0,180,s2b_height,function(draft) draw_s2_overlap())
},formats=figure_formats)
write_figure("Fig4",180,187,function() {
  in_panel(161.5,180,25,function(draft) draw_summary_panel())
  in_panel(75.5,180,85,function(draft) draw_snu601_profiles())
  in_panel(1,102,76,function(draft) draw_tree_panel(76))
  in_panel(1,74,76,function(draft) draw_dna(76),x=106)
},formats=figure_formats)

# Fig. S3 proceeds from tree scores to event contributions, then to 16b descendants and probabilities.
tree_scores <- read_tab("margins")[pair==1][order(round,method(input))]
event_scores <- read_tab("events")[pair==1 & round==1 & input=="official"][order(-fixed_minus_official)]
descendants_16b <- read_tab("event_placements")[pair==1 & round==1 & mode=="events" & event=="16b"]
probability_differences <- read_tab("16b_probability_difference")$abs_delta
score_direction <- function(delta) ifelse(delta<0,off,hs)
signed_score <- function(delta,digits) paste0(ifelse(delta<0,"−","+"),fmt_decimal(abs(delta),digits))

draw_cross_scoring <- function(height) {
  title_at("a","Cross-scoring of final cell trees",height)
  txt(c(5,23),height-11.6,c("Round","Scoring input"),8,muted)
  plot_x <- function(v) 51+(v+1000)*122/1360
  delta <- tree_scores$fixed_minus_official
  ys <- height-c(17,22,27.4,32.4)
  breaks <- c(-800,-600,-400,-200,0,200)
  line_at(plot_x(breaks),13.5,plot_x(breaks),height-14.4,light,.7)
  line_at(5,mean(ys[2:3]),175,mean(ys[2:3]),light,.7)
  line_at(plot_x(0),13.5,plot_x(0),height-14.4,gray,.85)
  txt(5,c(mean(ys[1:2]),mean(ys[3:4])),c("R1","R2"),8.4)
  txt(23,ys,as.character(method(tree_scores$input)),8.3,ink)
  line_at(plot_x(0),ys,plot_x(delta),ys,score_direction(delta),1.02)
  dot(plot_x(delta),ys,.85,score_direction(delta))
  values <- signed_score(delta,1)
  widths <- label_widths(values)
  label_x <- plot_x(delta)+2*sign(delta)
  rect_at(label_x+sign(delta)*widths/2,ys,widths+1,4.2,"#FFFFFF")
  txt(label_x[1:2],ys[1:2],values[1:2],8,align="right")
  txt(label_x[3:4],ys[3:4],values[3:4],8)
  txt(plot_x(breaks),11.1,fmt_signed_ticks(breaks),8,muted,align="center")
  txt(112,7,"Δ log-likelihood",8.3,align="center")
  dot(c(43,96),2.65,.83,c(off,hs))
  txt(c(45,98),2.65,c("Favors Numbat tree","Favors HaploSwift tree"),8)
}

draw_event_scores <- function(height) {
  title_at("b","Event-wise score contributions",height)
  txt(10.5,height-11,"Round 1, Numbat scoring input",8,muted)
  plot_x <- function(v) 18+(v+4550)*68/9100
  delta <- event_scores$fixed_minus_official
  ys <- seq(height-17,16,length.out=nrow(event_scores))
  breaks <- c(-4000,-2000,0,2000,4000)
  line_at(plot_x(breaks),11.7,plot_x(breaks),height-15,light,.7)
  line_at(plot_x(0),11.7,plot_x(0),height-15,gray,.85)
  txt(16,ys,event_scores$seg,8,muted,align="right")
  line_at(plot_x(0),ys,plot_x(delta),ys,score_direction(delta),.95)
  dot(plot_x(delta),ys,.79,score_direction(delta))
  extremes <- match(c("16b","19b_del"),event_scores$seg)
  txt(plot_x(c(3050,-3000)),ys[extremes]+2.3,signed_score(delta[extremes],2),8,align="center")
  txt(plot_x(breaks),8.5,fmt_signed_ticks(breaks),8,muted,align="center")
  txt(plot_x(0),3.5,"Δ log-likelihood",8.3,align="center")
}

draw_16b <- function(height) {
  title_at("c","16b deletion descendants",height)
  txt(10.5,height-11,"Round 1",8,muted)
  center <- 51.15
  left <- center-30; right <- center+30
  event_overlap(descendants_16b,center,height-30.2)
  txt(10.5,44.4,"Input probability differences",9.6)
  txt(10.5,40,"HaploSwift-only descendants",8,muted)
  limit <- ceiling(max(probability_differences)*1000)/1000
  plot_x <- function(v) left+(right-left)*v/limit
  plot_y <- function(v) 11+25.5*v
  x_breaks <- c(0,.005,.010,.015)
  y_breaks <- c(0,.5,1)
  line_at(plot_x(x_breaks),plot_y(0),plot_x(x_breaks),plot_y(1),light,.65)
  line_at(left,plot_y(y_breaks),right,plot_y(y_breaks),light,.65)
  line_at(left,plot_y(0),left,plot_y(1),gray,.68)
  line_at(left,plot_y(0),right,plot_y(0),gray,.68)
  # Start at F(0) and draw jumps at the original observations over the nonnegative domain.
  distribution <- ecdf(probability_differences)
  jumps <- knots(distribution)
  jumps <- jumps[jumps>0]
  grid.lines(mm(c(left,rep(plot_x(jumps),each=2),right)),
             mm(rep(plot_y(distribution(c(0,jumps))),each=2)),gp=gpar(col=hs,lwd=1.15))
  p95 <- quantile(probability_differences,.95)
  line_at(plot_x(p95),plot_y(0),plot_x(p95),plot_y(1),gray,.85,lty=2)
  txt(plot_x(p95)+2.4,plot_y(c(.42,.29)),c("95th percentile",sprintf("%.5f",p95)),8)
  txt(plot_x(x_breaks),7.8,c("0",sprintf("%.3f",x_breaks[-1])),8,muted,align="center")
  txt(left-2.4,plot_y(y_breaks),c("0","0.5","1"),8,muted,align="right")
  grid.text("Cumulative fraction",mm(left-12.6),mm(plot_y(.5)),rot=90,
            gp=gpar(fontfamily=family,fontsize=8.3,col=ink))
  txt(center,3.5,"Absolute probability difference",8.3,align="center")
}

s3_lower_height <- 98
s3_top_height <- 49
s3_gap <- .5
write_figure("FigS3",180,s3_lower_height+s3_gap+s3_top_height,function() {
  in_panel(s3_lower_height+s3_gap,180,s3_top_height,function(draft) draw_cross_scoring(s3_top_height))
  in_panel(0,89,s3_lower_height,function(draft) draw_event_scores(s3_lower_height))
  in_panel(0,88,s3_lower_height,function(draft) draw_16b(s3_lower_height),x=92)
},formats=figure_formats)

# Include only pairs with valid stage records in both rounds of both arms.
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
curve <- function(field,tag,title,label,divider=1) {
 values <- pa[,.(cells,pair,arm,value=.SD[[1L]]/divider),.SDcols=field]
 repeated <- values[, .N, by=.(cells,arm)][N>1L]
 central <- values[,.(value=median(value)),by=.(cells,arm)]
 center <- dcast(central,cells~arm,value.var="value")
 raw <- values[repeated,on=.(cells,arm)]
 raw[,position:=cells+(pair-mean(pair))*110,by=.(cells,arm)]
 if(field=="wall_s") {
   center[,effect:=sprintf("%.2f×",Numbat/HaploSwift)]
 } else {
   center[,effect:=sprintf("−%.1f%%",100*(1-HaploSwift/Numbat))]
 }
 numbat_max <- max(center$Numbat)
 # Keep the axis limits fixed and center the effects above the Numbat medians.
 top <- max(values$value,numbat_max+.09*numbat_max)
 center[, `:=`(effect_x=cells,effect_y=Numbat+.05*numbat_max)]
 # Move two labels up and left to clear the dashed Numbat line.
 center[cells==if(field=="wall_s") 7500 else 5000,
        `:=`(effect_x=cells-250,effect_y=effect_y+.028*numbat_max)]
 ggplot(central,aes(cells,value,colour=arm))+
   geom_line(aes(linetype=arm),linewidth=.53)+
   geom_point(data=raw,aes(x=position,shape=arm),size=1.58,alpha=.48,show.legend=FALSE)+
   geom_point(aes(shape=arm),size=1.5)+
   geom_text(data=center,aes(effect_x,effect_y,label=effect),
             inherit.aes=FALSE,hjust=.5,vjust=0,size=2.7,colour=hs)+
   xa+scale_colour_manual(values=engines)+scale_shape_manual(values=engine_symbols)+
   scale_linetype_manual(values=engine_lines)+scale_y_continuous(limits=c(0,top),expand=expansion(mult=c(0,.055)))+
   labs(tag=tag,title=title,x="Number of cells",y=label)+axis_frame+
   theme(panel.grid.major.x=element_blank(),
         axis.title.y=element_text(margin=margin(r=2)))
}
wb <- curve("wall_s","b","Wall time across Melanoma subsets","Wall time (min)",60)
wmem <- curve("peak_pss_gib","c","Peak PSS across Melanoma subsets","Peak PSS (GiB)")
tim <- merge(pa[,.(cells,pair,method,wall_s)],st[,.(seed=sum(seed_window_s),expr=sum(expression_window_s)),by=.(cells,pair,method)])
tim[, `:=`(seed=as.double(seed),expr=as.double(expr),other=wall_s-seed-expr)]
tm <- melt(tim,id.vars=c("cells","pair","method"),measure.vars=c("seed","expr","other"))
diff <- dcast(tm,cells+pair+variable~method,value.var="value");diff[,minutes:=(official-fixed)/60]
locations <- data.table(cells=rep(sizes,c(1,1,1,3)),pair=c(1,1,1,1:3),x=c(1,2.2,3.4,4.65,5.25,5.85))
diff <- diff[locations,on=.(cells,pair),nomatch=0]
diff[,stage:=factor(variable,levels=c("other","expr","seed"),labels=c("Other","Per-cell CNV","Seed tree"))]
share <- diff[,.(positive_top=sum(pmax(minutes,0)),
                 proportion=100*sum(minutes[variable %in% c("seed","expr")])/sum(minutes)),by=.(cells,pair,x)]
# Place the 98.3% label for the first 10K pair between the bar and the 80-min gridline.
share[,label_y:=positive_top-fifelse(cells==10000L & pair==1L,1.5,0)]
repeat_bracket <- segmentsGrob(
  x0=unit(c(0,0,1),"npc"),x1=unit(c(1,0,1),"npc"),
  y0=mm(c(-6.0,-6.0,-6.0)),y1=mm(c(-6.0,-5.0,-5.0)),
  gp=gpar(col=gray,lwd=.56))
wd <- ggplot(diff,aes(x,minutes,fill=stage))+
 geom_hline(yintercept=0,colour=gray)+geom_col(width=.48)+
 geom_text(data=share,aes(x,label_y,label=sprintf("%.1f%%",proportion)),
           inherit.aes=FALSE,vjust=-.45,size=effect_size/.pt,colour=ink)+
 annotation_custom(repeat_bracket,xmin=4.49,xmax=6.01,ymin=-Inf,ymax=-Inf)+
 coord_cartesian(clip="off")+
 scale_x_continuous(breaks=locations$x,labels=c("2.5K","5K","7.5K","P1","P2\n\n10K","P3"))+
 scale_y_continuous(expand=expansion(mult=c(.04,.16)))+
 scale_fill_manual(values=stage_cols,breaks=names(stage_cols))+
 labs(tag="d",title="Time savings by stage",
      x="Melanoma subsets",
      y="Numbat − HaploSwift (min)")+
 theme(plot.tag=element_text(margin=margin(t=-1.55,l=4.67)),
       plot.title=element_text(margin=margin(t=1.6,b=3,l=24.87)))
expected <- data.table(cells=c(sizes[1:3],rep(10000,3)),pair=c(1L,1L,1L,1:3))
finished <- nrow(fsetdiff(expected,accepted))==0L

# The two figures that use scaling data share the validation and source-table hashes.
figure_names <- c("Fig2","Fig3")
accepted_names <- if(finished) figure_names else paste0(figure_names,"_provisional")
curves <- (wb|wmem)+plot_layout(guides="collect") &
          theme(legend.position="bottom",legend.box.spacing=mm(1.15))
fig2 <- function() {
  # Give absolute performance and scaling plots separate areas to retain their own y-axis widths.
  foot <- if(finished) 0 else 4
  in_panel(65.8,180,72.7,draw_resource_comparison)
  draw_plot_at(curves,0,foot-1.5,180,68.3-foot)
  if(!finished) txt(6,2,"Interim results from completed two-round pairs",7.6,gray)
}
fig3 <- function() {
  worker <- ggplotGrob(worker_block)
  panes <- worker$layout[grepl("^panel-",worker$layout$name),]
  panes <- panes[order(panes$l),]
  for(i in rev(seq_len(nrow(panes)))) {
    worker <- add_effect_column(worker,panes[i,],worker_effects[i],.5,11.5,
                               paste0("worker-effect-",i))
  }
  top <- (ep|wrap_elements(full=worker,clip=FALSE))+plot_layout(widths=c(.83,1))
  draw_plot_at(top,0,129,180,68)
  in_panel(68.5,180,63,function(draft) {
    middle <- patchworkGrob(replays)
    pane <- middle$layout[middle$layout$name=="panel-1",]
    effects <- zoom_seed[order(round),sprintf("%.1f×",ratio)]
    grid.draw(add_effect_column(middle,pane,effects,c(.75,.25),11,"replay-effect"))
  })
  foot <- if(finished) 0 else 4
  draw_plot_at(wd,0,foot,180,70-foot)
  if(!finished) txt(6,2,"Interim results from completed two-round pairs",7.6,gray)
}
temps <- vapply(figure_names,function(name) tempfile(pattern=paste0(".scaling-",name,"-"),tmpdir="."),"")
write_figure(temps[1],figure_width_mm,138.5,fig2,formats=figure_formats)
write_figure(temps[2],figure_width_mm,197,fig3,formats=figure_formats)
stopifnot(identical(vapply(scaling_inputs,file_sha,""),input_hashes))
figure_paths <- function(stems) as.vector(t(outer(stems,figure_formats,paste,sep=".")))
outputs <- figure_paths(accepted_names)
stopifnot(all(file.rename(figure_paths(temps),outputs)))
unlink(figure_paths(if(finished) paste0(figure_names,"_provisional") else figure_names))
stamp <- paste0(temps[1],".sha256")
writeLines(paste(c(input_hashes,vapply(outputs,file_sha,"")),c(scaling_inputs,outputs),sep="  "),stamp)
stopifnot(file.rename(stamp,"scaling-render.sha256"))
