# Fig. 1 illustrates the verified computation. Fig. 4 summaries come from frozen tables.
library(grid)
family <- "Arial"
ink <- "#263746"; muted <- "#596C79"; line <- "#A5B3BC"; pale <- "#EDF1F3"
off <- "#7A8B99"; hs <- "#0E7C7B"
fix_mark <- "#8A5A23"; soft_teal <- "#DBEDE9"
gain <- "#C8524A"; loss <- "#4A7AB5"; baseline <- "#F0EDE5"; unresolved <- "#A0AFBD"
navy <- "#435767"; seed <- "#405A70"; cell <- "#D4A449"; handoff <- "#8977A8"; other <- "#DCE3E8"
mm <- function(x) unit(x,"mm")
txt <- function(x,y,label,size=8.2,col=ink,align="left",valign="center") {
  grid.text(label,mm(x),mm(y),just=c(align,valign),
            gp=gpar(fontfamily=family,fontsize=size,col=col,
                    fontface="plain",lineheight=1.02))
}
line_at <- function(x0,y0,x1,y1,col=line,lwd=.62,head=FALSE,lty=1) {
  grid.segments(mm(x0),mm(y0),mm(x1),mm(y1),
                gp=gpar(col=col,lwd=lwd,lty=lty),
                arrow=if(head) arrow(length=mm(1.25),type="closed") else NULL)
}
rect_at <- function(x,y,w,h,fill=NA,border=NA,lwd=.62) {
  grid.rect(mm(x),mm(y),mm(w),mm(h),gp=gpar(fill=fill,col=border,lwd=lwd))
}
dot <- function(x,y,r,fill,border=NA) {
  grid.circle(mm(x),mm(y),mm(r),gp=gpar(fill=fill,col=border,lwd=.55))
}
title_at <- function(letter,title,h) {
  grid.text(letter,mm(3.4),mm(h-5.5),just=c("left","bottom"),
            gp=gpar(fontfamily=family,fontface="bold",fontsize=14,col=ink))
  txt(10.5,h-5.5,title,9.6,valign="bottom")
}
# Retain the geometry and reading order and use generic labels for the illustrated objects.
wording <- function(draft,candidate,template) if(draft) template else candidate
in_panel <- function(y,w,h,draw,draft=FALSE,x=0) {
  pushViewport(viewport(x=mm(x),y=mm(y),width=mm(w),height=mm(h),just=c("left","bottom")))
  draw(draft)
  popViewport()
}
write_figure <- function(relative,w,h,draw,root=".",formats=c("pdf","svg")) {
  base <- file.path(root,relative)
  svg <- paste0(base,".svg")
  svglite::svglite(svg,w/25.4,h/25.4,bg="white",fix_text_size=FALSE)
  grid.newpage()
  draw()
  dev.off()
  s <- readLines(svg)
  s[2] <- sub("width='[^']+' height='[^']+'",sprintf("width='%gmm' height='%gmm'",w,h),s[2])
  writeLines(s,svg,useBytes=TRUE)
  export_figure(base,formats)
  if(!"svg" %in% formats) unlink(svg)
}
# The three output formats use the same SVG layout.
export_figure <- function(base,formats) {
  if(!any(c("pdf","png") %in% formats)) return(invisible(NULL))
  pdf <- paste0(base,".pdf")
  rsvg::rsvg_pdf(paste0(base,".svg"),pdf)
  if("png" %in% formats) {
    status <- system2("pdftoppm",c("-r","600","-png","-singlefile",shQuote(pdf),shQuote(base)))
    stopifnot(status==0)
  }
  if(!"pdf" %in% formats) unlink(pdf)
}

file_icon <- function(x,y,col=off) {
  grid.polygon(mm(x+c(0,2.7,3.7,3.7,0)),mm(y+c(2.2,2.2,1.1,-2.2,-2.2)),
               gp=gpar(fill="white",col=col,lwd=.72))
  line_at(x+.65,y+.55,x+2.85,y+.55,col)
  line_at(x+.65,y-.55,x+2.85,y-.55,col)
}
heat_icon <- function(x,y) {
  cols <- c(baseline,gain,loss,gain,baseline,baseline,loss,baseline,gain)
  rect_at(x+rep(0:2,3)*1.35,y+rep(1:-1,each=3)*1.35,1.2,1.2,cols)
}
tree_icon <- function(x,y,col=hs) {
  line_at(x,y,x+1.8,y,col)
  line_at(x+1.8,y-1.7,x+1.8,y+1.7,col)
  line_at(rep(x+1.8,2),y+c(-1.7,1.7),rep(x+4.6,2),y+c(-1.7,1.7),col)
}
matrix_icon <- function(x,y,colors) {
  rect_at(x+rep(0:2,3)*1.64,y+rep(1:-1,each=3)*1.50,1.46,1.34,colors)
}
nni_icon <- function(x,y) {
  inner <- x+c(-1.35,-1.35,1.35,1.35)
  tips <- x+c(-3.6,-3.6,3.6,3.6)
  levels <- y+c(-1.45,1.45,-1.45,1.45)
  line_at(inner,y,tips,levels,navy,.78)
  line_at(x-1.35,y,x+1.35,y,navy,.86)
  dot(tips,levels,.29,"white",navy)
}
flow_height <- 96
flow <- function(draft=FALSE) {
  title_at("a","Inputs and inherited inference workflow",flow_height)
  inputs <- c(37,93,149)
  rect_at(inputs,rep(80.3,3),47,6.1,"#F5F8FA",line,.55)
  # The three entry points take paired reads, an alignment with counts, or prepared inputs.
  rect_at(c(20.2,21.02,21.84,22.66),81.28,.54,.9,c(navy,off,navy,off))
  line_at(23.35,81.28,25.35,81.28,navy,.75)
  line_at(c(20.05,22.2,24.15),79.36,c(21.7,23.68,25.35),79.36,navy,.85)
  file_icon(71.7,80.3,navy)
  rect_at(c(76.7,77.52,78.34),c(79.83,80.17,80.52),.55,c(.92,1.6,2.3),c(off,navy,off))
  grid.polygon(mm(c(135,135,137.2,137.85,140.65,140.65)),
    mm(c(78.65,82.1,82.1,81.35,81.35,78.65)),
    gp=gpar(fill="white",col=navy,lwd=.72))
  line_at(136.15,79.84,139.48,79.84,navy,.57)
  txt(c(27.8,80.25,142.5),rep(80.3,3),
      c("10x sequencing reads","Aligned reads and counts","Prepared inputs"),8.55)

  # Alignment and quantification bring FASTQ input to the same state as BAM with counts and a cell list.
  rect_at(74.5,58.7,139,32.0,NA,"#C4D0D8",.55)
  txt(7.6,72,"Preparation",8)
  line_at(37,77.25,37,72.75,muted,head=TRUE)
  txt(37,70.95,"STARsolo",8.1,align="center")
  line_at(37,69.45,37,68.05,muted,head=TRUE)
  line_at(93,77.25,93,68.05,navy,.65,head=TRUE)
  rect_at(74.5,64.65,133,6.8,"#F5F8FA","#9BAFBB",.6)
  txt(74.5,66.35,"Aligned and quantified data",8.35,align="center")
  txt(74.5,63.05,"Aligned reads, expression counts and cell list",7.45,muted,align="center")

  # Pass expression evidence downstream and send the BAM and cell list to allele preparation.
  line_at(31.5,61.25,31.5,49.6,navy,.7,head=TRUE)
  line_at(60.3,61.25,60.3,58.5,navy,.64,head=TRUE)
  txt(60.3,56.15,"cellsnp-lite",7.45,hs,align="center")
  line_at(67.7,56.15,71.2,56.15,navy,.62)
  line_at(71.2,56.15,71.2,52,navy,.62)
  dot(71.2,56.15,.34,navy)
  line_at(71.2,56.15,73.4,56.15,navy,head=TRUE)
  rect_at(80.8,56.15,14.8,3.7,"#F0F4F7")
  txt(80.8,56.15,"Variant calls",7.15,navy,align="center")
  line_at(88.2,56.15,90.65,56.15,navy,head=TRUE)
  txt(91.45,56.15,"Format variants",7.15)
  line_at(109.8,56.15,112.1,56.15,navy,head=TRUE)
  txt(112.9,56.15,"Eagle2",7.15,hs)
  line_at(121.65,56.15,123.8,56.15,navy,head=TRUE)
  rect_at(133.5,56.15,19.4,3.7,"#F0F4F7")
  txt(133.5,56.15,"Phased variants",7.15,navy,align="center")
  line_at(133.5,54.3,133.5,52,navy)
  line_at(133.5,52,124.7,52,navy,head=TRUE)
  line_at(71.2,52,73.4,52,navy,head=TRUE)
  rect_at(86.9,52,27,3.7,"#F0F4F7")
  txt(86.9,52,"Allele and total depths",7.15,navy,align="center")
  line_at(100.4,52,102.45,52,navy,head=TRUE)
  txt(113.2,52,"Allele assembly",7.25,align="center")
  line_at(113.2,50.6,113.2,49.6,navy,head=TRUE)

  rect_at(31.5,46.5,47,6.2,"#F0F4F7","#9EAEBE",.55)
  matrix_icon(12.2,46.5,c("#ACC6CF",pale,off,off,"#ACC6CF",pale,pale,off,"#ACC6CF"))
  txt(32.4,46.5,"Expression counts\nand cell list",7.35,navy,align="center")
  rect_at(113.2,46.5,56,6.2,"#F0F4F7","#9EAEBE",.55)
  line_at(89.8,c(47.45,45.55),96,c(47.45,45.55),off,.6)
  dot(c(90.7,92.8,95.0),47.45,.4,navy)
  dot(c(90.7,92.8,95.0),45.55,.4,"white",navy)
  txt(98.1,46.5,"Phased allele counts",7.65,navy)
  line_at(c(31.5,113.2),43.4,c(31.5,113.2),40,navy,.68,head=TRUE)
  line_at(149,77.25,149,40,muted,.66,head=TRUE)

  rect_at(90,37.4,170,5.2,"#F5F8FA","#8FA5B3",.63)
  txt(90,37.4,"Prepared inference inputs",8.55,align="center")
  line_at(5,31.65,175,31.65,off,.6,lty=2)
  txt(24,29.55,"Inherited Numbat inference",8.3)
  txt(174.8,29.55,"Timed inference",7.5,muted,align="right")
  xx <- c(17.8,46.7,75.6,104.5,133.4,162.3)
  line_at(xx[1],34.8,xx[1],27.65,navy,.74,head=TRUE)

  # Node text colors distinguish optimizations and correctness fixes. The legend describes each mechanism.
  rect_at(xx,rep(21.85,6),25.6,11.6,"white","#A9BAC6",.58)
  line_at(xx[-6]+12.8,24,xx[-1]-12.8,24,navy,.63,head=TRUE)
  grid.lines(mm(xx[1]+c(-4,-1,-1,1.6,1.6,4)),mm(c(24.1,24.1,25.9,25.9,24.1,24.1)),
             gp=gpar(col=navy,lwd=.85))
  heat_icon(xx[2]-1.35,25.1)
  posterior <- c(.8,1.8,3.1,1.35,.65)
  rect_at(xx[3]+seq(-3,3,by=1.5),23.55+posterior/2,1.06,posterior,c(off,off,navy,off,off))
  line_at(xx[3]-3.8,23.55,xx[3]+3.8,23.55,navy,.5)
  tree_icon(xx[4]-2.3,25.1,navy)
  nni_icon(xx[5],25.1)
  line_at(xx[6]+c(-3.9,1.9),25.25,xx[6]+c(-1.25,4.05),25.25,navy,.64)
  dot(xx[6]+c(-3.9,-1.25,1.9,4.05),25.25,.47,navy)
  txt(xx,rep(19.85,6),c("Pseudobulk hidden\nMarkov model","Per-cell\ncopy number scoring","Joint posterior",
                        "Seed tree","Nearest-neighbor\ninterchange","Clone inference"),
      7.35,c(hs,hs,ink,hs,fix_mark,ink),align="center")
  line_at(xx[6],16.05,xx[6],14.3,navy,lty=2)
  line_at(xx[6],14.3,xx[1],14.3,navy,lty=2)
  line_at(xx[1],14.3,xx[1],16.05,navy,head=TRUE,lty=2)

  line_at(5,10.35,175,10.35,line,.48)
  line_at(c(5,175),10.35,c(5,175),11.6,line,.48)
  line_at(90,10.35,90,8.1,navy,.52,head=TRUE)
  rect_at(90,5.85,170,4.5,"#F5F8FA",line,.5)
  txt(7.5,5.85,"Outputs",7.8)
  rect_at(c(36.4,38,39.6,36.4,38,39.6),rep(c(6.45,5.25),each=3),
          1.47,.82,c(loss,baseline,gain,baseline,gain,baseline))
  txt(42.1,5.85,"Copy-number profiles",7.4)
  rect_at(c(69.8,72.35),5.85,1.03,1.03,c(navy,NA),navy,.52)
  txt(75.4,5.85,"Cell classes",7.4)
  dot(c(106.9,110.15),5.85,1.02,NA,navy)
  dot(c(106.55,107.23,109.8,110.48),c(6.12,5.59,6.12,5.59),.19,navy)
  txt(113.2,5.85,"Clones",7.4)
  line_at(139.15,5.85,140.5,5.85,navy)
  line_at(140.5,4.95,140.5,6.75,navy)
  line_at(140.5,c(4.95,6.75),142.35,c(4.95,6.75),navy)
  line_at(142.35,c(4.5,6.3),142.35,c(5.4,7.2),navy)
  line_at(142.35,c(4.5,5.4,6.3,7.2),144.25,c(4.5,5.4,6.3,7.2),navy)
  txt(146.7,5.85,"Cell trees",7.4)
}
gh_nodes <- function(k) {
  j <- matrix(0,k,k)
  i <- seq_len(k-1L)
  j[cbind(i,i+1L)] <- j[cbind(i+1L,i)] <- sqrt(i)
  sort(eigen(j,symmetric=TRUE,only.values=TRUE)$values)
}
numeric_mechanisms <- function(draft=FALSE) {
  title_at("b","Likelihood computation",56)
  txt(5,47.5,"Adaptive quadrature (AGH40)",8.5)
  # Select every third quadrature node to cover the center and tails.
  # Both rows use one horizontal scale. Adaptive nodes retain their relative positions.
  nodes <- gh_nodes(40)
  t <- nodes[seq.int(1L,40L,by=3L)]
  x_axis <- function(x) 38.5+2.72*x
  fx <- seq((6-38.5)/2.72,(71-38.5)/2.72,length.out=241)
  mode <- 4.4
  kappa <- 2.5
  z <- mode+t/sqrt(kappa)
  origin_x <- x_axis(0)
  mode_x <- x_axis(mode)
  grid.bezier(mm(c(origin_x,origin_x,mode_x,mode_x)),mm(c(32,28.3,30.1,24.2)),
              gp=gpar(col=hs,lwd=.85),arrow=arrow(length=mm(1.35),type="closed"))
  txt(origin_x,42.5,"Standard nodes",7.4,navy,align="center")
  txt(44.8,26.9,"Shift and scale",7.4,hs,align="right")
  line_at(6,37.2,71,37.2,off)
  line_at(origin_x,32.7,origin_x,40.5,off,.65,lty=2)
  dot(x_axis(t),37.2,.52,off)

  # The example curve and vertical lines show the function height at each node.
  f <- function(z) exp(-.5*kappa*(z-mode)^2)
  line_at(6,8,71,8,off)
  line_at(x_axis(z),8,x_axis(z),8+13*f(z),hs,.49)
  grid.lines(mm(x_axis(fx)),mm(8+13*f(fx)),gp=gpar(col=hs,lwd=1.06))
  line_at(mode_x,8,mode_x,23.2,navy,.64,lty=2)
  dot(x_axis(z),8,.49,hs)
  txt(mode_x+2.5,23.5,"Mode",7.4,navy)
  txt(mode_x,4,"Adapted nodes",7.4,hs,align="center")

  txt(81,47.5,"PLN integral reuse",8.5)
  xx <- seq(88,168,by=16)
  center <- mean(xx)
  unique_x <- center+c(-27,0,27)
  key <- c("A","B","A","C","B","C")
  keep <- unique(key)
  cc <- c(A="#EFF3F5",B="#DFE7EC",C="#CBD6DE")
  strip <- function(x,y,values,keys) {
    rect_at(x,y,13.5,5.8,unname(cc[keys]),"#B5C3CB",.48)
    txt(x,y,values,7.65,ink,align="center")
  }
  # Connect the arrows to the full result row with light end bars.
  row_guide <- function(x,y) {
    edge <- range(x)+c(-6.75,6.75)
    line_at(edge[1],y,edge[2],y,line,.45)
    line_at(edge,y,edge,y-.5,line,.45)
  }
  txt(81,42.5,"Gene-ordered keys",7.45,navy)
  strip(xx,37.2,key,key)
  row_guide(unique_x,28.05)
  line_at(center,33.5,center,28.05,hs,.85,head=TRUE)
  txt(center+3,30.8,"3 unique evaluations",7.45,hs)
  strip(unique_x,24.2,paste0("I(",keep,")"),keep)
  row_guide(xx,14.65)
  line_at(center,20.5,center,14.65,hs,.85,head=TRUE)
  txt(center+3,17.5,"Reuse results",7.45,hs)
  strip(xx,10.8,paste0("I(",key,")"),key)
  txt(center,4,"Original gene order",7.45,navy,align="center")
}
draw_matrix <- function(x,y,mat,w=5,h=4.2,highlight=-1,draft=FALSE) {
  for(j in seq_len(ncol(mat))) for(i in seq_len(nrow(mat))) {
    col <- if(j==highlight) soft_teal else if(mat[i,j]==0) "#F3F5F6" else "#DEE7EC"
    rect_at(x+(j-1)*w,y-(i-1)*h,w-.38,h-.34,col,"#B9C7CE",.45)
    if(!draft) txt(x+(j-1)*w,y-(i-1)*h,mat[i,j],8,ink,align="center")
  }
}
sparse_mechanism <- function(draft=FALSE) {
  title_at("c",wording(draft,"Sparse expression representation","Two representations of the same counts"),41)
  mat <- matrix(c(2,0,0,1,0,1,4,2,0,0,2,0),nrow=4)
  row_map <- c(3,1,4)
  cell <- 2
  cell_labels <- if(draft) c("A","B","C") else paste0("c",1:3)
  gene_labels <- if(draft) 1:4 else paste0("g",1:4)
  cell_colors <- c(muted,hs,muted)
  dense <- mat[row_map,,drop=FALSE]
  vector <- mat[row_map,cell,drop=FALSE]
  sparse_x <- c(13,21.4,29.8)
  engine_x <- 60.5

  txt(sparse_x[cell],29.95,"Sparse counts",8.5,align="center")
  draw_matrix(sparse_x[1],22,mat,8.4,4.6,cell,draft)
  rect_at(sparse_x[cell],15.1,8.2,18.3,NA,hs,.72)
  txt(sparse_x,25.95,cell_labels,8,cell_colors,align="center")
  txt(8.3,22-(0:3)*4.6,gene_labels,8,muted,align="right")
  txt(sparse_x[cell],3.8,paste0("Scoring rows: ",paste(row_map,collapse=", ")),8,align="center")

  # The top branch constructs a dense all-cell intermediate. The bottom uses the original matrix and mapping.
  line_at(34,15.1,41.5,15.1,navy)
  line_at(41.5,15.1,41.5,22,navy)
  line_at(41.5,22,93,22,navy,head=TRUE)
  txt(engine_x,30.45,wording(draft,"Numbat","Reference"),8.5,navy,align="center")
  txt(110.7,34.55,"Dense all-cell table",8,navy,align="center")
  draw_matrix(102.5,26.6,dense,8.2,4.6,cell,draft)
  txt(c(102.5,110.7,118.9),30.55,cell_labels,8,cell_colors,align="center")
  txt(97.4,26.6-(0:2)*4.6,gene_labels[row_map],8,muted,align="right")
  line_at(123.3,22,141.5,22,navy,head=TRUE)
  txt(125,24.5,wording(draft,"Extract c2","Extract one cell"),8,navy)

  line_at(41.5,15.1,41.5,2.1,hs)
  line_at(41.5,7.8,48,7.8,hs,head=TRUE)
  dot(41.5,15.1,.4,navy)
  txt(engine_x,16.75,wording(draft,"HaploSwift","Optimized"),8.5,hs,align="center")
  txt(engine_x,12.75,"Row map",8,hs,align="center")
  map_x <- engine_x+c(-8.2,0,8.2)
  rect_at(map_x,7.8,7.1,4.55,soft_teal,"#C5D6D3")
  if(!draft) txt(map_x,7.8,row_map,8,hs,align="center")
  line_at(73.2,7.8,92.5,7.8,hs,head=TRUE)
  line_at(41.5,2.1,106,2.1,hs)
  line_at(106,2.1,106,5.2,hs,head=TRUE)
  rect_at(106,7.8,26.5,5.2,"white",hs)
  txt(106,7.8,wording(draft,"Read c2","Read one cell"),8,hs,align="center")
  line_at(119.7,7.8,141.5,7.8,hs,head=TRUE)

  line_at(141.5,7.8,141.5,22,navy)
  dot(141.5,15.1,.4,navy)
  line_at(141.5,15.1,157.5,15.1,navy,head=TRUE)
  txt(163,27.65,"Same scoring input",8.5,ink,align="center")
  txt(163,23.55,cell_labels[cell],8,hs,align="center")
  draw_matrix(163,19.7,vector,8.2,4.6,1,draft)
}
# Draw four leaves per candidate with a common scale and line width.
nj_tree <- function(x,y,col) {
  join <- x+c(-3.1,3.1)
  tips <- rep(x+c(-9,9),each=2)
  levels <- rep(y+c(5,-5),2)
  line_at(join[1],y,join[2],y,col,.85)
  line_at(rep(join,each=2),y,tips,levels,col,.85)
  dot(tips,levels,.37,col)
}
upgma_tree <- function(x,y,col) {
  levels <- y+c(5,1.7,-1.7,-5)
  youngest <- mean(levels[3:4])
  middle <- mean(c(levels[2],youngest))
  root_y <- mean(c(levels[1],middle))
  nodes <- x+c(-9,-2.5,3)
  tip <- x+9
  line_at(nodes,c(middle,youngest,levels[4]),nodes,c(levels[1:2],levels[3]),col,.85)
  line_at(nodes[1:2],c(middle,youngest),nodes[2:3],c(middle,youngest),col,.85)
  line_at(nodes[c(1,2,3,3)],levels,tip,levels,col,.85)
  dot(tip,levels,.37,col)
  dot(nodes[1],root_y,.51,"white",col)
}
# Both icons use the same schematic distances for four leaves.
distance_glyph <- function(x,y,compact=FALSE) {
  distance <- as.matrix(dist(1:4))
  entries <- if(compact) lower.tri(distance) else matrix(TRUE,4,4)
  pos <- which(entries,arr.ind=TRUE)
  tones <- if(compact) c(NA,"#B8DAD8","#85BCB9","#539995") else
    c("#F5F8FA","#DFE7EC","#BCCAD4","#899EAD")
  xx <- x+1.58*(pos[,2]-mean(range(pos[,2])))
  yy <- y-1.58*(pos[,1]-mean(range(pos[,1])))
  rect_at(xx,yy,1.42,1.42,tones[distance[pos]+1L])
}
seed_mechanism <- function(draft=FALSE) {
  title_at("d","Seed-tree construction",51)
  arms <- c(43,136)
  center <- mean(arms)
  distance_glyph(center-13.6,42.4)
  txt(center+4.2,41.1,"Pairwise distances",8.3,align="center",valign="bottom")
  # Pass the same input to both engines. Each engine builds its own two candidates.
  line_at(center,39.9,center,37.6,muted)
  line_at(arms[1],37.6,arms[2],37.6,muted)
  line_at(center,6,center,35,"#D5DEE3",.46)
  for(i in 1:2) {
    x <- arms[i]
    nj_col <- c(navy,hs)[i]
    branches <- x+c(-21,21)
    branch_inputs <- branches
    if(i==2L) branch_inputs[1] <- branches[1]-14.2
    line_at(x,37.6,x,35.9,navy,head=TRUE)
    txt(x,33.7,c("Numbat","HaploSwift")[i],9.1,nj_col,align="center")
    line_at(x,31.5,x,30.3,navy)
    line_at(branch_inputs[1],30.3,branch_inputs[2],30.3,navy)
    line_at(branch_inputs,30.3,branch_inputs,28.7,c(nj_col,navy),head=TRUE)
    txt(branches[2],26.7,"UPGMA",7.55,navy,align="center")
    if(i==2L) {
      export_x <- branch_inputs[1]
      txt(export_x,26.2,"Compact export",7.55,hs,align="center")
      txt(branches[1],26.7,"DNJ",7.55,hs,align="center")
      distance_glyph(export_x,18.9,compact=TRUE)
      line_at(export_x+3.6,18.9,branches[1]-5.4,18.9,hs,.68,head=TRUE)
    } else {
      txt(branches[1],26.7,"ape::nj()",7.55,navy,align="center")
    }
    nj_tree(branches[1],18.9,nj_col)
    upgma_tree(branches[2],18.9,navy)
    line_at(branches,12.5,branches,8.4,navy)
    line_at(branches[1],8.4,branches[2],8.4,navy)
    line_at(x,8.4,x,6.2,navy,head=TRUE)
    txt(x,4.0,"Root, score and select seed",7.65,navy,align="center")
  }
}
panels <- list(a=flow,b=numeric_mechanisms,c=sparse_mechanism,d=seed_mechanism)
heights <- c(flow_height,56,41,51)
# The b and c viewports overlap by 1 mm within their margins to tighten panel spacing.
figure1_gaps <- c(0,-1,0,0)
figure1_height <- sum(heights)+sum(figure1_gaps)
draw_fig1 <- function(include_workflow=TRUE) {
  y <- figure1_height
  for(i in seq_along(panels)) {
    y <- y-heights[i]
    if(i!=1L || include_workflow) in_panel(y,180,heights[i],panels[[i]])
    y <- y-figure1_gaps[i]
  }
}
write_fig1 <- function(formats=c("pdf","svg","png")) {
  write_figure("Fig1",180,figure1_height,function() draw_fig1(include_workflow=FALSE),formats="svg")
  fig1 <- readLines("Fig1.svg")
  workflow <- readLines("fig1a_redrawn.svg",warn=FALSE)[-1L]
  workflow[1L] <- sub('width="180mm" height="96mm"',
    sprintf('x="0" y="0" width="%.8f" height="%.8f" preserveAspectRatio="none"',
            180*72/25.4,flow_height*72/25.4),workflow[1L],fixed=TRUE)
  writeLines(c(head(fig1,-1L),workflow,tail(fig1,1L)),"Fig1.svg",useBytes=TRUE)
  export_figure("Fig1",formats)
}
capture_grid <- function(w,h,draw) {
  scratch <- tempfile(fileext=".pdf")
  on.exit(unlink(scratch))
  grob <- grid.grabExpr(draw(),width=w/25.4,height=h/25.4,
                       device=function(width,height) grDevices::cairo_pdf(scratch,width=width,height=height))
  wrap_elements(full=grob)
}
