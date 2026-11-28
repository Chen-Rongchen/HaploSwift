# Draw the area-proportional set diagram for Fig. S3c using elements from architecture.R.
overlap_area <- function(d, r, s) {
  a <- (d^2+r^2-s^2)/(2*d*r)
  b <- (d^2+s^2-r^2)/(2*d*s)
  r^2*acos(a)+s^2*acos(b)-sqrt((-d+r+s)*(d+r-s)*(d-r+s)*(d+r+s))/2
}
event_overlap <- function(pl,center_x,center_y) {
  s <- 14.34
  r <- s*sqrt(pl$official/pl$fixed)
  target <- pi*s^2*pl$intersect/pl$fixed
  d <- uniroot(function(x) overlap_area(x,r,s)-target,c(abs(r-s)+1e-7,r+s-1e-7))$root
  x <- center_x-(d+s-r)/2
  grid.circle(mm(c(x,x+d)), mm(center_y), r=mm(c(r,s)),
              gp=gpar(fill=grDevices::adjustcolor(c(off,hs),alpha.f=.61),col=c(off,hs),lwd=.65))
  overlap_center <- x+mean(c(max(-r,d-s),min(r,d+s)))
  txt(overlap_center,center_y+2,"Shared",8,"#0F1A1F",align="center")
  txt(overlap_center,center_y-2.3,fmt_count(pl$intersect),10,"#0F1A1F",align="center")
  txt(4,center_y+10.8,"Numbat only",8,muted)
  txt(4,center_y+7,fmt_count(pl$official_only),9.4)
  # Place each leader at the circle cross-section that falls within the corresponding exclusive region.
  left_tip <- x+mean(c(-sqrt(r^2-4^2),d-sqrt(s^2-4^2)))
  line_at(4,center_y+4.6,22.6,center_y+4.6,off)
  line_at(22.6,center_y+4.6,left_tip,center_y+4,off)
  txt(84.5,center_y+10.8,"HaploSwift only",8,muted,align="right")
  txt(84.5,center_y+7,fmt_count(pl$fixed_only),9.4,align="right")
  right_tip <- x+mean(c(sqrt(r^2-3^2),d+sqrt(s^2-3^2)))
  line_at(74.8,center_y+4.6,84.5,center_y+4.6,hs)
  line_at(right_tip,center_y-3,74.8,center_y+4.6,hs)
  txt(center_x,center_y-s-4,sprintf("Jaccard similarity = %.3f",pl$jaccard),8,align="center")
}
