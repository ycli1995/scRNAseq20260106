setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_4/')
library(TrustVDJ)
library(ggplot2)

Sankey2 = function (VJab, out = NULL) 
{
  suppressMessages(library(ggalluvial))
  df = setNames(data.frame(do.call(rbind, strsplit(VJab, "~"))), 
    c("Va", "Ja", "Vb", "Jb"))
  color = unlist(lapply(apply(df, 2, function(i) length(unique(i))), 
    function(i) colorRampPalette(RColorBrewer::brewer.pal(10, 
      "Spectral"))(i)))
  Freq = data.frame(sort(table(VJab), T))
  df$Freq = sapply(1:nrow(df), function(i) Freq$Freq[match(VJab[i], 
    Freq$VJab)])
  df = df[order(-df$Freq), ]
  p = ggplot2::ggplot(df, ggplot2::aes(axis1 = factor(Va, 
    unique(Va)), axis2 = factor(Ja, unique(Ja)), axis3 = factor(Vb, 
    unique(Vb)), axis4 = factor(Jb, unique(Jb)))) + ggalluvial::geom_alluvium(ggplot2::aes(fill = factor(Va, 
    unique(Va))), width = 0.3, knot.pos = 0.5, curve_type = "cubic") + 
    ggplot2::scale_fill_manual(values = rev(colorRampPalette(RColorBrewer::brewer.pal(10, 
      "Spectral"))(length(unique(df$Va))))) + ggalluvial::geom_stratum(width = 0.3, 
    fill = color, color = color) + ggplot2::geom_text(stat = "stratum", 
    ggplot2::aes(label = ggplot2::after_stat(stratum)), 
    check_overlap = T, family = 'serif') + ggplot2::theme_void() + ggplot2::theme(legend.position = "none", text = element_text(family = 'serif'))
  if (have(out))
    ggplot2::ggsave(as.character(out), p, w = 16, h = 12)
  print(p)
}


vdj = readRDS('0.data/vdj.rds')

dir.create('Part1new/3.vjAB', F); setwd('Part1new/3.vjAB')

KDab = TableVJab(vdj, names = vdj@info$KD, out.pref = 'KD')
HCab = TableVJab(vdj, names = vdj@info$HC, out.pref = 'HC')
KDab = KDab[KDab$TotalName > 2,]
HCab = HCab[HCab$TotalName > 2,]

KD_ab = KDab$VJab
HC_ab = HCab$VJab

KDs = setdiff(KD_ab, HC_ab)
writeLines(KDs, '1.KD.specific.xls')
KDi = intersect(KD_ab, HC_ab)
writeLines(KDi, '1.KD.share.xls')

VJab = rep(KDab$VJab, KDab$TotalCell)
Sankey2(VJab, 'Fig2e.pdf') 

