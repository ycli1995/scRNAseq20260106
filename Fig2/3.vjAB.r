setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_4/')
library(TrustVDJ)
library(ggplot2)

vdj = readRDS('0.data/vdj.rds')

dir.create('Part1/3.vjAB', F); setwd('Part1/3.vjAB')

KDab = TableVJab(vdj, names = vdj@info$KD, out.pref = 'KD')
HCab = TableVJab(vdj, names = vdj@info$HC, out.pref = 'HC')
KDab = KDab[KDab$TotalName > 2,]
HCab = HCab[HCab$TotalName > 2,]

KD_ab = KDab$VJab
HC_ab = HCab$VJab

venn   = VennDiagram::venn.diagram(list(KD = KD_ab, HC = HC_ab), 
                                   col             = scales::hue_pal()(2), 
                                   margin          = .05,
                                   fontfamily      = 'sans', 
                                   cat.fontfamily  = 'sans', 
                                   filename        = NULL,
                                   disable.logging = T)

pdf('1.KD-HC.venn.pdf', width = 8, height = 6)
grid::grid.draw(venn) ; dev.off()
pie  = Pie(KD_ab, HC_ab)
ggsave('1.KD-HC.uniquePie.pdf', pie, w = 4, h = 4)
pie  = Pie(HC_ab, KD_ab, fill = c('white', '#00BFC4'))
ggsave('1.HC-KD.uniquePie.pdf', pie, w = 4, h = 4)

KDs = setdiff(KD_ab, HC_ab)
writeLines(KDs, '1.KD.specific.xls')
KDi = intersect(KD_ab, HC_ab)
writeLines(KDi, '1.KD.share.xls')

VJab = rep(KDab$VJab, KDab$TotalCell)
Sankey(VJab, '2.KD.sankey.pdf')
VJab = rep(HCab$VJab, HCab$TotalCell)
Sankey(VJab, '2.HC.sankey.pdf')

