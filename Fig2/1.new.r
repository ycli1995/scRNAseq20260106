setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_4')

library(TrustVDJ)
suppressMessages(library(ggplot2))
suppressMessages(library(ggheatmap))

vdj = readRDS('0.data/vdj.rds')

dir.create('Part1new/1.eachVDJ', F, T); setwd('Part1new/1.eachVDJ')

KD_gene = TableVDJ(vdj, names = vdj@info$KD, out.pref = 'KD')
HC_gene = TableVDJ(vdj, names = vdj@info$HC, out.pref = 'HC')
KD_gene = KD_gene$Gene[KD_gene$TotalName > 2]
HC_gene = HC_gene$Gene[HC_gene$TotalName > 2]
venn = VennDiagram::venn.diagram(list(KD = KD_gene, HC = HC_gene), col = scales::hue_pal()(2), margin = 0.05,
                                 fontfamily = 'serif', cat.fontfamily = 'serif', filename = NULL, disable.logging = T)
pdf('1.KD-HC.venn.pdf', width = 8, height = 6)
grid::grid.draw(venn) ; dev.off()
pie  = Pie(KD_gene, HC_gene) + theme(text = element_text(family = 'serif'))
ggsave('1.KD-HC.uniquePie.pdf', pie, w = 4, h = 4)
pie  = Pie(HC_gene, KD_gene, fill = c('white', '#00BFC4')) + theme(text = element_text(family = 'serif'))
ggsave('1.HC-KD.uniquePie.pdf', pie, w = 4, h = 4)

# save #
KDs = setdiff(KD_gene, HC_gene)
writeLines(KDs, '1.KD.specific.xls')
KDi = intersect(KD_gene, HC_gene)
writeLines(KDi, '1.KD.share.xls')

share  = KDi
DeGene = c()
# V - TRA TRB #
for (chain in c('TRA', 'TRB')) {
  iP = which(vdj@groups$KD@consensus@Chain == chain & vdj@groups$KD@consensus@Vgene %in% share)
  iH = which(vdj@groups$HC@consensus@Chain == chain & vdj@groups$HC@consensus@Vgene %in% share)
  vP = setNames(aggregate(vdj@groups$KD@consensus@Cells[iP], list(
         vdj@groups$KD@consensus@Vgene[iP]), function(i) sum(i, na.rm = T) ), c('gene', 'freq'))
  vH = setNames(aggregate(vdj@groups$HC@consensus@Cells[iH], list(
         vdj@groups$HC@consensus@Vgene[iH]), function(i) sum(i, na.rm = T) ), c('gene', 'freq'))
  PH = setNames(cbind(vP, vH[-1]), c(paste0(chain, 'V'), 'KD', 'HC'))
  PH = PH[order(-PH$KD), ]
  PH = cbind(PH, Fisher(PH$KD, PH$HC))
  PH$Type = factor(ifelse(PH$Pval < .05, ifelse(PH$Log2Fc > 0, 'Up', 'Down'), 'Not'), 
                 c('Up', 'Down', 'Not') )
  rm(iP, iH, vP, vH)
  # volcano
  write.table(PH, paste0('2.KD-HC.', chain, 'V.fisher.txt'), sep = '\t', row.names = F)
  lim = max(abs(PH$Log2Fc))
  p = ggplot(PH, aes(Log2Fc, -log10(Pval))) + geom_point(aes(color = Type)) + 
      geom_hline(yintercept = -log10(.05), lty = 2, color = 'grey') + geom_vline(xintercept = 0, lty = 2, color = 'grey') +
      labs(x = 'Fold Change (log2)', y = expression(-log[10](Pvalue)), title = paste0(chain, 'V')) +
      scale_color_manual(values = c(if('Up' %in% PH$Type) 'red', if('Down' %in% PH$Type) 'blue', 'black')) +
#      xlim(-1, 1) + ylim(0, 10) + theme_bw() + 
      xlim(-lim, lim) + theme_bw() +
      theme(panel.grid = element_blank(), plot.title = element_text(hjust = .5), text = element_text(family = 'serif'))
  suppressWarnings(ggsave(paste0('2.KD-HC.', chain, 'V.volcano.pdf'), p, w = 6, h = 5))
  # heatmap
  PH$Sig    = ifelse(PH$Type == 'Not', 'Not', 'Sig')
  PH        = PH[intersect(order(-PH$Log2Fc), which(PH$Sig == 'Sig')),]
  col_func  = colorRampPalette(rev(RColorBrewer::brewer.pal(n = 7, name = "RdYlBu") ))(100)
  heatData  = setNames(PH[grep('proportion', names(PH))], c('KD', 'HC'))
  rownames(heatData) = PH[[paste0(chain, 'V')]]
  p1 = ggheatmap(heatData, levels_rows = rev(rownames(heatData)), levels_cols = colnames(heatData),
                 legendName = 'Proportion', text_position_rows = 'left', border = 'lightgrey', color = col_func) + 
       theme(legend.position = 'left', legend.justification = c(0, .05), legend.title = element_text(angle = 90, hjust = .5), 
             text = element_text(size = 13, family = 'serif')) + guides(fill = guide_colorbar(title.position = 'left'))
#  PH$Sig = ifelse(PH$Type == 'Not', 'Not', 'Sig')
  colnames(PH)[1] = 'Gene'
  PH$Gene = factor(PH$Gene, rev(unique(PH$Gene)))
  p2 = ggplot(PH,  aes(Odds, Gene)) + geom_vline(xintercept = 1, lty = 2) + 
       geom_errorbar(aes(xmin = ConfMin, xmax = ConfMax), width = .3, color = 'grey') + 
       geom_point(aes(color = Sig), size = 4) + 
       scale_color_manual(values = c(if('Sig' %in% PH$Sig) 'red', 'grey'), 
                          labels = c(if('Sig' %in% PH$Sig) 'P < 0.05', 'P > 0.05')) +
       labs(y = '', x = '') +
       theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.x = element_line(), 
             panel.grid = element_blank(), panel.background = element_blank(), text = element_text(size = 13, family = 'serif'),
             legend.key = element_rect(fill = 'white'), legend.title = element_blank(), legend.position = 'right', 
             legend.justification = c(1, 1))
  p = p1 + p2
  ggsave(paste0('2.KD-HC.', chain, 'V-heatFisher.pdf'), p, width = 7, height = 9)
#  DeGene = c(DeGene, PH[PH$Sig == 'Sig', 1])
  DeGene = c( DeGene, rev(levels(PH$Gene))[1:min(5, length(levels(PH$Gene)))] )
}

# J - TRA TRB #
for (chain in c('TRA', 'TRB')) {
  iP = which(vdj@groups$KD@consensus@Chain == chain & vdj@groups$KD@consensus@Jgene %in% share)
  iH = which(vdj@groups$HC@consensus@Chain == chain & vdj@groups$HC@consensus@Jgene %in% share)
  vP = setNames(aggregate(vdj@groups$KD@consensus@Cells[iP], list(
    vdj@groups$KD@consensus@Jgene[iP]), function(i) sum(i, na.rm = T) ), c('gene', 'freq'))
  vH = setNames(aggregate(vdj@groups$HC@consensus@Cells[iH], list(
    vdj@groups$HC@consensus@Jgene[iH]), function(i) sum(i, na.rm = T) ), c('gene', 'freq'))
  PH = setNames(cbind(vP, vH[-1]), c(paste0(chain, 'J'), 'KD', 'HC'))
  PH = PH[order(-PH$KD), ]
  PH = cbind(PH, Fisher(PH$KD, PH$HC))
  PH$Type = factor(ifelse(PH$Pval < .05, ifelse(PH$Log2Fc > 0, 'Up', 'Down'), 'Not'),
                   c('Up', 'Down', 'Not') )
  rm(iP, iH, vP, vH)
  # volcano
  write.table(PH, paste0('2.KD-HC.', chain, 'J.fisher.txt'), sep = '\t', row.names = F)
  lim = max(abs(PH$Log2Fc))
  p = ggplot(PH, aes(Log2Fc, -log10(Pval))) + geom_point(aes(color = Type)) +
    geom_hline(yintercept = -log10(.05), lty = 2, color = 'grey') + geom_vline(xintercept = 0, lty = 2, color = 'grey') +
    labs(x = 'Fold Change (log2)', y = expression(-log[10](Pvalue)), title = paste0(chain, 'J')) +
    scale_color_manual(values = c(if('Up' %in% PH$Type) 'red', if('Down' %in% PH$Type) 'blue', 'black')) +
#    xlim(-1, 1) + ylim(0, 10) + theme_bw() +
    xlim(-lim, lim) + theme_bw() +
    theme(panel.grid = element_blank(), plot.title = element_text(hjust = .5), text = element_text(family = 'serif'))
  suppressWarnings(ggsave(paste0('2.KD-HC.', chain, 'J.volcano.pdf'), p, w = 6, h = 5))
  # heatmap
  PH$Sig    = ifelse(PH$Type == 'Not', 'Not', 'Sig')
  PH        = PH[intersect(order(-PH$Log2Fc), which(PH$Sig == 'Sig')),]
  col_func  = colorRampPalette(rev(RColorBrewer::brewer.pal(n = 7, name = "RdYlBu") ))(100)
  heatData  = setNames(PH[grep('proportion', names(PH))], c('KD', 'HC'))
  rownames(heatData) = PH[[paste0(chain, 'J')]]
  p1 = ggheatmap(heatData, levels_rows = rev(rownames(heatData)), levels_cols = colnames(heatData),
                 legendName = 'Proportion', text_position_rows = 'left', border = 'lightgrey', color = col_func) +
    theme(legend.position = 'left', legend.justification = c(0, .05), legend.title = element_text(angle = 90, hjust = .5),
          text = element_text(size = 13, family = 'serif')) + guides(fill = guide_colorbar(title.position = 'left'))
#  PH$Sig = ifelse(PH$Type == 'Not', 'Not', 'Sig')
  colnames(PH)[1] = 'Gene'
  PH$Gene = factor(PH$Gene, rev(unique(PH$Gene)))
  p2 = ggplot(PH,  aes(Odds, Gene)) + geom_vline(xintercept = 1, lty = 2) +
    geom_errorbar(aes(xmin = ConfMin, xmax = ConfMax), width = .3, color = 'grey') +
    geom_point(aes(color = Sig), size = 4) +
    scale_color_manual(values = c(if('Sig' %in% PH$Sig) 'red', 'grey'),
                       labels = c(if('Sig' %in% PH$Sig) 'P < 0.05', 'P > 0.05')) +
    labs(y = '', x = '') +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.x = element_line(),
          panel.grid = element_blank(), panel.background = element_blank(), text = element_text(size = 13, family = 'serif'),
          legend.key = element_rect(fill = 'white'), legend.title = element_blank(), legend.position = 'right',
          legend.justification = c(1, 1))
  p = p1 + p2
  ggsave(paste0('2.KD-HC.', chain, 'J-heatFisher.pdf'), p, width = 7, height = 9)
#  DeGene = c(DeGene, PH[PH$Sig == 'Sig', 1])
  DeGene = c( DeGene, rev(levels(PH$Gene))[1:min(5, length(levels(PH$Gene)))] )
}
# save DeGene #
writeLines(DeGene, '2.KD-HC.DeGene.xls')

# heatmap in each sample #
suppressMessages(library(ComplexHeatmap))
samples   = c(vdj@info$KD, vdj@info$HC)
PH_gene   = TableVDJ(vdj, names = samples)
#DEGs      = PH_gene[match(DeGene, PH_gene$Gene), seq(length(samples)+1)]
DEGs      = PH_gene[match(c(KDs, DeGene), PH_gene$Gene), seq(length(samples)+1)]
DEGs      = DEGs[-(1:2),]
#heatData  = t(apply(sweep(DEGs[-1], 2, colSums(DEGs[-1]), FUN = '/'), 1, scale))
heatData  = as.matrix(sweep(DEGs[-1], 2, colSums(DEGs[-1]), FUN = '/'))
# add *
for (i in 2:ncol(DEGs)) {
  sample = names(DEGs)[i]
  consen = unlist(strsplit(vdj@samples[[sample]]@clonotype@ConsenID[
    vdj@samples[[sample]]@clonotype@Cells >= 2], ';;;'))
  idx    = which(vdj@samples[[sample]]@consensus@ID %in% consen)
  vjClon = c(vdj@samples[[sample]]@consensus@Vgene[idx], vdj@samples[[sample]]@consensus@Jgene[idx])
  add    = which(DEGs$Gene %in% vjClon)
  if (length(add)) DEGs[add,i] = paste0(DEGs[add,i], '*')
}
#
#col_func  = circlize::colorRamp2(c(-2,0,2), c('#116dac', 'white', '#b81e34'))
col_func  = circlize::colorRamp2(c(0, median(heatData), max(heatData)), c('#116dac', 'white', '#b81e34'))
top_annot = HeatmapAnnotation(df  = data.frame(Group = sub('.$', '', samples)),
                              col = list(Group = c(KD = '#b81e34', HC = '#116dac')),
                              gap = unit(1, 'mm'),
                              show_legend          = F, 
                              show_annotation_name = F )
p = Heatmap(heatData, 
            col                   = col_func, 
            rect_gp               = gpar(col = 'grey', lwd = 1),
            cluster_rows          = F, 
            cluster_columns       = F,
            top_annotation        = top_annot, 
            row_names_side        = 'right', 
            column_names_rot      = 0,
            column_labels         = samples, 
            row_labels            = DEGs$Gene,
            column_names_side     = 'top', 
            column_names_centered = T,
            heatmap_legend_param  = list(title = '', direction = 'horizontal'),
            cell_fun              = function(i, j, x, y, width, height, fill) 
              grid.text(DEGs[-1][j, i], x, y, gp = gpar(fontsize = 10)) )
pdf('3.DeGene.Heatmap.Samples.pdf', width = 12, height = 12)
draw(p, heatmap_legend_side = 'bottom')
dev.off()

system('sh ~/sh/Convert.sh')

