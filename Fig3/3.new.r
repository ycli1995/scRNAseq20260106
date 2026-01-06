setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_4')
library(TrustVDJ)
library(ggplot2)

vdj = readRDS('0.data/vdj.rds')

KDs = readLines('Part1/2.vjPair/TableVJpair/1.KD.specific.xls')
KDd = readLines('Part1/2.vjPair/TableVJpair/2.KD-HC.DeGene.xls')
KD  = c(KDs, KDd)

setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_7/Fig3')
dir.create('2.vjPairnew', F, T); setwd('2.vjPairnew')

Pie2 = function (x, y, fill = c("white", "#f8766d"), color = "grey")
{
    color = as.character(color %|||% NA)
    fill = as.character(fill %|||% c("white", "#f8766d"))
    p = data.frame(t = c("unique", "shared"), f = c(length(setdiff(x,
        y)), length(intersect(x, y))))
    p$p = p$f/sum(p$f)
    p = p[order(p$p), ]
    p$ymax = cumsum(p$p)
    p$ymin = c(0, p$ymax[-nrow(p)])
    ggplot2::ggplot(p, ggplot2::aes(fill = t, ymax = ymax, ymin = ymin,
        xmin = 2, xmax = 4)) + ggplot2::geom_rect(color = color) +
        ggplot2::geom_text(x = 3, y = 0, label = makePct(p$p[1]), family = 'serif',
            size = 10) + ggplot2::coord_polar("y", start = pi/2) +
        ggplot2::scale_fill_manual(values = fill) + ggplot2::theme_minimal() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(),
            axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
            legend.position = "none")
}

Circos2 = function (VJpair, col_grid = NULL, col_link = NULL)
{
    data = data.frame(do.call(rbind, strsplit(VJpair, "~")))
    name = unique(as.character(unlist(data)))
    lab  = c(names(sort(table(data$X1), decreasing = T)), names(sort(table(data$X2), decreasing = T)))
    col_grid = setNames(as.character(col_grid %|||% colorRampPalette(rev(TrustVDJ:::color20))(length(name))), name)
    mar = strwidth(name[which.max(nchar(name))], cex = 1.2, units = "inches") * 1.3/(7/2)
    circlize::circos.par(canvas.xlim = c(-1 - mar, 1 + mar),
        canvas.ylim = c(-1 - mar, 1 + mar), points.overflow.warning = FALSE)
    circlize::chordDiagram(data, annotationTrack = "grid", order = lab,
        grid.col = col_grid, link.sort = TRUE, col = col_link)
    circlize::circos.track(track.index = 1, bg.border = NA, panel.fun = function(x, y)
        circlize::circos.text(circlize::CELL_META$xcenter, family = 'serif',
        circlize::CELL_META$ylim[2] + .2, circlize::CELL_META$sector.index,
        facing = "clockwise", cex = .3 +  circlize::CELL_META$xcenter/6, adj = c(0, .5), niceFacing = TRUE))
    circlize::circos.clear()
}

Upset2 = function (x, title = NULL, side.bar.col = NULL, main.bar.col = 'black', 
    out = NULL, w = 10, h = 6) 
{
    title = as.character(title %|||% "")
    w = as.numeric(w %|||% 10)
    h = as.numeric(h %|||% 6)
    side.bar.col = as.character(side.bar.col %|||% colorRampPalette(TrustVDJ:::color20)(length(x)))
    main.bar.col = as.character(main.bar.col %|||% "gray")
    pdata = reshape2::dcast(do.call(rbind, lapply(seq(x), function(i) data.frame(Sample = names(x)[i], 
        Clono = x[[i]], In = 1))), Clono ~ Sample, value.var = "In", fill = 0)
    p = UpSetR::upset(pdata, sets = names(x), nintersects = NA, text.scale = 1.4,
        keep.order = TRUE, sets.bar.color = side.bar.col, main.bar.color = main.bar.col, 
        mainbar.y.label = paste("Shared", title, "\n"), 
        sets.x.label = sub(".", toupper(substr(title, 1, 1)), title))
    if (have(out)) {
        pdf(out, width = w, height = h, family = 'Times')
        print(p, newpage = FALSE)
        dev.off()
    }
    print(p, newpage = FALSE)
}

#for (type in c('TRA', 'TRB')) {
vir = TableVJpair(vdj, names = vdj@info$Virus, out.pref = 'Virus')
genes = c(list(KD = KD), setNames(lapply(vdj@info$Virus, function(n) 
    intersect(vir$VJ[vir[[n]] > 0], KD) ), vdj@info$Virus) )
genes = genes[!!sapply(genes, length)]
#  Upset2(genes, title = 'VJ pair', out = paste0('1.KD.', type, '.upset.pdf'), main.bar.col = if(type == 'TRA') 'red' else 'blue')
#  p = Pie2(genes$KD, unlist(genes[-1]))
#  ggsave(paste0('1.KD.', type, '.pie.pdf'), p, w = 4, h = 4)
  target = setdiff(genes$KD, unlist(genes[-1]))
#  writeLines(target, paste0('TableVJpair/1.KD.', type, '.specific.xls'))
#  writeLines(KD,     paste0('TableVJpair/1.KD.', type, '.select.xls'))
  pdf(paste0('../2.KD.circos.pdf'), w = 5, h = 5, family = 'Times') 
  Circos2(target) ; dev.off()
#}

file.remove('Rplots.pdf')

