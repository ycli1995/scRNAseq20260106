setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_4')
library(TrustVDJ)
library(ggplot2)

vdj = readRDS('0.data/vdj.rds')

KDs = readLines('Part1/2.vjPair/TableVJpair/1.KD.specific.xls')
KDd = readLines('Part1/2.vjPair/TableVJpair/2.KD-HC.DeGene.xls')
KD  = c(KDs, KDd)

setwd('/kfs/Bio/Project/GHI22030322/GHI22030322_sup_7/Fig3')
dir.create('Part2/2.vjPair', F, T); setwd('Part2/2.vjPair')

vir = TableVJpair(vdj, names = vdj@info$Virus, out.pref = 'Virus')
genes = c(list(KD = KD), setNames(lapply(vdj@info$Virus, function(n) 
  vir$VJ[vir[[n]] > 0] ), vdj@info$Virus) )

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

Upset2(genes, 'VJ pair', out = '1.KD.upset.pdf')

p = Pie2(genes$KD, unlist(genes[-1]))
ggsave('1.KD.pie.pdf', p, w = 4, h = 4)

target = setdiff(genes$KD, unlist(genes[-1]))
writeLines(target, 'TableVJpair/1.KD.specific.xls')
writeLines(KD,     'TableVJpair/1.KD.select.xls')

pdf('2.KD.circos.pdf', w = 5, h = 5, family = 'Times') 
Circos(target) ; dev.off()

file.remove('Rplots.pdf')
