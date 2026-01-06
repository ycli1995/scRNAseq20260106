library(TrustVDJ)

vdj = readRDS('vdj.rds')

names = c(paste0('KD', 1:9), 'HC', vdj@info$Virus)

cloneAbundance = function(vdj, names = NULL, plot = TRUE, save = TRUE, out.pref = NULL) {
    names = checkName(vdj, names)
    out.pref = as.character(out.pref %|||% paste(names, collapse = "-"))
    clonotype = do.call(rbind, lapply(names, function(n) {
        if (n %in% names(vdj@samples)) 
            if (have(vdj@samples[[n]]@clonotype@Cells)) 
                return(data.frame(Names = factor(n), ID = vdj@samples[[n]]@clonotype@ID, 
                  Freq = vdj@samples[[n]]@clonotype@Cells))
        if (n %in% names(vdj@groups)) 
            if (have(vdj@groups[[n]]@clonotype@Cells)) 
                return(data.frame(Names = factor(n), ID = vdj@groups[[n]]@clonotype@ID, 
                  Freq = vdj@groups[[n]]@clonotype@Cells))
    }))
    if (!nrow(clonotype) %||% 0) 
        stop("!!! No clonotype freq !!!")
    Abun = alakazam::estimateAbundance(clonotype, "ID", "Freq", 
        "Names", min_n = 0)@abundance
    Abun$Names = factor(Abun$Names, levels(clonotype$Names))
    if (save) {
        dir.create("cloneAbundance", FALSE)
        write.table(Abun, paste0("cloneAbundance/", out.pref, 
            ".cloneAbundance.txt"), sep = "\t", row.names = FALSE)
    }
    if (plot) {
    p = ggplot2::ggplot(Abun, ggplot2::aes(rank, p, group = Names, fill = Names)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = .2) +
      ggplot2::geom_line(ggplot2::aes(color = Names)) + 
      ggplot2::scale_x_log10() +
      ggplot2::labs(x = 'Rank (log)', y = 'Relative Abundance', title = 'Rank-abundance curve') +
      ggplot2::theme_bw() + 
      ggplot2::theme(panel.grid = ggplot2::element_blank(), text = ggplot2::element_text(size = 18, family = 'serif'), 
                     plot.title = ggplot2::element_text(hjust = .5))
    print(p)
    if (save) ggplot2::ggsave(paste0('cloneAbundance/', out.pref, '.cloneAbundance.pdf'), p, width = 7, height = 9)
    ggplot2::ggsave('../Fig1d.pdf', p, width = 7, height = 9)
    ggplot2::ggsave('../Fig1d.png', p, width = 7, height = 9)
  }
  Abun
}

abun = cloneAbundance(vdj, names)
