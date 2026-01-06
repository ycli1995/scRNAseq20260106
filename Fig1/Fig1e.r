rm(list = ls())
library(TrustVDJ); library(ggplot2)
vdj   = readRDS('vdj.rds')
names = c(paste0('KD', 1:9), 'HC', vdj@info$Virus)

shanno = function(vdj, names = NULL, plot = TRUE, colors = NULL, save = TRUE, 
  out.pref = NULL) {
  names = checkName(vdj, names)
  colors = as.character(colors %|||% TrustVDJ:::color20)
  out.pref = paste(names, collapse = "-")
  shanno = do.call(rbind, lapply(names, function(n) {
    if (n %in% names(vdj@samples)) {
      cells = vdj@samples[[n]]@clonotype@Cells
      if (have(cells)) {
        props = cells/sum(cells, na.rm = TRUE)
        return(data.frame(Names = factor(n), Shanno = sum(-props * 
          log2(props), na.rm = TRUE)))
      }
    }
    if (n %in% names(vdj@groups)) {
      cells = vdj@groups[[n]]@clonotype@Cells
      if (have(cells)) {
        props = cells/sum(cells, na.rm = TRUE)
        return(data.frame(Names = factor(n), Shanno = sum(-props * 
          log2(props), na.rm = TRUE)))
      }
    }
  }))
  if (save) {
    dir.create("cloneShanno", FALSE)
    write.table(shanno, paste0("cloneShanno/", out.pref, 
      ".cloneShannon.txt"), sep = "\t", quote = FALSE)
  }
  if (plot) {
    p = ggplot2::ggplot(shanno, ggplot2::aes(Names, Shanno, 
      fill = Names)) + ggplot2::geom_bar(stat = "identity", 
      position = "stack", width = 0.8) + ggplot2::labs(x = "", 
      y = "Shannon enteopy") + ggplot2::scale_fill_manual(values = colorRampPalette(TrustVDJ:::color20)(length(levels(shanno$Names)))) + 
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0.01, 
        0.05))) + ggplot2::theme_classic() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, 
      vjust = 1, hjust = 1), plot.title = ggplot2::element_text(hjust = 0.5), text = ggplot2::element_text(size = 14, family = 'serif'))
    if (save) 
      ggplot2::ggsave(paste0("cloneShanno/", out.pref, 
        ".cloneShannon.pdf"), p, width = 7, height = 5)
    ggplot2::ggsave('Fig1e.pdf', p, width = 7, height = 5)
    ggplot2::ggsave('Fig1e.png', p, width = 7, height = 5)
  }
  shanno
}

shanno(vdj, names = names)

