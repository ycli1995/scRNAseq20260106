#!/Bio/Bin/pipeline/GD_trustVDJ/dev/Rsc4

library(TrustVDJ)
library(ggplot2)
library(dplyr)
library(ggrepel)

vdj = readRDS('vdj.rds')

names = c("KD", 'HC', vdj@info$Virus)

abun = clonotypeAbundance(vdj, names, save = T, plot = F)
saveRDS(abun, file = "abun.rds")

#old_levels = levels(abun$Names)
#new_levels = c("KD", setdiff(old_levels, paste0("KD", 1:9)))
#abun$Names = as.character(abun$Names)
#abun$Names[abun$Names %in% paste0("KD", 1:9)] = "KD"
#abun$Names = factor(abun$Names, levels = new_levels)

color = setNames(c("#1F77B4FF", "#FF7F0EFF", "#2CA02CFF", "#D62728FF", "#9467BDFF", "#8C564BFF", "#E377C2FF"), names)

p = ggplot2::ggplot(abun, ggplot2::aes(rank, p, group = Names, fill = Names)) + 
#    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.2) + 
    ggplot2::geom_line(ggplot2::aes(color = Names)) + 
	scale_color_manual(values = color) +
    ggplot2::scale_x_log10(limits = c(1, 1e5)) + 
	ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Rank (log)", y = "Relative Abundance (log)", title = "Rank-abundance curve") + 
    ggplot2::theme_bw() + 
    ggplot2::theme(panel.grid = ggplot2::element_blank(), text = ggplot2::element_text(size = 13), plot.title = ggplot2::element_text(hjust = 0.5))
ggplot2::ggsave("clonoAbundance/clonotypeAbundance_nolabel_nobold.pdf", p, width = 7, height = 7, limitsize = F)

lab = tapply(abun$p, abun$Names, max)

p = ggplot2::ggplot(abun, ggplot2::aes(rank, p, group = Names, fill = Names)) + 
#    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.2) + 
    ggplot2::geom_line(ggplot2::aes(color = Names)) + 
#    geom_label_repel(data = abun %>%  mutate(label = if_else(rank == max(rank), as.character(Names), NA_character_)), aes(label = Names), nudge_x = 0.35, size = 4, na.rm = TRUE) +
    scale_color_manual(values = color) +
    ggplot2::scale_x_log10(limits = c(10^-0.7, 1e5)) + 
	geom_text(data = data.frame(Names = names(lab), y = lab),
			  aes(label = Names, x = 10^-0.6, colour = Names, y = y, hjust = -.02)) + 
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Rank (log)", y = "Relative Abundance (log)", title = "Rank-abundance curve") + 
    ggplot2::theme_bw() +     ggplot2::theme(panel.grid = ggplot2::element_blank(), text = ggplot2::element_text(size = 13), plot.title = ggplot2::element_text(hjust = 0.5))
ggplot2::ggsave("clonoAbundance/clonotypeAbundance_label_nobold.pdf", p, width = 7, height = 7, limitsize = F)

p = ggplot2::ggplot(abun, ggplot2::aes(rank, p, group = Names, fill = Names)) + 
#    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.2) + 
    ggplot2::geom_line(ggplot2::aes(color = Names), size = 1.5) + 
    scale_color_manual(values = color) +
    ggplot2::scale_x_log10(limits = c(1, 1e5)) + 
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Rank (log)", y = "Relative Abundance (log)", title = "Rank-abundance curve") + 
    ggplot2::theme_bw() +     ggplot2::theme(panel.grid = ggplot2::element_blank(), text = ggplot2::element_text(size = 13), plot.title = ggplot2::element_text(hjust = 0.5))
ggplot2::ggsave("clonoAbundance/clonotypeAbundance_nolabel_bold.pdf", p, width = 7, height = 7, limitsize = F)

p = ggplot2::ggplot(abun, ggplot2::aes(rank, p, group = Names, fill = Names)) +
#    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.2) + 
    ggplot2::geom_line(ggplot2::aes(color = Names), size = 1.5) +
#    geom_label_repel(data = abun %>%  mutate(label = if_else(rank == max(rank), as.character(Names), NA_character_)), aes(label = Names), nudge_x = 0.35, size = 4, na.rm = TRUE) +
    scale_color_manual(values = color) +
    ggplot2::scale_x_log10(limits = c(10^-0.7, 1e5)) +
    geom_text(data = data.frame(Names = names(lab), y = lab),               aes(label = Names, x = 10^-0.6, colour = Names, y = y, hjust = -.02)) +        
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Rank (log)", y = "Relative Abundance (log)", title = "Rank-abundance curve") +
    ggplot2::theme_bw() +     ggplot2::theme(panel.grid = ggplot2::element_blank(), text = ggplot2::element_text(size = 13), plot.title = ggplot2::element_text(hjust = 0.5))
ggplot2::ggsave("clonoAbundance/clonotypeAbundance_label_bold.pdf", p, width = 7, height = 7, limitsize = F)

