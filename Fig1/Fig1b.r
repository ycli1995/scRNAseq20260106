library(TrustVDJ); library(ggplot2)
vdj = readRDS('vdj.rds')

names = c(paste0('KD', 1:9), paste0('HC', 1:6))

stat = CloneSize(vdj, names, colors = TrustVDJ:::color20[c(7, 12, 15)], sep = 2)
stat$pct = stat$`n >= 2`/(stat$`n =< 2` + stat$`n >= 2`)

pdata = data.frame(Name  = factor(rownames(stat), rownames(stat)), Pct = stat$pct,
                   Group = factor(c(rep('KD', 9), rep('HC', 6)), c('KD', 'HC')) )

p = ggplot(pdata, aes(Name, Pct)) + 
  geom_col(width = .01, fill = 'grey') + 
  labs(x = '', y = 'Proportion of clonal cells', title = 'n >= 2') + 
  geom_point(aes(color = Group), size = 4) + theme_classic() + 
  theme(plot.title = element_text(hjust = .5), text = element_text(size = 18, family = 'serif'), 
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave('Fig1b.pdf', p, width = 7, height = 6)
ggsave('Fig1b.png', p, width = 7, height = 6)

system('rm Rplots.pdf')
