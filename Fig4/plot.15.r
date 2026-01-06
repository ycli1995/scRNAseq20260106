#!/Bio/User/songlianhao/conda/bin/Rscript
source('~/Start.r')
args = commandArgs(T)
file = args[1]
name = args[2]

CDR3 = readLines(file)
CDR3 = CDR3[ nchar(CDR3) == 15 ]

# plot Logo #
suppressMessages(library(ggseqlogo)) ; suppressMessages(library(reshape2))
suppressMessages(library(ggplot2))
suppressMessages(library(patchwork))

split = strsplit(sub('.*: ', '', CDR3), '')
pdata = acast(na.omit(do.call(rbind, lapply(seq(max(sapply(split, length))), function(i)
  data.frame(Local = i, Char = sapply(split, function(char) char[i] ))))), Char ~ Local, value.var = 'Char', fun.aggregate = length)
write.table(cbind(Char = rownames(pdata), pdata), paste0(name, '.logo.xls'), sep = '\t', row.names = F, quote = F)
pdata = pdata[grepl('[A-Z]', rownames(pdata)), ]
p1 = suppressWarnings(ggplot() + geom_logo(pdata, seq_type = 'custom', namespace = rownames(pdata), method = 'probability',
                         col_scheme = make_col_scheme(chars = rownames(pdata), cols  = colorRampPalette(col20)(nrow(pdata)))) +
  theme_void() + ggtitle('CDR3 Probability') + theme(plot.title = element_text(hjust = .5, size = 18), text = element_text(family = 'serif')))
p2 = ggplot(melt(pdata), aes(Var2, value, fill = Var1)) + geom_col(show.legend = F) +
  scale_fill_manual(values = colorRampPalette(col20)(nrow(pdata))) +
  theme_classic() + labs(x = 'Position', y = 'Bits') + theme(text = element_text(size = 16, family = 'serif'))
p  = p1 / p2
ggsave(paste0(name, '.logo.pdf'), p, height = 5, width = 14, limitsize = F)

