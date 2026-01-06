library(TrustVDJ)

# 1. Read rawdata
dir.create('0.data', F)
contigs = list.files('Rawdata', 'filtered_contig_annotations.*gz$|virus.tsv.gz$', recursive = T, full.names = T)
names = c(paste0('HC', 1:6), paste0('KD', 1:9), c('CMV', 'COVID19', 'EBV', 'HSV-2', 'InfluenzaA'))
group = list(HC = names[1:6], KD = names[7:15], Virus = names[16:20])

properties = list( ConsenID = c('raw_consensus_id'), ClonoID = c('raw_clonotype_id', 'complex.id'), 
                   Vgene = c('v_gene', 'V'), Jgene = c('j_gene', 'J'), CDR3aa = c('cdr3', 'CDR3'), Barcode = c('barcode', 'complex.id') )

samples = lapply(seq(contigs), function(i) {
  message('--> Read: ', names[i], ' <--')
  data = Read10x(contig_file = contigs[i], verbose = F)
  if('complex.id' %in% colnames(data))
    data$complex.id[ data$complex.id == 0 ] = make.unique(as.character( data$complex.id[ data$complex.id == 0 ] ))
  CreateVdjSample(data, properties, name = names[i], rm_allele = T, verbose = F)
})

vdj = CreateVdjObject(samples, group, verbose = F)
rm(samples)
saveRDS(vdj, '0.data/vdj.rds')

