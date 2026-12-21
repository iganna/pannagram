# Wind a match between chromosomes and get the blocks of interest

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
})

source(system.file("chromotools/rearrange_func.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option(c("--path.aln"),       type = "character", default = NULL, help = "Path to the output directory with alignments"),
  make_option(c("--path.chr"),       type = "character", default = NULL, help = "Path to the output directory with chromosomes"),
  make_option(c("--path.processed"), type = "character", default = NULL, help = "Path to the output directory with processed chromosomes"),
  
  make_option(c("--ref"),            type = "character", default = NULL, help = "Name of the reference genome"),
  
  make_option(c("--corr.best"),      type = "numeric",   default = 0.15, help = "Minimal coverage of a reference chromosome, share of the coverage by the best accession chromosome"),
  make_option(c("--corr.level"),     type = "numeric",   default = 0.05, help = "Minimal coverage of a reference chromosome, share of the typical coverage in the pair of genomes"),
  make_option(c("--min.conc"),       type = "numeric",   default = 0.6,  help = "Minimal concentration of correspondences between chromosomes; lower - genomes are too different"),
  
  make_option(c("--cores"),          type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option(c("--path.log"),       type = "character", default = NULL, help = "Path for log files"),
  make_option(c("--log.level"),      type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# print(opt)


# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- Values of parameters ----

# Number of cores
num.cores <- opt$cores

path.aln       <- ifelse(!is.null(opt$path.aln), opt$path.aln, stop('Folder with Alignments is not specified'))
path.chr       <- ifelse(!is.null(opt$path.chr), opt$path.chr, stop('Folder with Chromosomes is not specified'))
path.processed <- ifelse(!is.null(opt$path.processed), opt$path.processed, stop('Output folder with processed genomes is not specified'))
ref            <- ifelse(!is.null(opt$ref), opt$ref, stop('Reference genome is not specified'))

checkDir(path.aln)
checkDir(path.chr)
checkDir(path.processed)

pokaz('Output folder with processed genomes:', path.processed)

# Create folders for the alignment results
if(!dir.exists(path.processed)) dir.create(path.processed)

# Accessions
pokaz('Folder with alignments:', path.aln)
files.aln <- list.files(path.aln, pattern = ".*_maj\\.rds$", full.names = F)
files.aln = sub("_maj.rds", "", files.aln)
accessions = c()
for(f in files.aln){
  s = strsplit(f, '_')[[1]]
  s = s[-(length(s)-(0:1))]
  s = paste0(s, collapse = '_')
  accessions = c(accessions, s)
  accessions = unique(accessions)
}

pokaz('Accessions:', accessions)

# ***********************************************************************
# ---- Variables ----

file.ref.len = paste0(path.chr, ref, '_chr_len.txt', collapse = '')
if(!file.exists(file.ref.len)) stop('File', file.ref.len, 'does not exist.')
ref.len = read.table(file.ref.len, header = 1)
min.overlap.fragment = 0.01

# Correspondence of chromosomes
corr.best = opt$corr.best
corr.level = opt$corr.level
min.conc = opt$min.conc
min.len.chr = 1e6   # shorter reference chromosomes do not define the typical coverage and the concentration


# ---- Per-accession processing (each accession is an independent task) ----
process.acc <- function(acc){
  pokaz('Accession', acc)
  
  # Correspondence from a previous run should not be used if the accession is skipped
  file.corresp = paste0(path.processed, 'corresp_',acc,'_to_',ref, c('.rds', '.txt'))
  file.remove(file.corresp[file.exists(file.corresp)])
  
  file.acc.len = paste0(path.chr, acc, '_chr_len.txt', collapse = '')
  acc.len = read.table(file.acc.len, header = 1)
  
  files.aln <- list.files(path.aln, pattern = paste0("^", acc, "_[0-9]+_[0-9]+_maj\\.rds$"), full.names = F)
  # pokaz(files.aln)
  files.sizes <- file.size(paste0(path.aln, files.aln))
  combinations = sub(paste0(acc, "_"), "", files.aln)
  combinations = sub("_maj.rds", "", combinations)
  
  result <- (do.call(rbind, strsplit(combinations, "_")))
  result <- data.frame(Col1 = as.numeric(result[, 1]), Col2 = as.numeric(result[, 2]))
  
  n.acc = max(result[,1])
  n.ref = max(result[,2])
  pokaz(n.acc, n.ref)
  
  pokaz("Correspondence to genome", ref, "(reference)...")
  
  # Coverage of reference chromosomes by accession chromosomes
  p.cover = matrix(0, nrow = n.ref, ncol = n.acc)
  for(i.chr.ref in 1:n.ref){
    for(i.chr.acc in 1:n.acc){
      file.aln = paste0(path.aln, acc, '_', i.chr.acc, '_', i.chr.ref, '_maj.rds')
      if(!file.exists(file.aln)) next
      x = readRDS(file.aln)
      p.cover[i.chr.ref, i.chr.acc] = lenUnion(x$V4, x$V5) / ref.len$len[i.chr.ref]
    }
  }
  
  # Chromosomes are reshuffled or correspond one-to-many: no rearrangement
  conc = corrConcentration(p.cover, ref.len$len[1:n.ref], acc.len$len[1:n.acc], min.len = min.len.chr)
  pokaz('Concentration of correspondences between chromosomes:', round(conc, 2))
  if(conc < min.conc){
    stop(paste0('Genomes ', acc, ' and ', ref, ' are too different: concentration of correspondences between chromosomes ',
                round(conc, 2), ' < ', min.conc, '. Chromosomes are reshuffled or correspond one-to-many, they cannot be rearranged.'))
  }
  
  corr.keep = corrKeep(p.cover, ref.len$len[1:n.ref], alpha = corr.best, beta = corr.level, min.len = min.len.chr)
  
  
  # if(acc == "GCA_016808245.1"){
  #   save(list = ls(), file = "tmp_workspace_acc.RData")
  # }
  corresp.pure = c()
  corresp.combined = c()
  for(i.chr.ref in 1:n.ref){
    i.chr.ref.len = ref.len$len[i.chr.ref]
    min.len = min(round(i.chr.ref.len * min.overlap.fragment), 10000)
    
    i.chr.corresp = which(corr.keep[i.chr.ref,])
    if(length(i.chr.corresp) == 0){
      pokaz('No correspondence for', i.chr.ref)
      next
    }
    pokaz('Corresp for', i.chr.ref, 'is', i.chr.corresp)
    
    if(length(i.chr.corresp) == 1){
      i.chr.acc = i.chr.corresp
      file.aln = paste0(path.aln, acc, '_', i.chr.acc, '_', i.chr.ref, '_maj.rds')
      x = readRDS(file.aln)
      corresp.pure = rbind(corresp.pure, 
                           c(i.chr.ref, i.chr.acc))
    } else {
      intervals = vector('list', length(i.chr.corresp))
      for(i in 1:length(i.chr.corresp)){
        i.chr.acc = i.chr.corresp[i]
        file.aln = paste0(path.aln, acc, '_', i.chr.acc, '_', i.chr.ref, '_maj.rds')
        x = readRDS(file.aln)
        x = x[order(x$V7),]
        intervals[[i]] = data.frame(beg = pmin(x$V4, x$V5),
                                    end = pmax(x$V4, x$V5),
                                    score = x$V6)
      }
      seg = buildSegScore(intervals, i.chr.ref.len)

      df.all = findBestChromosome(seg$pos, seg$seg.pos, seg$seg.len,
                                  i.chr.ref.len,
                                  i.chr.ref,
                                  i.chr.corresp,
                                  min.len)
      if(is.null(df.all)) next
      
      # Save
      corresp.combined = rbind(corresp.combined, df.all)
    }
  }
  if(!is.null(corresp.pure)){
    colnames(corresp.pure) = c('i.ref', 'i.acc')
    corresp.pure = as.data.frame(corresp.pure)  
    # Extend corresp.combined with the overlap
    for(i.cor in 1:nrow(corresp.pure)){
      i.chr.acc = abs(corresp.pure$i.acc[i.cor])
      i.chr.ref = corresp.pure$i.ref[i.cor]
      
      corresp.combined = rbind(corresp.combined,
                               data.frame(beg = 1, 
                                          end = ref.len$len[i.chr.ref],
                                          len = ref.len$len[i.chr.ref],
                                          i.ref = i.chr.ref,
                                          i.acc = i.chr.acc
                               ))
    }
  }
  
  
  
  if(is.null(corresp.combined)){
    pokazAttention('No correspondence between', acc, 'and', ref, '- accession is skipped')
    return(invisible(NULL))
  }
  
  # print(corresp.combined)
  corresp.combined = corresp.combined[order(corresp.combined$i.acc),]
  # print(corresp.combined)
  
  i.chr.split = unique(corresp.combined$i.acc[duplicated(corresp.combined$i.acc)])
  corresp.remain = corresp.combined[!(corresp.combined$i.acc %in% i.chr.split), ]
  corresp.acc2ref = c()
  
  # Split accession chromosomes
  pokaz("Split accession",acc,"chromosomes...")
  if(length(i.chr.split) > 0){
    for(i.chr.acc in i.chr.split){
      
      i.chr.acc.len = acc.len$len[i.chr.acc]
      min.len = min(round(i.chr.acc.len * min.overlap.fragment), 10000)
      i.chr.corresp = corresp.combined$i.ref[corresp.combined$i.acc == i.chr.acc]
      
      intervals = vector('list', length(i.chr.corresp))
      for(i in 1:length(i.chr.corresp)){
        i.chr.ref = i.chr.corresp[i]
        file.aln = paste0(path.aln, acc, '_', i.chr.acc, '_', i.chr.ref, '_maj.rds')
        x = readRDS(file.aln)
        x = x[order(x$V7),]
        intervals[[i]] = data.frame(beg = pmin(x$V2, x$V3),
                                    end = pmax(x$V2, x$V3),
                                    score = x$V6)
      }
      seg = buildSegScore(intervals, i.chr.acc.len)

      df.all = findBestChromosome(seg$pos, seg$seg.pos, seg$seg.len,
                                  i.chr.acc.len,
                                  i.chr.acc,
                                  i.chr.corresp,
                                  min.len)
      if(is.null(df.all)){
        pokazAttention('No correspondence for chromosome', i.chr.acc, 'of', acc)
        next
      }
      idx <- match(c('i.ref', 'i.acc'), colnames(df.all))
      colnames(df.all)[idx] <- c('i.acc', 'i.ref')
      
      corresp.acc2ref = rbind(corresp.acc2ref, df.all)
    }    
  }
  
  # Add the rest
  if(nrow(corresp.remain) != 0){
    for(irow in 1:nrow(corresp.remain)){
      i.chr.acc = corresp.remain$i.acc[irow]
      i.chr.ref = corresp.remain$i.ref[irow]
      i.chr.acc.len = acc.len$len[i.chr.acc]
      
      corresp.acc2ref = rbind(corresp.acc2ref,
                              data.frame(beg = 1, 
                                         end = i.chr.acc.len,
                                         len = i.chr.acc.len,
                                         i.acc = i.chr.acc,
                                         i.ref = i.chr.ref))
    }  # for
  }  # if
  
  
  pokaz("Get final correspondence...")
  if(is.null(corresp.acc2ref)){
    pokazAttention('No correspondence between', acc, 'and', ref, '- accession is skipped')
    return(invisible(NULL))
  }
  corresp.acc2ref = corresp.acc2ref[order(corresp.acc2ref$i.ref),]
  corresp.acc2ref$pos = 0
  
  for(irow in 1:nrow(corresp.acc2ref)){
    i.chr.acc = corresp.acc2ref$i.acc[irow]
    i.chr.ref = corresp.acc2ref$i.ref[irow]
    # pokaz(irow, i.chr.acc, i.chr.ref)
    
    file.aln = paste0(path.aln, acc, '_', i.chr.acc, '_', i.chr.ref, '_maj.rds')
    x = readRDS(file.aln)
    x.init = x
    x = x[(x$V2 >= corresp.acc2ref$beg[irow]) & (x$V3 <= corresp.acc2ref$end[irow]),]
    # No alignments fully inside the region: take the overlapping ones
    if(nrow(x) == 0){
      x = x.init[(x.init$V3 >= corresp.acc2ref$beg[irow]) & (x.init$V2 <= corresp.acc2ref$end[irow]),]
    }
    if(nrow(x) == 0){
      pokazAttention('No alignments for region', corresp.acc2ref$beg[irow], '-', corresp.acc2ref$end[irow],
                     'of chromosome', i.chr.acc, 'of', acc, '- region is skipped')
      corresp.acc2ref$pos[irow] = NA
      next
    }
    
    pos.mean = round((mean(x$V4) + mean(x$V5)) / 2)
    x$dir = (x$V4 > x$V5) * 1
    pos.plus = sum((x$V3 - x$V2 + 1) * (1 - x$dir))
    pos.minus = sum((x$V3 - x$V2 + 1) * x$dir)
    if(pos.minus > pos.plus){
      pos.mean = -pos.mean
    } 
    corresp.acc2ref$pos[irow] = pos.mean

  }
  if(any(is.na(corresp.acc2ref$pos))){
    corresp.acc2ref = corresp.acc2ref[!is.na(corresp.acc2ref$pos),,drop=F]
    if(nrow(corresp.acc2ref) == 0){
      pokazAttention('No correspondence between', acc, 'and', ref, '- accession is skipped')
      return(invisible(NULL))
    }
  }
  
  # Save
  print(corresp.acc2ref)
  saveRDS(corresp.acc2ref, 
          paste0(path.processed, 'corresp_',acc,'_to_',ref, '.rds'))
  write.table(corresp.acc2ref,
              paste0(path.processed, 'corresp_',acc,'_to_',ref, '.txt'), col.names = T, row.names = F, quote = F, sep = '\t')
  return(invisible(NULL))
}

# ***********************************************************************
# ---- Parallel backend ----
# FORK workers are a copy of this process as it is now, so the cluster is
# created after all the functions above exist.
if(num.cores > 1){
  myCluster <- makeCluster(num.cores, type = "FORK")
  registerDoParallel(myCluster)
}

# ---- Dispatch: one independent task per accession ----
if(num.cores > 1){
  foreach(acc = accessions, .packages = c('pannagram', 'crayon')) %dopar% process.acc(acc)
  stopCluster(myCluster)
} else {
  for(acc in accessions) process.acc(acc)
}



# 
# 
# genome.ref = c()
# for(i.chr.acc in 1:n.acc){
#   genome.ref[i.chr.acc] = readFasta(paste0(path.chr, )) 
# }
# # # TODO: Set up the direction for every block
# # for(i.acc in i.chr.corresp){
# #   
# # }
# 
# 
# # Write chromosomes in a right order in a right merge


