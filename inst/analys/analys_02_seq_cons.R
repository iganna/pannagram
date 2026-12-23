# Get sequence alignments and consensus sequence

suppressMessages({
  library(Biostrings)
  library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
})


# ***********************************************************************
# ---- Alignment types ----

source(system.file("utils/chunk_hdf5.R", package = "pannagram")) 
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option("--ref",               type = "character", default = "",           help = "Prefix of the reference file"),
  make_option("--path.chr",          type = "character", default = NULL,         help = "path to directory with chromosomes"),
  make_option("--path.seq",          type = "character", default = NULL,         help = "Path to seq dir"),
  make_option("--path.features.msa", type = "character", default = NULL,         help = "Path to msa dir (features)"),
  make_option("--chunk.seq",         type = "integer",  default = 65536, help = "Chunk size of the /accs datasets in seq_*.h5 (0 = one chunk for the whole vector, the old behaviour)"),
  make_option("--cores",             type = "integer",   default = 1,            help = "number of cores to use for parallel processing"),
  make_option("--aln.type",          type = "character", default = aln.type.msa, help = "type of alignment ('pan', 'ref', 'extra1', etc)"),
  make_option("--log.level",        type = "character", default = NULL, help = "Level of log to be shown on the screen"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Variables ----

num.cores <- opt$cores  # Set the number of cores for parallel processing

# Chunking of seq_*.h5. h5write() on its own makes ONE chunk for the whole vector, so
# any windowed read has to inflate the entire accession: 20 windows of 301 columns
# cost 0.57 s that way against 0.09 s at 64K, for ~2% more on disk. The alignment
# itself no longer lives here (see utils/interval_func.R), but the nucleotides do.
chunk.seq <- if(is.null(opt$chunk.seq)) 65536L else opt$chunk.seq

s.nts = c('A', 'C', 'G', 'T', '-')

# ***********************************************************************
# ---- Paths ----

path.seq <- opt$path.seq
if (!dir.exists(path.seq)) stop(paste0('No path.seq dir found!'))

path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop('features/msa dir does not exist')

path.chr <- opt$path.chr
if(!dir.exists(path.chr)) stop('intermediate/chromosomes dir does not exist')

# ***********************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

# Alignment prefix
if (!is.null(opt$aln.type)) {
  aln.type = opt$aln.type
} else {
  aln.type = aln.type.msa
}

# Reference genome
ref.name <- opt$ref
if(ref.name == "NULL" || is.null(ref.name)) ref.name <- ''

# Common code for aln.pref, ref.suffix and s.combinations
source(system.file("utils/chunk_combinations.R", package = "pannagram")) 

# s.combinations = '1_1'

# ***********************************************************************
# ---- MAIN program body ----

loop.function <- function(s.comb, echo = T){
# tmp = foreach(s.comb = pref.combinations, .packages=c('rhdf5', 'crayon'))  %dopar% {  # which accession to use
# # for(s.comb in pref.combinations){
  pokaz('* Combination', s.comb, file=file.log.main, echo=echo.loop)
  
  # Get accessions
  file.comb = paste0(path.features.msa, aln.pref, s.comb, ref.suff, '.h5')
  
  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]
  if(ref.name %in% accessions){
    accessions = c(ref.name, setdiff(accessions, ref.name))
  }
  n.acc = length(accessions)
  
  # File with sequences
  file.seq = paste0(path.seq, 'seq_', s.comb, ref.suff, seq.suff,'.h5')
  
  # Outdated file with sequences: the alignment or chromosomes are newer, or accessions differ
  if (file.exists(file.seq)){
    q.chrs = strsplit(s.comb, '_')[[1]]
    files.chr = paste0(path.chr, accessions, '_chr', ifelse(accessions == ref.name, q.chrs[2], q.chrs[1]), '.fasta')
    files.src = c(file.comb, files.chr[file.exists(files.chr)])
    tmp = h5ls(file.seq)
    acc.exist = tmp$name[tmp$group == gr.accs.b]
    if(any(file.mtime(files.src) > file.mtime(file.seq)) || (length(setdiff(acc.exist, accessions)) > 0)){
      pokazAttention('Sequences are outdated, the file is rebuilt:', file.seq, file=file.log.main)
      file.remove(file.seq)
    }
  }
  
  if (!file.exists(file.seq)){
    h5createFile(file.seq)
    h5createGroup(file.seq, gr.accs.e)  
    acc.exist = c()
    
  } else {
    tmp = h5ls(file.seq)
    acc.exist = setdiff(tmp$name, 'accs')
    
  }
  
  mx.consensus = NULL
  # idx.negative = c()
  for(acc in accessions){
    
    if(acc %in% acc.exist){
      s = h5read(file.seq, paste0(gr.accs.e, acc))
    } else {
      
      ivl = h5IvlRead(file.comb, acc)
      len.pan = h5AccLen(file.comb, acc)
      
      if(acc == ref.name){
        q.chr = strsplit(s.comb, '_')[[1]][2]
      } else {
        q.chr = strsplit(s.comb, '_')[[1]][1]  
      }
      
      pokaz('Accession', acc, 'Chromosome', q.chr, file=file.log.main, echo=echo.loop)
      
      file.chr = paste0(path.chr, acc, '_chr', q.chr, '.fasta')
      if(!file.exists(file.chr)){
        stop(paste0('Chromosomal file was not found', file.chr))
      }
      genome = toupper(readFasta(file.chr))
      len.genome = nchar(genome)
      
      if((nrow(ivl) > 0) && (max(ivl$acc.beg + (ivl$delta > 0) * (ivl$len - 1)) > len.genome)) {
        stop('Length of the genome is shorter than the index involved')
      }
      
      # Sequence of the alignment: pieces of the genome between gaps.
      # Reverse intervals are pieces of the reverse-complement genome.
      genome.rc = chartr('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN', 
                         intToUtf8(rev(utf8ToInt(genome))))
      idx.plus = ivl$delta > 0
      idx.mins = !idx.plus
      s.pieces = character(nrow(ivl))
      if(any(idx.plus)){
        s.pieces[idx.plus] = substring(genome, 
                                       ivl$acc.beg[idx.plus], 
                                       ivl$acc.beg[idx.plus] + ivl$len[idx.plus] - 1)
      }
      if(any(idx.mins)){
        s.pieces[idx.mins] = substring(genome.rc, 
                                       len.genome - ivl$acc.beg[idx.mins] + 1, 
                                       len.genome - ivl$acc.beg[idx.mins] + ivl$len[idx.mins])
      }
      
      # Gaps before every interval and after the last one
      len.gaps = c(ivl$pan.beg, len.pan + 1) - c(0, ivl$pan.beg + ivl$len - 1) - 1
      s.gaps = strrep('-', len.gaps)
      s = paste0(c(rbind(s.gaps[-length(s.gaps)], s.pieces), s.gaps[length(s.gaps)]), collapse = '')
      s = seq2nt(s)
      rm(genome.rc, s.pieces, s.gaps)
      
      s.acc = paste0(gr.accs.e, acc)
      suppressMessages({
        try(h5delete(file.seq, s.acc), silent = TRUE)   # idempotent on resume
        if(chunk.seq > 0){
          h5createDataset(file.seq, s.acc, dims = length(s),
                          storage.mode = "character", size = 1,
                          chunk = min(chunk.seq, length(s)),
                          level = 6, filter = "gzip", shuffle = TRUE)
        }
        h5write(s, file.seq, s.acc)
      })
    }
    
    if(is.null(mx.consensus)){
      mx.consensus = matrix(0, nrow = length(s), ncol = length(s.nts), dimnames = list(NULL, s.nts))
    }
    
    for(s.nt in s.nts){
      mx.consensus[,s.nt] = mx.consensus[,s.nt] + (s == s.nt)
    }
    
    rm(list = intersect(c("ivl","genome","s","idx.plus","idx.mins"), ls()))
    gc()
    
  }
  
  
  tmp = h5ls(file.seq)
  if(!('matrix' %in% tmp$name)){
    suppressMessages({
      h5write(mx.consensus, file.seq, 'matrix')
    })  
  }
  
  
  # ---- Consensus sequence ----
  pokaz('Prepare consensus fasta-sequence', file=file.log.main, echo=echo.loop)
  i.chr = comb2ref(s.comb)
  file.seq.cons = paste0(path.seq, 'seq_cons_', s.comb, ref.suff, seq.suff, '.fasta')
  
  n = nrow(mx.consensus)
  s.cons = rep('N', n)
  n.nt = rep(0, n)
  for(k in 1:4){
    idx.k =  mx.consensus[,k] > n.nt
    s.cons[idx.k] = s.nts[k]
    n.nt[idx.k] = mx.consensus[idx.k, k]
  }
  
  if(sum(s.cons == 'N') > 0) pokazAttention('Some nucleotides are N:', sum(s.cons == 'N'), file=file.log.main)
  s.cons = paste0(s.cons, collapse = '')
  
  pokaz('Saving consensus sequence...', file=file.log.main, echo=echo.loop)
  names(s.cons) = paste0('PanGen_Chr', i.chr)
  writeFasta(s.cons, file.seq.cons)
  
  rmSafe(mx.consensus)
  rmSafe(s.cons)
  H5close()
  gc()
  
  # pokaz('Done.', file=file.log.loop, echo=echo.loop)
}


# ***********************************************************************
# ---- Loop  ----

if(num.cores == 1){
  
  for(s.comb in s.combinations){
    loop.function(s.comb)
  }
} else {
  # Set the number of cores for parallel processing
  myCluster <- makeCluster(num.cores, type = "PSOCK") 
  registerDoParallel(myCluster) 
  
  foreach(s.comb = s.combinations, .packages=c('rhdf5', 'crayon', 'pannagram'))  %dopar% { 
    tmp = loop.function(s.comb)
    return(tmp)
  }
  stopCluster(myCluster)
}


