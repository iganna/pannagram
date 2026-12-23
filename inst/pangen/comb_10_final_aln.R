# Combine all alignments together into the final one

suppressMessages({
  library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
})

source(system.file("utils/utils.R", package = "pannagram"))

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly=TRUE)

option_list <- list(
  make_option("--path.mafft.out",   type = "character", default = NULL, help = "Path to directory where mafft results are"),
  make_option("--path.features.msa",type = "character", default = NULL, help = "Path to msa directory (features)"),
  make_option("--path.inter.msa",   type = "character", default = NULL, help = "Path to msa directory (internal)"),
  make_option("--path.inter.synteny",type = "character", default = NULL, help = "Path to alignments the between synteny blocks"),
  make_option("--accessions",        type = "character", default = NULL, help = "File containing accessions to analyze"),
  
  make_option("--cores",            type = "integer",   default = 1,    help = "Number of cores to use for parallel processing"),
  make_option("--path.log",         type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level",        type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list=option_list)
opt = parse_args(opt_parser, args = args)

n.flank = 30

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ---- HDF5 ----

source(system.file("utils/chunk_hdf5.R", package = "pannagram")) # a common code for variables in hdf5-files
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

aln.type.in = paste0(aln.type.clean, '_')
aln.type.out = paste0(aln.type.msa, '_')

# ***********************************************************************
# ---- Accessions ----

file.acc <- ifelse(!is.null(opt$accessions), opt$accessions, stop("File with accessions are not specified"))
accessions.specified <- as.character(read.table(file.acc, stringsAsFactors = FALSE, colClasses = 'character', quote = "", comment.char = "")[, 1])

# ***********************************************************************
# ---- Values of parameters ----

# Number of cores for parallel processing
num.cores <- opt$cores

if (!is.null(opt$path.mafft.out)) path.mafft.out <- opt$path.mafft.out

# Path with the MSA output (features)
path.features.msa <- opt$path.features.msa
path.inter.msa <- opt$path.inter.msa
path.inter.synteny <- opt$path.inter.synteny

if (is.null(path.features.msa) || is.null(path.inter.msa)) {
  stop("Error: both --path.features.msa and --path.inter.msa must be provided")
}

if (!dir.exists(path.features.msa)) stop('Features MSA directory does not exist')
if (!dir.exists(path.inter.msa)) stop('Internal MSA directory does not exist')

# ***********************************************************************

# ---- Combinations of chromosomes query-base to create the alignments ----

s.pattern <- paste0("^", aln.type.in, ".*")
files <- list.files(path = path.features.msa, pattern = s.pattern, full.names = FALSE)
pref.combinations = gsub(aln.type.in, "", files)
pref.combinations <- sub("\\.h5$", "", pref.combinations)

pokaz('Combinations', pref.combinations, file=file.log.main, echo=echo.main)


# ***********************************************************************
# ---- MAIN program body ----

stat.comb <- data.frame(comb = character(),
                        coverage = numeric(),
                        stringsAsFactors = FALSE)

# Rebuild the set of completed items from all worker logs (any core count)
done.set <- getDoneSet(path.log)
if(length(done.set) > 0){
  pokaz('Skip already done:', length(done.set), file=file.log.main, echo=echo.main)
}
assign('.worker.id', 1, envir = .GlobalEnv)   # sequential outer loop -> single core_1.log

for(s.comb in pref.combinations){

  # ---- Checkpoint: skip already completed combinations ----
  s.comb.id <- s.comb
  if(s.comb.id %in% done.set) next

  # One log file per worker (bounded number of files); also the checkpoint ledger
  file.log.loop = initLoopLog(path.log)

  pokaz('* Combination', s.comb, file=file.log.main, echo=echo.main)
  
  # ---- PRE-Resultant File: retired ---- (single-pass keeps v.new in memory; no
  # preliminary h5 file is written/read anymore)
  
  # Paths
  path.short.aln = paste0(path.inter.synteny, 'short_',s.comb,'/')
  path.large.aln = paste0(path.inter.synteny, 'large_',s.comb,'/')

  # Get accessions
  file.comb = paste0(path.features.msa, aln.type.in, s.comb,'.h5')
  
  groups = h5ls(file.comb)
  accessions = groups$name[groups$group == gr.accs.b]
  accessions = intersect(accessions, accessions.specified)
  n.acc = length(accessions)
  if (n.acc == 0) stop(paste("No accessions for combination", s.comb))
  
  len.aln.synteny = h5AccLen(file.comb, accessions[1])
  
  # ---- Read breaks ----
  # The most important is to get estimates of len.new!
  # Then read everything by accession and insert corresponding positions
  df.breaks = readRDS(paste0(path.inter.msa, "breaks_annotated_", s.comb,".rds"))
  df.breaks = df.breaks[,c("idx.beg", "idx.end", "type")]
  df.breaks$len.new = rep(0, nrow(df.breaks))
  
  # ---- Read singletons results ----
  data.single = readRDS(paste0(path.inter.msa, "singletons_", s.comb, ".rds"))
  df.single = data.single$ref.pos
  
  idx.beg <- which(data.single$pos.beg != 0, arr.ind = TRUE)
  idx.end <- which(data.single$pos.end != 0, arr.ind = TRUE)
  if(sum(idx.beg != idx.end) != 0) stop('Wrong data for singletons')
  idx.beg = idx.beg[order(idx.beg[,1]),,drop=FALSE]
  if(nrow(idx.beg) > 0 && nrow(idx.beg) != idx.beg[nrow(idx.beg),1]) stop('Indexes in singleton are wrong')
  
  df.single <- cbind(df.single, data.frame(
    acc.beg   = data.single$pos.beg[idx.beg],
    acc.end   = data.single$pos.end[idx.beg],
    acc = colnames(data.single$pos.beg)[idx.beg[, "col"]]
  ))
  df.single$extra.pos = df.single$acc.end - df.single$acc.beg - 1  # -1 is important!!!
  
  df.breaks$len.new[df.breaks$type == 'single'] = df.single$extra.pos
  
  # ---- Read len.new from short results ----
  
  # comb_05 writes no short files when there are no short breaks
  if(sum(df.breaks$type == 'short') > 0){
    data.short = readLines(paste0(path.short.aln, accessions[1], "_short_", s.comb, ".txt.aln.txt"))
  } else {
    data.short = character(0)
  }
  
  # REMOVE LATER:
  if((length(data.short) - 1) == sum(df.breaks$type == 'short')){
    data.short = data.short[-1]
  }
  
  if(length(data.short) != sum(df.breaks$type == 'short')) stop('Short alignments do not match')
  df.breaks$len.new[df.breaks$type == 'short'] = nchar(data.short)
  
  rm(data.short)
    
  # ---- Read len.new the Mafft results ----
  
  # comb_05 writes no large files when there are no long breaks
  if(sum(df.breaks$type == 'long') > 0){
    data.large = readLines(paste0(path.large.aln, accessions[1], "_large_", s.comb, ".txt.txt"))
  } else {
    data.large = character(0)
  }
  
  # REMOVE LATER:
  if((length(data.large) - 1) == sum(df.breaks$type == 'long')){
    data.large = data.large[-1]
  }
  
  if(length(data.large) != sum(df.breaks$type == 'long')) stop('Large alignments do not match')
  df.breaks$len.new[df.breaks$type == 'long'] = nchar(data.large)
  
  rm(data.large)
  
  # # TODO
  # # Checkup
  # tmp = table(df.breaks$type, df.breaks$len.new != 0)
  # if (any(tmp[,1] * tmp[,2]) != 0) stop('Wrong types and len.new')
  df.breaks = df.breaks[df.breaks$type != 'extra',]
  df.breaks = df.breaks[df.breaks$type != '-',]
  
  # ---- New combined coordinates ----
  
  # Remove those, who do not change the len.new: extra alignments
  # df.breaks = df.breaks[df.breaks$len.new > 0,]  # Put back this line, when the previous TODO is managed
  df.breaks$len = df.breaks$idx.end - df.breaks$idx.beg - 1
  df.breaks$extra = df.breaks$len.new - df.breaks$len
  
  # TODO
  df.breaks$fail = (df.breaks$len.new == 0) | (df.breaks$extra < 0)
  df.breaks$extra[df.breaks$fail] = 0

  # DEAD CHECK: `fail` above already zeroes every extra < 0, so this can never fire.
  # extra < 0 (aligned insertions shorter than the reference gap) is a legitimate
  # case handled by marking the break as `fail` (skipped below), not an error.
  # if(any(df.breaks$extra < 0)){
  #   stop('Why negative extra?')
  # }
  
  # Mapping old coordinates to new: from idx.beg + 1 on, everything moves by extra
  shift = getShift(df.breaks$idx.beg + 1, df.breaks$extra)
  
  if(any(shiftPos(c(1, shift$pos), shift) <= 0)) stop('Wrong mapping: zeros or negative')
  
  df.breaks$new.beg = shiftPos(df.breaks$idx.beg, shift) + 1
  df.breaks$new.end = shiftPos(df.breaks$idx.end, shift) - 1
  df.breaks$len.new[df.breaks$fail] = df.breaks$new.end[df.breaks$fail] - df.breaks$new.beg[df.breaks$fail] + 1
  
  if(any(df.breaks$new.beg[!df.breaks$fail] > df.breaks$new.end[!df.breaks$fail])) stop('Beging is highre than end')
  
  tmp = df.breaks$new.end - df.breaks$new.beg + 1
  if(any(df.breaks$len.new != tmp)) stop('Wrong mapping: length mismatch')
  
  # Length of new alignment
  len.aln.new = shiftPos(len.aln.synteny, shift)
  
  if(len.aln.new != sum(df.breaks$extra) + len.aln.synteny) stop('Wrong mapping: pangenome length')
  
  # Ranges which should be zero after mapping
  idx.fail2 = df.breaks$new.beg > df.breaks$new.end
  r.zero = data.frame(beg = df.breaks$new.beg[!idx.fail2], 
                      end = df.breaks$new.end[!idx.fail2])
  
  if(rangesLen(rangesMerge(r.zero$beg, r.zero$end)) != sum(df.breaks$len.new)) stop('Idx.zero are wrongly defined')
  
  # ---- Get results by accessions ----
  # Subsets of df.breaks are accession-invariant -> compute once outside the loop.
  df.single.sub <- df.breaks[df.breaks$type == 'single',]
  df.short.sub  <- df.breaks[df.breaks$type == 'short',]
  df.long.sub   <- df.breaks[df.breaks$type == 'long',]
  
  # Positions which are not zero in at least one accession
  r.remain = data.frame(beg = numeric(0), end = numeric(0))
  ivl.list = vector('list', length(accessions)); names(ivl.list) = accessions
  for(acc in accessions){

    pokaz('Accession', acc, file=file.log.loop, echo=echo.loop)
    
    # Read accession alignment and map it to the new coordinates
    ivl = h5IvlRead(file.comb, acc)
    ivl.new = ivlShift(ivl, shift, blocks = FALSE)
    ivl.new = ivlCut(ivl.new, r.zero, blocks = FALSE)
    
    # Inserted ranges and the positions with values inside them, in the order of assignments
    r.ins = list()
    pos.ins = list()
    v.ins = list()
    
    # Fill up singletons
    df.br.tmp = df.single.sub
    for(irow in which(df.single$acc == acc)){
      pos = df.br.tmp$new.beg[irow]:df.br.tmp$new.end[irow]
      r.ins[[length(r.ins) + 1]] = c(df.br.tmp$new.beg[irow], df.br.tmp$new.end[irow])
      pos.ins[[length(pos.ins) + 1]] = pos
      v.ins[[length(v.ins) + 1]] = rep_len((df.single$acc.beg[irow]+1):(df.single$acc.end[irow]-1), length(pos))
    }

    # Fill up short alignments
    for(s.type in c('short', 'large')){
      pokaz('Insert type', s.type, file=file.log.loop, echo=echo.loop)
      
      if(s.type == 'large'){
        df.br.tmp = df.long.sub
      } else {
        df.br.tmp = df.short.sub
      }
      
      # No breaks of this type -> comb_05 wrote no files, nothing to insert
      if(nrow(df.br.tmp) == 0) next
      
      file.df.acc = paste0(path.inter.synteny, acc, "_",s.type,"_", s.comb, "_df.rds")
      
      if(s.type == 'short'){
        s.ext = ".txt.aln.txt"
      } else {
        s.ext = ".txt.txt"
      }
      
      file.aln.acc = paste0(path.inter.synteny, s.type, "_", s.comb, '/' , 
                            acc, "_",s.type,"_", s.comb, s.ext)
      
      df.acc = readRDS(file.df.acc)
      aln.acc = readLines(file.aln.acc)
      
      # REMOVE LATER:
      if((length(aln.acc) - 1) == nrow(df.br.tmp)){
        aln.acc = aln.acc[-1]
      }
      if (length(unique(c(nrow(df.br.tmp),
                          length(aln.acc),
                          nrow(df.acc)))) != 1) {
        stop('Alignment wrong lengths')
      }
      
      # Non-gap positions of all alignment lines at once
      aln.matches = gregexpr("[^-]", aln.acc)

      for(i in seq_along(aln.acc)){

        if(df.br.tmp$fail[i]) next  # Kostyl
        if(df.br.tmp$extra[i] < 0) next

        if(df.acc$p1[i] == 0) next

        p.own = df.acc$p1.own[i]:df.acc$p2.own[i]

        idx.tmp.aln = c(aln.matches[[i]])
        idx.tmp.aln = idx.tmp.aln[idx.tmp.aln > 0]  # gregexpr gives -1 for a line without residues
        
        if(length(idx.tmp.aln) != length(p.own)) {
  
          if((length(idx.tmp.aln) - 60) != length(p.own)){
            next  # Kostyl
          } 
          
          idx.tmp.aln <- idx.tmp.aln[(n.flank + 1):(length(idx.tmp.aln) - n.flank)]
        }
        
        if(length(idx.tmp.aln) != length(p.own)) stop('Wrong length aligned')
        # Only the aligned positions; the rest of the range becomes zero
        r.ins[[length(r.ins) + 1]] = c(df.br.tmp$new.beg[i], df.br.tmp$new.end[i])
        pos.ins[[length(pos.ins) + 1]] = df.br.tmp$new.beg[i] - 1 + idx.tmp.aln
        v.ins[[length(v.ins) + 1]] = p.own
      }
      
    }
    
    # Put the inserts: cut their ranges, add their pieces
    if(length(r.ins) > 0){
      r.ins = do.call(rbind, r.ins)
      r.ins = data.frame(beg = r.ins[,1], end = r.ins[,2])
      r.ord = r.ins[order(r.ins$beg),,drop=F]
      if(all(r.ord$end >= r.ord$beg) && all(r.ord$beg[-1] > r.ord$end[-nrow(r.ord)])){
        # Ranges do not overlap: every position is assigned once.
        # Inside an insert positions go up, so it is enough to order the inserts.
        idx.ord = order(r.ins$beg)
        pieces = piecesFromPairs(unlist(pos.ins[idx.ord]), unlist(v.ins[idx.ord]))
        ivl.new = ivlReplace(ivl.new, r.ins, pieces, blocks = FALSE)
      } else {
        # Overlapping assignments: every insert sets its whole range, in order
        for(k in seq_len(nrow(r.ins))){
          pos = r.ins$beg[k]:r.ins$end[k]
          v = rep(0, length(pos))
          v[match(pos.ins[[k]], pos)] = v.ins[[k]]
          pos.ins[[k]] = pos
          v.ins[[k]] = v
        }
        ivl.new = ivlSet(ivl.new, unlist(pos.ins), unlist(v.ins), blocks = FALSE)
      }
    }
    rm(r.ins, pos.ins, v.ins)

    # Duplicates (Kostyl): remove all copies of a duplicated position
    ivl.new = ivlRemoveDup(ivl.new, signed = FALSE, blocks = FALSE)

    r.remain = rangesMerge(c(r.remain$beg, ivl.new$pan.beg), 
                           c(r.remain$end, ivlPanEnd(ivl.new)))

    ivl.list[[acc]] = ivl.new
    rmSafe(ivl.new)
  }
  
  # Remove zeros
  pokaz('Resultant file: remove seros', file=file.log.loop, echo=echo.loop)
  len.remain = rangesLen(r.remain)
  for(acc in accessions){
    
    # ---- Resultant File ----
    file.res = paste0(path.features.msa, aln.type.out, s.comb,'.h5')
    if (!file.exists(file.res)) {
      h5createFile(file.res)
      suppressMessages({
        h5createGroup(file.res, gr.accs.e)
      })  
    }
    
    pokaz('Accession', acc, file=file.log.loop, echo=echo.loop)

    # Drop the positions which are zero in all accessions
    ivl.remain = ivlCompress(ivl.list[[acc]], r.remain)
    ivl.list[[acc]] = NULL

    # Save (idempotent)
    h5IvlWrite(file.res, acc, ivl.remain, len.remain)

  }

  h5PanLenSet(file.res, len.remain)

  H5close()
  gc()

  # ---- Checkpoint marker: combination fully processed ----
  markDone(s.comb.id, file=file.log.loop, echo=echo.loop)

}


pokaz('Done.', file=file.log.main, echo=echo.main)

