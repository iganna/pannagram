#' Merge Rows from Blast results
#'
#' This function merges blast hits if they follow each other.
#'
#' @param x.all A data frame containing the input data. It should include the columns `dir`, `V2`, `V3`, `V4`, `V5`, `V7`, `V8`, and `V9`.
#' 
#' @return A data frame where rows have been merged based on the specified conditions.
#'
#' @export
glueZero <- function(x.all){
  
  # Check if input is NULL
  if (is.null(x.all)) stop("Error: x.all cannot be NULL")
  
  # Check if input is a data frame
  if (!is.data.frame(x.all)) stop("Error: x.all must be a data frame")
  
  # Check if necessary columns exist in the data frame
  required_columns <- c("dir", "V2", "V3", "V4", "V5", "V7", "V8", "V9")
  missing_columns <- setdiff(required_columns, colnames(x.all))
  if (length(missing_columns) > 0) {
    stop(paste("Error: Missing required columns:", paste(missing_columns, collapse = ", ")))
  }
  
  # Nothing to glue: return the empty table (not NULL), with the idx column a non-empty result has
  if(nrow(x.all) == 0){
    x.all$idx = integer(0)
    return(x.all)
  }
  
  x.all.idx = 1:nrow(x.all)
  x.new = c()
  for(dir.val in 0:1){
    
    # subtable with the specific direction
    idx.dir = (x.all$dir == dir.val)
    if(sum(idx.dir) == 0) next
    x = x.all[idx.dir,]
    x$idx = x.all.idx[idx.dir]
    x.nrow = nrow(x)
    
    if(x.nrow > 1){
      # Operate on plain vectors: per-element data.frame $/[ access dominated the runtime.
      # Two-pass to kill the O(chain_len^2) string blow-up: the OLD code did
      # V8[jrow] = paste0(V8[irow], V8[jrow]) inside the loop, re-copying the growing
      # accumulator on every merge, so gluing a chain of K contiguous blocks copied
      # ~O(K^2) characters. The glue DECISIONS depend only on positions (V2..V5), never on
      # the sequences, so we keep the exact same loop (identical control flow + V2/V4/V7
      # updates) but only RECORD which row each row glues into; then concatenate each chain's
      # V8/V9 once. Verified byte-identical to the old result; ~500x faster on long chains.
      V2 <- x$V2; V3 <- x$V3; V4 <- x$V4; V5 <- x$V5; V7 <- x$V7
      idx.remove <- logical(x.nrow)
      merged.into <- integer(x.nrow)   # forward pointer: row -> row it glues into (0 = survives)
      # jrow = first row after irow with V2[jrow] >= V3[irow] (the old linear while-scan).
      # The linear scan was O(n^2) when V2 is not increasing in stored order, e.g. a long
      # reverse run (V2 decreasing): every row scanned to the next "wall", i.e. ~the whole table.
      # Instead: V2 is cut into blocks of size B with the exact block maximum in V2.bmax;
      # search the rest of irow's block, then jump to the first block whose max >= V3[irow].
      # V2.bmax is refreshed whenever V2 changes, so jrow is exactly the old one.
      B <- 256L
      n.blk <- (x.nrow - 1L) %/% B + 1L
      V2.bmax <- apply(matrix(c(V2, rep(-Inf, n.blk * B - x.nrow)), nrow = B), 2, max)
      for(irow in 1:(x.nrow - 1)){
        jrow = irow + 1
        if(!(V2[jrow] >= V3[irow])){
          blk = (jrow - 1L) %/% B + 1L
          k = which(V2[jrow:min(blk * B, x.nrow)] >= V3[irow])
          if(length(k) > 0){
            jrow = jrow - 1L + k[1]
          } else {
            k = if(blk < n.blk) which(V2.bmax[(blk + 1L):n.blk] >= V3[irow]) else integer(0)
            if(length(k) == 0) break   # no such row: the old scan ran off the end -> stop
            blk = blk + k[1]
            jrow = (blk - 1L) * B + which(V2[((blk - 1L) * B + 1L):min(blk * B, x.nrow)] >= V3[irow])[1]
          }
        }
        d1 = V2[jrow] - V3[irow]
        d2 = V4[jrow] - V5[irow]
        # Contiguous blocks: the query continues (+1), the base continues along the direction
        # (+1 forward, -1 reverse). Was d1 == d2 == -1 for reverse, unreachable (d1 >= 0 here).
        if((d1 == 1) && (d2 == (if(dir.val == 0) 1 else -1))) {
          V2[jrow] = V2[irow]
          blk = (jrow - 1L) %/% B + 1L
          V2.bmax[blk] = max(V2[((blk - 1L) * B + 1L):min(blk * B, x.nrow)])
          V4[jrow] = V4[irow]
          V7[jrow] = V7[jrow] + V7[irow]
          merged.into[irow] = jrow
          idx.remove[irow] = TRUE
        }
      }  #for(irow in 1:(x.nrow - 1))

      # Pass 2: concatenate sequences per chain in a single paste0 each.
      # terminal[i] = surviving row that i ends up glued into; computed right-to-left since
      # merged.into[i] > i. split() keeps members in ascending index order == the left-to-right
      # accumulation order of the original per-merge paste0, so the strings match byte-for-byte.
      if(any(idx.remove)){
        V8 <- x$V8; V9 <- x$V9
        terminal <- integer(x.nrow)
        for(i in x.nrow:1) terminal[i] <- if(merged.into[i] == 0) i else terminal[merged.into[i]]
        grp <- split(seq_len(x.nrow), terminal)
        # Iterate the groups BY POSITION: grp[[gi]] is O(1), whereas grp[[name]] does an O(n)
        # linear name scan -> looping all groups by name was O(n^2) and blew merge up to ~1070s
        # on real (many-row, sparse-glue) data. Terminal == max index in each ascending chain.
        for(gi in seq_along(grp)){
          members <- grp[[gi]]
          if(length(members) > 1L){
            ti <- members[length(members)]
            V8[ti] <- paste0(V8[members], collapse = "")
            V9[ti] <- paste0(V9[members], collapse = "")
          }
        }
        x$V8 <- V8; x$V9 <- V9
      }

      x$V2 <- V2; x$V4 <- V4; x$V7 <- V7
      if(any(idx.remove)) x = x[!idx.remove,]
    }  # if(x.nrow > 1)
    
    x.new = rbind(x.new, x)
  }
  
  return(x.new)
}


#' Clean All Overlaps in a Data Frame
#'
#' This function cleans both big and small overlaps in the provided data frame.
#' It applies the cleaning functions to query and base sequences.
#'
#' @param x.df A data frame containing the alignment with overlaps
#' @param rm.threshold A numeric value between 0 and 1 indicating the threshold for 
#'                     determining significant overlaps. Default is 0.5.
#'
#' @return A data frame cleaned of both big and small overlaps.
#'

cleanOverlaps <- function(x.df, rm.threshold = 0.5) {
  
  repeat {
    previous_df <- x.df
    x.df <- cleanOverlapsPre(x.df, rm.threshold = rm.threshold)
    
    if (identical(x.df, previous_df)) {
      break
    }
  }
  
  return(x.df)
}



cleanOverlapsPre <- function(x.df, rm.threshold = 0.5){
  
  # Remove short overlaps: twice, because from "both sides"
  for(i.tmp in 1:2){
    x.df = cleanBigOverlaps(x.df, rm.threshold = rm.threshold)
    x.df = cutSmallOverlaps(x.df)
  }
  
  for(i.tmp in 1:2){
    x.df = cleanBigOverlapsQuery(x.df, rm.threshold = rm.threshold)
    x.df = cutSmallOverlapsQuery(x.df)
  }
  
  return(x.df)
  
}

#' Determine Small Overlaps
#'
#' This function identifies small overlaps between rows in a data frame.
#' It compares adjacent rows based on their overlap and 
#' removes the smaller overlap based on column 'V7' (length).
#' The function adds a new column 'rm.len' which indicates the length of the overlap removed.
#'
#' @param x.df A data frame with alignment.
#'               Expected to be sorted based on 'p.beg'.
#'
#' @return A data frame similar to the input but with column 'rm.len' added.
#
defineOverlappsQuery <- function(x.df){
  
  if(anyNA(x.df$V2) || anyNA(x.df$V3)){
    stop('defineOverlappsQuery: NA in query positions (V2/V3) in ', sum(is.na(x.df$V2) | is.na(x.df$V3)),
         ' row(s), e.g. ', x.df$V1[which(is.na(x.df$V2) | is.na(x.df$V3))[1]])
  }
  
  # if not sorted - SORT!
  if(is.unsorted(x.df$V2)){
    # Sort by the position in the reference
    x.df = x.df[order(-x.df$V7),]
    x.df = x.df[order(x.df$V2),]
  }
  
  # Empty alignment: nothing overlaps, but callers rely on the rm.len column
  if(nrow(x.df) == 0){
    x.df$rm.len = numeric(0)
    return(x.df)
  }
  
  x.df$rm.len = 0
  idx.overlap = which(x.df$V2[-1] <= x.df$V3[-nrow(x.df)])
  
  # x.df[c(irow, irow+1),]
  
  for(irow in idx.overlap){
    # We cut either irow or [irow+1]
    
    # Which row to cut
    icut = ifelse(x.df$V7[irow] > x.df$V7[irow + 1], irow + 1, irow)
    ibig = ifelse(x.df$V7[irow] > x.df$V7[irow + 1], irow, irow + 1)
    
    # Find left(value = 1) or right(value = -1) tails 
    # of irow(i.e., tail.irow) or [irow+1](i.e., tail.next), 
    # which are involved in the overlap
    tail.icut = ifelse((x.df$V2[icut] >= x.df$V2[ibig]) & 
                         (x.df$V2[icut] <= x.df$V3[ibig]), 
                       1, -1)
    
    # how much to cut
    ncut = length(intersect(x.df$V2[irow]:x.df$V3[irow],
                            x.df$V2[irow+1]:x.df$V3[irow+1]))
    # Remember the cut
    x.df$rm.len[icut] = ncut * tail.icut
  }
  
  # if(!sort.flaf){
  #   x.df[order(x.df[,new.col.name]),]
  #   x.df = x.df[,colnames(x.df) != new.col.name]
  # }
  
  
  return(x.df)
}


#' Clean Big Overlaps in Query Sequences in the alignment
#'
#' This function iteratively cleans rows in a data frame based on overlap criteria.
#' It uses the `defineOverlappsQuery` function to determine overlaps 
#' and removes rows based on the `rm.threshold`.
#' If the ovelaps is higher than 50% of length - remove.
#'
#' @param x.df A data frame containing overlap or alignment information.
#' @param rm.threshold A numeric value between 0 and 1 indicating the threshold for removing rows based on overlap criteria. Default is 0.5.
#'
#' @return A data frame after cleaning rows based on overlap criteria.
#'
cleanBigOverlapsQuery <- function(x.df, rm.threshold = 0.5){
  
  # Check if rm.threshold is between 0 and 1
  if (rm.threshold < 0 || rm.threshold > 1) {
    stop("Error: rm.threshold must be between 0 and 1.")
  }
  
  while(T){
    n.row = nrow(x.df)
    x.df = defineOverlappsQuery(x.df)
    x.df =  x.df[((abs(x.df$rm.len) / x.df$V7) <= rm.threshold) | (x.df$rm.len == 0),]
    if(n.row == nrow(x.df)) break
  }
  
  return(x.df)
}

#' Remove Small Overlaps in Query sequences
#'
#' The function identifies and processes peviously defined overlaps.
#'
#' @param x.df A data frame with the alignment
#'
#' @return A modified data frame without overlaps.
#' 
cutSmallOverlapsQuery <- function(x.df){
  
  # if(!isSorted(x.df$p.beg)) pokazAttention('2!!')
  
  idx.cut = which(x.df$rm.len != 0)
  idx.rm = rep(FALSE, nrow(x.df))
  for(irow in idx.cut){
    
    # print(info(x.df[irow,]))
    # if(x.df$dir[irow] == 1) stop('dir')
    
    adjustment <- x.df$rm.len[irow]  # sing says about "begin" or "end"
    # adjustment.dir <- ifelse(x.df$dir[irow] == 0, adjustment, (-1) * adjustment)
    n.symbols = abs(adjustment)
    
    # The overlap covers the whole query part of the row: nothing would remain -> remove the row
    # (cutting it would give NA positions, or an empty query with V2 > V3)
    if(n.symbols >= sum(seq2nt(x.df$V8[irow]) != '-')){
      idx.rm[irow] = TRUE
      next
    }
    
    if(adjustment > 0){
      # stop('3')
      # From the befinning!
      
      # Adjust strings in the alignment
      seq = seq2nt(x.df$V8[irow])
      aln.adjust = which(seq != '-')[n.symbols]
      x.df$V8[irow] = substr(x.df$V8[irow], (aln.adjust+1), nchar(x.df$V8[irow]))
      x.df$V9[irow] = substr(x.df$V9[irow], (aln.adjust+1), nchar(x.df$V9[irow]))
      
      # Adjust positions - query
      s.q.cut = seq2nt(x.df$V8[irow])
      adjustment.q = sum(s.q.cut != '-') - 1
      x.df$V2[irow] = x.df$V3[irow] - adjustment.q
      
      # Adjust positions - base
      s.b.cut = seq2nt(x.df$V9[irow])
      adjustment.b = sum(s.b.cut != '-') - 1
      x.df$V4[irow] = x.df$V5[irow] - adjustment.b * sign(0.5 - x.df$dir[irow])
      
    }
    if(adjustment < 0){
      # stop('4')
      # From the ending!
      
      # Adjust strings in the alignment
      seq = seq2nt(x.df$V8[irow])
      aln.adjust = tail(which(seq != '-'), n=n.symbols)[1]
      x.df$V8[irow] = substr(x.df$V8[irow], 1, (aln.adjust-1))
      x.df$V9[irow] = substr(x.df$V9[irow], 1, (aln.adjust-1))
      
      # Adjust positions
      
      s.q.cut = seq2nt(x.df$V8[irow])
      adjustment.q = sum(s.q.cut != '-') - 1
      x.df$V3[irow] = x.df$V2[irow] + adjustment.q
      
      # if(x.df$dir[irow] == 1) stop('dir')
      # Adjust positions - base
      s.b.cut = seq2nt(x.df$V9[irow])
      adjustment.b = sum(s.b.cut != '-') - 1
      x.df$V5[irow] = x.df$V4[irow] + adjustment.b * sign(0.5 - x.df$dir[irow])
    }
    
    x.df$V7[irow] = nchar(x.df$V8[irow])  # doesn't matter 8 or 9 here
    
    # print(x.df[irow, -c(8,9)])
    # if(x.df$V1[irow] == 'acc_10001|chr_1|part_157|780001') stop()
  }
  
  # Remove rows that were fully covered, or lost all nucleotides on the other (base) side
  idx.rm = idx.rm | !grepl('[^-]', x.df$V8) | !grepl('[^-]', x.df$V9)
  x.df = x.df[!idx.rm,]
  
  # Undate begin-eng positions
  x.df$p.beg <- ifelse(x.df$V4 < x.df$V5, x.df$V4, x.df$V5)
  x.df$p.end <- ifelse(x.df$V4 < x.df$V5, x.df$V5, x.df$V4)
  
  return(x.df)
}



#' Determine Small Overlaps
#'
#' This function identifies small overlaps between rows in a data frame.
#' It compares adjacent rows based on their overlap and 
#' removes the smaller overlap based on column 'V7' (length).
#' The function adds a new column 'rm.len' which indicates the length of the overlap removed.
#'
#' @param x.df A data frame with alignment.
#'               Expected to be sorted based on 'p.beg'.
#'
#' @return A data frame similar to the input but with column 'rm.len' added.
#
defineOverlapps <- function(x.df){
  
  # sort.flaf = isSorted(x.df$p.beg)
  # new.col.name = 'tmp'
  # if(!sort.flaf){
  #   x.df[,new.col.name] = 1:nrow(x.df)
  #   x.df[order(x.df$p.beg),]
  # }
  
  if(sum(c('p.beg', 'p.end') %in% colnames(x.df)) != 2){
    x.df$p.beg <- ifelse(x.df$V4 < x.df$V5, x.df$V4, x.df$V5)
    x.df$p.end <- ifelse(x.df$V4 < x.df$V5, x.df$V5, x.df$V4)
  }
  
  
  if(anyNA(x.df$p.beg) || anyNA(x.df$p.end)){
    stop('defineOverlapps: NA in base positions (V4/V5) in ', sum(is.na(x.df$p.beg) | is.na(x.df$p.end)),
         ' row(s), e.g. ', x.df$V1[which(is.na(x.df$p.beg) | is.na(x.df$p.end))[1]])
  }
  
  # if not sorted - SORT!
  if(is.unsorted(x.df$p.beg)){
    # Sort by the position in the reference
    x.df = x.df[order(-x.df$V7),]
    x.df = x.df[order(x.df$p.beg),]
  }
  
  # Empty alignment: nothing overlaps, but callers rely on the rm.len column
  if(nrow(x.df) == 0){
    x.df$rm.len = numeric(0)
    return(x.df)
  }
  
  x.df$rm.len = 0
  idx.overlap = which(x.df$p.beg[-1] <= x.df$p.end[-nrow(x.df)])

  if(length(idx.overlap) > 0){
    # Plain vectors + arithmetic overlap length (was length(intersect(V4:V5, ...)),
    # which allocated two integer ranges per overlapping pair). Same result.
    V4 = x.df$V4; V5 = x.df$V5; V7 = x.df$V7; pb = x.df$p.beg; pe = x.df$p.end
    b = pmin(V4, V5); e = pmax(V4, V5)
    rm.len = x.df$rm.len
    for(irow in idx.overlap){
      j = irow + 1L
      if(V7[irow] > V7[j]){ icut = j; ibig = irow } else { icut = irow; ibig = j }
      tail.icut = if((V4[icut] >= pb[ibig]) && (V4[icut] <= pe[ibig])) 1 else -1
      ncut = max(0L, min(e[irow], e[j]) - max(b[irow], b[j]) + 1L)
      rm.len[icut] = ncut * tail.icut
    }
    x.df$rm.len = rm.len
  }
  
  # if(!sort.flaf){
  #   x.df[order(x.df[,new.col.name]),]
  #   x.df = x.df[,colnames(x.df) != new.col.name]
  # }
  
  
  return(x.df)
}


#' Clean Big Overlaps in Base Sequences in the alignment
#'
#' This function iteratively cleans rows in a data frame based on overlap criteria.
#' It uses the `defineOverlappsQuery` function to determine overlaps 
#' and removes rows based on the `rm.threshold`.
#' If the ovelaps is higher than 50% of length - remove.
#'
#' @param x.df A data frame containing overlap or alignment information.
#' @param rm.threshold A numeric value between 0 and 1 indicating the threshold for removing rows based on overlap criteria. Default is 0.5.
#'
#' @return A data frame after cleaning rows based on overlap criteria.
#'
cleanBigOverlaps <- function(x.df, rm.threshold = 0.5){
  
  # Check if rm.threshold is between 0 and 1
  if (rm.threshold < 0 || rm.threshold > 1) {
    stop("Error: rm.threshold must be between 0 and 1.")
  }
  
  while(T){
    n.row = nrow(x.df)
    x.df = defineOverlapps(x.df)
    x.df =  x.df[((abs(x.df$rm.len) / x.df$V7) <= rm.threshold) | (x.df$rm.len == 0),]
    if(n.row == nrow(x.df)) break
  }
  
  return(x.df)
}

#' Remove Small Overlaps in Base sequences
#'
#' The function identifies and processes peviously defined overlaps.
#'
#' @param x.sk A data frame with the alignment
#'
#' @return A modified data frame without overlaps.
#' 
cutSmallOverlaps <- function(x.sk){
  
  # if(!isSorted(x.sk$p.beg)) pokazAttention('2!!')
  
  idx.cut = which(x.sk$rm.len != 0)
  idx.rm = rep(FALSE, nrow(x.sk))
  for(irow in idx.cut){
    
    # if(x.sk$dir[irow] == 1) stop('dir')
    
    adjustment <- x.sk$rm.len[irow]  # sing says about "begin" or "end"
    adjustment.dir <- ifelse(x.sk$dir[irow] == 0, adjustment, (-1) * adjustment)
    n.symbols = abs(adjustment)
    
    # The overlap covers the whole base part of the row: nothing would remain -> remove the row
    if(n.symbols >= sum(seq2nt(x.sk$V9[irow]) != '-')){
      idx.rm[irow] = TRUE
      next
    }
    
    if(adjustment > 0){
      # stop('3')
      # From the befinning!
      
      # Adjust strings in the alignment
      seq = seq2nt(x.sk$V9[irow])
      aln.adjust = which(seq != '-')[n.symbols]
      x.sk$V8[irow] = substr(x.sk$V8[irow], (aln.adjust+1), nchar(x.sk$V8[irow]))
      x.sk$V9[irow] = substr(x.sk$V9[irow], (aln.adjust+1), nchar(x.sk$V9[irow]))
      
      # Adjust positions
      s.q.cut = seq2nt(x.sk$V8[irow])
      adjustment.q = sum(s.q.cut != '-') - 1
      x.sk$V2[irow] = x.sk$V3[irow] - adjustment.q
      
      # x.sk$V2[irow] = x.sk$V2[irow] + adjustment.q * sign(adjustment)
      x.sk$V4[irow] = x.sk$V4[irow] + adjustment.dir
      
    }
    if(adjustment < 0){
      # stop('4')
      # From the ending!
      
      # Adjust strings in the alignment
      seq = seq2nt(x.sk$V9[irow])
      aln.adjust = tail(which(seq != '-'), n=n.symbols)[1]
      x.sk$V8[irow] = substr(x.sk$V8[irow], 1, (aln.adjust-1))
      x.sk$V9[irow] = substr(x.sk$V9[irow], 1, (aln.adjust-1))
      
      # Adjust positions
      
      s.q.cut = seq2nt(x.sk$V8[irow])
      adjustment.q = sum(s.q.cut != '-') - 1
      x.sk$V3[irow] = x.sk$V2[irow] + adjustment.q
      
      # x.sk$V3[irow] = x.sk$V3[irow] + adjustment.q * sign(adjustment)
      x.sk$V5[irow] = x.sk$V5[irow] + adjustment.dir
    }
    
    x.sk$V7[irow] = nchar(x.sk$V8[irow])
    
    # print(x.sk[irow, -c(8,9)])
    # if(x.sk$V1[irow] == 'acc_10001|chr_1|part_157|780001') stop()
  }
  
  # Remove rows that were fully covered, or lost all nucleotides on the other (query) side
  idx.rm = idx.rm | !grepl('[^-]', x.sk$V8) | !grepl('[^-]', x.sk$V9)
  x.sk = x.sk[!idx.rm,]
  
  # Undate begin-eng positions
  x.sk$p.beg <- ifelse(x.sk$V4 < x.sk$V5, x.sk$V4, x.sk$V5)
  x.sk$p.end <- ifelse(x.sk$V4 < x.sk$V5, x.sk$V5, x.sk$V4)
  
  return(x.sk)
}


#' Check Correspondence to Genome
#'
#' This function examines the alignment data and compares the end positions of synteny blocks
#' to the original genomes. It ensures that all positions remain accurate and were not distorted
#' during any insinuations in the alignment process.
#'
#' @param x A data frame containing alignment information.
#' @param base.fas.fw A character vector representing the forward base genome sequence.
#' @param base.fas.bw A character vector representing the backward base genome sequence.
#' @param query.fas A character vector representing the query genome sequence.
#' @param k An integer determining the length of the end positions to check. Default is 10.
#'
#' @return This function does not return a value. Instead, it stops with an error message 
#'         if any discrepancies are found in the end positions of the alignment.
#'
checkCorrespToGenome <- function(x, base.fas.fw, base.fas.bw, query.fas, k = 10){
  for(irow in seq_len(nrow(x))) {
    s1 = toupper(remainLastN(x[irow, 'V8'], k))
    s1 = gsub("\\-","",s1)
    
    if(nchar(s1) == 0){
      s2 = s1
    } else {
      s2 = toupper(paste0(query.fas[(-(nchar(s1)-1):0) + x[irow, 'V3']], collapse = ''))
    }
    
    if(s1 != s2 ){
      pokaz('Row', irow)
      pokaz(s1)
      pokaz(s2)
      stop('Checking the query not passed')
    }
    
    s1 = toupper(remainLastN(x[irow, 'V9'], k))
    s1 = gsub("\\-","",s1)
    if(x$dir[irow] == 0) {
      base.fas = base.fas.fw
    } else {
      base.fas = base.fas.bw
    }
    
    if(nchar(s1) == 0){
      s2 = s1
    } else {
      s2 = toupper(paste0(base.fas[(-(nchar(s1)-1):0) + x[irow, 'V5']], collapse = ''))
    }
    
    if(s1 != s2 ){
      pokaz('Row', irow)
      pokaz(s1)
      pokaz(s2)
      stop('Checking the base was not passed')
    }
  }
  
  checkLengths(x)
}

#' Check the length consistency of sequences in a data frame
#' @param x.gap A data frame with the alignment; aligned query and base sequences in columns 8 and 9.
checkLengths <- function(x.gap) {
  for(igap in seq_len(nrow(x.gap))) {
    s1 = x.gap[igap, 9]
    s1 = seq2nt(s1)
    s1 = s1[s1 != '-']
    n.s1 = length(s1)
    n.s2 = abs(x.gap$V5[igap] - x.gap$V4[igap]) + 1
    if(n.s1 != n.s2) stop(paste("Mismatch in BASE at row", igap, ": n.s1 =", n.s1, "n.s2 =", n.s2))
  }
  
  for(igap in seq_len(nrow(x.gap))) {
    s1 = x.gap[igap, 8]
    s1 = seq2nt(s1)
    s1 = s1[s1 != '-']
    n.s1 = length(s1)
    n.s2 = abs(x.gap$V3[igap] - x.gap$V2[igap]) + 1
    if(n.s1 != n.s2) stop(paste("Mismatch in QUERY at row", igap, ": n.s1 =", n.s1, "n.s2 =", n.s2))
  }
}


#' Traverse of blast results, to find the optimal path
#'
#' This function traverses a graph allowing the search in a last skipped window
#'
#' @param x.tmp A data frame containing graph information.
#' @param irow The current row index.
#' @param x.top The top x-coordinate (query)
#' @param y.top The top y-coordinate (base)
#' @param w.beg The beginning of the window (base)
#' @param w.end The end of the window (base)
#' @param visit.info A list containing traversal information.
#' @param forward Logical. If TRUE, the skipped window is not passed to the next step. Default is FALSE.
#'
#' @return A list containing updated traversal information.
#'
graphTraverseWnd <- function(x.tmp, irow, x.top, y.top, w.beg, w.end, visit.info,
                             forward = F) {
  
  # x.top = x.tmp$V3[1]
  # y.top = x.tmp$V5[1]
  # w.beg = 0
  # w.end = 0
  # 
  
  if(irow == nrow(x.tmp)) return(visit.info)
  
  # Find neighbours
  i.rem = -(1:irow)
  jrow = which(((x.tmp$V3[i.rem] - x.top) > 0) &
                 ((x.tmp$V5[i.rem] - y.top) > 0)) + irow
  
  x.over = x.top - x.tmp$V2[jrow]
  y.over = y.top - x.tmp$V4[jrow]
  max.over = pmax(ifelse(x.over > 0, x.over, 0), ifelse(y.over > 0, y.over, 0))
  w.pure = x.tmp$w[jrow] - 2 * max.over
  delta = (-x.over + max.over) + (-y.over + max.over)
  
  d = visit.info$d.to[irow] + delta - w.pure + max.over*2
  
  
  if((w.end -  w.beg) > 0){
    jrow.add =  which((x.tmp$V3[i.rem] > x.top) & 
                        (x.tmp$V5[i.rem] > w.beg) & 
                        (x.tmp$V4[i.rem] < w.end)) + irow 
    
    y.over = ifelse(x.tmp$V5[jrow.add] > w.end, 
                    x.tmp$V5[jrow.add] - w.end, 0) +  # up
      ifelse(x.tmp$V4[jrow.add] < w.beg, 
             w.beg - x.tmp$V4[jrow.add], 0)  # low
    x.over = x.top - x.tmp$V2[jrow.add]
    max.over = pmax(ifelse(x.over > 0, x.over, 0), y.over)
    w.pure = x.tmp$w[jrow.add] - 2 * max.over
    
    d.add = visit.info$d.to[irow] + (-x.over + max.over) - w.pure + max.over*2
    
    jrow = c(jrow, jrow.add)
    d = c(d, d.add)
  }
  
  if(length(jrow) == 0) return(visit.info)
  
  # Order neighbours
  order.neighbours <- order(d)
  d     <- d[order.neighbours]
  jrow  <- jrow[order.neighbours]
  
  for (j in 1:length(jrow)) {
    if(d[j] >= visit.info$d.to[jrow[j]]) next
    
    visit.info$d.to[jrow[j]] = d[j]
    visit.info$v.prev[jrow[j]] = irow
    
    if(x.tmp$V5[jrow[j]] > y.top){ 
      # New window
      w.beg.next = y.top
      w.end.next = x.tmp$V4[jrow[j]]
    } else {
      # Shrink previous window
      w.beg.next = w.beg
      w.end.next = x.tmp$V4[jrow[j]]
    }
    
    # Remove the window, if it's covered now
    if((w.end.next - w.beg.next < 250)){
      w.beg.next = 0
      w.end.next = 0
    }
    
    if(forward){
      w.beg.next = 0
      w.end.next = 0
    }
    
    visit.info = graphTraverseWnd(x.tmp, jrow[j], 
                                  x.tmp$V3[jrow[j]], 
                                  max(x.tmp$V5[jrow[j]], y.top), 
                                  w.beg.next, 
                                  w.end.next, 
                                  visit.info)
  }
  return(visit.info)
}

#' Reconstruct Path from Predecessor Vector
#'
#' This function reconstructs a path based on a given predecessor vector.
#' The path is determined by traversing the predecessor vector from end to start.
#'
#' @param predecessor A numeric vector containing the predecessor index for each position.
#'
#' @return A numeric vector indicating the reconstructed path.
#'
reconstructTraverse <- function(predecessor) {
  start = 1
  end = length(predecessor)
  path <- integer(0)
  while (!is.na(end)) {
    path <- c(end, path)
    if (end == start) break
    end <- predecessor[end]
  }
  return(path)
}


#' Initialize Visit Information for Graph Traversal in Bellman-Ford Algorithm
#'
#' This function prepares the initial structure required for the Bellman-Ford algorithm.
#' It initializes data structure with `v.prev` indicating the predecessor of each vertex,
#' and `d.to` indicating the distance to each vertex. At the start, `v.prev` is set to `NA`
#' for all vertices, indicating no predecessors, and `d.to` is set to `Inf` for all vertices,
#' indicating an infinite distance, except for the first vertex, which is set to 0.
#'
#' @param n An integer representing the number of vertices in the graph.
#' 
#' @return A list with two components:
#' \itemize{
#'   \item \code{v.prev}: A numeric vector of length `n`
#'                        representing the predecessor of each vertex.
#'   \item \code{d.to}: A numeric vector of length `n` representing 
#'                        distances to each vertex.
#' }
#' 
initVisitInfo <- function(n){
  if(n <= 1) stop('Number of visits should be positive')
  vist.info = list(v.prev = rep(NA, n),
                   d.to = rep(Inf, n))
  vist.info$d.to[1] = 0
  return(vist.info)
}

#' Remove Specified Columns from a Data Frame or Matrix
#'
#' @param x A data frame or matrix.
#' @param columnt.to.remove A numeric vector of column indices to remove. Default is c(8,9).
#' 
#' @return Modified data frame or matrix without the specified columns.
#' 
info <- function(x, columnt.to.remove = c(8,9)){
  return(x[,-columnt.to.remove])
}



#' Identify the Optimal Alignment Path in the Dencrease-Pos-Query (Down) Direction from the Synteny Block Begin
#'
#' This function identifies the optimal alignment path when base and query directions are the same (Plus).
#' 
#' It first flips the base and query positions and then uses the `pathUpPlus` function 
#' to determine the best alignment path.
#'
#' @param x.tmp A data frame containing alignment information.
#' 
#' @return An integer vector indicating the rows of x.tmp, which form the best alignment path.
#'
pathDownPlus <- function(x.tmp){
  
  # Flip base
  b.max = max(c(x.tmp$V4, x.tmp$V5)) + 1
  x.tmp$V4 = b.max - x.tmp$V4
  x.tmp$V5 = b.max - x.tmp$V5
  
  # Flip query
  q.max = max(c(x.tmp$V2, x.tmp$V3)) + 1
  x.tmp$V2 = q.max - x.tmp$V2
  x.tmp$V3 = q.max - x.tmp$V3
  
  # DON'T SORT
  # PLEASE NO SORTING AND NO CHANGES OF V4-V5
  
  # Get the best path
  idx.visit = pathUpPlus(x.tmp)
  
  return(idx.visit)
}

#' Identify the Optimal Alignment Path in the Dencrease-Pos-Query (Down) Direction from the Synteny Block Begin
#'
#' This function identifies the optimal alignment path when base and query directions are opposite (Minus).
#' It first flips the query positions and then uses the `pathUpPlus` function 
#' to determine the best alignment path.
#'
#' @param x.tmp A data frame containing alignment information.
#'
#' @return An integer vector indicating the rows of x.tmp, which form the best alignment path.
#'
pathDownMinus <- function(x.tmp){
  
  # Flip query
  q.max = max(c(x.tmp$V2, x.tmp$V3)) + 1
  x.tmp$V2 = q.max - x.tmp$V2
  x.tmp$V3 = q.max - x.tmp$V3
  
  # DON'T SORT
  # PLEASE NO SORTING AND NO CHANGES OF V4-V5
  
  # Get the best path
  idx.visit = pathUpPlus(x.tmp)
  
  return(idx.visit)
}


#' Identify the Optimal Alignment Path in the Increase-Pos-Query (Up) Direction from the Synteny Block End
#'
#' This function identifies the optimal alignment path when base and query directions are opposite (Minus). 
#' It first inverts the base positions and then utilizes the `pathUpPlus` function to determine the 
#' best alignment path.

#' @param x.tmp A data frame containing alignment information.
#'
#' @return An integer vector indicating the rows of x.tmp, which form the best alignment path.
#'
pathUpMinus <- function(x.tmp){
  
  # Flip base
  b.max = max(c(x.tmp$V4, x.tmp$V5)) + 1
  x.tmp$V4 = b.max - x.tmp$V4
  x.tmp$V5 = b.max - x.tmp$V5
  
  # DON'T SORT
  # PLEASE NO SORTING AND NO CHANGES OF V4-V5
  
  idx.visit = pathUpPlus(x.tmp)
  return(idx.visit)
}

#' Identify the Optimal Alignment Path in the Increase-Pos-Query (Up) Direction from the Synteny Block End
#'
#' This function identifies the optimal alignment path when base and query directions are the same (Plus).
#' 
#' @param x.tmp A data frame containing alignment information.
#'
#' @return An integer vector indicating the rows of x.tmp, which form the best alignment path.
#'
pathUpPlus <- function(x.tmp){
  
  # shave the initial order
  x.tmp$ord = 1:nrow(x.tmp)
  
  # Flip begin-end points
  idx.flip = x.tmp$V2 > x.tmp$V3
  tmp = x.tmp$V2[idx.flip]
  x.tmp$V2[idx.flip] = x.tmp$V3[idx.flip]
  x.tmp$V3[idx.flip] = tmp
  
  tmp = x.tmp$V4[idx.flip]
  x.tmp$V4[idx.flip] = x.tmp$V5[idx.flip]
  x.tmp$V5[idx.flip] = tmp
  
  x.tmp = x.tmp[order(x.tmp$V2),]
  
  # Add final destination
  x.tmp = rbind(x.tmp, 0)
  n.tmp = nrow(x.tmp)
  
  x.max = max(c(x.tmp$V2, x.tmp$V3)) + 1
  y.max = max(c(x.tmp$V4, x.tmp$V5)) + 1
  
  x.tmp$V2[n.tmp] = x.max
  x.tmp$V3[n.tmp] = x.max
  x.tmp$V4[n.tmp] = y.max
  x.tmp$V5[n.tmp] = y.max
  
  # Set up direction
  idx.dir = which(x.tmp$V5 < x.tmp$V4)
  tmp = x.tmp$V4[idx.dir]
  x.tmp$V4[idx.dir] = x.tmp$V5[idx.dir]
  x.tmp$V5[idx.dir] = tmp
  x.tmp$dir = 0
  x.tmp$dir[idx.dir] = 1
  
  # Run the traverse
  visit.info = initVisitInfo(nrow(x.tmp))
  visit.info = graphTraverseWnd(x.tmp, 1, x.tmp$V3[1], x.tmp$V5[1], 0, 0, visit.info)
  idx.visit = reconstructTraverse(visit.info$v.prev)  # Reconstruct the optimal path
  idx.visit = idx.visit[-c(1, length(idx.visit))]
  # idx.visit = idx.visit[-c(length(idx.visit))]  # Remain the anchor
  
  
  # Return previous order
  idx.visit = x.tmp$ord[idx.visit]
  
  return(idx.visit)
}



#' Get Correspondence of Query coordinates to Base Coordinates
#'
#' This function determines the correspondence of positions from the alignment.
#'
#' @param x A data frame or matrix containing alignment information.
#' @param base.len An integer representing the length of the base sequence.
#'
#' @return A numeric vector indicating the correspondence of positions between the sequences.
#' Positive values indicate direct correspondence, while negative values indicate reverse correspondence.
#'
getCorresp2BaseSign <- function(x, base.len){

  pos.corresp = rep(0, base.len)
  # Pull columns out once (per-row data.frame $ access was ~2.4% self-time on its own).
  V8 <- x$V8; V9 <- x$V9; V2 <- x$V2; V3 <- x$V3; V4 <- x$V4; V5 <- x$V5; xdir <- x$dir
  dash <- as.raw(45L)  # '-'
  for(irow in seq_len(nrow(x))){

    # Non-gap masks straight from bytes: charToRaw(s) != '-' is byte-identical to
    # seq2nt(s) != '-' (strsplit) for ASCII sequences but ~11x faster (no character-vector
    # allocation). seq2nt was the top hot spot of comb_01 via this function.
    mask.q = charToRaw(V8[irow]) != dash
    mask.b = charToRaw(V9[irow]) != dash
    aln.len = length(mask.q)

    # Occupied positions in query
    positions.q = rep(0, aln.len)
    positions.q[mask.q] = V2[irow]:V3[irow]

    # Occupied positions in base
    positions.b = rep(0, aln.len)
    positions.b[mask.b] = V4[irow]:V5[irow] * sign(0.5 - xdir[irow])

    positions.q = positions.q[positions.b != 0]
    positions.b = positions.b[positions.b != 0]
    pos.corresp[abs(positions.b)] = positions.q * sign(positions.b)

  }

  return(pos.corresp)
}

#' Set Direction for Synteny Blocks in the  Alignment
#'
#'
#' @param x A data frame containing alignment information with columns 'V4' and 'V5' indicating positions.
#' @param base.len An integer representing the length of the base sequence used in the alignment.
#'
#' @return A modified data frame with an additional column 'dir' indicating the direction (0 for forward, 1 for reverse).
#'
setDir <- function(x, base.len){
  # direction
  x$dir = c()
  idx.dir = x[,'V5'] < x[,'V4']
  pos1 = base.len - x[idx.dir,'V5'] + 1
  pos2 = base.len - x[idx.dir,'V4'] + 1
  
  x[idx.dir,'V5'] <- base.len - x[idx.dir,'V5'] + 1
  x[idx.dir,'V4'] <- base.len - x[idx.dir,'V4'] + 1
  x[, 'dir'] = 0
  x[idx.dir, 'dir'] = 1
  
  return(x)
}

#' Extract the Last N Characters from a String
#'
#' This function extracts the last `n` characters from the provided string `x`.
#'
#' @param x A character string from which the last `n` characters will be extracted.
#' @param n An integer specifying the number of characters to extract from the end of the string.
#'
#' @return A character string containing the last `n` characters of `x`.
#
remainLastN <- function(x, n){
  substr(x, nchar(x)-n+1, nchar(x))
}


#' Extract information from a preference combination string
#'
#' This function takes a string in the format `accName_queryChr_baseChr` and 
#' splits it into its components, returning the accession (`acc`), 
#' the query chromosome (`query.chr`), and the base chromosome (`base.chr`).
#'
#' @param pref.comb A character string in the format `acc_queryChr_baseChr`.
#'
#' @return A list with the following components:
#'   \describe{
#'     \item{acc}{The accession prefix, everything before the last two parts of the string.}
#'     \item{query.chr}{The query chromosome, the second to last part of the string.}
#'     \item{base.chr}{The base chromosome, the last part of the string.}
#'   }
pref2info <- function(pref.comb){
  parts <- strsplit(pref.comb, "_")[[1]]
  
  query.chr <- parts[length(parts) - 1]
  base.chr <- parts[length(parts)]
  parts = parts[-c(length(parts) - 1, length(parts))]
  acc <- paste0(parts, collapse = '_')
  return(list(acc = acc,
              query.chr = query.chr,
              base.chr = base.chr))
}



#' Save blocks, which are removed from the synteny as not in the correct place
#'
#' These blocks are suspects for translocations, they are checked after the pangenome is built.
#'
#' @param x BLAST hits of parts, all of them.
#' @param x.major Major hits with block.id and dir.
#' @param remain.block IDs of blocks, which remain in the synteny.
#' @param file.suspect Output rds file.
#' @param gap.locus Hits of one part farther than this are different loci.
#' @return data.frame with q.beg q.end r.beg r.end dir n.parts n.uniq
#'
saveSuspects <- function(x, x.major, remain.block, file.suspect, gap.locus = 5000){
  
  x.sus = data.frame(q.beg = integer(0), q.end = integer(0), r.beg = integer(0), r.end = integer(0),
                     dir = integer(0), n.parts = integer(0), n.uniq = integer(0))
  
  block.rm = setdiff(unique(x.major$block.id), remain.block)
  if(length(block.rm) > 0){
    
    # Number of loci for every part in the reference chromosome (copy number).
    # Only hits not shorter than a half of the best hit of the part
    y = x[, c('V1', 'p.beg', 'V7')]
    y = y[y$V7 >= 0.5 * ave(y$V7, y$V1, FUN = max),,drop=F]
    y = y[order(y$V1, y$p.beg),,drop=F]
    idx.new = c(T, (y$V1[-1] != y$V1[-nrow(y)]) | (diff(y$p.beg) > gap.locus))
    n.loci = tapply(idx.new, y$V1, sum)
    
    y = x.major[x.major$block.id %in% block.rm,,drop=F]
    y$uniq = (n.loci[y$V1] == 1) * 1
    x.sus = data.frame(q.beg   = as.integer(tapply(y$V2,    y$block.id, min)),
                       q.end   = as.integer(tapply(y$V3,    y$block.id, max)),
                       r.beg   = as.integer(tapply(y$p.beg, y$block.id, min)),
                       r.end   = as.integer(tapply(y$p.end, y$block.id, max)),
                       dir     = as.integer(tapply(y$dir,   y$block.id, function(d) (mean(d) > 0.5) * 1)),
                       n.parts = as.integer(tapply(y$uniq,  y$block.id, length)),
                       n.uniq  = as.integer(tapply(y$uniq,  y$block.id, sum)))
  }
  
  saveRDS(x.sus, file.suspect)
  return(invisible(x.sus))
}
