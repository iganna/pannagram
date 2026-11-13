mergeOverlaps <- function(breaks){
  
  # Input validation: check if the input is a data frame
  if (!is.data.frame(breaks)) {
    stop("Input must be a data frame.")
  }
  
  # Input validation: check if the data frame is empty
  if (nrow(breaks) == 0) {
    warning("Input data frame is empty.")
    return(breaks)
  }
  
  # Input validation: check if the required columns are present
  required_cols <- c('idx.beg', 'idx.end')
  if (!all(required_cols %in% colnames(breaks))) {
    stop("The input data frame must contain the following columns: 'idx.beg', 'idx.end'.")
  }
  
  # Input validation: check if 'idx.beg' and 'idx.end' are numeric
  if (!is.numeric(breaks$idx.beg) || !is.numeric(breaks$idx.end)) {
    stop("'idx.beg' and 'idx.end' must be numeric.")
  }
  
  # ---- Merge coverage ----
  n.init = nrow(breaks)
  breaks = breaks[,c('idx.beg', 'idx.end')]
  
  breaks = breaks[order(-breaks$idx.end),]
  breaks = breaks[order(breaks$idx.beg),]
  
  breaks$id = 1:nrow(breaks)
  
  breaks = breaks[!duplicated(breaks[, c('idx.beg', 'idx.end')]),]
  breaks$cnt = c(breaks$id[-1], n.init+1) - breaks$id
  if(!(sum(breaks$cnt) == n.init)) stop('Checkpoint1')
  if (any(breaks$cnt < 0)) stop('Checkpoint2')
  
  breaks <- breaks[order(-breaks$idx.end), ]
  breaks <- breaks[order(breaks$idx.beg), ]
  
  
  # Merge overlaps: rows are sorted by idx.beg, so a row joins the current group
  # when it begins not later than the furthest end seen so far (one pass instead
  # of the iterative pairwise merging; the groups are the same)
  idx.end.max = cummax(breaks$idx.end)
  idx.new = c(TRUE, breaks$idx.beg[-1] > idx.end.max[-nrow(breaks)])
  gr = cumsum(idx.new)
  idx.last = c(which(idx.new)[-1] - 1, nrow(breaks))
  
  cnt.gr = rowsum(breaks$cnt, gr, reorder = FALSE)[,1]
  breaks = breaks[idx.new,]
  breaks$cnt = as.numeric(cnt.gr)
  breaks$idx.end = idx.end.max[idx.last]
  
  if(is.unsorted(breaks$idx.beg)) stop('Chrckpoint sorted 1')
  if(is.unsorted(breaks$idx.end)) stop('Chrckpoint sorted 2')
  
  breaks$len = breaks$idx.end - breaks$idx.beg + 1
  
  return(breaks)
}


mergeOverlapsTolerance <- function(breaks, 
                                   len.tol = 0.95,
                                   dist.tol = 0.5,
                                   member.tol = 0.5){
  
  # Input validation: check if the input is a data frame
  if (!is.data.frame(breaks)) {
    stop("Input must be a data frame.")
  }
  
  # Input validation: check if the data frame is empty
  if (nrow(breaks) == 0) {
    warning("Input data frame is empty.")
    return(breaks)
  }
  
  # Input validation: check if the required columns are present
  required_cols <- c('idx.beg', 'idx.end')
  if (!all(required_cols %in% colnames(breaks))) {
    stop("The input data frame must contain the following columns: 'idx.beg', 'idx.end'.")
  }
  
  # Input validation: check if 'idx.beg' and 'idx.end' are numeric
  if (!is.numeric(breaks$idx.beg) || !is.numeric(breaks$idx.end)) {
    stop("'idx.beg' and 'idx.end' must be numeric.")
  }
  
  # ---- Merge coverage ----
  n.init = nrow(breaks)
  # Keep the untouched per-accession rows BEFORE the columns are dropped: after the
  # overlap merge below, len.acc holds only the MAX over the accessions of a merged
  # interval. That max is the right size to RESERVE, but a poor statistic to COMPARE
  # two breaks by -- one accession whose insertion is a few bp longer than its
  # neighbours' shifts the ratio and can push a genuine pair below len.tol. We
  # recompute a robust representative length from these rows once intervals are final,
  # and use the accession column to tell a real second event from alignment noise.
  has.acc = 'acc' %in% colnames(breaks)
  breaks.rows = breaks[, c('idx.beg', 'idx.end', 'len.acc',
                           if (has.acc) 'acc'), drop = FALSE]
  breaks = breaks[,c('idx.beg', 'idx.end', 'len.acc')]

  breaks <- breaks[order(breaks$idx.beg,
                         -breaks$idx.end,
                         -breaks$len.acc), ]
  
  breaks$id = 1:nrow(breaks)
  
  # Remove duplicates
  idx.keep = c(T, diff(breaks$idx.beg) != 0 | diff(breaks$idx.end) != 0)
  breaks = breaks[idx.keep,]
  
  breaks$cnt = c(breaks$id[-1], n.init+1) - breaks$id
  if(!(sum(breaks$cnt) == n.init)) stop('Checkpoint1')
  if (any(breaks$cnt < 0)) stop('Checkpoint2')
  
  
  # Merge overlaps: rows are sorted by idx.beg, so a row joins the current group
  # when it begins not later than the furthest end seen so far (one pass instead
  # of the iterative pairwise merging; the groups are the same)
  idx.end.max = cummax(breaks$idx.end)
  idx.new = c(TRUE, breaks$idx.beg[-1] > idx.end.max[-nrow(breaks)])
  gr = cumsum(idx.new)
  idx.last = c(which(idx.new)[-1] - 1, nrow(breaks))
  
  cnt.gr = rowsum(breaks$cnt, gr, reorder = FALSE)[,1]
  len.acc.gr = sapply(split(breaks$len.acc, gr), max)
  breaks = breaks[idx.new,]
  breaks$cnt = as.numeric(cnt.gr)
  breaks$idx.end = idx.end.max[idx.last]
  breaks$len.acc = unname(len.acc.gr)
  
  # ---- Representative length per (merged) interval ----
  # Assign every original row to the interval that swallowed it, drop the small
  # indels that share the window with a big insertion (< half of the max), and
  # take the median of what is left. On a clean interval this equals the max; on
  # a ragged one it ignores the single longest outlier.
  k = findInterval(breaks.rows$idx.beg, breaks$idx.beg)
  k[k < 1] = 1
  # Median per group with one sort (the same values as median() in every group).
  # For integer lengths (a+b)/2 is exactly what median() gives; otherwise median() itself.
  if(all(breaks.rows$len.acc == round(breaks.rows$len.acc))){
    idx.ord = order(k, breaks.rows$len.acc)
    k.ord = k[idx.ord]
    len.ord = breaks.rows$len.acc[idx.ord]
    idx.last = c(k.ord[-1] != k.ord[-length(k.ord)], TRUE)
    len.max = rep(len.ord[idx.last], tabulate(cumsum(c(TRUE, idx.last[-length(idx.last)]))))
    idx.keep = len.ord >= 0.5 * len.max
    k.ord = k.ord[idx.keep]
    len.ord = as.numeric(len.ord[idx.keep])
    gr.first = which(c(TRUE, k.ord[-1] != k.ord[-length(k.ord)]))
    gr.n = diff(c(gr.first, length(k.ord) + 1))
    i.mid = gr.first + (gr.n - 1) %/% 2
    rep.len = ifelse(gr.n %% 2 == 1, len.ord[i.mid], (len.ord[i.mid] + len.ord[i.mid + (gr.n %% 2 == 0)]) / 2)
    names(rep.len) = k.ord[gr.first]
  } else {
    grp = split(breaks.rows$len.acc, k)
    rep.len = vapply(grp, function(v){
      v = v[v >= 0.5 * max(v)]
      stats::median(v)
    }, numeric(1))
  }
  breaks$len.rep = breaks$len.acc
  pos = as.integer(names(rep.len))
  ok = pos >= 1 & pos <= nrow(breaks)
  breaks$len.rep[pos[ok]] = rep.len[ok]
  
  # ---- Accessions that substantially belong to each interval ----
  # A break may list an accession that contributes only a couple of nucleotides
  # there while all of its actual sequence sits in the neighbouring break. That is
  # alignment noise, not evidence of two independent events, so membership is
  # counted only above member.tol of the interval's representative length.
  acc.sets = vector('list', nrow(breaks))
  if (has.acc) {
    rows.by = split(seq_len(nrow(breaks.rows)), k)
    # By the index, not by the name: a lookup by name scans the whole list
    gr.names = as.integer(names(rows.by))
    for (i.gr in seq_along(rows.by)) {
      pp = gr.names[i.gr]
      if (pp < 1 || pp > nrow(breaks)) next
      rr = rows.by[[i.gr]]
      keep = breaks.rows$len.acc[rr] >= member.tol * breaks$len.rep[pp]
      acc.sets[[pp]] = unique(breaks.rows$acc[rr][keep])
    }
  }
  
  len.max.sv = 15000
  gap.max = 5000
  
  # Columns as plain vectors: the loop below touches them many times
  n.br = nrow(breaks)
  v.merge = rep(0, n.br)
  v.len.acc = breaks$len.acc
  v.len.rep = breaks$len.rep
  v.beg = breaks$idx.beg
  v.end = breaks$idx.end
  if(n.br > 1){
    for(i in 1:(n.br-1)){
      if(v.len.acc[i] > len.max.sv)  next
      
      for(j in (i+1):n.br){
        len.sim = min(v.len.rep[i], v.len.rep[j]) / 
          max(v.len.rep[i], v.len.rep[j])
        
        gap =  (v.beg[j] - v.end[i] + 1)
        if(gap > gap.max) break
        
        dist.sim = gap / max(v.len.acc[i], v.len.acc[j])
        if(dist.sim > dist.tol) break
        
        if(len.sim >= len.tol){
          # Refuse to merge when one accession substantially occupies more than one
          # of the intervals being joined: that is two real events, not one split.
          if (!has.acc || !any(duplicated(unlist(acc.sets[i:j])))) {
            v.merge[i:j] = 1
          }
        }
      }
    }  
  }
  breaks$merge = v.merge
  
  
  if(sum(breaks$merge) > 0){
    df.merges = findOnes((breaks$merge > 0) * 1)
    breaks.add = data.frame(matrix(0, nrow = nrow(df.merges), 
                                   ncol = ncol(breaks),
                                   dimnames = list(NULL, colnames(breaks))))
    for(irow in 1:nrow(df.merges)){
      breaks.add$idx.beg[irow] = breaks$idx.beg[df.merges$beg[irow]]
      breaks.add$idx.end[irow] = breaks$idx.end[df.merges$end[irow]]
      breaks.add$len.acc[irow] = max(breaks$len.acc[df.merges$beg[irow]:
                                                      df.merges$end[irow]])
      breaks.add$len.rep[irow] = max(breaks$len.rep[df.merges$beg[irow]:
                                                      df.merges$end[irow]])
      breaks.add$cnt[irow] = sum(breaks$cnt[df.merges$beg[irow]:
                                                  df.merges$end[irow]])
      breaks.add$id = breaks.add$idx.beg
      
      breaks$merge[df.merges$beg[irow]:df.merges$end[irow]] = irow
    }
    breaks = rbind(breaks[breaks$merge == 0,], breaks.add)
    
    breaks <- breaks[order(breaks$idx.beg,
                           -breaks$idx.end,
                           -breaks$len.acc), ]
  }
  
  
  if(is.unsorted(breaks$idx.beg)) stop('Chrckpoint sorted 1')
  if(is.unsorted(breaks$idx.end)) stop('Chrckpoint sorted 2')
  
  breaks$len = breaks$idx.end - breaks$idx.beg + 1
  
  return(breaks)
}


solveLong2 <- function(breaks, breaks.init, len.max) {
  # Identify breaks where the length exceeds the len.max
  idx.to.solve = which(breaks$len > len.max)
  
  breaks.init$id <- seq_len(nrow(breaks.init))
  
  idx.rem.init <- c()
  for (irow in idx.to.solve) {
    pokaz(irow)
    pos.b <- breaks$idx.beg[irow]
    pos.e <- breaks$idx.end[irow]
    n <- pos.e - pos.b + 1
    
    # Select initial breaks that fit within the current merged break
    breaks.tmp <- breaks.init[(breaks.init$idx.beg >= pos.b) & (breaks.init$idx.end <= pos.e),]
    
    # Remove some breaks pased on idx
    breaks.tmp.len = pos.e - pos.b + 1
    pos.cov = rep(0, breaks.tmp.len)
    for(irow in 1:nrow(breaks.tmp)){
      irow.idx = (breaks.tmp$idx.beg[irow]:breaks.tmp$idx.end[irow]) - pos.b + 1
      pos.cov[irow.idx] = pos.cov[irow.idx] + 1
    }
    
    removed = removePositionsOverlap(pos.cov, len.max)
    idx.rem = c()
    for(i.pos in removed){
      pos.remove = i.pos - 1 + pos.b  
      idx.rem = c(idx.rem, which((breaks.tmp$idx.beg <= pos.remove) & (breaks.tmp$idx.end >= pos.remove)))
    }
    idx.rem = unique(idx.rem)
    idx.rem.init = c(idx.rem.init, breaks.tmp[idx.rem,]$id)
    
  }
  
  return(idx.rem.init)
}

removePositionsOverlap  <- function(pos.cov, len.max) {
  # Remove minimum of sequences to split into streaches of 25000
  n <- length(pos.cov)
  
  # a[1] = dummy 0 on the left
  # a[2..n+1] = original array
  # a[n+2] = dummy 0 on the right
  a <- c(0, pos.cov, 0)
  
  dp <- rep(0, n + 2)
  prev_pos <- rep(-1, n + 2)
  
  # deque implemented with arrays head..tail, storing indices of positions in dp
  q <- integer(n + 2)
  head <- 1
  tail <- 1
  q[1] <- 1   # index of the left dummy position
  
  # i = 2..n+2 corresponds to original positions 1..n and the right dummy position
  for (i in 2:(n + 2)) {
    # remove positions that are too far:
    # (i-1) - (j-1) > len.max  <=>  j < i - len.max
    while (head <= tail && q[head] < i - len.max) {
      head <- head + 1
    }
    
    best_j <- q[head]
    dp[i] <- dp[best_j] + a[i]
    prev_pos[i] <- best_j
    
    while (head <= tail && dp[q[tail]] >= dp[i]) {
      tail <- tail - 1
    }
    tail <- tail + 1
    q[tail] <- i
  }
  
  # reconstruct removed positions
  removed <- integer()
  cur <- n + 2
  while (cur != 1) {
    if (cur != n + 2) {
      # convert index from R-model back to array position: cur -> cur - 1
      removed <- c(cur - 1, removed)
    }
    cur <- prev_pos[cur]
  }

  return(removed)
}


#' Find Breaks in a Vector
#'
#' This function identifies breaks in the input vector `v`, detects blocks based 
#' on ranks, and creates a data frame of the break points. It filters blocks based 
#' on specific conditions and adds attributes like accuracy and lengths to the result.
#'
#' @param v A numeric vector to analyze.
#' 
findBreaks <- function(v, acc) {
  # `acc` used to be read from the caller's global environment (df$acc <- acc below).
  # That silently works only while the caller is a top-level loop; the moment the loop
  # body moves into a function - as it did when comb_11 was parallelised - the lookup
  # fails with "object 'acc' not found" inside each worker.
  v[is.na(v)] = 0
  # Remove zeros and retain indices
  v.idx <- 1:length(v)
  i.rm = v != 0
  v.idx <- v.idx[i.rm]
  v <- v[i.rm]

  # A fully-absent accession (all zeros) has no breaks.
  if(length(v) == 0){
    return(data.frame(
      val.beg = numeric(0), val.end = numeric(0),
      idx.beg = numeric(0), idx.end = numeric(0),
      acc     = character(0), len.acc = numeric(0), len.comb = numeric(0)
    ))
  }

  # Rank the values and adjust for negative ranks
  v.r <- rank(abs(v))
  v.r[v < 0] <- v.r[v < 0] * (-1)
  
  # Find continuous blocks in ranked data
  v.b <- findRuns(v.r)
  
  # Assign start and end values and their indices
  v.b$v.beg <- v[v.b$beg]
  v.b$v.end <- v[v.b$end]
  v.b$i.beg <- v.idx[v.b$beg]
  v.b$i.end <- v.idx[v.b$end]
  
  # Initialize an array for block accumulation (indexed by abs() below, so it
  # must be sized by the max ABSOLUTE value, not the signed max).
  blocks.acc <- rep(0, max(abs(v)))
  for(irow in 1:nrow(v.b)) {
    blocks.acc[abs(v.b$v.beg[irow]):abs(v.b$v.end[irow])] <- irow
  }
  
  # Identify breaks where consecutive values differ by more than 1
  i.br.acc <- which(abs(diff(v)) != 1)
  if(length(i.br.acc) == 0){
    df <- data.frame(
      val.beg  = numeric(0),
      val.end  = numeric(0),
      idx.beg  = numeric(0),
      idx.end  = numeric(0),
      acc      = character(0),
      len.acc  = numeric(0),
      len.comb = numeric(0)
    )
    
  } else {
    df <- data.frame(
      val.beg = v[i.br.acc],
      val.end = v[i.br.acc + 1],
      idx.beg = v.idx[i.br.acc],
      idx.end = v.idx[i.br.acc + 1]
    )
    
    # Filter based on blocks
    df <- df[blocks.acc[abs(df$val.beg)] == blocks.acc[abs(df$val.end)],]
    
    # All jumps are between blocks: no breaks, same empty template as above
    if(nrow(df) == 0){
      return(data.frame(
        val.beg = numeric(0), val.end = numeric(0),
        idx.beg = numeric(0), idx.end = numeric(0),
        acc     = character(0), len.acc = numeric(0), len.comb = numeric(0)
      ))
    }
    
    # Add attributes: accuracy and lengths
    df$acc <- acc
    df$len.acc <- abs(df$val.end - df$val.beg) - 1
    df$len.comb <- abs(df$idx.end - df$idx.beg) - 1
  }
 
  return(df)
}
