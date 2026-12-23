# Dotplots

#' Create a Dotplot for Two Nucleotide Sequences
#'
#' @description
#' `dotplot` generates a dotplot to visualize the relationship between two nucleotide sequences.
#' It compares two nucleotide sequences, represented as character vectors, using
#' a specified window size and a minimum number of matches. The function produces a graphical
#' representation with colored tiles, showing areas of similarity and differences
#' between the two sequences, including both forward (dark) and reverse complement (pink) alignments.
#' The color intensity of each tile reflects the number of matches within the specified window size.
#'
#' @param seq1 A character vector representing the first nucleotide sequence.
#' @param seq2 A character vector representing the second nucleotide sequence.
#' @param wsize Window size for the comparison (an integer). This specifies the length of
#' the sequence segment to be compared at each position.
#' @param nmatch Minimum number of matches required within the window (an integer). This
#' defines the threshold for considering a match significant.
#'
#' @return A ggplot object representing the dotplot. 
#'
#' @examples
#' # Example usage:
#' seq1 <- c("A", "C", "G", "T", "A", "C", "G", "T", "A", "C", "G", "T")
#' seq2 <- c("T", "G", "C", "A", "T", "G", "C", "A", "T", "G", "C", "A")
#' p <- dotplot(seq1, seq2, wsize = 3, nmatch = 2)
#' p
#'
#' @export
#'
dotplot <- function(seq1, seq2, wsize=15, nmatch=12) {
  
  seq1 <- prepareNtSeq(seq1)
  seq2 <- prepareNtSeq(seq2)
  if(wsize < nmatch) stop('wsize must be larger than nmatch')
  
  # Remove gaps
  seq1 = seq1[seq1 != '-']
  seq2 = seq2[seq2 != '-']
  
  if((length(seq1) < wsize) || (length(seq2) < wsize)){
    stop(paste0('Sequences must be at least wsize (', wsize, ') nucleotides long, lengths: ', 
                length(seq1), ', ', length(seq2)))
  }
  
  seq2.rc = revCompl(seq2)
  
  result = dotHits(seq1, seq2, wsize, nmatch)
  
  result.rc = dotHits(seq1, seq2.rc, wsize, nmatch)
  result.rc$values = -result.rc$values
  result.rc$col = length(seq2) - result.rc$col - wsize + 2
  result = rbind(result.rc, result)
  result = rbind(result, data.frame(row = 1, col = length(seq2) - wsize + 1, values=0))
  
  len1 = length(seq1) - wsize + 2
  len2 = length(seq2) - wsize + 2
  
  result = result[order(result$values),]
  result = result[order(abs(result$values)),]
  
  # pokaz(len1, len2, max(result$row), max(result$col))
  p = invisible(
        ggplot(result, aes(x = row, y = col, fill = values, color = values)) +
        geom_tile(width = 1, height = 1, linewidth = 0.5) +
        xlab(NULL) + ylab(NULL) +
        # xlim(c(0, len1)) +
        # ylim(c(0, len2)) +
        theme_minimal() + coord_fixed() +
        scale_x_continuous(expand = c(0, 0), limits = c(0, len1)) + 
        scale_y_continuous(expand = c(0, 0), limits = c(0, len2)) +
        scale_fill_gradient2(low = "#CE1F6A", mid = "white", high = "#27374D",
                             breaks = c(-wsize, 0, wsize)) +
        scale_color_gradient2(low = "#CE1F6A", mid = "white", high = "#27374D",
                              breaks = c(-wsize, 0, wsize)) +
        theme(panel.border = element_rect(colour = "grey", fill = NA, size = 1)) +
        # guides(fill = FALSE, color = FALSE) + 
        theme(legend.position = "none") +
        annotate('text', x = len1/2, y = len2, 
                 label = paste('(',wsize,',',nmatch, ')', sep = ''), 
                 vjust = 1.2, hjust = 0.5)
    )
    
  # p
  return(p )
}


#' Create a Dotplot for Two Protein Sequences
#'
#' @param seq1 A character vector representing the first sequence.
#' @param seq2 A character vector representing the second sequence.
#' @param wsize Window size for the comparison (an integer).
#' @param nmatch Minimum number of matches required within the window (an integer).
#'
#' @return A ggplot object representing the dotplot.
#' @export
dotprot <- function(seq1, seq2, wsize=10, nmatch=5) {
  
  if(wsize < nmatch) stop('wsize must be larger than nmatch')
  
  seq1 <- prepareNtSeq(seq1)
  seq2 <- prepareNtSeq(seq2)
  
  # Remove gaps
  seq1 = seq1[seq1 != '-']
  seq2 = seq2[seq2 != '-']
  
  if((length(seq1) < wsize) || (length(seq2) < wsize)){
    stop(paste0('Sequences must be at least wsize (', wsize, ') residues long, lengths: ', 
                length(seq1), ', ', length(seq2)))
  }
  
  mx1 = toupper(seq2mx(seq1, wsize))
  mx2 = toupper(seq2mx(seq2, wsize))
  
  result = mxComp.a(mx1, mx2, wsize, nmatch)
  result = rbind(result, data.frame(row=1, col=length(seq2)-1, values=0))
  
  len1 = length(seq1)
  len2 = length(seq2)
  
  p = invisible(
    ggplot(result, aes(x = row, y = col, fill = values, color = values)) +
      geom_tile(width = 1, height = 1, linewidth = 0.5) +
      xlab(NULL) + ylab(NULL) +
      # xlim(c(0, len1)) +
      # ylim(c(0, len2)) +
      theme_minimal() + coord_fixed() +
      scale_x_continuous(expand = c(0, 0), limits = c(0, length(seq1))) + 
      scale_y_continuous(expand = c(0, 0), limits = c(0, length(seq2))) +
      scale_fill_gradient2(low = "white", mid = "#4C7B8B", high = "#27374D",
                           breaks = c(-wsize, 0, wsize)) +
      scale_color_gradient2(low = "white", mid = "#4C7B8B", high = "#27374D",
                            breaks = c(-wsize, 0, wsize)) +
      theme(panel.border = element_rect(colour = "grey", fill = NA, linewidth = 1)) +
      guides(fill = FALSE, color = FALSE) + 
      annotate('text', x = len1/2, y = len2, 
               label = paste('(',wsize,',',nmatch, ')', sep = ''), 
               vjust = 1.2, hjust = 0.5)
  )
  
  # p
  return(p )
}

#' Generate a Dotplot for One Nucleotide Sequence
#' 
#' @description
#' `dotself` creates a dotplot to visualize the self-comparison of a single nucleotide sequence.
#' The plot consists of two triangles: forward and reverse-complement.
#' 
#' @param seq A character vector representing the nucleotide sequence.
#' @param wsize Window size for the comparison (an integer). 
#' @param nmatch Minimum number of matches required within the window (an integer). 
#' @param return.mx Logical; if TRUE, return a list with the hits (`val`) and the axis limit (`dim`) instead of the plot.
#' 
#' @return A ggplot object representing the self-comparison dotplot.
#' 
#' @examples
#' # Example usage:
#' seq <- c("A", "C", "G", "T", "A", "C", "G", "T", "A", "C", "G", "T")
#' p <- dotself(seq, wsize = 3, nmatch = 2)
#' p
#' 
#' @export

dotself <- function(seq, wsize=15, nmatch=12, return.mx=F) {
  
  if(wsize < nmatch) stop('wsize must be larger than nmatch')
  
  seq <- prepareNtSeq(seq)
  
  # Remove gaps
  seq = seq[seq != '-']
  if(length(seq) < wsize){
    stop(paste0('Sequence must be at least wsize (', wsize, ') nucleotides long, length: ', length(seq)))
  }
  seq.rc = revCompl(seq)
  seq.len = length(seq)
  
  result = dotHits(seq, seq, wsize, nmatch)
  result.rc = dotHits(seq, seq.rc, wsize, nmatch)
  
  result.rc$values = -result.rc$values
  result.rc$col = seq.len - result.rc$col - wsize + 2
  
  result = result[result$row >= result$col,]
  result.rc = result.rc[result.rc$row < result.rc$col,]
  
  result = rbind(result.rc, result)
  axis.lim = seq.len-wsize + 1
  
  if(return.mx){
    return(list(val = result, dim=axis.lim))
  }
  
  p = invisible(
    ggplot(result, aes(x = row, y = col, fill = values, color = values)) +
      geom_tile(width = 1, height = 1, linewidth = 0.5) +
      xlab(NULL) + ylab(NULL) +
      # xlim(c(0, len1)) +
      # ylim(c(0, len2)) +
      theme_minimal() + coord_fixed() +
      scale_x_continuous(expand = c(0, 0), limits = c(0, axis.lim+1)) + #
      scale_y_continuous(expand = c(0, 0), limits = c(0, axis.lim+1)) + #, limits = c(0, seq.len-wsize+2)
      scale_fill_gradient2(low = "#CE1F6A", mid = "white", high = "#27374D",
                           breaks = c(-wsize, 0, wsize)) +
      scale_color_gradient2(low = "#CE1F6A", mid = "white", high = "#27374D",
                            breaks = c(-wsize, 0, wsize)) +
      theme(panel.border = element_rect(colour = "grey", fill = NA, size = 1)) +
      guides(fill = FALSE, color = FALSE) + 
      annotate('text', x = axis.lim/2, y = axis.lim, 
               label = paste('(',wsize,',',nmatch, ')', sep = ''), 
               vjust = 1.2, hjust = 0.5)
  )
  
  
  return(p )
}


#' Dotplot for Sequences and Their Reverse Complements
#'
#' @description
#' This function generates two dotplots: one comparing a nucleotide sequence to itself,
#' and another comparing the sequence to its reverse. 
#' 
#' @param seq A character vector representing the nucleotide sequence.
#' @param wsize Window size for the comparison (an integer).
#' @param nmatch Minimum number of matches within the window (an integer).
#'
#' @return A combined ggplot object displaying both dotplots side by side.
#'
#' @examples
#' # Example usage:
#' if (requireNamespace("gridExtra", quietly = TRUE)) {
#'   seq <- c("A", "C", "G", "T", "A", "C", "G", "T", "A", "C", "G", "T")
#'   dotspiegel(seq, wsize = 3, nmatch = 2)
#' }
#'
#' @export
dotspiegel <- function(seq, wsize=15, nmatch=12) {
  
  seq <- prepareNtSeq(seq)
  
  p.fw = dotplot(seq, seq, wsize, nmatch) + ggtitle('seq vs seq')
  p.rev = dotplot(seq, rev(seq), wsize, nmatch) + ggtitle('seq vs rev(seq)')
  
  pp = invisible(gridExtra::grid.arrange(p.fw, p.rev, nrow = 1))
  
  return(pp)
}


#' Several dotplots with varying nmatch
#'
#' @param seq1 The first sequence to be compared.
#' @param seq2 The second sequence to be compared.
#' @param wsize The window size to be used in the dot plot.
#' @param nmatch.range Optional; a vector of match thresholds to use.
#'                     If NULL, defaults to wsize:(wsize-5).
#' @param nrow Optional; number of rows in the output grid (default = 1).
#' @return A graphical object containing the grid of dotplots.
#'
#' @export
dotgrid <- function(seq1, seq2, wsize, nmatch.range = NULL, nrow = 1) {
  
  seq1 <- prepareNtSeq(seq1)
  seq2 <- prepareNtSeq(seq2)
  
  # If the range is not provided, use default sequence
  if (is.null(nmatch.range)) {
    nmatch.range <- wsize:(wsize - 5)
  }
  
  p.list <- list()
  for (nmatch in nmatch.range) {
    p.list[[length(p.list) + 1]] <- dotplot(seq1, seq2, wsize, nmatch)
  }
  
  pp <- cowplot::plot_grid(plotlist = p.list, nrow = nrow)
  return(pp)
}




#' Dotplot Hits for Two Nucleotide Sequences
#'
#' @description
#' `dotHits` finds all pairs of windows of length `wsize` in `seq1` and `seq2`
#' with at least `nmatch` matching nucleotides (A/C/G/T, case-insensitive).
#' Results are identical to `mxComp(toupper(seq2mx(seq1, wsize)), toupper(seq2mx(seq2, wsize)), wsize, nmatch)`,
#' but computed by the compiled `dotHitsCpp` with a sliding window along diagonals:
#' O(length(seq1) * length(seq2)) time and no dense matrix in memory.
#' Falls back to `mxComp` if the compiled symbol is unavailable (e.g. an R-only install).
#'
#' @param seq1 A character vector of nucleotides.
#' @param seq2 A character vector of nucleotides.
#' @param wsize Window size.
#' @param nmatch Minimum number of matches within the window.
#'
#' @return A data frame with columns row, col (window starts in seq1 and seq2) and values (number of matches).
#' @export
dotHits <- function(seq1, seq2, wsize, nmatch){
  # Scripts source() this file without library(pannagram), so reach the compiled
  # function through the installed namespace; fall back to pure R if missing.
  # Only a missing compiled symbol (or package) means "use R"; an error of the
  # C++ code itself (bad input, out of memory) is passed on, not hidden.
  res <- tryCatch(pannagram:::dotHitsCpp(seq1, seq2, wsize, nmatch),
                  error = function(e){
                    if(grepl('_pannagram_dotHitsCpp|no package called', conditionMessage(e))) return(NULL)
                    stop(e)
                  })
  if(is.null(res)){
    return(mxComp(toupper(seq2mx(seq1, wsize)), toupper(seq2mx(seq2, wsize)), wsize, nmatch))
  }
  as.data.frame(res)
}


#' Compare Two Matrices for Dotplot Generation
#'
#' @description
#' `mxComp` compares two matrices and identifies matches based on a specified window size 
#' and minimum number of matches. It is used for generating a dotplot by comparing 
#' nucleotide sequences represented in matrix form.
#'
#' @param mx1 The first matrix representing a nucleotide sequence.
#' @param mx2 The second matrix representing a nucleotide sequence.
#' @param wsize Window size for the comparison. This parameter is not directly used in the function, 
#' but it's kept for consistency with the overall dotplot generation process.
#' @param nmatch Minimum number of matches required for a significant comparison result.
#'
#' @return A data frame with indices of matching positions and the number of matches at these positions.
#' The data frame has three columns: row index, column index, and the value (number of matches).
#' @export
mxComp <- function(mx1, mx2, wsize, nmatch){
  mx.res = 0
  for(s in c('A', 'C', 'G', 'T')){
    mx.res = mx.res + (mx1 == s) %*% t(mx2 == s)
  }
  # mx.res = (mx.res >= nmatch) * 1
  mx.res[mx.res < nmatch] = 0
  
  indices <- which(mx.res != 0, arr.ind = TRUE)
  values <- mx.res[indices]
  result <- cbind(indices, values)
  result = as.data.frame(result)
  return(result)
}

mxComp.a <- function(mx1, mx2, wsize, nmatch){
  mx.res = 0
  for(s in c("A", "G", "C", "D", "E", "N", "Q", "I", "L", "M", 
             "V", "F", "W", "Y", "H", "K", "R", "P", "S", "T", "X")){
    mx.res = mx.res + (mx1 == s) %*% t(mx2 == s)
  }
  # mx.res = (mx.res >= nmatch) * 1
  mx.res[mx.res < nmatch] = 0
  
  indices <- which(mx.res != 0, arr.ind = TRUE)
  values <- mx.res[indices]
  result <- cbind(indices, values)
  result = as.data.frame(result)
  return(result)
}


#' Calculate Sequence Complexity
#'
#' @description
#' `seqComplexity` calculates the complexity of a nucleotide sequence. The complexity is 
#' determined based on the number of matches found in a dotplot comparison of the sequence 
#' against itself and its reverse complement. The method used for comparison can be specified.
#'
#' @param seq1 A character vector representing the nucleotide sequence.
#' @param method The method used for complexity calculation, default is 'dotplot'.
#' @param wsize Window size for the comparison, default is 10.
#' @param nmatch Minimum number of matches required for considering a segment as complex, default is 9.
#'
#' @return A numeric value representing the complexity of the sequence. This value is 
#' calculated as the total number of matching segments normalized by the length of the sequence.
#' @export 
seqComplexity <- function(seq1, method='dotplot', wsize=10, nmatch=9) {
  
  if(length(seq1) < wsize){
    stop(paste0('Sequence must be at least wsize (', wsize, ') nucleotides long, length: ', length(seq1)))
  }
  
  result = dotHits(seq1, seq1, wsize, nmatch)
  
  seq1.rc = revCompl(seq1)
  result.rc = dotHits(seq1, seq1.rc, wsize, nmatch)
  
  n.match = (nrow(result) + nrow(result.rc)) / length(seq1) 
  
  return(n.match)
}

#' Compute Dot Plot-Based Similarity Score Between Two Sequences
#'
#' Calculates a similarity score between two nucleotide sequences using a dot plot–based window comparison.
#' The function returns normalized scores for both the forward and reverse complement orientations of the second sequence.
#'
#' @param seq1 A character string representing the first nucleotide sequence.
#' @param seq2 A character string representing the second nucleotide sequence.
#' @param method Character string specifying the method. Currently only `'dotplot'` is supported (default: `'dotplot'`).
#' @param wsize Integer. Size of the sliding window used to segment sequences (default: 10).
#' @param nmatch Integer. Minimum number of matches required within a window to count it as a match (default: 9).
#'
#' @export
dotscore <- function(seq1, seq2, wsize=10, nmatch=9, method='dotplot') {
  
  seq1 <- prepareNtSeq(seq1)
  seq2 <- prepareNtSeq(seq2)
  
  if((length(seq1) < wsize) || (length(seq2) < wsize)){
    stop(paste0('Sequences must be at least wsize (', wsize, ') nucleotides long, lengths: ', 
                length(seq1), ', ', length(seq2)))
  }
  
  result = dotHits(seq1, seq2, wsize, nmatch)
  n.forward = nrow(result)
  
  seq2.rc = revCompl(seq2)
  
  result.rc = dotHits(seq1, seq2.rc, wsize, nmatch)
  n.backward = nrow(result.rc)
  
  n = (length(seq1) + length(seq2)) / 2
  return(c(n.forward, n.backward) / n)
}

#' Calculate dotplot-based sequence coverage
#'
#' Computes the fraction of a sequence covered by matching windows between two sequences
#' using a dotplot comparison, including reverse complement matches.
#'
#' @param seq1 Character string, first DNA sequence.
#' @param seq2 Character string, second DNA sequence.
#' @param wsize Integer, window size (default: 10).
#' @param nmatch Integer, minimum number of matching characters per window (default: 9).
#' @param strand Integer, which matches to count: 0 - both strands (default), 1 - forward only, -1 - reverse complement only.
#'
#' @return Numeric value — proportion of seq1 covered by matches with seq2 or its reverse complement.
#' @export
dotcover <- function(seq1, seq2, wsize=10, nmatch=9,
                     strand=0) {
  
  if((length(seq1) < wsize) || (length(seq2) < wsize)){
    stop(paste0('Sequences must be at least wsize (', wsize, ') nucleotides long, lengths: ', 
                length(seq1), ', ', length(seq2)))
  }
  
  result = dotHits(seq1, seq2, wsize, nmatch)
  
  seq2.rc = revCompl(seq2)
  result.rc = dotHits(seq1, seq2.rc, wsize, nmatch)
  
  if(strand == 0){
    n.cover = length(unique(c(result.rc$row, result$row)))  
  } else if (strand == 1){
    n.cover = length(unique(c(result$row)))  
  } else if (strand == -1){
    n.cover = length(unique(c(result.rc$row)))  
  } else {
    stop('Wrong strand value. Allowed: -1, 0, 1.')
  }
  
  n = (length(seq1))
  return(n.cover / n)
}

dotScore <- function(...) {
  dotscore(...)
}

#' Dotplot Values for Two Nucleotide Sequences
#'
#' The hits of \code{dotplot} as a table, without plotting.
#'
#' @param seq1 A character vector representing the first nucleotide sequence.
#' @param seq2 A character vector representing the second nucleotide sequence.
#' @param wsize Window size for the comparison (an integer).
#' @param nmatch Minimum number of matches required within the window (an integer).
#'
#' @return A data frame with columns \code{x}, \code{y} and \code{value}: positions
#' of the windows and the number of matches, negative for the reverse complement.
#' @export
dotvalue <- function(seq1, seq2, wsize=15, nmatch=12) {
  
  seq1 <- prepareNtSeq(seq1)
  seq2 <- prepareNtSeq(seq2)
  if(wsize < nmatch) stop('wsize must be larger than nmatch')
  
  # Remove gaps
  seq1 = seq1[seq1 != '-']
  seq2 = seq2[seq2 != '-']
  
  if((length(seq1) < wsize) || (length(seq2) < wsize)){
    stop(paste0('Sequences must be at least wsize (', wsize, ') nucleotides long, lengths: ', 
                length(seq1), ', ', length(seq2)))
  }
  
  seq2.rc = revCompl(seq2)
  
  result = dotHits(seq1, seq2, wsize, nmatch)
  
  result.rc = dotHits(seq1, seq2.rc, wsize, nmatch)
  result.rc$values = -result.rc$values
  result.rc$col = length(seq2) - result.rc$col - wsize + 2
  result = rbind(result.rc, result)
  result = rbind(result, data.frame(row = 1, col = length(seq2) - wsize + 1, values=0))
  
  len1 = length(seq1) - wsize + 2
  len2 = length(seq2) - wsize + 2
  
  
  result = result[order(-abs(result$values)),]
  # result = result[result$row > result$col,]
  result = result[result$values != 0,]
  result <- result[!duplicated(result[, c("row", "col")]), ]
  colnames(result) = c('x', 'y', 'value')
  return(result)
}
