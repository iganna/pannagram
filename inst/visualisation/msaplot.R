#' Plot Multiple Sequence Alignment (MSA)
#'
#' This function creates a visual representation of a multiple sequence alignment (MSA) using ggplot2.
#' It supports both nucleotide (`nt`) and amino acid (`aa`) sequences, and colors the alignment according 
#' to the specified color scheme.
#'
#' @param aln A matrix or vector representing the sequences to be plotted. Each row corresponds to 
#' a sequence, and each column corresponds to a position in the alignment.
#' @param seq.type A character string indicating the type of sequences provided: either `'nt'` 
#' for nucleotide sequences or `'aa'` for amino acid sequences. Default is `'nt'`.
#' @param msa.cols A named vector of colors to be used for each nucleotide or amino acid. If `NULL`, 
#' a default color scheme will be used based on the sequence type (`nt` or `aa`).
#' @param show.legend Logical, show the legend of colors at the bottom. Default is FALSE.
#' @param show.letters Logical, print the letters of the alignment in the cells. Default is FALSE.
#' @param letter.color Color of the letters. Default is `"black"`.
#' @param letter.size Size of the letters. Default is 3.
#'
#' @return A ggplot object representing the MSA plot.
#' 
#' @details The function first checks the `seq.type` to determine whether the sequences are nucleotides 
#' or amino acids, and sets a default color scheme if none is provided. It then processes the sequences, 
#' converting them into a format suitable for plotting with ggplot2. The plot is generated using `geom_tile` 
#' to represent each position in the alignment, with colors corresponding to the nucleotide or amino acid 
#' at each position.
#'
#' @export
msaplot <- function(aln, seq.type='nt', msa.cols = NULL,
                    show.legend = FALSE,
                    show.letters = F,
                    letter.color = "black",
                    letter.size = 3){
  
  # Input handling
  if(is.vector(aln) && is.character(aln)){
    aln <- aln2mx(aln)
  }
  
  # If input is matrix, ensure correct type
  if(!is.matrix(aln)){
    stop("Input must be either a character vector of aligned sequences or a matrix.")
  }
  
  # Colors
  if(is.null(msa.cols)){
    if(seq.type == 'nt'){
      msa.cols = c("A" = "#8ACD9D", 
                   "C" = "#EE7571", 
                   "G" = "#7E9CC8", 
                   "T" = "#FFD97C", 
                   '-' = '#EEEDEF',
                   'N' = '#31363F')
    } else if(seq.type == 'aa'){
      msa.cols <- c(
        "A" = "#8EDB8E",  # Light green
        "G" = "#8EDB8E",  # Light green
        "C" = "#ACEC78",  # Green
        "D" = "#70B94A",  # Dark green
        "E" = "#70B94A",  # Dark green
        "N" = "#70B94A",  # Dark green
        "Q" = "#70B94A",  # Dark green
        "I" = "#7BB9F9",  # Blue
        "L" = "#7BB9F9",  # Blue
        "M" = "#7BB9F9",  # Blue
        "V" = "#7BB9F9",  # Blue
        "F" = "#9999F8",  # Lilac
        "W" = "#9999F8",  # Lilac
        "Y" = "#9999F8",  # Lilac
        "H" = "#5555F6",  # Dark blue
        "K" = "#F7CE83",  # Orange
        "R" = "#F7CE83",  # Orange
        "P" = "#E4ADAA",  # Pink
        "S" = "#EC545B",  # Red
        "T" = "#EC545B",  # Red
        "-" = "#EEEDEF",  # Gap
        "X" = "#31363F"   # Unknown
      )
    } else {
      stop('Wrong type of sequences. Only `nt` or `aa` are allowed')
    }
  }
  
  # Row names
  if(is.null(row.names(aln))){
    pokazAttention('Names of sequences are not provided. They will be .')
    row.names(aln) = paste0('s.', 1:nrow(aln), '.', rownames(aln))
  }
  
  if(length(unique(row.names(aln))) != nrow(aln)){
    pokazAttention('Names of sequences are not unique. They were modified.')
    rownames(aln)[rownames(aln) == ''] = 's'
    rownames(aln) = paste0(rownames(aln), '.', 1:nrow(aln))
  }
  
  if (is.vector(aln)){
    aln = t(matrix(aln))
  }
  
  if(is.null(rownames(aln))){
    rownames(aln) = paste('s', 1:nrow(aln), sep = '_')
  }
  
  aln = toupper(aln)
  df <- reshape2::melt(aln)
  df$Var1 = factor(df$Var1, levels = rev(rownames(aln)))
  df$Var2 = as.numeric(df$Var2)
  
  names(msa.cols) = toupper(names(msa.cols))
  
  g.msa = ggplot(df, aes(x = Var2, y = Var1, fill = value, color = value)) + 
    geom_tile() +
    scale_fill_manual(values = msa.cols) +
    scale_color_manual(values = msa.cols) +
    theme_bw() + 
    scale_x_continuous(limits = c(0, ncol(aln)+1), expand = c(0, 0)) +
    theme(panel.grid = element_blank(),
          panel.border = element_blank()) + ylab('') + 
    xlab(NULL) +
    theme(legend.position = "none")
  
  if(show.letters){
    g.msa = g.msa +
      geom_text(aes(label = value),
                color = letter.color,
                size = letter.size)
  }
  
  if(show.legend){
    g.msa = g.msa +
      theme(legend.position = "bottom") + 
      guides(color = guide_legend(title = NULL),
             fill = guide_legend(title = NULL,
                                 override.aes = list(colour = "black")))
  }
  
  return(g.msa)
  
}

#' Highlight Differences in Multiple Sequence Alignment (MSA)
#'
#' This function identifies and highlights differences in a multiple sequence alignment (MSA) relative 
#' to a reference sequence. It marks positions that are the same as, different from, or gaps compared 
#' to the reference sequence.
#'
#' @param aln A matrix representing the sequences to be analyzed. Each row corresponds to a sequence, 
#' and each column corresponds to a position in the alignment.
#' @param i.ref An integer indicating the index of the reference sequence within `aln`. 
#' The default is 0, which means that the consensus sequence is used as the reference; 
#' gaps do not participate in the consensus.
#' @param show.legend Logical, show the legend of colors at the bottom. Default is FALSE.
#' @param show.letters Logical, print the letters of the alignment in the cells. Default is FALSE.
#' @param letter.color Color of the letters. Default is `'black'`.
#' @param letter.size Size of the letters. Default is 3.
#'
#' @return A ggplot object representing the MSA plot, with differences, similarities, and gaps highlighted 
#' in different colors.
#' 
#' @details The function compares each sequence in the alignment to a reference sequence. Positions that 
#' differ from the reference are marked as "diff", positions that are the same are marked as "same", and 
#' gaps are marked as "gap". These differences are then visualized using the `msaplot` function.
#'
#' @export
msadiff <- function(aln, i.ref=0, show.legend=F, show.letters = F, letter.color = 'black',
                    letter.size = 3){
  
  # Input handling
  if(is.vector(aln) && is.character(aln)){
    aln <- aln2mx(aln)
  }
  
  # If input is matrix, ensure correct type
  if(!is.matrix(aln)){
    stop("Input must be either a character vector of aligned sequences or a matrix.")
  }
  
  
  # Row names
  if(is.null(row.names(aln))){
    pokazAttention('Names of sequences are not provided. They will be .')
    row.names(aln) = paste0('s.', 1:nrow(aln), '.', rownames(aln))
  }
  
  if(length(unique(row.names(aln))) != nrow(aln)){
    pokazAttention('Names of sequences are not unique. They were modified.')
    rownames(aln)[rownames(aln) == ''] = 's'
    rownames(aln) = paste0(rownames(aln), '.', 1:nrow(aln))
  }
  
  aln = toupper(aln)
  
  # Reference sequence: the consensus (i.ref = 0) or a row of the alignment
  if(i.ref == 0){
    s.val = setdiff(unique(as.vector(aln)), '-')
    if(length(s.val) <= 1){
      s.ref = rep(ifelse(length(s.val) == 1, s.val, '-'), ncol(aln))
    } else {
      # Gaps do not participate in the consensus
      s.ref = mx2cons(aln, s.val = s.val)
    }
  } else {
    if((i.ref < 0) || (i.ref > nrow(aln))) stop('Wrong index of the reference sequence')
    s.ref = aln[i.ref,]
  }
  
  # Compare with the reference sequence (keeps the matrix shape for any number of rows/columns)
  bin.mx <- (aln != matrix(s.ref, nrow(aln), ncol(aln), byrow = TRUE)) + 2
  dimnames(bin.mx) <- list(rownames(aln), NULL)
  bin.mx[,s.ref == '-'] = 2
  bin.mx[aln == '-'] = 1
  values = c('gap', 'same', 'diff')
  bin.mx[] <- values[bin.mx]
  
  b.msa = msaplot(bin.mx,
                  msa.cols = c("same" = "grey80", "diff" = "grey20", "gap" = "white"),
                  show.legend = show.legend)
  
  if(show.letters){
    df.letters <- reshape2::melt(aln)
    df.letters$Var1 = factor(df.letters$Var1, levels = rev(rownames(aln)))
    df.letters$Var2 = as.numeric(df.letters$Var2)
    
    b.msa <- b.msa +
      geom_text(
        data = df.letters,
        aes(x = Var2, y = Var1, label = value),
        inherit.aes = FALSE,
        color = letter.color,
        size = letter.size
      )
  }
  
  return(b.msa)
  
}


