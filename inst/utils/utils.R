suppressMessages({
  library(crayon)
})

# Functions of the base and imported packages used without '::' in the package code
#' @importFrom grDevices colorRamp colorRampPalette dev.off pdf png rgb
#' @importFrom stats aggregate as.dist ave cutree dist embed hclust pbinom setNames var
#' @importFrom utils adist head install.packages read.table tail write.table
#' @importFrom igraph components graph_from_data_frame induced_subgraph
#' @importFrom ape is.rooted dist.nodes Ntip
NULL

#' Read FASTA File
#'
#' This function reads a FASTA file and returns a named vector of sequences.
#' 
#' This function 3 times faster than the standard reading:
#' start_time <- Sys.time()
#' q.fasta = read.fasta(file.fasta)
#' end_time <- Sys.time()
#' elapsed_time <- end_time - start_time
#' print(elapsed_time)
#' 
#' @param file.fasta A string, the path to the FASTA file to be read.
#' 
#' @param stop.on.error Should the function stop if FASTA file is empty or has header-sequence missmatch
#' 
#' @param keep.spaces.in.names Logical. If FALSE (default), spaces and tabs in sequence names are replaced by '_'.
#' 
#' @return A named vector where the names are the sequence headers
#'
#' @author Anna A. Igolkina
#' @useDynLib pannagram, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @export
readFasta <- function(file.fasta, stop.on.error = T, keep.spaces.in.names = F) {
  
  if(!file.exists(file.fasta)){
    stop(paste('readFasta: File', file.fasta, 'does not exist'))
  }
  # `readLines` is pathologically slow on the very long single-sequence lines
  # that the pipeline writes (1.6 MB/s on a 118 Mb chromosome); reading the whole
  # file at once and splitting it is ~90x faster (145 MB/s) and returns exactly
  # the same vector. Fall back to `readLines` when a single R string cannot hold
  # the file, or when the file is compressed (`readChar` would not decompress it).
  n.bytes <- file.size(file.fasta)
  if(is.na(n.bytes) || n.bytes == 0){
    file.content <- character(0)
  } else if(n.bytes >= 2^31 - 1 || grepl('\\.(gz|bz2|xz|zip)$', file.fasta)){
    file.content <- readLines(file.fasta)
  } else {
    file.content <- strsplit(readChar(file.fasta, n.bytes, useBytes = TRUE),
                             '\n', fixed = TRUE)[[1]]
    # `readLines` strips the CR of CRLF line endings, so do the same
    idx.cr <- which(endsWith(file.content, '\r'))
    if(length(idx.cr) > 0){
      file.content[idx.cr] <- substr(file.content[idx.cr], 1, nchar(file.content[idx.cr]) - 1)
    }
  }
  
  if (length(file.content) == 0) {
    if (stop.on.error) {
      stop(paste("Error: Empty FASTA\n", file.fasta))
    } else {
      return(character(0))
    }
  }
  
  # header.idx <- which(substr(file.content, 1, 1) == ">")
  header.idx = which(grepl("^>", file.content))
  # for(i in 1:length(file.content)){
  #   f = file.content[i]
  #   # pokaz(i)
  #   grepl("^>", f)
  # }
  
  n.seq <- length(header.idx)
  
  if (n.seq == 0) {
    if (stop.on.error) {
      stop(paste("Error: No headers in FASTA\n", file.fasta))
    } else {
      return(character(0))
    }
  }
  
  sequences <- character(n.seq)
  for (i.seq in 1:n.seq) {
    # pokaz(i.seq)
    start <- header.idx[i.seq] + 1
    end <- if (i.seq < n.seq) header.idx[i.seq + 1] - 1 else length(file.content)
    if (start <= end) {
      sequences[i.seq] <- paste(file.content[start:end], collapse = '')
    } else {
      if (stop.on.error) {
        stop(paste("Error: In FASTA\n", file.fasta, "\nEmpty sequence for header\n", file.content[header.idx[i.seq]]))
      } else {
        sequences[i.seq] <- ""
      }
    }
  }
  
  seq.names <- substr(file.content[header.idx], 2, nchar(file.content[header.idx]))
  names(sequences) <- seq.names
  
  if(!keep.spaces.in.names){
    names(sequences) = gsub('\t', '_', names(sequences))
    names(sequences) = gsub(' ', '_', names(sequences))    
  }
  
  return(sequences)
}


#' Write Sequences to a FASTA File
#'
#' This function writes a named vector of sequences to a FASTA file. Each sequence
#' in the vector will be written to the file with its corresponding name as a header.
#'
#' @param sequences A vector of sequences to be written to the FASTA file.
#' @param file A string specifying the path to the output FASTA file.
#' @param seq.names Optional character vector of sequence names. If NULL, names of `sequences` are used.
#' @param pref A string used as a prefix for sequence names when neither `seq.names` nor names
#' of `sequences` are provided. Default is NULL, which gives names seq_1, seq_2, etc.
#' @param append Logical. If TRUE, sequences will be appended to the file (if it exists). 
#' If FALSE, the function will overwrite the file with the new sequences. Default is FALSE.
#'
#' @return Invisible NULL.
#' 
#' @author Anna A. Igolkina
#' @export
writeFasta <- function(sequences, file, seq.names = NULL, pref = NULL, append = FALSE){
  
  if(length(sequences) == 0) {
    if(!append) {
      file.create(file)
    }
    return(invisible(NULL))
  }
  
  if(is.null(seq.names)){
    if(!is.null(names(sequences))){
      seq.names = names(sequences)
    } else if(!is.null(pref)){
      seq.names = paste(pref, 1:length(sequences), sep = '')
    } else {
      pref = 'seq_'
      seq.names = paste(pref, 1:length(sequences), sep = '')
    }
  }
  # Open the file connection for writing or appending
  mode <- ifelse(append, "a", "w")
  con <- file(file, mode)
  
  # Check the beginning of the seq.names
  # TODO
  
  # Write each sequence to the file in FASTA format
  for (i in 1:length(sequences)) {
    cat(sprintf(">%s\n", seq.names[i]), file = con)
    cat(sprintf("%s\n", sequences[i]), file = con)
  }
  close(con)
}


#' Split a Sequence into Fixed-Length Chunks
#'
#' This function splits a given sequence into chunks of a specified length. If the sequence's length 
#' is not a multiple of the specified chunk length, the last chunk will be padded with empty characters 
#' to match the specified length.
#'
#' @param sequence A character string representing the sequence to be split.
#' @param n Numeric. The desired length for each chunk. Default is 5000.
#' @param step Integer. Number of first characters to skip before chunking. Default is 0.
#' @param merge Logical. If TRUE (default), return chunks as strings; if FALSE, return a character
#' matrix with one chunk per row, the last row padded with ''.
#'
#' @return A vector of character strings, where each string represents a chunk of the sequence.
#'
#' @examples
#' \dontrun{
#' seq <- "ACGTAnna0123456789?"
#' splitSeq(seq, n=4)
#'}
#'
#' @author Anna A. Igolkina 
#' @export
splitSeq <- function(sequence, n = 5000, step = 0, merge = T) {

  # ---- Fast path (merge = TRUE) ----
  # Chunk directly with vectorised substring() instead of exploding the
  # sequence into a per-character vector + matrix + apply(paste0). This is
  # ~60x faster on chromosome-scale input and returns identical chunks.
  if(merge){
    seq.trim <- if(step != 0) substring(sequence, step + 1, nchar(sequence)) else sequence
    len <- nchar(seq.trim)
    if(len == 0) return(character(0))
    pos.beg <- seq(1, len, by = n)
    pos.end <- pmin(pos.beg + n - 1, len)
    return(substring(seq.trim, pos.beg, pos.end))
  }

  # ---- Character-matrix path (merge = FALSE) ----
  # Returns a matrix (one chunk per row, last row padded with ''), as used by
  # ntplot(). Kept as-is to preserve the exact padded-matrix contract.
  sst <- seq2nt(sequence)
  if(step != 0){
    sst = sst[-(1:step)]
  }
  n.add <- ceiling(length(sst) / n) * n - length(sst)
  sst <- c(sst, rep('', n.add))

  m <- matrix(sst, nrow = n)
  return(t(m))
}


#' Convert a string to a vector of nucleotides
#'
#' @param s A single string representing a sequence.
#' 
#' @return A character vector where each element is a single nucleotide.
#' 
#' @author Anna A. Igolkina 
#' @export
seq2nt <- function(s){
  if(length(s) != 1) stop('There should be only one sequence')
  return(strsplit(s, '')[[1]])
}



#' Convert a vector of nucleotides to a string
#'
#' @param s A character vector where each element is a single nucleotide.
#' @return A single string representing a sequence.
#' 
#' @author Anna A. Igolkina 
#' @export
nt2seq <- function(s){
  return(paste0(s, collapse = ''))
}


#' Convert Aligned Sequences to Nucleotide Matrix
#'
#' This function takes a vector of aligned sequences and converts them into a matrix,
#' where each row represents one sequence converted into nucleotides.
#'
#' @param s.aln A list of aligned sequences.
#' @return A matrix where each row represents a sequence from `s.aln` converted into nucleotides.
#' Each sequence is represented as a row.
#' @examples
#' 
#' s.aln <- c("ACGTACTTACGGACGT", "ACGCACGTACGTACAT", "ACGTGCGTACGTTCGT")
#' seqs.mx <- aln2mx(s.aln)
#' msaplot(seqs.mx)
#' 
#' @author Anna A. Igolkina 
#' @export 
aln2mx <- function(s.aln) {
  if (length(s.aln) == 0) {
    return(matrix(character(0), nrow = 0, ncol = 0))
  }
  
  aln.len <- unique(nchar(s.aln))
  if (length(aln.len) != 1) stop('Aligned sequences have different lengths')
  
  if (is.null(names(s.aln))) {
    seq.names <- paste('s', 1:length(s.aln), sep = '')
  } else {
    seq.names <- names(s.aln)
  }
  seqs.mx <- matrix('-', length(s.aln), aln.len, dimnames = list(seq.names, NULL))
  for (i.s in 1:length(s.aln)) {
    seqs.mx[i.s, ] <- seq2nt(s.aln[i.s])
  }
  return(seqs.mx)
}


#' aln2pos
#'
#' This function converts aligned sequences into a position matrix, 
#' where each non-gap position is filled with the corresponding nucleotide position.
#'
#' @param seqs A character vector of aligned sequences.
#'
#' @return A matrix where each row represents a sequence and the positions of non-gap characters
#'         are represented by their respective nucleotide positions.
#'
#' @examples
#' seqs <- c(seq1 = "AT-GC", seq2 = "A--GC")
#' aln2pos(seqs)
#' 
#' @export
aln2pos <- function(seqs) {
  
  # Check that all sequences are of the same length
  if (length(unique(nchar(seqs))) != 1) {
    stop("All sequences must be of the same length.")
  }
  
  # Initialize matrix to store positions
  seq_length <- nchar(seqs[1]) # All sequences have the same length
  pos.cl.mx <- matrix(0, nrow = length(seqs), ncol = seq_length)
  
  # Fill the matrix with positions of non-gap characters
  for (irow in 1:length(seqs)) {
    seq_row <- unlist(strsplit(seqs[irow], ""))  # Split sequence into individual characters
    pos.cl.mx[irow, seq_row != '-'] <- 1:sum(seq_row != '-')  # Assign positions where character is not a gap
  }
  
  # Add row names
  rownames(pos.cl.mx) <- names(seqs)
  
  return(pos.cl.mx)
}



#' Convert Nucleotide Matrix to Sequences of the alignment
#'
#' This function takes a matrix of nucleotides representing the alignment,
#' and converts the matrix back into a vector of aligned sequences.
#'
#' @param mx A matrix where each row represents a sequence converted into nucleotides.
#' @return A vector of sequences, where each element is a sequence from `mx`.
#' Each sequence is represented as an element in the vector.
#' @examples
#'
#' mx <- matrix(c('A', 'C', 'G', 'T', 'A', 'C', 'T', 'T', 'A', 'C', 'G', 'G', 'A', 'C', 'G', 'T',
#'                'A', 'C', 'G', 'C', 'A', 'C', 'G', 'T', 'A', 'C', 'G', 'T', 'A', 'C', 'A', 'T',
#'                'A', 'C', 'G', 'T', 'G', 'C', 'G', 'T', 'A', 'C', 'G', 'T', 'T', 'C', 'G', 'T'),
#'              nrow = 3, byrow = TRUE, dimnames = list(c('s1', 's2', 's3'), NULL))
#' seqs <- mx2seq(mx)
#' print(seqs)
#'
#' @author Anna A. Igolkina 
#' @export
mx2aln <- function(mx) {
  if (nrow(mx) == 0 || ncol(mx) == 0) {
    return(character(0))
  }
  
  seqs <- character(nrow(mx))
  for (irow in 1:nrow(mx)) {
    seqs[irow] <- paste0(mx[irow, ], collapse = '')
  }
  
  if (is.null(rownames(mx))) {
    seq.names <- paste('s', 1:nrow(mx), sep = '')
  } else {
    seq.names <- rownames(mx)
  }
  
  names(seqs) <- seq.names
  return(seqs)
}


#' Convert Nucleotide Matrix to Sequences without gaps (unaligned)
#'
#' This function takes a matrix of nucleotides representing the alignment,
#' and converts the matrix back into a vector of sequences.
#'
#' @param mx A matrix with nucleotides and gaps '-'.
#' @return A vector of sequences.
#' Each sequence is represented as an element in the vector.
#' 
#' @author Anna A. Igolkina 
#' @export
mx2seq <- function(mx) {
  if (nrow(mx) == 0 || ncol(mx) == 0) {
    return(character(0))
  }
  
  seqs <- character(nrow(mx))
  for (irow in 1:nrow(mx)) {
    s <- mx[irow, ]
    s <- s[s != '-']
    seqs[irow] <- paste0(s, collapse = '')
  }
  
  if (is.null(rownames(mx))) {
    seq.names <- paste('s', 1:nrow(mx), sep = '')
  } else {
    seq.names <- rownames(mx)
  }
  
  names(seqs) <- seq.names
  return(seqs)
}


#' Calculate Distance Matrix Based on Row Differences
#'
#' Computes a symmetric distance matrix for a given matrix `mx`, where the distance
#' between rows is defined as the count of differing columns between them.
#'
#' @param mx A numeric or logical matrix. Each row is compared with every other row.
#' @param ratio Logical. Currently ignored: it is set to TRUE inside, so the distance is always
#' 1 minus the share of matching non-gap positions.
#'
#' @author Anna A. Igolkina 
#' @export
mx2dist <- function(mx, ratio = F){
  ratio = T
  n = nrow(mx)
  mx.dist <- matrix(0, nrow = n, ncol = n, 
                    dimnames = list(rownames(mx), rownames(mx)))
  for(i in 1:n){
    for(j in i:n){
      if(j <= i) next
      idx.nongap = (mx[i,] != '-') & (mx[j,] != '-')
      d = sum(mx[i,idx.nongap] == mx[j,idx.nongap])
      if(ratio){
        d = 1 - d /  min(sum(mx[i,] != '-'), sum(mx[j,] != '-'))
      }
      mx.dist[i,j] = d
      mx.dist[j,i] = d
    }
  }
  return(mx.dist)
}


#' Convert matrix of the sequence alignment to the position matrix
#'
#' This function takes a matrix of sequences and converts it into a position matrix,
#' where each non-gap character ('-') is assigned a position number, ignoring specified
#' flanking regions.
#'
#' @param mx A character matrix where each row represents an aligned sequence.
#' @param n.flank Integer, number of flank positions to ignore at both the beginning
#'        and end of each sequence. Defaults to 0, which means no flanking positions are ignored.
#'
#' @return A matrix of the same dimensions as `mx`, where each non-gap position
#'         in the original matrix is replaced by its position number, adjusted
#'         for flanking positions. Gap positions remain zero.
#'
#' @author Anna A. Igolkina 
#' @export
mx2pos <- function(mx, n.flank = 0){
  pos = matrix(0, nrow = nrow(mx), ncol = ncol(mx), 
               dimnames = list(rownames(mx), NULL))
  
  for(irow in seq_len(nrow(mx))){
    idx = which(mx[irow,] != '-')
    if(n.flank != 0){
      # Too short to have anything between the flanks
      if(length(idx) <= 2 * n.flank){
        idx = integer(0)
      } else {
        idx = idx[(n.flank + 1):(length(idx) - n.flank)]
      }
    }
    pos[irow, idx] = seq_along(idx)
  }
  return(pos)
  
}


#' Calculate consensus sequence for each column in the alignment matrix
#'
#' This function computes the consensus sequence for each column of a character matrix `mx`.
#' The function allows for specification of valid sequence characters in `s.val`.
#' The most frequent character in each column is chosen as the consensus for that column.
#'
#' @param mx A character matrix where each row represents a aligned sequence and each column represents a position.
#' @param s.val Character vector specifying valid sequence characters, defaults to c('A', 'C', 'G', 'T').
#'        Values are case-insensitive.
#' @param amount Integer or NULL. If NULL (default), return the consensus vector; otherwise return a matrix
#'        of `amount` consensus rows, where extra rows keep the consensus only in columns with enough non-gap symbols.
#' @param use.gap Logical. If TRUE, the gap '-' is also counted as a valid consensus character. Default is FALSE.
#'
#' @return A character vector of length equal to the number of columns in `mx`, containing the consensus sequence.
#'
#' @author Anna A. Igolkina 
#' @export
mx2cons <- function(mx,
                    s.val = c('A', 'C', 'G', 'T'),
                    amount = NULL,
                    use.gap = F){
  s.val = toupper(s.val)
  if(use.gap){
    s.val = c(s.val, '-')
  }
  if(length(s.val) <= 1) stop('Wrong values are provided')
  n = ncol(mx)
  s.cons = rep(s.val[1], n)
  n.cons = colSums(toupper(mx) == s.val[1])
  for(i in 2:length(s.val)){
    val.cnt = colSums(toupper(mx) == s.val[i])
    idx.more = val.cnt > n.cons
    s.cons[idx.more] = s.val[i]
    n.cons[idx.more] = val.cnt[idx.more]
  }
  
  if(is.null(amount)){
    return(s.cons)
  }
  
  amount = min(amount, nrow(mx))
  if(amount < 1) stop('Wrong number for the "amount" parameter')
  
  s.cons = matrix(s.cons, nrow = 1)
  
  if(amount > 1){
    
    n.add = amount - 1
    s.cons.add = matrix('-',
                        nrow = n.add,
                        ncol = n)
    
    freq = colSums(mx != '-')
    freq = round(freq / nrow(mx) * amount)
    for(i.am in 1:n.add){
      s.cons.add[i.am, freq >= i.am] = s.cons[freq >= i.am]
    }
    
    s.cons = rbind(s.cons, s.cons.add)
  }
  row.names(s.cons) = paste0('cons_', 1:amount)
  
  return(s.cons)
}

#' Calculate Nucleotide Profile for Each Position in The Alignment Matrix
#'
#' This function computes a profile matrix showing the count of each nucleotide
#' ('A', 'C', 'G', 'T') at every position in a given matrix of DNA sequences.
#'
#' @param mx Alignment matrix where each row represents a sequence and each
#' column represents a nucleotide position in alignment.
#' @param gap.flag Logical. If TRUE, add a fifth row with the count of gaps '-'. Default is FALSE.
#'
#' @return A numeric matrix with 4 rows, each representing one of the nucleotides
#' ('A', 'C', 'G', 'T'). The columns correspond to the positions in the input alignment,
#' and the values represent the count of each nucleotide at each position.
#'
#' @author Anna A. Igolkina 
#' @export
mx2profile <- function(mx, gap.flag = F){
  s.nts = c('A', 'C', 'G', 'T')
  if(gap.flag){
    s.nts = c(s.nts, '-') 
  }
  
  # Diversity by each position
  aln.len = ncol(mx)
  mx = toupper(mx)
  pos.profile = matrix(0, nrow = length(s.nts), ncol = aln.len, dimnames = list(c(s.nts, NULL)))
  for(s.nt in s.nts){
    pos.profile[s.nt,] = colSums(mx == s.nt)
  }
  return(pos.profile)
}


#' Convert a Nucleotide Sequence to a Matrix of Words of a Specific Size
#'
#' @description
#' `seq2mx` converts a nucleotide sequence into a matrix representation. This function is used 
#' in the context of generating a dotplot. It takes a sequence and a window size, then creates 
#' a matrix where each row represents a segment of the sequence of the specified window size.
#'
#' @param seq A character vector representing the nucleotide sequence.
#' @param wsize The window size (an integer) for segmenting the sequence.
#'
#' @return A matrix where each row corresponds to a segment of the sequence, represented 
#' by `wsize` nucleotides.
#'
#' @examples
#' # Example usage:
#' seq <- c("A", "C", "T", "G", "A", "C", "T", "G")
#' wsize <- 3
#' seq2mx(seq, wsize)
#'
#' @author Anna A. Igolkina 
#' @export
seq2mx <- function(seq, wsize){
  
  m <- embed(seq, wsize)
  matrix_seq <- m[, ncol(m):1, drop = F]
  
  return(matrix_seq)
}


#' Clean and Trim Sequence List
#'
#' This function processes a list of sequences by removing all dashes (`-`) and trimming
#' a specified number of characters from both ends of each sequence.
#'
#' @param seqs A character vector of sequences to be processed.
#' @param n.flank An integer specifying the number of characters to trim from both ends of each sequence.
#' 
#' @return A character vector with cleaned and trimmed sequences.
#' 
#' @examples
#' seqs <- c("----AT--GC----", "----CGTA----")
#' seqs.clean <- seq2clean(seqs, 1)
#' print(seqs.clean) # Expected output: "ATGC", "CGTA"
#' 
#' @export
seq2clean <- function(seqs, n.flank=0) {
  sapply(gsub('-', '', seqs), function(seq) substr(seq, n.flank + 1, nchar(seq) - n.flank))
}


#' Translate Nucleotide Sequence to Amino Acid Sequence
#'
#' This function translates a given nucleotide sequence into its corresponding
#' amino acid sequence based on the standard genetic code. Non-standard codons are
#' represented by a '-'.
#'
#' @param seq A character string representing the nucleotide sequence to be translated.
#' @return A character vector representing the translated amino acid sequence.
#' @examples
#' translateSeq('atgctctgccagtgccacggcggaagcgacaaagccBBB')
#' 
#' @author Anna A. Igolkina 
#' @export
translateSeq <- function(seq) {
  # Define the genetic code as a named vector
  genetic.code <- c(
    "TTT" = "F", "TTC" = "F", "TTA" = "L", "TTG" = "L",
    "CTT" = "L", "CTC" = "L", "CTA" = "L", "CTG" = "L",
    "ATT" = "I", "ATC" = "I", "ATA" = "I", "ATG" = "M",
    "GTT" = "V", "GTC" = "V", "GTA" = "V", "GTG" = "V",
    "TCT" = "S", "TCC" = "S", "TCA" = "S", "TCG" = "S",
    "CCT" = "P", "CCC" = "P", "CCA" = "P", "CCG" = "P",
    "ACT" = "T", "ACC" = "T", "ACA" = "T", "ACG" = "T",
    "GCT" = "A", "GCC" = "A", "GCA" = "A", "GCG" = "A",
    "TAT" = "Y", "TAC" = "Y", "TAA" = "*", "TAG" = "*",
    "CAT" = "H", "CAC" = "H", "CAA" = "Q", "CAG" = "Q",
    "AAT" = "N", "AAC" = "N", "AAA" = "K", "AAG" = "K",
    "GAT" = "D", "GAC" = "D", "GAA" = "E", "GAG" = "E",
    "TGT" = "C", "TGC" = "C", "TGA" = "*", "TGG" = "W",
    "CGT" = "R", "CGC" = "R", "CGA" = "R", "CGG" = "R",
    "AGT" = "S", "AGC" = "S", "AGA" = "R", "AGG" = "R",
    "GGT" = "G", "GGC" = "G", "GGA" = "G", "GGG" = "G"
  )
  
  # Convert sequence to uppercase to ensure matching
  seq <- toupper(seq)
  seq.len = nchar(seq) - 2
  
  # Not a single full codon
  if(seq.len < 1) return(NULL)
  
  # Extract codons from the sequence
  codons <- sapply(seq(1, seq.len, by = 3), function(i) {
    substr(seq, i, i+2)
  })
  
  # Translate codons to amino acids
  aa.seq = genetic.code[codons]
  
  # Replace NA values with '-', indicating unknown codons
  aa.seq[is.na(aa.seq)] = '-'
  # aa.seq = aa.seq[!is.na(aa.seq)]
  # if(length(aa.seq) == 0) return(NULL)
  
  # Remove names for a clean output
  names(aa.seq) = NULL
  
  return(aa.seq)
}


#' Identify and Extract Open Reading Frames (ORFs) from a Nucleotide Sequence
#'
#' This function identifies open reading frames (ORFs) within a nucleotide sequence by translating it
#' to an amino acid sequence and finding sequences between stop codons that meet a minimum length criterion.
#' The sequence name, if available, is preserved and appended with ORF identification and positional information.
#'
#' @param seq A character string or named character string representing the nucleotide sequence.
#' @param orf.min.len An integer value specifying the minimum length for an ORF to be considered valid. Default is 25.
#'
#' @return A list with two components:
#' \item{pos}{A matrix with two columns indicating the start and end positions of each ORF within the amino acid sequence.}
#' \item{orf}{A named character vector where each element is an ORF sequence, and names provide the original sequence name (if available), ORF, start and end positions, and ORF length.}
#'
#' @examples
#' seq <- "ATGGCCATGGCCCCCGCTTCTTCTTCTTCTTCTTCTTCTTCTTCTTCTTAG"
#' result <- seq2orf(seq)
#' print(result$pos)
#' print(result$orf)
#'
#' @author Anna A. Igolkina 
#' @export
seq2orf <- function(seq, orf.min.len = 25){
  # Handle sequence naming
  if(is.null(names(seq))){
    seq.name = 'seq' 
  } else {
    seq.name = names(seq)[1]
  }
  
  # Translate the nucleotide sequence to amino acids
  aa.seq = translateSeq(seq)
  if(is.null(aa.seq)){
    return(list(pos = NULL, orf = NULL))  
  }
  
  seq.len = length(aa.seq)
  
  # Identify stop codon positions and calculate ORF lengths
  idx.stop = c(0, which(aa.seq == '*'), seq.len + 1)
  block.len = diff(idx.stop) - 1
  
  # Filter ORFs based on minimum length
  idx.remain = which(block.len >= orf.min.len)
  if(length(idx.remain) == 0){
    return(list(pos = NULL, orf = NULL))  
  }
  
  pos.orf = cbind(idx.stop[idx.remain]+1, idx.stop[idx.remain+1]-1)
  
  # Convert ORF positions from amino acids to nucleotides
  pos.orf.nt = data.frame(cbind((pos.orf[,1]-1)*3+1, pos.orf[,2]*3))
  colnames(pos.orf.nt) = c('beg', 'end')
  
  # Extract ORF sequences
  aa.orf = c()
  idx.remove = c()
  for(i in 1:nrow(pos.orf)){
    pos1 = pos.orf[i, 1]
    pos2 = pos.orf[i, 2]
    seq.aa = aa.seq[pos1:pos2]
    seq.aa = seq.aa[seq.aa != '-']
    if(length(seq.aa) < orf.min.len) {
      seq.tmp = ''
      idx.remove = c(idx.remove, i)
    } else {
      seq.tmp = paste0(seq.aa, collapse = '')
    }
    aa.orf[i] = seq.tmp
  }
  
  if(length(idx.remove) > 0){
    aa.orf = aa.orf[-idx.remove]
    pos.orf = pos.orf[-idx.remove,,drop=F]
    pos.orf.nt = pos.orf.nt[-idx.remove,,drop=F]
  }
  
  if(length(aa.orf) == 0){
    return(list(pos = NULL, orf = NULL))  
  }
  
  # Return ORF positions and sequences
  return(list(pos = pos.orf.nt, orf = aa.orf))  
}


#' Generate the reverse complement of a vectorized sequence
#'
#' @param s A character vector where each element is a single nucleotide.
#' @return A character vector representing the reverse complement of the input.
#' 
#' @examples
#' revCompl(c("A", "T", "G", "C"))
#' 
#' @author Anna A. Igolkina 
#' @export
revCompl <- function(s){
  
  if(length(s) == 1){
    s.name = names(s)
    flag.merge = T
  } else {
    flag.merge = F
  }
  s <- prepareNtSeq(s)
  
  # Empty sequence
  if(length(s) == 0){
    if(flag.merge){
      seqs.rc = ''
      names(seqs.rc) = s.name
      return(seqs.rc)
    }
    return(character(0))
  }
  
  if(nchar(s[1]) != 1) stop('Sequence should be vectorised by nucleotides')
  complementary_nts <- c(
    A='T', T='A', C='G', G='C', 
    R='Y', Y='R', S='S', W='W', 
    K='M', M='K', B='V', D='H', 
    H='D', V='B', N='N', X='N',
    a='T', t='A', c='G', g='C', 
    r='Y', y='R', s='S', w='W', 
    k='M', m='K', b='V', d='H', 
    h='D', v='B', n='N', x='N', U='A', u='A'
  )
  
  seqs.rc = rev(complementary_nts[s])
  if(sum(is.na(seqs.rc)) != 0) stop('Wrong nucleotides are provided')
  
  if(flag.merge){
    seqs.rc = nt2seq(seqs.rc)
    names(seqs.rc) = s.name
  } else {
    names(seqs.rc) = NULL
  }
  return(seqs.rc)
}


#' Convert a Nucleotide Sequence to its Reverse Complement
#'
#' This function takes a nucleotide sequence, converts it into its reverse complement,
#' and returns the result as a single string.
#'
#' @param seq A character string representing the nucleotide sequence.
#' @return A character string representing the reverse complement of the input sequence.
#'
#' @examples
#' revComplSeq("ATGC")
#'
#' @author Anna A. Igolkina 
#' @export
revComplSeq <- function(seq){
  
  seq.names = names(seq)
  
  seq.rc = c()
  for(s in seq){
    seq.rc = c(seq.rc, revCompl(s))
  }

  names(seq.rc) = seq.names
  
  return(seq.rc)
}



#' Generate the complement of a vectorized sequence
#'
#' @param s A character vector where each element is a single nucleotide.
#' @return A character vector representing the reverse complement of the input.
#' 
#' @examples
#' justCompl(c("A", "T", "G", "C"))
#' 
#' @author Anna A. Igolkina 
#' @export
justCompl <- function(s){
  
  if(length(s) == 1){
    flag.merge = T
  } else {
    flag.merge = F
  }
  s <- prepareNtSeq(s)
  
  # Empty sequence
  if(length(s) == 0){
    if(flag.merge) return('')
    return(character(0))
  }
  
  if(nchar(s[1]) != 1) stop('Sequence should be vectorised by nucleotides')
  complementary_nts <- c(
    A='T', T='A', C='G', G='C', 
    R='Y', Y='R', S='S', W='W', 
    K='M', M='K', B='V', D='H', 
    H='D', V='B', N='N', 
    a='T', t='A', c='G', g='C', 
    r='Y', y='R', s='S', w='W', 
    k='M', m='K', b='V', d='H', 
    h='D', v='B', n='N'
  )
  
  seqs.c = complementary_nts[s]
  if(sum(is.na(seqs.c)) != 0) stop('Wrong nucleotides are provided')
  
  if(flag.merge){
    seqs.c = nt2seq(seqs.c)
  } else {
    names(seqs.c) = NULL
  }
  
  return(seqs.c)
}


#' Perform Pairwise Alignment of Two DNA Sequences
#' 
#' Global alignment with \code{pwalign::pairwiseAlignment} (the function has
#' moved there from Biostrings, where it is defunct since 2.77.1).
#' 
#' @param s1 A character string representing the first DNA sequence.
#' @param s2 A character string representing the second DNA sequence.
#' @param gapOpening Gap opening penalty.
#' @param gapExtension Gap extension penalty.
#' @param substitutionMatrix Substitution matrix, or NULL for the default scoring.
#' 
#' @return A character vector with the two aligned sequences of equal length,
#' gaps included; named by the names of \code{s1} and \code{s2}.
#' @importFrom Biostrings DNAString
#' @export
pwAln <- function(s1, s2, gapOpening = 5, gapExtension = 2, substitutionMatrix = NULL){
  
  if (!is.character(s1)) stop("Error: s1 must be a character string.")
  if (!is.character(s2)) stop("Error: s2 must be a character string.")
  
  if(length(s1) * length(s2) != 1) stop("Error: Both s1 and s2 must be single-element arrays.")
  
  if(!requireNamespace("pwalign", quietly = TRUE)) stop("Error: pwAln needs the Bioconductor package 'pwalign'.")
  
  seq1 <- Biostrings::DNAString(s1)
  seq2 <- Biostrings::DNAString(s2)
  
  global.align <- pwalign::pairwiseAlignment(seq1, seq2,
                                    substitutionMatrix = substitutionMatrix, 
                                    gapOpening = gapOpening, gapExtension = gapExtension, 
                                    type = "global")
  # alignedPattern/alignedSubject keep both insertions and deletions, so the two
  # strings are of the same length; pattern()/subject() drop the insertions
  aligned.seq1 <- as.character(pwalign::alignedPattern(global.align))
  aligned.seq2 <- as.character(pwalign::alignedSubject(global.align))
  
  aligned = c(aligned.seq1, aligned.seq2)
  names(aligned) = c(names(s1), names(s2))
  
  return(c(aligned))
}

#' Compute Pairwise P-Distances
#'
#' This function calculates the pairwise p-distance matrix for a given alignment matrix.
#' The p-distance is the proportion of differing sites between two sequences, ignoring gap positions ('-').
#'
#' @param mx A character matrix where each row represents a sequence, and each column represents a site. 
#'
#' @return A numeric matrix representing pairwise p-distances. The matrix is symmetric,
#'         with `NA` values for sequence pairs where no valid alignment positions exist.
#' @export
distP.mx <- function(mx) {
  
  n <- nrow(mx)
  dist.mx <- matrix(0, n, n)
  
  for (i in seq_len(n)) {
    for (j in seq_len(n)) {
      if(j <= i) next
      
      valid.pos <- (mx[i, ] != "-") & (mx[j, ] != "-")
      
      diff.count <- sum(mx[i, valid.pos] != mx[j, valid.pos])
      aln.len <- sum(valid.pos)
      
      if (aln.len > 0) {
        dist.mx[i, j] <- diff.count / aln.len
        dist.mx[j, i] <- dist.mx[i, j]
      } else {
        dist.mx[i, j] <- NA
        dist.mx[j, i] <- NA
      }
    }
  }
  
  if(!is.null(rownames(mx))){
    colnames(dist.mx) = rownames(mx)
    rownames(dist.mx) = rownames(mx)
  }
  
  return(dist.mx)
}


#' Display attention messages with stylization
#'
#' This function displays a stylized attention message to alert the user.
#'
#' @param ... Arguments to be concatenated into an attention message string.
#' @param file Optional path to a log file; if not NULL, the message is appended to it.
#' @param echo Logical. If TRUE (default), print the message to the console.
#'
#' @return No return value, called for side effects.
#' 
#' @author Anna A. Igolkina 
#' @export
pokazAttention <- function(..., file = NULL, echo = T) {
  arguments_list <- list(...)
  # Check if any arguments are vectors
  for (i in seq_along(arguments_list)) {
    if (is.character(arguments_list[[i]]) && length(arguments_list[[i]]) > 1) {
      arguments_list[[i]] <- paste(arguments_list[[i]], collapse = " ")
    }
  }
  
  arguments <- paste('  Attention: ', paste(arguments_list, collapse = " "), sep = '')
  
  text.color <- crayon::make_style("#FF5F5F")  # same as pokaz_attention in bash (38;5;203)
  # bg <- make_style("grey5", bg = TRUE)
  fancy <- crayon::combine_styles(text.color)
  formatted_output <- fancy(arguments)
  
  if (echo) {
    # Output to console
    cat(formatted_output)
    cat('\n')
  }  
  
  if (!is.null(file)){
    # Capture the output and write to file
    write(arguments, file = file, append = TRUE)
  }
}


#' Display general stylized messages
#'
#' This function displays a general stylized message to the user.
#'
#' @param ... Arguments to be concatenated into a message string.
#' @param file Optional path to a log file; if not NULL, the message is appended to it.
#' @param echo Logical. If TRUE (default), print the message to the console.
#'
#' @author Anna A. Igolkina 
#' @export
pokaz <- function(..., file = NULL, echo = T) {
  arguments_list <- list(...)
  # Check if any arguments are vectors
  for (i in seq_along(arguments_list)) {
    if (is.character(arguments_list[[i]]) && length(arguments_list[[i]]) > 1) {
      arguments_list[[i]] <- paste(arguments_list[[i]], collapse = " ")
    }
  }
  
  arguments <- paste('  ', paste(arguments_list, collapse = " "), sep = '')
  
  # No colour: use the default foreground of the terminal theme
  formatted_output <- arguments

  if (echo) {
    # Output to console
    cat(formatted_output)
    cat('\n')
  }
  
  if (!is.null(file)){
    # Capture the output and write to file
    write(arguments, file = file, append = TRUE)
  }
}


#' Display a stage stylized messages
#'
#' This function displays a general stylized message to the user.
#'
#' @param ... Arguments to be concatenated into a message string.
#' @param file Optional path to a log file; if not NULL, the message is appended to it.
#' @param echo Logical. If TRUE (default), print the message to the console.
#'
#' @author Anna A. Igolkina 
#' @export
pokazStage <- function(..., file = NULL, echo = T) {
  arguments_list <- list(...)
  # Check if any arguments are vectors
  for (i in seq_along(arguments_list)) {
    if (is.character(arguments_list[[i]]) && length(arguments_list[[i]]) > 1) {
      arguments_list[[i]] <- paste(arguments_list[[i]], collapse = " ")
    }
  }
  
  arguments <- paste('* ', paste(arguments_list, collapse = " "), sep = '')
  
  text.color <- crayon::make_style("#00AFAF")  # same as pokaz_stage in bash (38;5;37)
  # bg <- make_style("grey5", bg = TRUE)
  fancy <- crayon::combine_styles(text.color)
  formatted_output <- fancy(arguments)
  
  if (echo) {
    # Output to console
    cat(formatted_output)
    cat('\n')
  }  
  
  if (!is.null(file)){
    # Capture the output and write to file
    write(arguments, file = file, append = TRUE)
  }
}


#' Safe Removal of Variable from Global Environment
#'
#' This function safely removes a specified variable from the global environment
#' if it exists. It avoids errors associated with trying to remove non-existent variables.
#' The function uses the variable itself as an argument and internally determines its name.
#'
#' @param var Variable to be removed (provided as the variable itself, not as a string).
#'
#' @examples
#' x <- 42
#' rmSafe(x)
#' rmSafe(xxx)  # no error
#' # x is now removed from the global environment
#' 
#' @author Anna A. Igolkina 
#' @export
rmSafe <- function(var) {
  var.name = deparse(substitute(var))
  if (exists(var.name, envir = globalenv())) {
    rm(list = var.name, envir = globalenv())
  }
}


#' Save All Local Objects in the current workspace to a File
#'
#' @param file.ws the name of the file where the workspace will be saved.
#'
#' @return None.
#'
#' @author Anna A. Igolkina 
#' @export
saveWorkspace <- function(file.ws){
  all.local.objects <- ls()
  save(list = all.local.objects, file = file.ws)
  pokaz('Workspace is saved in', file.ws)
}


#' Calculate the Repeat Score of a String
#'
#' @description
#' `repeatScore` computes the repeat score for a given string based on the frequency 
#' of repeating substrings within the string. The repeat score is the ratio of the 
#' total count of repeating substrings (exceeding a specified cutoff) to the total 
#' number of substrings.
#'
#' @param s The input string for which the repeat score is to be calculated.
#' @param wsize Window size for substring generation (default is 11). This determines 
#' the length of each substring extracted from the input string for analysis.
#' @param dup.cutoff Cutoff for considering a substring as repeating (default is 2). 
#' Substrings that appear more times than this cutoff contribute to the repeat score.
#'
#' @return A single numeric value representing the repeat score of the input string.
#' This score is the ratio of the count of substrings appearing more than `dup.cutoff` 
#' times to the total number of substrings generated.
#' A sequence shorter than `wsize` has no full window: the score is 0, with a warning.
#'
#' @examples
#' library(stringi)  # Ensure the stringi package is loaded
#' s = 'TAAACCCTAAACCCTAAACCCTAAACCCTAACCCTAAACCCTAAACCCTAAACCCTAAACCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCCTAAACCC'
#' repeatScore(s)
#'
#' @author Anna A. Igolkina 
#' @export
repeatScore <- function(s, wsize = 11, dup.cutoff = 2){

  n.wnd <- nchar(s) - wsize + 1

  # ---- Sequence shorter than wsize: no full window ----
  if(n.wnd < 1){
    warning('Sequence is shorter than wsize: no full window, repeat score is 0')
    return(0)
  }

  # ---- Fast path ----
  # Encode each window as a single integer key in base = (#distinct symbols),
  # then integer/radix-sort instead of sorting wsize-length strings. This is a
  # bijective encoding of the windows, so duplicate counts (and therefore the
  # score) are byte-identical to the string-sort version, but ~6x faster.
  r    <- as.integer(charToRaw(s))          # byte code per character
  u    <- sort(unique(r))                   # distinct symbols actually present
  code <- match(r, u) - 1L                  # 0-based digit per position
  base <- length(u)

  # A double holds integers exactly only up to 2^53: for longer windows different
  # keys would merge, so compare the windows themselves
  if(wsize * log2(base) > 53){
    substrings <- sort(substring(s, 1:n.wnd, wsize:nchar(s)), method = 'radix')
    cnt <- rle(substrings)$lengths
    return(sum(cnt[cnt > dup.cutoff]) / n.wnd)
  }

  # windows x wsize matrix of digits -> weighted sum = per-window key
  idx  <- outer(0:(n.wnd - 1L), 0:(wsize - 1L), "+") + 1L
  keys <- sort(as.vector(matrix(code[idx], nrow = n.wnd) %*% base^(0:(wsize - 1))))

  cnt <- rle(keys)$lengths
  return(sum(cnt[cnt > dup.cutoff]) / n.wnd)
}


#' Repeat Score for a Vector of Sequences (compiled fast path)
#'
#' Vectorised equivalent of \code{sapply(s, repeatScore)}. Delegates to the
#' compiled \code{repeatScoreVecCpp} (~8x faster on chromosome-scale input);
#' results are byte-identical to \code{\link{repeatScore}}. Sequences shorter
#' than \code{wsize} get 0, with one warning for all of them. Falls back to the
#' pure-R loop if the compiled symbol is unavailable (e.g. an R-only install).
#'
#' @param s A character vector of sequences (the parts of a chromosome).
#' @param wsize Window (k-mer) length. Default 11.
#' @param dup.cutoff Minimum group size to count as a repeat. Default 2.
#' @return A numeric vector of repeat scores, one per element of \code{s}.
#'
#' @author Anna A. Igolkina
#' @export
repeatScoreVec <- function(s, wsize = 11, dup.cutoff = 2){
  # Scripts source() utils.R without library(pannagram), so reach the compiled
  # function through the installed namespace; fall back to pure R if missing.
  # Only a missing compiled symbol (or package) means "use R"; an error of the
  # C++ code itself (bad input, out of memory) is passed on, not hidden.
  sc <- tryCatch(pannagram:::repeatScoreVecCpp(s, wsize, dup.cutoff),
                 error = function(e){
                   if(grepl('_pannagram_repeatScoreVecCpp|no package called', conditionMessage(e))) return(NULL)
                   stop(e)
                 })
  if(is.null(sc)){
    return(vapply(s, repeatScore, numeric(1), wsize, dup.cutoff, USE.NAMES = FALSE))
  }
  # Sub-wsize parts return NA from C++: no full window, score 0
  sh <- which(nchar(s) < wsize)
  if(length(sh)){
    warning(length(sh), ' sequence(s) shorter than wsize: no full window, repeat score is 0')
    sc[sh] <- 0
  }
  sc
}


#' Convert Combination String to Reference Chromosome Number
#'
#' This function parses a combination string of the format 'X_Y' where X and Y are numbers.
#' It extracts the second number (Y) from the combination and returns it as a numeric value.
#' The function is designed to work with chromosome combinations.
#'
#' @param s.comb A string representing a chromosome combination in the format 'X_Y'.
#'               Both X and Y must be numeric values.
#'
#' @return An integer representing the second part (Y) of the combination.
#'
#' @examples
#' comb2ref("3_5") # returns 5
#' 
#' @author Anna A. Igolkina 
#' @export
comb2ref <- function(s.comb){
  pattern <- "^\\d+_\\d+$"
  if(!grepl(pattern, s.comb)) stop('Something is wrong with the combinations of chromosomes')
  ref.chr = as.numeric(strsplit(s.comb, '_')[[1]][2])
  return(ref.chr)
}


#' Load or Install and Load an R Package
#'
#' This function attempts to load an R package. If the package is not already installed,
#' it tries to install the package from CRAN and then loads it. This is useful for ensuring
#' that scripts or analyses have access to required packages with minimal manual intervention.
#'
#' @param package The name of the package to load. This should be a character string.
#'
#' @return Invisible NULL. This function is called for its side effect of loading a package
#' or displaying a message if the package cannot be installed.
#'
#' @examples
#' load.library("ggplot2") # Attempts to load ggplot2, installing it first if necessary
#' 
#' @author Anna A. Igolkina 
#' @export
load.library <- function(package) {
  # Attempt to load the package
  if (!require(package, character.only = TRUE, quietly = TRUE)) {
    # If the package is not installed, attempt to install it
    install_result <- tryCatch({
      install.packages(package, quiet = TRUE)
      TRUE  # Return TRUE if the installation is successful
    }, error = function(e) {
      FALSE  # Return FALSE if an error occurs during installation
    })
    
    # Check if the installation was successful
    if (!install_result) {
      message(paste("Failed to install package '", package, 
                    "'. Check if it is available for your version of R and if the package name is correct.", sep=""))
    } else {
      # Attempt to load the package after installation
      library(package, character.only = TRUE)
    }
  }
}


#' Find Sequences of Ones in Binary Vector
#'
#' Identifies and returns the start and end indices of consecutive sequences of ones in a binary vector.
#'
#' @param g.bin A vector containing zeros and ones.
#' 
#' @return A data frame with columns `beg` and `end`.
#' 
#' @examples
#' g.bin <- c(0, 1, 1, 0, 1, 0, 0, 1, 1, 1, 0)
#' findOnes(g.bin)
#' #   beg end
#' # 1   2   3
#' # 2   5   5
#' # 3   8  10
#' 
#' @author Anna A. Igolkina 
#' @export
findOnes <- function(g.bin) {
  if (!all(g.bin %in% c(0, 1))) stop("The array should contain only 0 and 1")
  
  changes <- diff(c(0, g.bin, 0))
  beg <- which(changes == 1)
  end <- which(changes == -1) - 1
  return(data.frame(beg = beg, end = end))
}

#' Find consecutive runs in a numeric vector
#'
#' This function identifies sequences of consecutive numbers in a numeric vector
#' and returns the starting and ending positions of each sequence, as well as 
#' the values at the start and end of the sequence and the length of each run.
#'
#' @param vec A numeric vector to analyze for consecutive runs.
#' @return A data frame with the following columns:
#' \item{beg}{Starting index of each run.}
#' \item{end}{Ending index of each run.}
#' \item{len}{Length of each run (number of consecutive numbers).}
#' \item{v.beg}{Value at the start of each run.}
#' \item{v.end}{Value at the end of each run.}
#' 
#' @examples
#' # Example usage
#' vec <- c(1, 2, 3, 5, 6, 7, 10, 11, 12, 14)
#' findRuns(vec)
#'
#' @export
findRuns <- function(vec) {
  # Check if the vector is empty
  if(length(vec) == 0) {
    return(data.frame( beg = integer(), 
                       end = integer(), 
                       len = integer(), 
                       v.beg = numeric(), 
                       v.end = numeric() ))
  }
  
  # Find the starting indices of consecutive sequences
  pos.beg <- which(c(TRUE, abs(diff(vec)) != 1))
  
  # Find the ending indices of consecutive sequences
  pos.end <- c(pos.beg[-1] - 1, length(vec))
  
  # Return a data frame with start/end positions, values, and lengths of runs
  return(data.frame(
    beg = pos.beg, 
    end = pos.end, 
    len = pos.end - pos.beg + 1,
    v.beg = vec[pos.beg], 
    v.end = vec[pos.end]
  ))
}


#' Replace zero elements with the previous non-zero element
#'
#' This function replaces all zero elements in a numeric vector with the last non-zero element that appeared before it.
#'
#' @param x A numeric vector which may contain zeros.
#' @return A numeric vector with zeros replaced by the most recent non-zero value.
#' @examples
#' x <- c(0, 3, 0, 0, 10, 0, 6, 0, 0, 2, 0, 1111,1,1,1, -19, 0, 34, 0)
#' fillPrev(x)
#'
#' @export
fillPrev <- function(x) {
  
  # Determine how many first elements are zeros
  n <- sum(cumprod(x == 0))
  
  if(n == length(x)) return(x)
  
  non_zero <- x != 0  # non-zero elements
  
  # Use cummax to fill zero positions with the last non-zero value
  x <- x[cummax(seq_along(x) * non_zero)]
  
  # Append n first zeros
  if (n > 0) {
    x <- c(rep(0, n), x)
  }
  
  return(x)
}

#' Fill zeros with the next non-zero value
#'
#' @param x A numeric vector that may contain zeros.
#' @return A numeric vector where zeros are filled with the next non-zero values.
#' If there is no next non-zero value, the zeros remain unchanged.
#' @export
fillNext <- function(x) {
  
  # Apply rev-fillPrev-rev
  x <- rev(fillPrev(rev(x)))

  return(x)
}


# Example usage
# vec <- c(0, 3, 0, 0, 5, 0, 6, 0, 0, 2)
# replace_zeros_with_last_nonzero(vec)


#' Finds Duplicates and return unique values
#'
#' @param x Vector to search for duplicates.
#' @return Vector of unique duplicated values from `x`.
#' @examples
#' uniqueDuplicates(c(1, 2, 2, 3, 4, 4, 5))
#' 
#' @author Anna A. Igolkina 
#' @export
uniqueDuplicates <- function(x){
  return(unique(x[duplicated(x)]))
}


#' Finds indexes of all non-unique values
#'
#' @param x Vector to search for duplicates.
#' @return Indexes of duplicated values from `x`.
#' 
#' @author Anna A. Igolkina 
#' @export
idxDuplicates <- function(x){
  y = unique(x[duplicated(x)])
  return(which(x %in% y))
}


#' Write GFF Data to File
#'
#' Writes first 9 columns of the table to the gff file.
#'
#' @param gff A data frame representing GFF data.
#' @param file The path to the file where the GFF data should be written.
#' 
#' @author Anna A. Igolkina 
#' @export
writeGFF <- function(gff, file){
  gff.header <- c("##gff-version 3")
  writeLines(gff.header, con = file)
  write.table(gff[,1:9], file,
              quote = FALSE, row.names = FALSE,
              col.names = FALSE, sep = "\t", append = TRUE)
}


#' Calculate Moving Window Mean
#'
#' This function calculates the moving window mean for a given numeric vector.
#' The window size is adjustable, allowing for flexibility in how the mean is calculated over the vector.
#'
#' @param v A numeric vector
#' @param wnd.size The size of the window over which the mean is calculated. Default is 10000.
#'
#' @return A numeric vector containing the moving window mean values.
#' @examples
#' v <- 1:100000
#' wndMean(v, wnd.size = 10000)
#' 
#' @author Anna A. Igolkina 
#' @export
wndMean <- function(v, wnd.size = 10000){
  # Calculate the length of the input vector
  len.v <- length(v)
  # Determine the number of full parts within the window size
  num.parts <- len.v %/% wnd.size
  # Initialize a vector for storing the mean values
  wnd.mean <- numeric(num.parts + ifelse(len.v %% wnd.size > 0, 1, 0))
  
  # Calculate the mean for each full part
  for(i in seq_len(num.parts)) {
    wnd.mean[i] <- mean(v[((i-1) * wnd.size + 1) : (i * wnd.size)])
  }
  
  # Calculate the mean for the last part if it is smaller than the window size
  if(len.v %% wnd.size > 0) {
    wnd.mean[num.parts + 1] <- mean(v[(num.parts*wnd.size + 1):len.v])
  }
  
  return(wnd.mean)
}

#' Sliding Window Summation
#'
#' @param d Numeric vector. The data vector for which the sliding summation is performed.
#' @param wnd.len Integer. The length of the sliding window. Must be a positive integer.
#' @param echo Logical. If `TRUE`, the function will print dots to the console during execution. Default is `TRUE`.
#'
#' @return A numeric vector containing the result of the sliding window summation.
#' 
#' @author Anna A. Igolkina 
#' @export
wndSum <- function(d, wnd.len, echo=T){
  d.len = length(d)
  d.sum <- d
  if(echo) cat('\n')
  for (i in seq_len(min(wnd.len - 1, d.len))) {
    if(echo) cat('.')
    d.sum <- d.sum + c(tail(d, d.len - i), rep(0, i))
  }
  if(echo) cat('\n')
  if(echo) pokazAttention('Please fix this function: remove flanking results')
  return(d.sum)
}


#' Read BLAST Output File
#'
#' Reads a BLAST output file and returns its contents as a data frame. If the file contains
#' no data (only comments or empty), `NULL` is returned. It assumes that the file does not
#' have a header and all strings should not be converted to factors.
#'
#' @param file The BLAST output file to be read.
#' @param stringsAsFactors Logical. Should character columns be converted to factors. Default is FALSE.
#' @param header Logical. Does the file have a header line. Default is FALSE.
#' @return A data frame containing the contents of the BLAST file if it contains data; otherwise, `NULL`.
#' 
#' @author Anna A. Igolkina 
#' @export
readBlast <- function(file, stringsAsFactors=F, header=F) {
  # Fast path: data.table::fread reads these BLAST tables (dominated by the large
  # qseq/sseq columns) ~5-10x faster than read.table and scans the file only once,
  # instead of the readLines()+read.table() double read below. Output is identical
  # (same columns/classes/values). Falls back to read.table if data.table is absent.
  if(requireNamespace("data.table", quietly = TRUE)){
    x <- tryCatch(
      suppressWarnings(data.table::fread(file, header = header, sep = "\t", data.table = FALSE,
                                         showProgress = FALSE,
                                         stringsAsFactors = stringsAsFactors)),
      error = function(e) NULL)
    if(is.null(x) || nrow(x) == 0) return(NULL)
    return(x)
  }

  # Fallback: original reader (no data.table available)
  if (any(grepl("^[^#]", readLines(file)))) {
    return(read.table(file, sep = "\t", quote = "", stringsAsFactors = stringsAsFactors,  header = header, comment.char = "", check.names = F))
  } else {
    return(NULL)
  }
}

#' Read Lower Triangular Distance Matrix from File
#'
#' @param file A character string specifying the path to the input file.
#' @return A symmetric numeric matrix.
#'
#' @export
readDist <- function(file) {
  
  # Read file line by line
  lines <- readLines(file)
  
  # Parse each line: split by whitespace and convert to numeric
  parsed <- lapply(lines, function(line) {
    as.numeric(strsplit(trimws(line), "\\s+")[[1]])
  })
  
  # Check consistency: line i should have i elements (lower triangular form)
  n <- length(parsed) + 1
  if (!all(sapply(seq_len(n-1), function(i) length(parsed[[i]]) == i))) {
    stop("File format is not a valid lower triangular distance matrix.")
  }
  
  # Initialize a square matrix of size n x n
  mat <- matrix(0, n, n)
  
  # Fill the lower and upper triangle symmetrically
  for (i in seq_len(n-1)) {
    mat[i+1, 1:i] <- parsed[[i]]
    mat[1:i, i+1] <- parsed[[i]]
  }
  
  return(mat)
}


#' Show BLAST Results Without Sequences
#'
#' This function displays a subset of BLAST results, focusing on specific columns and optionally, specific rows.
#'
#' @param x A data frame containing BLAST results.
#' @param irow Optional vector of row indices to display. If NULL, it displays the first 100 rows or less if the data frame is smaller.
#' @param add Optional vector of additional column indices to include in the display.
#'
#' @return Prints the specified subset of the BLAST data frame. This function does not return any value.
#' 
#' @author Anna A. Igolkina 
#' @export
showt <- function(x, irow=NULL, add = c()){
  idx = c(1:5, 7, add)
  idx = intersect(idx, 1:ncol(x))
  irow = irow[irow <= nrow(x)]
  
  if(is.null(irow)){
    print(x[seq_len(min(100, nrow(x))), idx])
  } else {
    print(x[irow, idx])
  }
}


#' Max value in each row
#'
#' @param mx Numeric matrix
#' @return Numeric vector with the maximum values of each row
#' 
#' @author Anna A. Igolkina 
#' @export
rowMax <- function(mx) {
  res = rep(NA, nrow(mx))
  idx.not.na = rowSums(!is.na(mx)) > 0
  res[idx.not.na] = apply(mx[idx.not.na,,drop=F], 1, max, na.rm = TRUE)
  names(res) = rownames(mx)
  return(res)
}

#' Max value in each column
#'
#' @param mx Numeric matrix
#' @return Numeric vector with the maximum values of each column
#' 
#' @author Anna A. Igolkina 
#' @export
colMax <- function(mx) {
  res = rep(NA, ncol(mx))
  idx.not.na = colSums(!is.na(mx)) > 0
  res[idx.not.na] = apply(mx[, idx.not.na, drop=F], 2, max, na.rm = TRUE)
  names(res) = colnames(mx)
  return(res)
}

#' Min value in each row
#'
#' @param mx Numeric matrix
#' @return Numeric vector with the minimum values of each row
#' 
#' @author Anna A. Igolkina 
#' @export
rowMin <- function(mx) {
  res = rep(NA, nrow(mx))
  idx.not.na = rowSums(!is.na(mx)) > 0
  res[idx.not.na] = apply(mx[idx.not.na, , drop=F], 1, min, na.rm = TRUE)
  names(res) = rownames(mx)
  return(res)
}

#' Min value in each column
#'
#' @param mx Numeric matrix
#' @return Numeric vector with the minimum values of each column
#' 
#' @author Anna A. Igolkina 
#' @export
colMin <- function(mx) {
  res = rep(NA, ncol(mx))
  idx.not.na = colSums(!is.na(mx)) > 0
  res[idx.not.na] = apply(mx[, idx.not.na, drop=F], 2, min, na.rm = TRUE)
  names(res) = colnames(mx)
  return(res)
}

#' Check for the presence of the word "Done" in a log file
#'
#' This function reads the content of a specified log file and checks if the word "Done" (case-insensitive)
#' is present in any line. If the word is found, the function returns TRUE. Otherwise, it returns FALSE.
#' If the word is found, the function exits early.
#'
#' @param file.log A character string specifying the path to the log file.
#' @param word A word to search for (case-insensitive). Default is "Done".
#' @return Logical. TRUE if the word "Done" is found, FALSE otherwise.
#' 
#' @author Anna A. Igolkina 
#' @export
checkDone <- function(file.log, word = "Done") {
  
  if (!file.exists(file.log)) {
    return(FALSE)
  }
  
  log.content <- readLines(file.log, warn = FALSE)
  contains.done <- any(grepl(word, log.content, ignore.case = TRUE))
  if (contains.done) {
    return(TRUE)
  } else {
    return(FALSE)
  }
}


#' Check if a file exists
#' @param file.name File name
#' @export
checkFile <- function(file.name) {
  if (!file.exists(file.name)) {
    pokazAttention("File", file.name, "does not exist.")
    stop("File does not exist.")
  }
  invisible(NULL)
}

#' Check if a folder exists
#' @param dir.name Directory name
#' @export
checkDir <- function(dir.name) {
  if (!dir.exists(dir.name)) {
    pokazAttention("Directory", dir.name, "does not exist.")
    stop("Directory does not exist.")
  }
  invisible(NULL)
}


#' Find the Longest Common Prefix of Strings
#'
#' @param info A character vector of strings
#'
#' @return A character string representing the longest common prefix of all input strings 
#' 
#' @export
commonPrefix <- function(info){
  if(length(info) == 0){
    return('')
  }
  if(length(info) == 1){
    return(info)
  }
  s.pref = seq2nt(info[1])
  for(i in 2:length(info)){
    s = seq2nt(info[i])
    for(j in seq_along(s.pref)){
      if((j > length(s)) || (s[j] != s.pref[j])){
        if(j == 1){
          return('')
        }
        s.pref = s.pref[1:(j-1)]
        break
      }
    }
  }
  return(paste0(s.pref, collapse = ''))
}

#' Check Format of Combinations
#'
#' Validates that all elements of a character vector follow the pattern "number_number".
#'
#' @param vec A character vector to check.
#'
#' @return Logical scalar. `TRUE` if all elements match the pattern, otherwise `FALSE`.
#' @examples
#' checkCombinations(c("12_34", "5_67"))   # TRUE
#' checkCombinations(c("12_34", "ab_c"))    # FALSE
#' @export
checkCombinations <- function(vec) {
  if (!all(sapply(vec, is.character))) {
    stop('All elements should strings')
  }
  pattern <- "^\\d+_\\d+$"
  all(grepl(pattern, vec))
}


#' Parse specific part of split strings
#'
#' @param strings Character vector to parse.
#' @param n Index of the part to extract (integer).
#' @param split Split pattern (default "\\|").
#' @param numeric Logical; convert output to numeric (default FALSE).
#'
#' @return A character or numeric vector with the extracted elements.
#' @examples
#' parseStrings(c("A|B|C", "D|E|F"), 2)
#' parseStrings(c("1|2|3", "4|5|6"), 3, numeric = TRUE)
#'
#' @export
parseStrings <- function(strings, n, split = "\\|", numeric = FALSE) {
  if (missing(n)) stop("`n` is required")
  if (length(strings) == 0) return(if (numeric) numeric(0) else character(0))
  m = max(lengths(strsplit(strings, split)))
  parts <- stringr::str_split_fixed(strings, split, m)
  res <- parts[, n]
  if (numeric) res <- as.numeric(res)
  names(res) = strings
  return(res)
}

#' Helper function to validate and preprocess input sequences
#' @param seq A single string or a character vector of single nucleotides.
#' @export
prepareNtSeq <- function(seq) {
  ## --- Convert and validate a sequence ---
  
  # If input is a single string, convert it to a character vector
  if (is.character(seq) && length(seq) == 1) {
    # Convert string to vector of letters (assumes seq2nt is available)
    seq <- seq2nt(seq)
  }
  
  # Ensure the result is a character vector
  if (!is.character(seq)) {
    stop("Input sequence must be a character vector or a convertible string.")
  }
  
  # Ensure the vector of characters
  if (any(nchar(seq) != 1)) {
    # seq.long = seq[nchar(seq) > 1]
    stop("Sequence contains elements longer than one character.")
  }
  
  return(seq)
}
