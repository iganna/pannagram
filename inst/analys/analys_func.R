#' Convert GFF Annotations Using MSA Data
#'
#' This function converts GFF annotations using multiple sequence alignment (MSA) data.
#' It processes data for a specified number of chromosomes and modifies annotations according to
#' the mappings in the MSA.
#'
#' @param acc1 String representing the first accession (which has the annotation).
#' @param acc2 String representing the second accession (which annotation you want to produce).
#' @param gff1 DataFrame of GFF annotations of the first accession to be converted.
#' @param path.proj String path to the Pannagram project folder (MSA files are taken from features/alignments/).
#' @param aln.type String specifying the prefix or type of alignment data being used; this might include prefixes such as 'pan' for generic MSA or 'comb_' for combined reference-based alignments.
#' @param ref.acc String identifier for the accession, which was used to sort the MSA position order.
#' @param exact.match Logical flag determining the use of exact position matching (default is TRUE).
#' @param s.chr String used to split the chromosomal name and extract the chromosome number, following a specific pattern such as '*_ChrX' where 'X' denotes a chromosome number.
#' @param echo Logical flag for messages during execution (default is FALSE).
#' @param pangenome.name String specifying a name to represent the pangenomic coordinate system if one of the accessions is named 'pangen', enabling transfers with pangenome coordinates.
#' @param remain Logical; if TRUE, return all columns of \code{gff1}, otherwise only the first nine GFF columns (default is FALSE).
#' @param ... For Pannagram v1.1 output, \code{path.cons} (or \code{path.msa}) with the path to MSA files instead of \code{path.proj}.
#' 
#' @return Data frame of the annotations converted to \code{acc2}, in GFF format.
#' Annotations which can not be transferred (they fall into a gap or across the
#' border of a synteny block) are dropped. Columns are as in \code{gff1} when
#' \code{remain} is TRUE, otherwise the first nine GFF columns.
#' 
#' @examples
#' \dontrun{
#' gff_data <- gff2gff("acc1", "acc2", gff1, path.proj = "path/to/project/")
#' }
#' 
#' @export
gff2gff <- function(acc1, acc2, # if one of the accessions is called 'pangen', then transfer is with pangenome coordinate
                    gff1, 
                    path.proj=NULL,
                    aln.type = 'pan',  # please provide correct prefix. For example, in case of reference-based, it's 'comb_'
                    ref.acc='',
                    exact.match=T, 
                    s.chr = '_Chr', # in this case the pattern is "*_ChrX", where X is the number
                    echo=FALSE,
                    pangenome.name='Pangen',
                    remain=F, ...
                    ){
  
  # --- Determine Pannagram version and corresponding paths ---
  dot.args <- list(...)
  pannagram.paths = getPannagramPaths(path.proj, dot.args)
  path.cons <- pannagram.paths$path.msa
  
  # --- Variables ---
  gr.accs.e = "accs/"
  
  # Set of names of accettions, which can be used to specify pangenomes coordinates
  pangenome.names = unique(c(pangenome.name, 'Pangen', 'Pangenome', 'Pannagram'))
  colnames.full1 = colnames(gff1)
  
  if(ref.acc == ''){
    ref.suff = ref.acc
  } else {
    # ref.suff = paste0('_ref_', ref.acc)
    ref.suff = paste0('_', ref.acc)
  }
  
  if(ref.acc != ''){
    aln.type = 'ref'
  }
  
  if(acc1 == acc2) stop('Accessions provided are identical')
  
  # --- Determine the number of chromosomes ---
  
  i.chr <- 1
  while (TRUE) {
    file.msa.tmp <- paste0(path.cons, aln.type, '_', i.chr, '_', i.chr, ref.suff, '.h5')
    if (!file.exists(file.msa.tmp)) break
    i.chr <- i.chr + 1
  }
  n.chr <- i.chr - 1
  if (n.chr == 0) {
    pokaz(path.cons)
    pokaz(aln.type)
    pokazAttention('Required format:', paste0(path.cons, aln.type, '_', 'X_X', ref.suff, '.h5'))
    stop('Files in the required format do not exist.')
  }
  if(echo) pokaz("Number of chromosome is", n.chr)
 
  # Remove zero or negative positions
  idx_negative <- ((gff1$V4 <= 0) | (gff1$V5 <= 0))
  if (any(idx_negative)) {
    pokazAttention("Some positions in the input data are <= 0. They will be removed")
    gff1 <- gff1[!idx_negative, ]
  }
  
  # Indexing
  gff1$idx = seq_len(nrow(gff1))
  
  # Get chromosomes by format
  gff1 =  extractChrByFormat(gff1, s.chr)
  gff1 = gff1[order(gff1$chr),]

  # Fitler out blocks
  gff1 = filterBlocks(acc1, gff1, pangenome.names, n.chr, path.cons, aln.type, ref.suff, gr.accs.e,
                      exact.match = exact.match)

  if(nrow(gff1) == 0){
    pokazAttention('No annotations to convert')
    if(remain){
      return(gff1[,colnames.full1])
    }else {
      return(gff1[,1:9])
    }
  }
  
  # Construct 2
  colnames.1.to.9 = colnames(gff1)[1:9]
  colnames(gff1)[1:9] = paste0('V', 1:9)
  # Prepare new annotation
  gff2 = gff1
  gff2$len.init = gff2$V5 - gff2$V4 + 1
  gff2$V9 = paste0(gff2$V9, ';len_init=', gff2$len.init)
  gff2$V2 = 'pannagram'
  gff2$V4 = 0
  gff2$V5 = 0
  gff2$V1 = gsub(acc1, acc2, gff2$V1)
  
  for(i.chr in 1:n.chr){
    pokaz('Chromosome', i.chr)
    
    # ---
    # If there some regions to annotate from the chromosome i.chr
    idx.chr = which(gff2$chr == i.chr)
    if(length(idx.chr) == 0) next
    # ---
    
    if(echo) pokaz('Chromosome', i.chr)
    file.msa = paste0(path.cons, aln.type, '_', i.chr, '_', i.chr, ref.suff, '.h5')
    
    if(tolower(acc1) %in% tolower(pangenome.names)){
      v = rhdf5::h5read(file.msa, paste0(gr.accs.e, acc2))
      v = cbind(1:length(v), v)
    } else if (tolower(acc2) %in% tolower(pangenome.names)){
      v = rhdf5::h5read(file.msa, paste0(gr.accs.e, acc1))
      v = cbind(v, 1:length(v))
    } else {  # Two different accessions
      v = cbind(rhdf5::h5read(file.msa, paste0(gr.accs.e, acc1)),
                rhdf5::h5read(file.msa, paste0(gr.accs.e, acc2)))  
    }
    
    max.chr.len = max(nrow(v), max(abs(v[!is.na(v)])))
    idx.chr = idx.chr[gff1$V5[idx.chr] <= max.chr.len]
    
    v = v[v[,1]!=0,,drop=F]
    v = v[!is.na(v[,1]),,drop=F]
    v = v[!is.na(v[,2]),,drop=F]
    idx.v.neg = which(v[,1] < 0)
    if(length(idx.v.neg) > 0){
      v[idx.v.neg,] = v[idx.v.neg,] * (-1)
    }
    # v = v[order(v[,1]),]  # Not necessarily 
    
    # Get correspondence between two accessions
    v.corr = rep(0, max.chr.len)
    v.corr[v[,1]] = v[,2]
    
    if(echo) pokaz('Number of provided annotations:', length(idx.chr))
    
    if(exact.match){
      # Exact match of positions
      gff2$V4[idx.chr] = v.corr[gff1$V4[idx.chr]]
      gff2$V5[idx.chr] = v.corr[gff1$V5[idx.chr]]
    } else {
      w = getPrevNext(v.corr)
      w$v.next[is.na(w$v.next)] = 0
      w$v.prev[is.na(w$v.prev)] = 0
      
      gff2$V4[idx.chr] = w$v.next[gff1$V4[idx.chr]]
      gff2$V5[idx.chr] = w$v.prev[gff1$V5[idx.chr]]
      
      # save(list = ls(), file = "tmp_workspace_gff2gff.RData")
      
      # If ids > length of the alignment, it will introduce NAs
      # gff2$V4[is.na(gff2$V4)] = 0
      # gff2$V5[is.na(gff2$V5)] = 0
      
      # if(sum(is.na(gff2$V4[idx.chr]) > 0)) stop('NA in gff2$V4[idx.chr]')
      # if(sum(is.na(gff2$V5[idx.chr]) > 0)) stop('NA in gff2$V5[idx.chr]')
    }
    idx.chr = idx.chr[(gff2$V4[idx.chr] != 0) & (gff2$V5[idx.chr] != 0)]
    
    # Information about blocks
    blocks = getSequntialBlocks(v[,2])
    bl.beg = blocks[abs(gff2$V4[idx.chr])]
    bl.end = blocks[abs(gff2$V5[idx.chr])]
    
    # save(list = ls(), file = "tmp_workspace_gff2gff.RData")
    
    idx.noneq = (bl.beg != bl.end) *1
    idx.noneq[is.na(idx.noneq)] = 1
    
    if(sum(idx.noneq) > 0){
      gff2$V4[idx.chr[idx.noneq == 1]] = 0
      gff2$V5[idx.chr[idx.noneq == 1]] = 0  
    }
    
    if(sum(is.na(gff2$V4[idx.chr])) > 0) stop('NA in gff2$V4[idx.chr]')
    if(sum(is.na(gff2$V5[idx.chr])) > 0) stop('NA in gff2$V5[idx.chr]')
  }
  
  idx.wrong.blocks = (sign(gff2$V4 * gff2$V5) != 1)
  
  # gff2[idx.wrong.blocks, c('V4', 'V5')] = 0
  gff2.loosing = gff2[idx.wrong.blocks,]
  gff2.remain = gff2[!idx.wrong.blocks,]
  
  # Fix direction
  s.strand = c('+'='-', '-'='+', '.'='.')
  idx.neg = gff2.remain$V4 < 0
  tmp = abs(gff2.remain$V4[idx.neg])
  # print(head(gff2.remain[idx.neg,]))
  gff2.remain$V4[idx.neg] = abs(gff2.remain$V5[idx.neg])
  gff2.remain$V5[idx.neg] = tmp
  gff2.remain$V7[idx.neg] = s.strand[gff2.remain$V7[idx.neg]]
  
  idx.trans = which(gff2.remain$V4 > gff2.remain$V5)
  if(length(idx.trans) > 0){
    gff2.remain = gff2.remain[-idx.trans,]
  }
  
  # Fitler out blocks
  gff2.remain = filterBlocks(acc2, gff2.remain, pangenome.names, n.chr, path.cons, aln.type, ref.suff, gr.accs.e)
  
  
  # Prepare results
  gff2.remain$len.new = gff2.remain$V5 - gff2.remain$V4 + 1
  if(nrow(gff2.remain) > 0){
    gff2.remain$V9 = paste0(gff2.remain$V9, ';len_new=', gff2.remain$len.new)  # add new length
    gff2.remain$V9 = paste(gff2.remain$V9, ';len_ratio=', 
                           round(gff2.remain$len.new / gff2.remain$len.init, 2), sep='')  # add new length
  } else {
    pokazAttention('No annotations were converted')
  }
  
  colnames(gff2.loosing)[1:9] = colnames.1.to.9
  colnames(gff2.remain)[1:9] = colnames.1.to.9
  
  
  if(remain){
    return(gff2.remain[,colnames.full1])
  }else {
    return(gff2.remain[,1:9])
  }
}


#' Convert BED Annotations Using MSA Data
#'
#' This function utilizes Multiple Sequence Alignment (MSA) data to convert BED annotations
#' from one genomic accession to another. It processes annotations and modifies them based
#' on the MSA mappings.
#'
#' @param bed1 DataFrame containing the BED annotations of the first accession.
#' @param ... Additional parameters passed to the gff2gff function, such as:
#'   - acc1: String identifier for the first accession, which contains the original annotations.
#'   - acc2: String identifier for the second accession, to which annotations are being transferred.
#'   - path.proj: String specifying the path to the Pannagram project folder.
#'   - ref.acc: String identifier for the accession used in to sort the positions in MSA.
#'   - exact.match: Logical flag indicating whether exact position matching should be used.
#'   - aln.type: String specifying the prefix of alignment files being used.
#'   - echo: Logical flag to enable or disable messages during the function's execution.
#'   - pangenome.name: String specifying a name to represent the pangenomic coordinate system.
#'   - s.chr: String used to split chromosomal names and extract the chromosome number.
#'
#' @return A DataFrame in BED format containing the converted annotations.
#'
#' @examples
#' \dontrun{
#' bed_data <- read.table("path/to/data.bed", header = TRUE, sep = "\t")
#' converted_bed <- bed2bed(bed_data, acc1 = "acc1", acc2 = "acc2", path.proj = "path/to/project/")
#' }
#'
#' @export
bed2bed <- function(bed1, 
                    ... # Use '...' to capture all other arguments
) {
  pokaz('bed2bed')
  # Convert BED to GFF-like format
  colnames.bed1 = colnames(bed1)
  colnames(bed1) = c('chrom', 'beg', 'end', 'name', 'score', 'strand')
  gff1 = data.frame(V1 = bed1$chrom,
                    V2 = 'tmp',
                    V3 = 'type',
                    V4 = bed1$beg + 1, # counting starts from 0
                    V5 = bed1$end,
                    V6 = bed1$score,
                    V7 = bed1$strand,
                    V8 = '.',
                    V9 = bed1$name
  )
  
  # Call gff2gff function, passing all additional parameters through '...'
  gff2 = gff2gff(gff1 = gff1, 
                 ...)
  gff2$V4 = gff2$V4 - 1  # counting starts from 0
  
  # Convert the output back to BED format
  bed2 = gff2[,c(1, 4, 5, 9, 6, 7)]
  colnames(bed2) = colnames.bed1[1:6]
  
  return(bed2)
}


#' Convert Positions between Accessions
#'
#' Wrapper over \code{gff2gff} for single positions.
#'
#' @param pos1 Data frame with three columns: chromosome, position and information.
#' @param ... Other arguments passed to \code{gff2gff}.
#'
#' @return Data frame of the same format with the converted positions.
#' @export
pos2pos <- function(pos1, 
                    ... # Use '...' to capture all other arguments
) {
  
  # Convert Positions to GFF-like format
  colnames.pos1 = colnames(pos1)
  colnames(pos1) = c('chrom', 'pos', 'info')
  gff1 = data.frame(V1 = pos1$chrom,
                    V2 = 'tmp',
                    V3 = 'type',
                    V4 = pos1$pos,
                    V5 = pos1$pos,
                    V6 = 0,
                    V7 = '+',
                    V8 = '.',
                    V9 = pos1$info
  )
  
  # Call gff2gff function, passing all additional parameters through '...'
  gff2 = gff2gff(gff1 = gff1, 
                 ...)
  
  # Convert the output back to Positions format
  pos2 = gff2[,c(1, 5, 9)]
  colnames(pos2) = colnames.pos1[1:3]
  
  return(pos2)
}

#' Extract chromosome number by a provided format
#' 
#' This function matches a specified chromosome format 
#' in the chromosome names of a GFF file,
#' extracts and saves the corresponding chromosome numbers.
#' 
#' @param gff A data frame containing the GFF file data.
#' @param s.chr The chromosome format to match. For example, "chr" for formats like "chr1", "chr2", etc.
#' @return A modified data frame with chromosome information extracted.
#' 
#' @examples
#' \dontrun{
#' gff_data <- read.table("data.gff", header = FALSE)
#' extractChrByFormat(gff_data, "chr") # Matches chromosome format starting with "chr"
#' }
#' 
extractChrByFormat <- function(gff, s.chr){
  
  n.gff = nrow(gff)
  # Cheromosome ID
  gff.matched.chr.format <- grepl(paste0(".*",s.chr,"\\d+"), gff$V1)
  if(sum(gff.matched.chr.format) < 0.7 * n.gff) stop('Check the chromosome formats (#1)')
  
  gff = gff[gff.matched.chr.format,]
  
  gff$chr <- as.numeric(sub(paste(".*",s.chr,"(\\d+)", sep = ''), "\\1", gff$V1))  # as.numeric: "Chr_01" -> 1, so it matches i.chr
  if(sum(is.na(gff$chr)) > 0) stop('Check the chromosome formats (#3)')
  
  if(nrow(gff) != n.gff){
    pokazAttention('Not all the gff records were recognized by chromosomal format, only',nrow(gff), 'out of', n.gff)
  }
  
  return(gff)
}

plotMsaFragment <- function(path.cons, 
                       acc,
                       chr,
                       beg,
                       end,
                       diff.mode=F,
                       ref.acc = '0', 
                       exact.match=T,
                       gr.accs.e = "accs/",
                       aln.type = 'pan',  # please provide correct prefix. For example, in case of reference-based, it's 'comb_'
                       echo=T,
                       pangenome.name='Pangen',
                       s.chr = '_Chr' # in this case the pattern is "*_ChrX", where X is the number
                       ){

  pokazAttention('Better not to use `plotMsaFragment`, but use `getMxFragment` together with `msaplot` ')
  seq.mx = getMxFragment(path.cons = path.cons, 
                         acc = acc,
                         chr = chr,
                         beg = beg,
                         end = end,
                         ref.acc=ref.acc,
                         exact.match=exact.match,
                         gr.accs.e=gr.accs.e,
                         aln.type=aln.type,
                         echo=echo,
                         pangenome.name=pangenome.name,
                         s.chr=s.chr)
  
  if(diff.mode){
    p3 = msadiff(seq.mx)
    s.diff = '_diff'
  } else {
    p3 = msaplot(seq.mx)
    s.diff = ''
  }  
  

  return(p3)
}

getMxFragment <- function(path.cons, 
                            acc,
                            chr,
                            beg,
                            end,
                            ref.acc = '0', 
                            exact.match=T,
                            gr.accs.e = "accs/",
                            aln.type = 'pan',  # please provide correct prefix. For example, in case of reference-based, it's 'comb_'
                            echo=T,
                            pangenome.name='Pangen',
                            s.chr = '_Chr' # in this case the pattern is "*_ChrX", where X is the number
){
  
  gr.accs.e <- "accs/"
  gr.accs.b <- "/accs"
  
  i.chr = chr
  pos1 = beg
  pos2 = end
  
  if(pos1 > pos2){
    pokazAttention('Positions were sorted')
    tmp = pos1
    pos1 = pos2
    pos2 = tmp
  }
  
  # Get positions in the pangenome coordinates
  pangenome.names = unique(c(pangenome.name, 'Pangen', 'Pangenome', 'Pannagram'))
  if(tolower(acc) %in% tolower(pangenome.names)){
    pos1.acc = pos1
    pos2.acc = pos2
  } else {
    file.msa = paste0(path.cons, aln.type, '_', i.chr, '_', i.chr, '_ref_',ref.acc,'.h5')
    v.acc = rhdf5::h5read(file.msa, paste0(gr.accs.e, acc))
    pos1.acc = which(v.acc == pos1)
    pos2.acc = which(v.acc == pos2)  
  }
  
  if(length(pos1.acc) == 0) stop('First position does not exist')
  if(length(pos2.acc) == 0) stop('Second position does not exist')
  
  # Get Alignment
  file.seq.msa = paste0(path.cons, 'seq_', i.chr, '_', i.chr, '_ref_',ref.acc,'.h5')
  
  rhdf5::h5ls(file.seq.msa)
  
  # Get accession names
  groups = rhdf5::h5ls(file.seq.msa)
  accessions = groups$name[groups$group == gr.accs.b]
  
  # Initialize vector and load MSA data for each accession
  seq.mx = matrix('-', nrow = length(accessions), ncol = pos2.acc - pos1.acc + 1)
  
  s.verbose = c('|', rep('-', length(accessions)), '|\n')
  if(echo) cat(paste0(s.verbose, collapse = ''))
  if(echo) cat('|')
  for(i.acc in seq_along(accessions)){
    # pokaz(accessions[i.acc])
    if(echo) cat('.')
    s.acc = rhdf5::h5read(file.seq.msa, paste0(gr.accs.e, accessions[i.acc]))
    
    # if(length(s.acc) != length(v.acc))  stop('MSA and seq do not match')
    seq.mx[i.acc,] = s.acc[pos1.acc:pos2.acc]
  }
  rownames(seq.mx) = accessions
  if(echo) cat('|\n')
  
  return(seq.mx)
}



#' Fill a vector with 1 corresponding to Begin and End positions in GFF Annotations
#' 
#' @param len.acc Integer, length of the vector.
#' @param gff Data frame with `beg` and `end` columns for GFF annotations: whole
#' numbers, \code{1 <= beg <= end}; intervals are closed and must not overlap.
#' An annotation which ends after \code{len.acc} is dropped as a whole.
#' Optional column `idx` gives the values to fill, otherwise 1, 2, ... in the order of `beg`.
#' 
#' @return Numeric vector of length \code{len.acc}: the value of the annotation at
#' each of its positions, 0 outside the annotations.
#' 
#' @examples
#' fillBegEnd(100, data.frame(beg = c(10, 30), end = c(20, 40)))
#' @export
fillBegEnd <- function(len.acc, gff){
  # One extra position for the step down after an annotation which ends at len.acc
  g = rep(0, len.acc + 1)

  gff = gff[gff$end <= len.acc,] # remove genes which are over the aligned regions
  gff = gff[order(gff$beg),]

  # Positions are whole numbers, 1 <= beg <= end
  idx.wrong = is.na(gff$beg) | is.na(gff$end) | 
    (gff$beg != round(gff$beg)) | (gff$end != round(gff$end)) |
    (gff$beg < 1) | (gff$beg > gff$end)
  if(any(idx.wrong)) {
    print(gff[idx.wrong,])
    stop('Wrong coordinates in GFF')
  }

  # Check for the overlap; intervals are closed, so a shared position is an overlap too
  diff = gff$beg[-1] <= gff$end[-nrow(gff)]
  if(sum(diff) > 0) {
    print(gff[min(which(diff)) + (0:1),])
    stop('Overlap in GFF')
  }

  if(!('idx' %in% colnames(gff))){
    gff$idx = seq_len(nrow(gff))
  }
  # Step up at the beginning and down right after the end.
  # The next annotation can begin right after the end, so the steps are added
  g[gff$beg] = gff$idx
  g[gff$end + 1] = g[gff$end + 1] - gff$idx
  g = cumsum(g)[seq_len(len.acc)]
  return(g)
}



#' Identify Included and Overlapping Annotations in GFF Data
#'
#' This function processes a GFF data frame to find and distinguish between 'include' relationships 
#' (where one annotation is completely within another of the same type) and overlaps (where annotations 
#' of the same type intersect but neither is completely within the other). It iteratively removes identified 
#' includes and overlaps from the dataset, returning a list with indices of includes, overlaps, and the 
#' remaining GFF data.
#'
#' @param gff A data frame representing GFF annotations, expected to contain `beg`, `end`, and `V1` 
#' columns, where `beg` and `end` represent the start and end of the annotations, respectively, and 
#' `V1` indicates the annotation type. The data frame should also contain an `idx` column, which uniquely 
#' identifies each annotation.
#' @param echo Logical flag to print the number of found includes and overlaps at each iteration (default is FALSE).
#'
#' @return A list containing three elements: `idx.include`, a data frame with `child` and `parent` indices 
#' indicating include relationships; `idx.overlap`, a vector of indices indicating overlaps; and `gff.cut`, 
#' the modified input data frame with includes and overlaps removed.
#'
#' @export
findIncludeAndOverlap <- function(gff, echo = F){
  
  gff.cut = gff
  
  # Find "Include"
  idx.include = c()
  while(T){
    n.gff.cut = nrow(gff.cut)
    idx = which((gff.cut$beg[-1] < gff.cut$end[-n.gff.cut]) &
                  (gff.cut$end[-1] <= gff.cut$end[-n.gff.cut]) &
                  (gff.cut$V1[-1] == gff.cut$V1[-n.gff.cut]))
    if(length(idx) == 0) break
    idx = idx + 1
    idx = setdiff(idx, idx + 1)
    if (echo) pokaz(length(idx))
    idx.include = rbind(idx.include, cbind(gff.cut$idx[idx], gff.cut$idx[idx-1]))
    gff.cut = gff.cut[-idx,]
  }
  idx.include = data.frame(child = idx.include[,1], parent = idx.include[,2])
  if(nrow(idx.include) > 0) idx.include = idx.include[order(idx.include$parent),]
  
  # Found Overlap
  idx.overlap = c()
  while(T){
    n.gff.cut = nrow(gff.cut)
    idx = which((gff.cut$beg[-1] < gff.cut$end[-n.gff.cut]) & 
                  (gff.cut$V1[-1] == gff.cut$V1[-n.gff.cut]))
    if(length(idx) == 0) break
    idx = idx + 1
    idx = setdiff(idx, idx + 1)
    if (echo) pokaz(length(idx))
    idx.overlap = c(idx.overlap, gff.cut$idx[idx])
    gff.cut = gff.cut[-idx,]
  }
  
  pokaz('Remained types:', unique(gff.cut$type))
  pokaz('Inlcude types:', unique(gff[gff$idx %in% idx.include$child,]$type))
  pokaz('Overlap types:', unique(gff[gff$idx %in% idx.overlap,]$type))
  
  return(list(idx.include = idx.include,
              idx.overlap = idx.overlap,
              gff.cut = gff.cut))
}


#' Check for Translocations in Numeric Vector
#'
#' Evaluates a numeric vector for translocations by identifying repeated 
#' non-zero elements after removing consecutive duplicates.
#'
#' @param g Numeric vector to be checked for translocations.
#' @param raise.error Logical; if TRUE, stop with an error when a translocation is found (default is FALSE).
#' 
#' @return NULL
#' 
#' @examples
#' g <- c(0, 1, 2, 2, 3, 1, 4) # This will trigger a translocation error
#' checkTranslocations(g)
#' 
#' @export
checkTranslocations <- function(g, raise.error = F){
  g = g[g != 0]
  idx.diff = c(1, which(diff(g) != 0)+1)
  g = g[idx.diff]
  
  if(length(g) != length(unique(g))) {
    if(raise.error) stop('Translocation')
    g.trans = uniqueDuplicates(g)
    pokazAttention('Translocation was found,', length(g.trans), 'gene affected')
    return(g.trans)
  }
  return(NULL)
}




#' 
getGeneBlocks <- function(g.tmp, len.pan, v.acc){
  
  idx.fill = (v.acc != 0)
  g = rep(0, len.pan)
  g[abs(v.acc[idx.fill])] = g.tmp[idx.fill]
  g.trans = checkTranslocations(g)
  if(length(g.trans) > 0){
    g[g %in% g.trans] = 0
  }
  
  g = cbind(g, 1:length(g))
  g = g[g[,1] != 0,,drop=F]

  if(nrow(g) == 0){
    return(data.frame(beg = numeric(0),
                      end = numeric(0),
                      idx = numeric(0)))
  }
  
  idx.beg = c(1, which(diff(g[,1]) != 0)+1)
  idx.end = c(which(diff(g[,1]) != 0), nrow(g))
  
  if(sum(g[idx.beg,1] != g[idx.end,1])) stop("GENE IDs DONT MATCH")
  
  return(data.frame(beg = g[idx.beg,2],
                    end = g[idx.end,2],
                    idx = g[idx.beg,1]))
}


saveVCF2 <- function(snp.val, snp.pos, chr.name, file.vcf, append=F, snp.ref=NULL,
                     min.alleles = 2,  # positions with fewer different nucleotides are removed; 1 - keep invariant
                     singer = F        # SINGER format (-ploidy 1): biallelic, no missing, haploid genotypes
                     ) {
  
  if(length(snp.pos) != nrow(snp.val)) stop("Dimensions of the SNP matrix and the vector of positions must match")
  
  if (!is.null(snp.ref)) {
    if (length(snp.ref) != nrow(snp.val)) {
      stop("Length of snp.ref must equal nrow(snp.val)")
    }
  }
  
  # ---- Matrix of nucleotides ----
  nts = c('A', 'C', 'G', 'T')
  mx = matrix(0, nrow = nrow(snp.val), ncol = length(nts), 
              dimnames = list(NULL, nts))
  for(nt in nts){
    mx[, nt] <- rowSums(snp.val == nt, na.rm = TRUE)
  }
  # Remove non-standard positions
  idx.remove = which(rowSums(mx > 0) < min.alleles)
  if(singer){
    # Only biallelic positions with all accessions called
    idx.remove = which((rowSums(mx > 0) != 2) | (rowSums(mx) != ncol(snp.val)))
  }
  if(length(idx.remove) > 0){
    snp.val = snp.val[-idx.remove, ,drop=F]
    snp.pos = snp.pos[-idx.remove]
    mx      = mx[-idx.remove, , drop=FALSE]
    if(!is.null(snp.ref)){
      snp.ref = snp.ref[-idx.remove]
    }
  }

  # ---- No SNPs: write the header only ----
  if(nrow(snp.val) == 0){
    pokazAttention('No SNPs to save into', file.vcf)
    file.vcf.conn <- file(file.vcf, open = if (append) "at" else "wt")
    if (!append) {
      cat("##fileformat=VCFv4.2\n", file = file.vcf.conn)
      cat('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
          file = file.vcf.conn)
      cat(paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                  colnames(snp.val)), collapse = "\t"), "\n", file = file.vcf.conn, sep = "")
    }
    close(file.vcf.conn)
    return(invisible(NULL))
  }
  
  # ---- Reference nucleotides ----
  if(!is.null(snp.ref)){
    ref.vec <- snp.ref
  } else {
    ref.vec <- nts[max.col(mx, ties.method = "first")]
  }
  # If there are gaps in ref.vec
  idx.gap <- ref.vec == '-'
  if (any(idx.gap)) {
    ref.vec[idx.gap] <- nts[
      max.col(mx[idx.gap, , drop = FALSE], ties.method = "first")
    ]
  }

  if(singer){
    # REF must be one of the two alleles
    idx.absent <- is.na(match(ref.vec, nts))
    idx.absent[!idx.absent] <- mx[cbind(which(!idx.absent), match(ref.vec[!idx.absent], nts))] == 0
    ref.vec[idx.absent] <- nts[max.col(mx[idx.absent, , drop = FALSE], ties.method = "first")]

    alt <- nts[max.col(mx * (matrix(nts, nrow(mx), 4, byrow = T) != ref.vec), ties.method = "first")]
    # Haploid genotypes: 0 - REF, 1 - ALT
    genotypes <- matrix(as.character((snp.val != ref.vec) * 1), nrow = nrow(snp.val),
                        dimnames = dimnames(snp.val))
    alleles <- cbind(REF = ref.vec)
  }
  
  if(!singer){
  # ---- Matrix of Alternative nucleotides ----
  # REF + ALT1 + ALT2 + ALT3
  alleles <- matrix("", nrow = length(ref.vec), ncol = length(nts))
  colnames(alleles) <- c("REF", "ALT1", "ALT2", "ALT3")
  alleles[, 1] <- ref.vec
  
  mx.tmp <- mx
  for (i.alt in 2:length(nts)) {
    prev <- alleles[, i.alt - 1]
    idx.prev <- which(prev != '-')
    mx.tmp[cbind(idx.prev, 
                 match(prev[idx.prev], nts))] <- 0
    
    irow.alt <- rowSums(mx.tmp) > 0
    if (!any(irow.alt)) break
    
    alleles[irow.alt, i.alt] <- nts[
      max.col(mx.tmp[irow.alt, , drop = FALSE], ties.method = "first")
    ]
  }
  
  
  # ---- Numeric SNP matrix ----
  genotypes <- matrix('./.', nrow = nrow(snp.val), ncol = ncol(snp.val),
                      dimnames = dimnames(snp.val))
  
  for (j in 1:ncol(alleles)) {
    idx <- snp.val == alleles[, j]
    genotypes[idx] <- sprintf("%d/%d", j - 1L, j - 1L)
  }
  
  genotypes[is.na(snp.val)] <- "./."
  
  # ---- ALT column for VCF ----
  # Vectorised: apply() by rows is slow for millions of SNPs
  alt <- alleles[, "ALT1"]
  for (s.alt in c("ALT2", "ALT3")) {
    idx <- alleles[, s.alt] != ""
    alt[idx] <- ifelse(alt[idx] == "", alleles[idx, s.alt], paste(alt[idx], alleles[idx, s.alt], sep = ","))
  }
  alt[alt == ""] <- "."
  }
  
  # ---- Lines of the VCF table ----
  # Positions are written without the scientific notation: write.table() gave 7e+06
  # Lines are pasted directly: write.table() of a data.frame is slow for millions of SNPs
  vcf.lines <- paste(chr.name, format(snp.pos, scientific = FALSE, trim = TRUE), ".",
                     alleles[, "REF"], alt, ".", "PASS", ".", "GT", sep = "\t")
  for (j in seq_len(ncol(genotypes))) {
    vcf.lines <- paste(vcf.lines, genotypes[, j], sep = "\t")
  }

  # ---- Open file connection ----
  mode <- if (append) "at" else "wt"
  file.vcf.conn <- file(file.vcf, open = mode)

  # ---- Write VCF header only for new file ----
  if (!append) {
    cat("##fileformat=VCFv4.2\n", file = file.vcf.conn)
    cat('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        file = file.vcf.conn)
    cat(paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                colnames(snp.val)), collapse = "\t"), "\n", file = file.vcf.conn, sep = "")
  }

  writeLines(vcf.lines, file.vcf.conn)
  
  # ---- Close file connection ----
  close(file.vcf.conn)
}


#' Get SNPs from the Pangenome Alignment
#'
#' Library version of the features step `-snp`: finds SNPs on all chromosomes
#' of the alignment and saves them into VCF files, one per chromosome.
#' A position is a SNP if at least one accession differs from
#' the consensus there (gaps are ignored).
#' Uses the files produced by features: `seq_<comb>.h5` and
#' `seq_cons_<comb>.fasta` (consensus folder) and the alignment files `<aln.type>_<comb>.h5`.
#'
#' @param path.proj Path to the project folder.
#' @param acc Accession in whose coordinates SNPs are returned,
#'   or 'pangenome' (also 'pangen', 'pannagram') for pangenome coordinates.
#' @param aln.type Prefix of the alignment files (default 'pan').
#' @param ref.acc Reference accession, only if the alignment is reference-based.
#' @param positions Which positions to return: 'snp' (default) - only variable positions,
#'   'invariant' - only non-variable positions, 'all' - all positions of the alignment.
#'   'invariant' and 'all' are large for whole genomes!
#' @param cores Number of cores to read accessions in parallel (default 1).
#' @param singer If TRUE, the VCF is prepared as input for SINGER (only with positions = 'snp'):
#'   only biallelic positions where all accessions have a nucleotide (no gaps/N),
#'   haploid genotypes `0`/`1`. Run SINGER with `-ploidy 1`.
#'   Files get the prefix `singer_`.
#'
#' @return Invisibly, paths to the saved VCF files. Files are saved into
#'   `<path.proj>/features/snp/` with names
#'   `snps_`/`invariant_`/`all_` + `<comb><ref.suff><aln.suff>_<pangen|acc>.vcf`,
#'   where `<aln.suff>` is empty for the default alignment ('pan') and `_<aln.type>` for the others.
#'   For `acc` = pangenome, REF is the consensus nucleotide; otherwise it is the nucleotide of `acc`.
#'   Positions are processed by chunks to limit memory.
#'
#' @examples
#' \dontrun{
#' getSNPs(path.proj = 'path_to_alignment_project/')
#' getSNPs(path.proj = 'path_to_alignment_project/', acc = 'name_genome1')
#' getSNPs(path.proj = 'path_to_alignment_project/', aln.type = 'synteny', singer = TRUE)
#' }
#'
#' @export
getSNPs <- function(path.proj = NULL,
                    acc = 'pangenome',
                    aln.type = 'pan',
                    ref.acc = '',
                    positions = c('snp', 'invariant', 'all'),
                    cores = 1,
                    singer = F){

  positions <- match.arg(positions)
  singer <- isTRUE(as.logical(singer))
  if(singer && positions != 'snp') stop("singer = TRUE works only with positions = 'snp'")

  # --- Paths ---
  if(is.null(path.proj)) stop("Path to the project folder must be provided!")
  path.proj = paste0(sub('/+$', '', path.proj), '/')
  path.msa = paste0(path.proj, 'features/alignments/')
  path.seq = paste0(path.proj, 'features/consensus/')
  path.out = paste0(path.proj, 'features/snp/')

  # --- Variables ---
  gr.accs.e = "accs/"
  gr.accs.b = "/accs"
  pangenome.names = c('pangen', 'pangenome', 'pannagram')
  acc.pangen = tolower(acc) %in% pangenome.names

  ref.suff = if (ref.acc == '') '' else paste0('_', ref.acc)
  aln.pref = paste0(aln.type, '_')
  # The default alignment ('pan') keeps the old names: seq_1_1.h5; the rest get seq_1_1_<aln.type>.h5
  seq.suff = if (aln.type == 'pan') '' else paste0('_', aln.type)

  # --- Combinations (chromosomes) from the alignment files ---
  s.combinations <- list.files(path = path.msa, pattern = paste0("^", aln.pref, ".*\\.h5$"))
  s.combinations = sub(aln.pref, "", s.combinations)
  s.combinations = sub("\\.h5$", "", s.combinations)
  if(ref.suff != ''){
    s.combinations = s.combinations[endsWith(s.combinations, ref.suff)]
    s.combinations = substr(s.combinations, 1, nchar(s.combinations) - nchar(ref.suff))
  }
  s.combinations = s.combinations[grepl("^[0-9]+_[0-9]+$", s.combinations)]
  if(length(s.combinations) == 0){
    pokazAttention('Required format:', paste0(path.msa, aln.pref, 'X_X', ref.suff, '.h5'))
    stop('Files in the required format do not exist.')
  }
  s.combinations = s.combinations[order(sapply(s.combinations, comb2ref))]

  # --- Check that sequence files from features (-seq) exist ---
  files.seq.cons = paste0(path.seq, "seq_cons_", s.combinations, ref.suff, seq.suff, ".fasta")
  files.seq      = paste0(path.seq, "seq_",      s.combinations, ref.suff, seq.suff, ".h5")
  files.missing  = c(files.seq.cons, files.seq)[!file.exists(c(files.seq.cons, files.seq))]
  if(length(files.missing) > 0){
    pokazAttention('Missing files:', files.missing)
    stop('Sequence files do not exist. Run the features step -seq first.')
  }

  # --- Parallel ---
  # The cluster is created anew for each round to free the memory of workers
  if(cores > 1) `%dopar%` <- foreach::`%dopar%`

  # --- Output files ---
  if(!dir.exists(path.out)) dir.create(path.out, recursive = TRUE)
  if(!dir.exists(path.out)) stop(paste("The output folder was not created:", path.out))
  file.pref = c(snp = 'snps_', invariant = 'invariant_', all = 'all_')[positions]
  if(singer) file.pref = 'singer_'
  file.suff = if(acc.pangen) '_pangen' else paste0('_', acc)
  min.alleles = if(positions == 'snp') 2 else 1
  n.chunk = 10^6  # max number of positions in memory at once

  files.vcf = c()
  for (s.comb in s.combinations) {
    pokaz("Combination", s.comb)
    i.chr = comb2ref(s.comb)

    # Get Consensus
    file.seq.cons = paste0(path.seq, "seq_cons_", s.comb, ref.suff, seq.suff, ".fasta")
    s.pangen = seq2nt(readFasta(file.seq.cons))

    # Get accessions
    file.seq = paste0(path.seq, "seq_", s.comb, ref.suff, seq.suff, ".h5")
    groups = rhdf5::h5ls(file.seq)
    accessions = groups$name[groups$group == gr.accs.b]
    if(!acc.pangen && !(acc %in% accessions)) stop(sprintf("Accession '%s' is not in the alignment", acc))

    # Round 1: positions of differences
    if(positions == 'all'){
      pos = seq_along(s.pangen)
    } else {
      if(cores == 1){
        pos.diff.list = lapply(accessions, function(acc.tmp) {
          v = rhdf5::h5read(file.seq, paste0(gr.accs.e, acc.tmp))
          which((v != s.pangen) & (v != "-"))
        })
      } else {
        myCluster <- parallel::makeCluster(cores, type = "PSOCK")
        doParallel::registerDoParallel(myCluster)
        pos.diff.list = tryCatch(
          foreach::foreach(acc.tmp = accessions, .errorhandling = "stop") %dopar% {
            v = rhdf5::h5read(file.seq, paste0(gr.accs.e, acc.tmp))
            which((v != s.pangen) & (v != "-"))
          },
          finally = parallel::stopCluster(myCluster))
        rm(myCluster)
      }
      pos = sort(unique(unlist(pos.diff.list, use.names = FALSE)))
      rm(pos.diff.list)
      if(positions == 'invariant') pos = setdiff(seq_along(s.pangen), pos)
    }

    # Positions in the output coordinates
    if(acc.pangen){
      chr.name = paste0("PanGen_Chr", i.chr)
      pos.out = pos
    } else {
      # Convert to the coordinates of the accession
      chr.name = paste0(acc, "_Chr", i.chr)
      file.comb = paste0(path.msa, aln.pref, s.comb, ref.suff, ".h5")
      pos.acc = rhdf5::h5read(file.comb, paste0(gr.accs.e, acc))[pos]
      pos.acc[is.na(pos.acc)] = 0
      pos = pos[pos.acc != 0]
      pos.out = abs(pos.acc[pos.acc != 0])
      rm(pos.acc)

      ord = order(pos.out)
      pos = pos[ord]
      pos.out = pos.out[ord]
      rm(ord)
    }

    if (length(pos) == 0) {
      pokaz("No positions were found..")
      next
    }

    # Round 2: nucleotides in positions, by chunks
    file.vcf = paste0(path.out, file.pref, s.comb, ref.suff, seq.suff, file.suff, ".vcf")
    idx.chunks = split(seq_along(pos), ceiling(seq_along(pos) / n.chunk))
    for(i.chunk in seq_along(idx.chunks)){
      pos.chunk = pos[idx.chunks[[i.chunk]]]
      # Only the range of the chunk is read from h5 (start/count: much faster than index = for strings)
      p.beg = min(pos.chunk)
      p.end = max(pos.chunk)
      pos.chunk = pos.chunk - p.beg + 1

      if(cores == 1){
        val.list = lapply(accessions, function(acc.tmp) {
          rhdf5::h5read(file.seq, paste0(gr.accs.e, acc.tmp), start = p.beg, count = p.end - p.beg + 1)[pos.chunk]
        })
      } else {
        myCluster <- parallel::makeCluster(cores, type = "PSOCK")
        doParallel::registerDoParallel(myCluster)
        val.list = tryCatch(
          foreach::foreach(acc.tmp = accessions, .errorhandling = "stop") %dopar% {
            rhdf5::h5read(file.seq, paste0(gr.accs.e, acc.tmp), start = p.beg, count = p.end - p.beg + 1)[pos.chunk]
          },
          finally = parallel::stopCluster(myCluster))
        rm(myCluster)
      }
      snp.val = do.call(cbind, val.list)
      colnames(snp.val) = accessions
      rm(val.list)

      snp.ref = if(acc.pangen) s.pangen[pos.chunk + p.beg - 1] else snp.val[, acc]
      snp.pos = pos.out[idx.chunks[[i.chunk]]]

      saveVCF2(snp.val, snp.pos, chr.name = chr.name, file.vcf = file.vcf,
               append = (i.chunk > 1), snp.ref = snp.ref, min.alleles = min.alleles,
               singer = singer)
      rm(snp.val, snp.ref, snp.pos, pos.chunk)
      gc()
    }
    pokaz('Saved', file.vcf)
    files.vcf = c(files.vcf, file.vcf)

    rm(s.pangen, pos, pos.out, idx.chunks)
    rhdf5::h5closeAll()
    gc()
  }

  return(invisible(files.vcf))
}


#' Compute PI per Window
#'
#' This function calculates the sum of PI values per defined window length (`len.wnd`) on the result of
#' vcftools --vcf snps.vcf --site-pi --out output
#'
#' @param data A data frame containing at least two columns: `POS` (positions) and `PI` (values).
#' @param len.wnd Numeric. The length of each window. Default is 300000.
#'
#' @return A named numeric vector with the average PI values per window.
#' 
#' @export
piVCF <- function(data, len.wnd = 300000) {
  if (!all(c("POS", "PI") %in% names(data))) {
    stop("The data frame must contain 'POS' and 'PI' columns.")
  }
  
  data$wnd <- ceiling(data$POS / len.wnd)
  pi.wnd <- tapply(data$PI, data$wnd, sum) / len.wnd
  
  df = data.frame(pi = pi.wnd, pos = (as.numeric(names(pi.wnd)) - 1) * len.wnd)
  
  return(df)
}


defineBlocks <- function(v){

  v.idx = 1:length(v)
  
  v.idx = v.idx[v != 0]
  v = v[v != 0]
  if(length(v) == 0) return(numeric(0))
  v.r = rank(abs(v))
  v.r[v < 0] = v.r[v < 0] * (-1)
  v.b = findRuns(v.r)
  
  v.b$v.beg = v[v.b$beg]
  v.b$v.end = v[v.b$end]
  
  v.b$i.beg = v.idx[v.b$beg]
  v.b$i.end = v.idx[v.b$end]
  
  blocks.acc = rep(0, max(abs(v)))
  for(irow in 1:nrow(v.b)){
    blocks.acc[abs(v.b$v.beg[irow]):abs(v.b$v.end[irow])] = irow
  }
  
  return(blocks.acc)
}

filterBlocks <- function(acc, gff, pangenome.names, n.chr, path.cons, aln.type, ref.suff, gr.accs.e, exact.match = T) {
  # Convert pangenome.names to lowercase once for efficiency
  pangenome.names <- tolower(pangenome.names)
  
  # Initialize an empty vector for indices to remove
  idx.remove <- c()
  if (!(tolower(acc) %in% pangenome.names)) {
    # Loop over each chromosome
    for (i.chr in 1:n.chr) {
      # Find indices for the current chromosome
      idx.chr <- which(gff$chr == i.chr)
      gff.chr <- gff[idx.chr, ]
      
      # Generate the MSA file name
      file.msa <- paste0(path.cons, aln.type, '_', i.chr, '_', i.chr, ref.suff, '.h5')
      
      # Check if the MSA file exists before reading
      if (file.exists(file.msa)) {
        # Read MSA data
        v <- rhdf5::h5read(file.msa, paste0(gr.accs.e, acc))
        v[is.na(v)] = 0
        
        # Define blocks and get start and end for each block
        v.blocks <- defineBlocks(v)
        
        # Check block boundaries within v.blocks
        bl.beg <- v.blocks[gff.chr$V4]
        bl.end <- v.blocks[gff.chr$V5]

        # Not exact match: an end out of blocks is moved inwards, to the nearest block
        if(!exact.match){
          pos.bl <- which(v.blocks != 0)
          bl.beg <- c(v.blocks[pos.bl], NA)[findInterval(gff.chr$V4 - 1, pos.bl) + 1]
          bl.end <- c(NA, v.blocks[pos.bl])[findInterval(gff.chr$V5, pos.bl) + 1]
        }

        # Append indices where block starts and ends do not match
        idx.remove <- c(idx.remove, idx.chr[which(bl.beg != bl.end)])
        # Append indices where block start or end is NA
        idx.remove <- c(idx.remove, idx.chr[which(is.na(bl.beg) | is.na(bl.end))])
        # Append indices where block start or end is outside of all blocks
        idx.remove <- c(idx.remove, idx.chr[which((bl.beg == 0) | (bl.end == 0))])
      } else {
        message(paste("File not found:", file.msa))
      }
    }
  }
  
  # Remove rows from gff based on idx.remove if there are any indices
  if (length(idx.remove) > 0) {
    idx.remove <- unique(idx.remove)
    gff <- gff[-idx.remove, ]
  }
  
  # Return the filtered gff
  return(gff)
}


#' Previous and Next values in the vector
#'
#' If some elements are equal to 0, then this fucntion will find the previous and next non-zero element,
#' if this 0 is in one block with the flanking non-zero elements
#'
#' @param x.acc A numeric vector with positions.
#' @return A list containing two elements: 'prev' and 'next', each is a vector of calculated values.
getPrevNext_old <- function(x.acc){
  ### ---- Find prev and next ----
  n = length(x.acc)
  for(i.tmp in 1:2){
    v.acc = x.acc
    if(i.tmp == 2) {
      v.acc = rev(v.acc)
    }
    v.rank = rank(v.acc)
    v.rank[v.acc == 0] = 0
    
    v.zero.beg = which((v.acc[-1] == 0) & (v.acc[-n] != 0)) + 1
    v.zero.end = which((v.acc[-1] != 0) & (v.acc[-n] == 0))
    if(v.acc[1] == 0) v.zero.end = v.zero.end[-1]
    if(v.acc[n] == 0) v.zero.end = c(v.zero.end, n)
    
    # ..... WITHIN ONE STRATCH BLOCK .....
    idx = which(abs(v.rank[v.zero.beg-1] - v.rank[v.zero.end+1]) != 1)
    if(length(idx) > 0){
      v.zero.beg = v.zero.beg[-idx]
      v.zero.end = v.zero.end[-idx]
    }
    # .....
    
    tmp = rep(0, n)
    tmp[v.zero.beg] = v.acc[v.zero.beg-1]
    tmp[v.zero.end] = -v.acc[v.zero.beg-1]
    tmp[v.zero.end[v.zero.beg == v.zero.end]] = 0
    tmp = cumsum(tmp)
    tmp[v.zero.end] = v.acc[v.zero.beg-1]
    
    if(i.tmp == 1){
      v.prev = x.acc + tmp
    } else {
      tmp = rev(tmp)
      v.next = x.acc + tmp
    }
  }
  
  return(list(v.prev = v.prev, 
              v.next = v.next))
}


getPrevNext <- function(x.acc){
  
  n = length(x.acc)
  for(i.tmp in 1:2){
    v.acc = x.acc
    if(i.tmp == 2) {
      v.acc = rev(v.acc)
    }
    
    v.zero = findOnes((v.acc == 0)*1)
    v.acc[v.acc == 0] = NA
    for(irow in seq_len(nrow(v.zero))){
      if(v.zero$beg[irow] == 1) next
      v.acc[v.zero$beg[irow]:v.zero$end[irow]] = v.acc[v.zero$beg[irow]-1]
    }
    
    if(sum(v.acc[!is.na(v.acc)] == 0) > 1) stop('Zeros were found')
    
    if(i.tmp == 1){
      v.prev = v.acc
    } else {
      v.acc = rev(v.acc)
      v.next = v.acc
    }
  }
  
  return(list(v.prev = v.prev, 
              v.next = v.next))
}


getSequntialBlocks <- function(v){
  v.idx = 1:length(v)
  
  v.idx = v.idx[v != 0]
  v = v[v != 0]
  if(length(v) == 0) return(numeric(0))
  v.r = rank(abs(v))
  v.r[v < 0] = v.r[v < 0] * (-1)
  v.b = findRuns(v.r)
  
  v.b$v.beg = v[v.b$beg]
  v.b$v.end = v[v.b$end]
  
  v.b$i.beg = v.idx[v.b$beg]
  v.b$i.end = v.idx[v.b$end]
  
  v.b = v.b[order(abs(v.b$v.beg)),]
  
  blocks.acc = rep(0, max(abs(v)))
  for(irow in 1:nrow(v.b)){
    blocks.acc[abs(v.b$v.beg[irow]):abs(v.b$v.end[irow])] = irow
  }
  return(blocks.acc)
}



