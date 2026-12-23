library(ggplot2)


#' Plot Synteny Between Two Genomic Regions
#'
#' This function generates a ggplot2-based visualization of synteny in the alignment.
#' Synteny blocks are displayed as segments.
#'
#' @param x A data frame representing the alignment. Must contain columns `V2`, `V3`, `V4`, and `V5`.
#' (`V2`, `V3`) - begin-end positions in a query sequence
#' (`V4`, `V5`) - begin-end positions in a reference sequence
#' 
#' @param hlines Numeric vector. Y-coordinates at which horizontal lines should be drawn. Default is `NULL`.
#' @param vlines Numeric vector. X-coordinates at which vertical lines should be drawn. Default is `NULL`.
#' @param col.fw Color for forward-oriented synteny blocks. Default is '#27374D'.
#' @param col.rc Color for reverse-complement synteny blocks. Default is '#CE1F6A'.
#' @param col.line Color for the optional horizontal and vertical lines. Default is '#362FD9'.
#' @param show.point Flag to show the plot thicker with the help of dots in the beginning of synteny segments.
#' @param point.alpha Float value for points alpha channel if `show.point` is `TRUE`. Default is `1.0`.
#' @param query.label String to label x axis of the plot
#' @param ref.label String to label y axis of the plot
#' @param expand.axis A vector of range expansion constants used to add axis padding. Defaults to `waiver()`.
#' To eliminate axis offsets set to `c(0,0)`. See docs for `scale_x_continuous` or `scale_y_continuous` for more details.
#' @param npx Size of the pixel grid used to deduplicate points when `show.point` is `TRUE`. Default is `3000`.
#'
#' @return A `ggplot2` plot object.
#'
#' @examples
#' \dontrun{
#' data <- data.frame(V2 = c(1, 4), V3 = c(3, 5), V4 = c(1, 2), V5 = c(3, 4))
#' plotSynteny(data)
#' }
#'
#' @import ggplot2
#' @export
plotSynteny <- function(x, 
                        # base.len = NULL,  
                        hlines=NULL, vlines=NULL,
                        col.fw = '#27374D',
                        col.rc = '#CE1F6A',
                        col.line = '#362FD9',
                        show.point = F,
                        point.alpha = 1.0,
                        query.label = NULL,
                        ref.label = NULL,
                        expand.axis = waiver(),
                        npx = 3000
){
  # if(!is.null(base.len)) x = getBase(x, base.len)
  if (is.null(query.label)) query.label = 'query'
  if (is.null(ref.label)) ref.label = 'base'

  x.limits = c(x$V2,x$V3)
  y.limits = c(x$V4,x$V5)
  # Empty alignment: an empty plot
  if(length(x.limits) == 0) x.limits = c(0, vlines)
  if(length(y.limits) == 0) y.limits = c(0, hlines)
  
  range.x = max(x.limits) - min(x.limits)
  range.y = max(y.limits) - min(y.limits)
  range.m = max(range.x, range.y)
  max.lim = max(x.limits, y.limits)

  if (range.m <1.05e6){
    n.scale.step <- 0.1
  } else if (range.m <5.1e6){
    n.scale.step <- 0.5
  } else if (range.m <10.2e6){
    n.scale.step <- 1
  } else {
    n.scale.step <- 5
  }
  # n.scale.step = 0.5
  for(i.scale in 6:2){
    n.scale = 10^i.scale
    if((range.m > n.scale*n.scale.step) || (i.scale == 2)){
      seq.lab.n = round(max.lim / n.scale) + 2
      seq.lab =  seq(0, seq.lab.n, by = n.scale.step)
      v.ticks = seq.lab * n.scale
      s.ticks = paste(seq.lab, 'e', i.scale ,sep = '' )
      break
    }
  }
  
  # Replase 0eX to 0
  s.ticks <- ifelse(grepl("^0e", s.ticks), "0", s.ticks)
  
  p <- ggplot(x, aes(x=V2, y=V4, xend=V3, yend=V5, color=as.factor(V4<V5))) +
    geom_segment(show.legend = FALSE) +
    theme_bw() +
    xlab(query.label) +
    ylab(ref.label) +
    scale_color_manual(values = c("FALSE"=col.rc, "TRUE"=col.fw)) +
    coord_fixed(ratio=1) +
    scale_y_continuous(breaks = v.ticks, labels = s.ticks, expand=expand.axis) +
    scale_x_continuous(breaks = v.ticks, labels = s.ticks, expand=expand.axis) +
    theme( axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

  if(!is.null(hlines)) p <- p + geom_hline(yintercept=hlines, color= col.line)
  if(!is.null(vlines)) p <- p + geom_vline(xintercept=vlines, color= col.line)
  if(show.point){
    # Deduplicate the point layer to the raster pixel grid. At genome-wide scale
    # hundreds of thousands of points collapse onto a few thousand distinct pixels,
    # so drawing only the unique set is visually identical but far cheaper to render.
    range.x.pt = max(x.limits) - min(x.limits)
    range.y.pt = max(y.limits) - min(y.limits)
    if(range.x.pt > 0 && range.y.pt > 0){
      px = round((x$V2 - min(x.limits)) / range.x.pt * npx)
      py = round((x$V4 - min(y.limits)) / range.y.pt * npx)
      # Encode (px, py, direction) as one integer key so !duplicated() stays fast.
      key = (px * (npx + 1) + py) * 2 + (x$V4 < x$V5)
      x.pt = x[!duplicated(key), , drop = FALSE]
    } else {
      x.pt = x
    }
    p <- p + geom_point(data = x.pt, show.legend = FALSE, size = 0.8, alpha = point.alpha)
  }

  return(p)
}



#' Plot Synteny Between Two Genomes
#'
#' This function wraps `plotSynteny` to visualize synteny regions between two full genomes, reading the files, produced by the pangen pipeline
#'
#' @param path.aln Char with path to **directory**, where `<acc>_<i>_<j>_maj.rds` files with alignments are located
#' @param acc Char with the name of the accession, used as query (horizontal axis)
#' @param ref Char with the name of the reference accession (vertical axis)
#' @param chr.len Data frame with chromosome lengths: columns `acc`, `chr`, `len`, and optionally `name` for axis annotations
#' @param seq.order Sequence reordering type (both axis): 'default': fasta file order, 'descending': sorted from longest to shortest sequence, 'alphanum': sorted by the names in `chr.len$name` (text, then number), or by the number when there are no names
#'
#' @return A `ggplot2` plot object.
#'
#' @import ggplot2
plotSynAllChr <- function(path.aln, 
                               acc, 
                               ref,
                               chr.len,
                               seq.order = "default"
                               ) {
  
  # # Get alignments and numbers of chromosomes
  # pattern <- ".*_[0-9]+_[0-9]+_maj\\.rds$"
  # files.aln <- list.files(path = path.aln, pattern = pattern, full.names = F)
  # acc.ids <- unique(sapply(files.aln, function(s) sub("^(.*?)_\\d+_\\d+_maj\\.rds$", "\\1", s)))
  # acc.chrs <- unique(sapply(files.aln, function(s) sub(".*_([0-9]+)_[0-9]+_maj\\.rds$", "\\1", s)))
  # ref.chrs <- unique(sapply(files.aln, function(s) sub(".*_[0-9]+_([0-9]+)_maj\\.rds$", "\\1", s)))
  
  if(!(ref %in% chr.len$acc)) stop('Number of chromosomes in the reference genomes in not defined')
  if(!(acc %in% chr.len$acc)) stop('Number of chromosomes in the accession genomes in not defined')
  
  # Number of chromosomes
  n.chr.ref = max(chr.len$chr[chr.len$acc == ref])
  n.chr.acc = max(chr.len$chr[chr.len$acc == acc])
  
  # Lengths of chromosomes
  chr.len.acc = chr.len[chr.len$acc == acc,]
  chr.len.ref = chr.len[chr.len$acc == ref,]
  chr.len.acc = chr.len.acc[order(chr.len.acc$chr),]
  chr.len.ref = chr.len.ref[order(chr.len.ref$chr),]
  
  # save(list = ls(), file = "tmp_workspace_plot.RData")
  
  # Check that all choromosomes are presented
  if(nrow(chr.len.acc) != n.chr.acc){
    pokaz(nrow(chr.len.acc), n.chr.acc)
    stop('Wrong number of chromosomes in accession')
  } 
  if(nrow(chr.len.ref) != n.chr.ref){
    pokaz(nrow(chr.len.ref), n.chr.ref)
    stop('Wrong number of chromosomes in reference')
  } 
  
  # === === === === Reordering === === === ===
  if (seq.order=="descending") {
    order.acc <- order(-chr.len.acc$len)
    order.ref <- order(-chr.len.ref$len)
  } else if (seq.order == "alphanum"){
    # Natural order of the names: Chr2 before Chr10
    orderAlphanum <- function(chr.len.x){
      if(!("name" %in% colnames(chr.len.x))) return(order(chr.len.x$chr))
      s = as.character(chr.len.x$name)
      order(gsub('[0-9]+', '', s), suppressWarnings(as.numeric(gsub('[^0-9]', '', s))), s)
    }
    order.acc <- orderAlphanum(chr.len.acc)
    order.ref <- orderAlphanum(chr.len.ref)
  } else if (seq.order == "default"){
    order.acc <- 1:n.chr.acc
    order.ref <- 1:n.chr.ref
  } else {
    stop("Unknown keyword for `seq.order`. Options: 'default', 'descending', 'alphanum'")
  }
  
  # === === === === Main === === === ===
  
  # Cumulative lengths
  cum.acc <- c(0, cumsum(as.numeric(chr.len.acc$len[order.acc])))
  cum.ref <- c(0, cumsum(as.numeric(chr.len.ref$len[order.ref])))
  
  # pokaz('Number of chromosomes ref and acc:', n.chr.ref, n.chr.acc)
  
  # Read the alignments. Keep only the coordinate columns (V2:V5) and drop the
  # heavy alignment-sequence columns, then bind once instead of growing the
  # data.frame with rbind() inside the loop.
  df.list <- list()
  for (i.acc in order.acc) {
    for (i.ref in order.ref) {
      file.aln = paste0(path.aln, acc, "_", i.acc, "_", i.ref, "_maj.rds")
      if (file.exists(file.aln)) {
        # Synteny
        data.ij <- readRDS(file.aln)[, c("V2", "V3", "V4", "V5")]
        # Offsets follow the order on the plot, not the number of the chromosome
        data.ij[, c("V2", "V3")] = data.ij[, c("V2", "V3")] + cum.acc[which(order.acc == i.acc)]
        data.ij[, c("V4", "V5")] = data.ij[, c("V4", "V5")] + cum.ref[which(order.ref == i.ref)]
        df.list[[length(df.list) + 1]] <- data.ij
      }
    }
  }
  df <- if (length(df.list) > 0) do.call(rbind, df.list) else data.frame(V2 = numeric(0), V3 = numeric(0), 
                                                                          V4 = numeric(0), V5 = numeric(0))
  
  if(nrow(df) == 0){
    pokazAttention('Alignment of', acc, 'on', ref, 'was not performed, the synteny plot is empty')
  }
  
  v.sep.acc = cum.acc[-length(cum.acc)]
  h.sep.ref = cum.ref[-length(cum.ref)]
  
  # Annotations
  
  if("name" %in% colnames(chr.len)){
    acc.labels = chr.len.acc$name[order.acc]
    ref.labels = chr.len.ref$name[order.ref]
  } else {
    acc.labels = paste('Chr', order.acc)
    ref.labels = paste('Chr', order.ref)  
  }
  
  
  annot.acc = data.frame(x = cum.acc[-1], 
                           y = rep(0, length(cum.acc) - 1),
                           label = acc.labels)
  annot.ref = data.frame(x = rep(0, length(cum.ref) - 1), 
                           y = cum.ref[-1],
                           label = ref.labels)
  
  # # Remain only the existing chromosomes
  # v.sep.acc = v.sep.acc[1:max.acc.chr]
  # h.sep.ref = h.sep.ref[1:max.ref.chr]
  # 
  # annot.acc = annot.acc[1:max.acc.chr,]
  # annot.ref = annot.ref[1:max.ref.chr,]
  # 
  # 
  
  # Plot
  synteny.plot = plotSynteny(df,
                             query.label = acc,
                             ref.label = ref,
                   hlines = h.sep.ref,
                   vlines = v.sep.acc,
                   show.point = TRUE,
                   expand.axis = c(0, 0)
  ) +
    annotate("text", x = cum.acc[-1], y = rep(0, length(cum.acc) - 1),
             label = acc.labels,
             vjust = -0.3, hjust = -0.02,
             size = 2.7, angle=90,
             color = "#7D7D7D") +
    annotate("text", x = rep(0, length(cum.ref) - 1), y = cum.ref[-1],
             label = ref.labels,
             vjust = 1.2, hjust = -0.02,
             size = 2.7,
             color = "#7D7D7D")
  return(synteny.plot)
}

#' Plot Genome-wide Synteny Between Two Accessions
#'
#' This function produces a genome-wide synteny plot between a accession and a
#' reference genome.
#'
#' @param path.project Path to the Pannagram project directory.
#' @param acc Accession identifier used as the query (x-axis).
#' @param ref Accession identifier used as the reference (y-axis). 
#' This must match an accession from the set of references.
#'
#' @return A \code{ggplot2} object showing the genome-wide synteny between
#'   \code{acc} (x-axis) and \code{ref} (y-axis).
#'
#' @import ggplot2
#' @export
syntenyplot <- function(path.project, 
                          acc, 
                          ref){
  
  path.aln = paste0(path.project, '/.intermediate/alignments/', ref, '/')
  path.chr = paste0(path.project, '/.intermediate/chromosomes/')
  
  chr.len = c()
  for(id in unique(c(ref, acc))){
    file.chr.len = paste0(path.chr, id, '_chr_len.txt')  
    # pokaz(file.chr.len)
    if(file.exists(file.chr.len)){
      chr.len.id = read.table(file.chr.len, header=T)
      chr.len = rbind(chr.len, chr.len.id)  
    } else {
      pokazAttention('File with chromosoma length does not exist. Lengths will be recalculated')
      for(i.chr in 1:1e10){
        file.chr =  paste0(path.chr, id, '_chr',i.chr,'.fasta')
        # pokaz('Chromosomel file', file.chr)
        if(!file.exists(file.chr)) break
        seq.chr = readFasta(file.chr)
        chr.len.tmp = data.frame(acc = id,
                                 chr = i.chr,
                                 len = nchar(seq.chr))
        chr.len = rbind(chr.len, chr.len.tmp)
      }
      write.table(chr.len[chr.len$acc == id,], file.chr.len, sep = '\t', col.names = T, row.names = F, quote = F)
    }
  }
  chr.len = chr.len[!is.na(chr.len$acc),]
  
  p = plotSynAllChr(path.aln = path.aln, acc = acc, ref = ref, chr.len = chr.len)
  
  return(p)
  
} 



#' Plot Pangenome Coordinate Projection for One Accession
#'
#' This function visualizes how the coordinates of a single accession map
#' onto a pangenome coordinate for a given chromosome. 
#' 
#' @param path.project Path to the Pannagram project directory.
#' @param acc Accession identifier whose coordinates will
#'   be plotted on the y-axis.
#' @param i.chr Chromosome index.
#' @param aln.type Prefix of the alignment files (default is 'pan'); set to 'ref' when `ref.acc` is given.
#' @param ref.acc Reference accession used as a suffix of the alignment file name (default is '', no suffix).
#' @param size Size of the points.
#'
#' @import ggplot2
#' @export
pangrowth <- function(path.project, acc, i.chr, aln.type='pan', ref.acc='', size = 0.5){
  
  ref.suff <- if (ref.acc == '') '' else paste0('_', ref.acc)
  if(ref.suff != '') aln.type='ref'
  
  path.msa = paste0(path.project, '/', 'features/alignments/')
  file.msa = paste0(path.msa, aln.type, '_', i.chr, '_', i.chr, ref.suff, '.h5')
  
  # Setup
  gr.accs.e <- "accs/"
  axis.breaks = seq(0, 30, by = 5)
  idx.step = 10000
  
  c.red = '#CE1F6A'
  c.black = '#27374D'
  c.grey = '#EBEBEB'
  
  # Read the correspondence for one accession. The plot subsamples every
  # idx.step-th position, so only those positions are looked up in the interval
  # table -- the alignment is never expanded.
  ivl.acc = h5IvlRead(file.msa, acc)
  pan.len = h5AccLen(file.msa, acc)
  if(pan.len == 0){
    stop(paste('Pangenome alignment for accession', acc, 'is empty in', file.msa))
  }
  idx = seq(1, pan.len, idx.step)
  v.acc = data.frame(pan = idx, acc = ivlAccAt(ivl.acc, idx))
  v.acc = v.acc[v.acc$acc != 0,]
  if(nrow(v.acc) == 0){
    stop(paste('Accession', acc, 'has no positions aligned to the pangenome in', file.msa))
  }
  
  pokaz(sum(v.acc < 0))
  
  # Generate a ggplot for the accession
  p = ggplot(v.acc, aes(x = pan, y = abs(acc), color=as.factor(sign(acc)))) + 
    # geom_abline(slope = 1, intercept = 0, color = c.grey) +
    geom_point(size = size) + 
    theme_bw() +
    labs(x = "Pangenome, Mbp", 
         y = paste0(acc, ', Mbp'), 
         title = NULL) +
    scale_color_manual(values = c("-1" = c.red, "1" = c.black)) +
    theme(legend.position = "none") +
    scale_x_continuous(limits = c(0, max(v.acc$pan)), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, max(abs(v.acc$acc))), expand = c(0, 0)) +
    coord_fixed(ratio=1) 
  
  return(p)
  
}
