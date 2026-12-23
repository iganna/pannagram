# This file contains functions for visualising inversions on the synteny plot

#' Frames of the accessions with an inversion
#'
#' For every accession with an inversion (value -1) takes the synteny blocks of the accession
#' inside the inversion (beg.in..end.in in the pangenome) and finds where the inversion lies in the
#' own genome of the accession: the main group of the pieces, so the pieces moved far away
#' (e.g., transpositions) do not stretch the frame.
#' @param inv Table of inversions (one row - one inversion; columns id, chr, beg.out, beg.in, end.in, end.out and accessions).
#' @param idx.break Synteny blocks of the chromosome (own.b, own.e, pan.b, pan.e, acc).
#' @param y.of Named vector: the position of every accession on the y axis of the plot.
#' @return Data frame: id, acc, y, xmin, xmax (own coordinates), n.car (number of accessions with the inversion), len.
#' @export
invFrames <- function(inv, idx.break, y.of){

  accs = intersect(colnames(inv), names(y.of))

  # Inverted blocks have pan.b > pan.e
  pan.lo = pmin(idx.break$pan.b, idx.break$pan.e)
  pan.hi = pmax(idx.break$pan.b, idx.break$pan.e)

  frames = list()
  for(i in seq_len(nrow(inv))){
    v = unlist(inv[i, accs])
    car = names(v)[v == -1]
    len = inv$end.in[i] - inv$beg.in[i] + 1

    for(a in car){
      b = idx.break[(idx.break$acc == a) & (pan.hi >= inv$beg.in[i]) & (pan.lo <= inv$end.in[i]), ]
      if(nrow(b) == 0) next

      # Main pieces: not shorter than 1% of the inversion
      big = b[(abs(b$pan.e - b$pan.b) + 1) >= 0.01 * len, ]
      if(nrow(big) == 0) big = b

      lo = pmin(big$own.b, big$own.e)
      hi = pmax(big$own.b, big$own.e)
      o = order(lo)
      lo = lo[o]
      hi = hi[o]

      # Groups of the pieces: the gap is not larger than 10% of the inversion
      gap = max(0.1 * len, 5e4)
      grp = cumsum(c(TRUE, lo[-1] - cummax(hi)[-length(hi)] > gap))
      len.grp = tapply(hi - lo + 1, grp, sum)
      g = as.integer(names(len.grp)[which.max(len.grp)])

      frames[[length(frames) + 1]] = data.frame(id = inv$id[i], acc = a, y = unname(y.of[a]),
                                                xmin = min(lo[grp == g]), xmax = max(hi[grp == g]),
                                                n.car = length(car), len = len, stringsAsFactors = FALSE)
    }
  }

  if(length(frames) == 0) return(NULL)
  return(do.call(rbind, frames))
}

#' Positions of the labels of inversions without overlaps
#'
#' Every label is put below the lowest frame of its inversion or in another place
#' near the frames of the inversion, where it does not overlap the labels already placed
#' (and, if possible, the frames of other inversions). The labels of the most frequent inversions go first.
#' @param fr Frames of inversions (see \code{invFrames}); the columns id, y, xmin, xmax, n.car, label.
#' @param x.span Length of the x axis.
#' @param n.row Number of accessions (rows of the plot).
#' @param char.w Width of one character of a label as a fraction of the x axis.
#' @param h Height of a label in rows.
#' @return Data frame: id, label, x, y.
#' @export
invLabelPlace <- function(fr, x.span, n.row, char.w = 0.0066, h = 0.55){

  overlap <- function(b, B){
    # b - box (x1, x2, y1, y2), B - matrix of boxes with the same columns
    if(nrow(B) == 0) return(0)
    sum((b[1] < B[,2]) & (b[2] > B[,1]) & (b[3] < B[,4]) & (b[4] > B[,3]))
  }

  ids = unique(fr$id)
  n.car = sapply(ids, function(s) fr$n.car[fr$id == s][1])
  ids = ids[order(-n.car, ids)]

  boxes.fr = cbind(fr$xmin, fr$xmax, fr$y - 0.42, fr$y + 0.42)
  boxes.lab = matrix(numeric(0), ncol = 4)
  res = list()

  for(s in ids){
    d = fr[fr$id == s, ]
    label = d$label[1]
    w = nchar(label) * char.w * x.span

    # Candidates: below and above the frames of the inversion, the lowest frame first
    d = d[order(d$y), ]
    cand = rbind(data.frame(x = (d$xmin + d$xmax) / 2, y = d$y - 0.6),
                 data.frame(x = (d$xmin + d$xmax) / 2, y = d$y + 0.6))
    cand = cand[order(abs(cand$y - (d$y[1] - 0.6)) + 0.001 * (cand$y > d$y[1])), , drop = FALSE]
    cand = cand[(cand$y >= 0.45) & (cand$y <= n.row + 0.55), , drop = FALSE]
    if(nrow(cand) == 0) cand = data.frame(x = mean(c(d$xmin[1], d$xmax[1])), y = d$y[1] - 0.6)

    # Shifts along x are tried only when no place is free without them
    shifts = c(0, -0.6, 0.6, -1.2, 1.2) * w
    best = NULL
    best.score = Inf
    own = (fr$id == s)
    for(dx in shifts){
      for(k in seq_len(nrow(cand))){
        x = min(max(cand$x[k] + dx, w / 2), x.span - w / 2)
        b = c(x - w / 2, x + w / 2, cand$y[k] - h / 2, cand$y[k] + h / 2)
        score = 1000 * overlap(b, boxes.lab) + overlap(b, boxes.fr[!own, , drop = FALSE])
        if(score < best.score){
          best.score = score
          best = c(x, cand$y[k], b)
        }
        if(score == 0) break
      }
      if(best.score == 0) break
    }

    boxes.lab = rbind(boxes.lab, best[3:6])
    res[[length(res) + 1]] = data.frame(id = s, label = label, x = best[1], y = best[2],
                                        stringsAsFactors = FALSE)
  }

  return(do.call(rbind, res))
}

#' Plot Inversions on the Synteny Plot
#'
#' The synteny plot of a chromosome (\code{panplot}) with the frames of the inversions in
#' every accession which has the inversion (the value -1 in the table of inversions).
#' An inversion of two and more accessions has its own colour and the label with the number of its id
#' (INV_2_id_04 - 04), the inversions of one accession are blue frames.
#'
#' @param path.project Character string. Path to the project directory (the synteny blocks are needed, see the step -blocks).
#' @param i.chr Numeric. Chromosome to plot.
#' @param inv Data frame. Table of inversions of the project (all the chromosomes are allowed).
#' @param aln.type Character string. Alignment type. Defaults to \code{'pan'}.
#' @param ref.acc Character string. Reference accession of a reference-based alignment; \code{''} otherwise.
#' @param wnd.size Integer. Window size used for summarizing synteny blocks. Default is \code{100000}.
#' @param len.frame Integer. Minimal width of a frame, so a short inversion is visible.
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' inv = read.table("features/inversions/inversions.txt", header = TRUE, sep = "\t", comment.char = "#", check.names = FALSE)
#' invplot("/path/to/project", 1, inv)
#' }
#'
#' @export
invplot <- function(path.project, i.chr, inv, aln.type = 'pan', ref.acc = '',
                    wnd.size = 100000, len.frame = 150000){

  inv = inv[inv$chr == i.chr, , drop = FALSE]

  p = panplot(path.project, i.chr, aln.type = aln.type, ref.acc = ref.acc, wnd.size = wnd.size)

  # Synteny blocks and the order of accessions on the plot
  ref.suff = if(ref.acc == '') '' else paste0('_', ref.acc)
  if(ref.suff != '') aln.type = 'ref'
  idx.break = readRDS(paste0(path.project, '/.intermediate/msa/syn_blocks_', aln.type, ref.suff, '.rds'))
  idx.break = idx.break[idx.break$comb == paste0(i.chr, '_', i.chr), ]

  df.acc = NULL
  for(l in p$layers){
    if(is.data.frame(l$data) && all(c('acc', 'acc.val') %in% colnames(l$data))){
      df.acc = unique(l$data[, c('acc', 'acc.val')])
    }
  }
  if(is.null(df.acc)) stop('The order of accessions was not found in the synteny plot')
  y.of = setNames(df.acc$acc.val, as.character(df.acc$acc))

  fr = invFrames(inv, idx.break, y.of)

  if(!is.null(fr)){

    # A short inversion is extended to be visible
    mid = (fr$xmin + fr$xmax) / 2
    short = (fr$xmax - fr$xmin) < len.frame
    fr$xmin[short] = mid[short] - len.frame / 2
    fr$xmax[short] = mid[short] + len.frame / 2

    pal = c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#A65628", "#F781BF", "#17BECF",
            "#BCBD22", "#1B9E77", "#7570B3", "#666666", "#D95F02", "#66A61E", "#E6AB02", "#8DD3C7")

    # Shared inversions: own colour and label
    fr.sh = fr[fr$n.car >= 2, ]
    fr.one = fr[fr$n.car < 2, ]

    if(nrow(fr.sh) > 0){
      fr.sh$col = pal[(match(fr.sh$id, unique(fr.sh$id)) - 1) %% length(pal) + 1]
      # The label is the number of the id: INV_2_id_04 -> 04
      fr.sh$label = sub('.*_', '', fr.sh$id)

      x.span = max(idx.break$own.e, idx.break$own.b)
      lab = invLabelPlace(fr.sh, x.span, length(y.of))
      lab$col = fr.sh$col[match(lab$id, fr.sh$id)]

      p = p + geom_rect(data = fr.sh, aes(xmin = xmin, xmax = xmax, ymin = y - 0.42, ymax = y + 0.42),
                        fill = fr.sh$col, alpha = 0.35, colour = fr.sh$col, linewidth = 0.3, inherit.aes = FALSE) +
        geom_text(data = lab, aes(x = x, y = y, label = label), colour = lab$col, size = 2, inherit.aes = FALSE)
    }

    # Inversions of one accession
    if(nrow(fr.one) > 0){
      p = p + geom_rect(data = fr.one, aes(xmin = xmin, xmax = xmax, ymin = y - 0.42, ymax = y + 0.42),
                        fill = NA, colour = "#1f4fd8", linewidth = 0.4, inherit.aes = FALSE)
    }
  }

  p = p + ggtitle(paste0('chr', i.chr, ': ', nrow(inv), ' inversions')) + coord_cartesian(clip = 'off')

  return(p)
}
