# Alignment of SV families, their consensus, boundaries and TSD

# ***********************************************************************
# ---- Alignment and consensus ----

#' Orient Members of a Family by K-mers
#'
#' This function brings the members of a family to one strand by the number of k-mers
#' shared with the reference. It is a fallback for \code{\link{getComponentSequences}},
#' when the graph of the family is not available.
#'
#' @param seqs A named vector of sequences.
#' @param ref A reference sequence; by default the longest member.
#' @param k Length of the k-mer.
#'
#' @return A list with `seqs` (the sequences on one strand) and `strand`.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyOrient <- function(seqs, ref = NULL, k = 12){

  seqs = toupper(seqs)
  if(is.null(ref)) ref = seqs[[which.max(nchar(seqs))]]
  ref = toupper(ref)

  kmers <- function(s){
    n = nchar(s)
    if(n < k) return(character(0))
    unique(substring(s, 1:(n - k + 1), k:n))
  }
  km.ref = kmers(ref)

  strand = rep('+', length(seqs))
  for(i in seq_along(seqs)){
    s.rc = revCompl(seqs[[i]])
    if(sum(kmers(s.rc) %in% km.ref) > sum(kmers(seqs[[i]]) %in% km.ref)){
      seqs[[i]] = s.rc
      strand[i] = '-'
    }
  }
  names(strand) = names(seqs)

  return(list(seqs = seqs, strand = strand))
}


#' Align Sequences with MAFFT
#'
#' This function aligns sequences with MAFFT and returns the alignment as a matrix.
#' The default gap penalties are stricter than in MAFFT: with cheap gaps the members
#' of a family are torn into pieces.
#'
#' @param seqs A named vector of sequences.
#' @param path.work Directory for temporary files.
#' @param args Arguments of MAFFT.
#' @param bin Name or path of the MAFFT executable.
#'
#' @return A character matrix of the alignment, one row per sequence.
#'
#' @author Anna A. Igolkina
#' @export
svAlnMafft <- function(seqs, path.work = tempdir(), args = '--op 5 --ep 0.2 --quiet', bin = 'mafft'){

  if(length(seqs) < 2) stop('At least two sequences are needed for the alignment')
  if(is.null(names(seqs))) names(seqs) = paste0('seq_', seq_along(seqs))

  pref = tempfile(pattern = 'sv_aln_', tmpdir = path.work)
  file.in  = paste0(pref, '_in.fasta')
  file.out = paste0(pref, '_out.fasta')
  on.exit(unlink(c(file.in, file.out)), add = T)

  writeFasta(seqs, file.in)
  status = system(paste(bin, args, shQuote(file.in), '>', shQuote(file.out)))
  if((status != 0) || !file.exists(file.out) || (file.size(file.out) == 0)){
    stop(paste0('MAFFT has failed, check that "', bin, '" is available'))
  }

  mx = aln2mx(readFasta(file.out))
  return(mx[names(seqs), , drop = F])
}


#' Coverage of Alignment Columns
#'
#' This function counts how many sequences cover every column. A sequence covers
#' everything between its first and its last nucleotide, internal gaps included.
#'
#' @param mx A character matrix of the alignment.
#'
#' @return An integer vector with the coverage of every column.
#'
#' @author Anna A. Igolkina
#' @export
svAlnCover <- function(mx){

  cov = integer(ncol(mx))
  for(i in seq_len(nrow(mx))){
    idx = which(mx[i, ] != '-')
    if(length(idx) == 0) next
    span = idx[1]:idx[length(idx)]
    cov[span] = cov[span] + 1L
  }

  return(cov)
}


#' Span of Sequences in an Alignment
#'
#' This function marks the columns between the first and the last nucleotide of
#' every sequence, see \code{\link{svAlnCover}}.
#'
#' @param mx A character matrix of the alignment.
#'
#' @return A logical matrix of the size of `mx`.
#'
#' @author Anna A. Igolkina
#' @export
svAlnSpan <- function(mx){

  span = matrix(F, nrow(mx), ncol(mx), dimnames = dimnames(mx))
  for(i in seq_len(nrow(mx))){
    idx = which(mx[i, ] != '-')
    if(length(idx) == 0) next
    span[i, idx[1]:idx[length(idx)]] = T
  }

  return(span)
}


#' Agreement in Alignment Columns
#'
#' This function computes the share of the dominant nucleotide in every column,
#' among the sequences that cover the column.
#'
#' @param mx A character matrix of the alignment.
#' @param use.gap Logical. Should an internal gap compete with nucleotides. Default is FALSE.
#'
#' @return A numeric vector with the agreement in every column.
#'
#' @author Anna A. Igolkina
#' @export
svAlnAgree <- function(mx, use.gap = F){

  mx = toupper(mx)
  mx[!svAlnSpan(mx)] = ''   # outside of a sequence: not a variant

  cnt = mx2profile(mx, gap.flag = use.gap)
  n = colSums(cnt)
  agree = ifelse(n > 0, apply(cnt, 2, max) / n, 0)

  return(agree)
}


#' Trim Edges of an Alignment
#'
#' This function trims both edges of an alignment inwards, up to the first window
#' of `wnd` columns, where every column is covered by `min.cov` sequences and agrees
#' at the level of `min.agree`.
#'
#' @param mx A character matrix of the alignment.
#' @param min.cov Minimum coverage of a column.
#' @param wnd Size of the window.
#' @param min.agree Minimum agreement in a column.
#' @param use.gap Parameter of \code{\link{svAlnAgree}}.
#'
#' @return A list with the trimmed matrix `mx`, the profiles `cov` and `agree`
#' and the boundaries `beg` and `end` of the trimmed part.
#'
#' @author Anna A. Igolkina
#' @export
svAlnTrim <- function(mx, min.cov = 3, wnd = 5, min.agree = 0.9, use.gap = F){

  cov = svAlnCover(mx)
  agree = svAlnAgree(mx, use.gap = use.gap)

  # an alignment of two sequences cannot be covered by three
  min.cov = min(min.cov, nrow(mx))

  res = list(mx = NULL, cov = cov, agree = agree, beg = NA, end = NA)

  n = ncol(mx)
  if(n < wnd) return(res)

  good = (cov >= min.cov) & (agree >= min.agree)

  # windows where all the columns are good
  cs = cumsum(c(0, as.integer(good)))
  wnd.good = which((cs[(wnd + 1):(n + 1)] - cs[1:(n - wnd + 1)]) == wnd)
  if(length(wnd.good) == 0) return(res)

  res$beg = wnd.good[1]
  res$end = wnd.good[length(wnd.good)] + wnd - 1
  res$mx = mx[, res$beg:res$end, drop = F]

  return(res)
}


#' Mask Diverged Parts of Sequences in an Alignment
#'
#' This function masks the windows of a sequence, which differ from the majority
#' consensus: e.g., a foreign element at the end of a composite SV, or the second
#' unit of a dimer. The consensus is taken by columns, gaps do not vote. Only the
#' confident columns are compared: at least `min.vote` sequences vote there and the
#' majority has at least `min.vote` of them and a half. A window of `wnd` nucleotides
#' is masked if its identity to the consensus is less than `min.id`; a window needs
#' at least a half of confident columns. The masked positions become N: they cover
#' the column, but do not vote. The masking is repeated until it does not change.
#' Then every sequence is cut to its outermost reliable segments of at least
#' `min.seg` unmasked nucleotides, the parts outside of them become gaps.
#'
#' @param mx A character matrix of the alignment.
#' @param wnd Size of the window, in nucleotides of a sequence.
#' @param min.id Minimum identity of a window to the consensus.
#' @param min.vote Minimum number of sequences that vote for the consensus in a confident column.
#' @param min.seg Minimum length of a reliable segment at the ends of a sequence.
#' @param n.iter Maximum number of iterations.
#'
#' @return The masked matrix of the same size, with the attribute `masked`:
#' the share of the masked nucleotides of every sequence.
#'
#' @author Anna A. Igolkina
#' @export
svAlnMaskDiverged <- function(mx, wnd = 30, min.id = 0.85, min.vote = 3, min.seg = 100, n.iter = 5){

  mx = toupper(mx)
  s.nts = c('A', 'C', 'G', 'T')
  n.nt = rowSums(mx != '-')

  for(it in seq_len(n.iter)){
    # majority consensus and confident columns
    cnt = mx2profile(mx, gap.flag = F)
    n.vote = colSums(cnt)
    n.top = apply(cnt, 2, max)
    cons = s.nts[apply(cnt, 2, which.max)]
    conf = (n.vote >= min.vote) & (n.top >= pmax(min.vote, n.vote / 2))

    mx.new = mx
    for(i in seq_len(nrow(mx))){
      pos = which(!(mx[i, ] %in% c('-', 'N')))
      if(length(pos) < wnd) next
      cf = as.numeric(conf[pos])
      m = as.numeric(mx[i, pos] == cons[pos]) * cf
      cs.m = cumsum(c(0, m))
      cs.cf = cumsum(c(0, cf))
      n.w = length(pos) - wnd + 1
      w.cf = cs.cf[(wnd + 1):(length(pos) + 1)] - cs.cf[1:n.w]
      w.id = (cs.m[(wnd + 1):(length(pos) + 1)] - cs.m[1:n.w]) / pmax(w.cf, 1)
      bad = rep(F, length(pos))
      for(k in which((w.id < min.id) & (w.cf >= wnd / 2))) bad[k:(k + wnd - 1)] = T
      mx.new[i, pos[bad]] = 'N'
    }

    n.change = sum(mx.new != mx)
    mx = mx.new
    if(n.change == 0) break
  }

  # outermost reliable segments
  for(i in seq_len(nrow(mx))){
    pos = which(mx[i, ] != '-')
    if(length(pos) == 0) next
    r = rle(mx[i, pos] != 'N')
    e = cumsum(r$lengths)
    b = e - r$lengths + 1
    len.max = max(c(0, r$lengths[r$values]))
    seg = which(r$values & (r$lengths >= min(min.seg, len.max)))
    if((length(seg) == 0) || (len.max == 0)){
      mx[i, ] = '-'
      next
    }
    keep = b[min(seg)]:e[max(seg)]
    mx[i, pos[-keep]] = '-'
  }

  attr(mx, 'masked') = 1 - rowSums((mx != '-') & (mx != 'N')) / pmax(n.nt, 1)

  return(mx)
}


#' Consensus of an Alignment
#'
#' This function takes the most frequent symbol in every column among the sequences
#' covering it. The gap votes as the fifth symbol: a column where most sequences
#' have a deletion leaves the consensus. Leading and trailing gaps do not vote.
#'
#' @param mx A character matrix of the alignment.
#'
#' @return A list with the consensus `seq` (gaps removed), `cons` (by columns),
#' the coverage `cov` and the share `freq` of the winning symbol.
#'
#' @author Anna A. Igolkina
#' @export
svAlnCons <- function(mx){

  mx = toupper(mx)
  s.val = c('A', 'C', 'G', 'T', '-')

  mx[!svAlnSpan(mx)] = ''   # only covering sequences vote
  cnt = mx2profile(mx, gap.flag = T)

  n = colSums(cnt)
  i.max = apply(cnt, 2, which.max)
  cons = ifelse(n > 0, s.val[i.max], '-')
  freq = ifelse(n > 0, apply(cnt, 2, max) / n, 0)

  return(list(seq  = nt2seq(cons[cons != '-']),
              cons = cons,
              cov  = n / nrow(mx),
              freq = freq))
}


#' Representatives of a Family
#'
#' This function takes the longest members among those with a mutual edge in the
#' graph of the family. A one-sided edge means nestedness, and the longest SVs
#' are often composite.
#'
#' @param len Lengths of the members.
#' @param n.repr Number of representatives.
#' @param mutual A logical vector in the order of `len`: has the member a mutual edge;
#' NULL if the graph is not available.
#'
#' @return Indices of the representatives in `len`, from the longest one.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyRepr <- function(len, n.repr = 20, mutual = NULL){

  keep = seq_along(len)
  if(!is.null(mutual)){
    k = which(mutual)
    if(length(k) >= 2) keep = k   # without mutual edges the family is left as it is
  }

  ord = keep[order(len[keep], decreasing = T)]

  return(ord[seq_len(min(length(ord), n.repr))])
}


#' Alignment of an SV Family (deprecated)
#'
#' Deprecated: use \code{\link{getFamilyAln}} for a family of a project,
#' or \code{\link{buildFamilyAln}} for sequences. The function is kept for compatibility
#' and calls \code{\link{buildFamilyAln}}. It does not trim the alignment and does not
#' build the consensus anymore: it returns the alignment only.
#'
#' @param seqs A named vector of the members.
#' @param nestedness The nestedness table of the family, see \code{\link{buildFamilyAln}};
#' without it the members are oriented by \code{\link{svFamilyOrient}}.
#' @param n.repr Maximum number of members to align.
#' @param mutual Ignored: the mutual members are taken from `nestedness`.
#' @param trim.cov,trim.wnd,trim.agree Ignored: the alignment is not trimmed.
#' @param path.work,mafft.args Parameters of \code{\link{svAlnMafft}}.
#' @param mafft.bin Ignored.
#'
#' @return A character matrix of the alignment, rows are named by the SVs; or NULL.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyAln <- function(seqs, nestedness = NULL, n.repr = 20, mutual = NULL,
                        trim.cov = 3, trim.wnd = 5, trim.agree = 0.9,
                        path.work = tempdir(), mafft.args = '--op 5 --ep 0.2 --quiet', mafft.bin = 'mafft'){

  warning(paste('svFamilyAln is deprecated: use getFamilyAln for a family of a project,',
                'or buildFamilyAln for sequences.',
                'It does not trim the alignment and does not build the consensus anymore:',
                'only the alignment is returned.'))

  if(length(seqs) < 2) return(NULL)

  st = buildFamilyAln(seqs, nestedness = nestedness, n.repr = n.repr, use.kmer = T,
                      path.work = path.work, mafft.args = mafft.args)

  return(st$mx)
}


#' Terminal Repeat Supported by Family Members
#'
#' This function counts the members carrying the 5'- and the 3'-arm of a terminal
#' inverted repeat separately: a truncated copy often has only one arm.
#' The arms are taken from the consensus, or from the member with the strongest repeat.
#'
#' @param seqs A named vector of the members, on one strand.
#' @param cons Consensus of the family.
#' @param w Size of the terminal window.
#' @param min.id Minimum identity of an arm.
#' @param min.cov.arm Minimum covered share of an arm.
#' @param min.arm Minimum number of members with one of the arms.
#' @param min.both Minimum number of members with both arms.
#' @param tir.par Parameters of \code{\link{findTIR}}.
#'
#' @return A list with the arms, their source, the counts `n5`, `n3`, `n.both`
#' and the verdict `tir`; or NULL.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyArms <- function(seqs, cons, w = 150, min.id = 0.8, min.cov.arm = 0.7,
                         min.arm = 3, min.both = 1, tir.par = list()){

  arms <- function(s, r) list(a5 = substr(s, r$beg, r$beg + r$len - 1),
                              a3 = substr(revCompl(s), r$off.3, r$off.3 + r$len - 1))

  cand = NULL
  r = do.call(findTIR, c(list(s = cons), tir.par))
  if(!is.null(r)){
    cand = arms(cons, r); cand$src = 'cons'; cand$score = r$score
  } else {
    for(nm in names(seqs)){
      rr = do.call(findTIR, c(list(s = seqs[[nm]]), tir.par))
      if(is.null(rr)) next
      if(is.null(cand) || (rr$score > cand$score)){
        cand = arms(seqs[[nm]], rr); cand$src = nm; cand$score = rr$score
      }
    }
  }
  if(is.null(cand)) return(NULL)

  hasArm <- function(x, arm, side){
    n = nchar(x)
    w.cur = min(w, n)
    win = if(side == 5) substr(x, 1, w.cur) else revCompl(substr(x, n - w.cur + 1, n))
    h = svAlnLocal(seq2nt(win), seq2nt(arm), mism = -4)
    !is.null(h) && (h$len >= min.cov.arm * nchar(arm)) && (h$ident >= min.id)
  }

  v5 = vapply(seqs, hasArm, logical(1), arm = cand$a5, side = 5)
  v3 = vapply(seqs, hasArm, logical(1), arm = cand$a3, side = 3)

  res = list(a5 = cand$a5, a3 = cand$a3, src = cand$src,
             n5 = sum(v5), n3 = sum(v3), n.both = sum(v5 & v3), n = length(seqs))
  res$tir = (max(res$n5, res$n3) >= min.arm) && (res$n.both >= min.both)

  return(res)
}


#' Circular Permutation of Two Sequences
#'
#' This function checks whether two sequences are rotated relative to each other:
#' the beginning of one is the end of the other. The shift between shared k-mers is
#' taken modulo the length; for a rotated pair it is one value, and the rotation
#' point has to be far from the termini, otherwise it is the indel drift of a collinear pair.
#'
#' @param a,b Two sequences.
#' @param k Length of the k-mer.
#' @param tol Tolerance of the shift, in nucleotides.
#' @param min.frac Minimum share of the k-mers agreeing on the shift.
#' @param min.side Minimum share of the k-mers on the smaller side of the rotation point.
#' @param min.shift Minimum circular shift, as a share of the length of `b`.
#'
#' @return A list with `perm`, the shift `shift`, its circular value `shift.circ`,
#' the shares `frac` and `side`; or NULL if there are no shared k-mers.
#'
#' @author Anna A. Igolkina
#' @export
svPermuted <- function(a, b, k = 12, tol = 10, min.frac = 0.5, min.side = 0.15,
                       min.shift = 0.05){

  a = toupper(a); b = toupper(b)
  na = nchar(a); nb = nchar(b)
  if((na < 2 * k) || (nb < 2 * k)) return(NULL)

  ka = substring(a, 1:(na - k + 1), k:na)
  kb = substring(b, 1:(nb - k + 1), k:nb)
  pos.b = split(seq_along(kb), kb)
  pos.b = pos.b[lengths(pos.b) == 1]   # unique k-mers only
  hit = pos.b[ka]
  keep = lengths(hit) == 1
  if(sum(keep) < 10) return(NULL)

  i = which(keep)
  j = unlist(hit[keep], use.names = F)
  d = (j - i) %% nb

  # the dominant shift
  br = round(d / tol)
  tb = table(br)
  d.best = as.numeric(names(tb)[which.max(tb)]) * tol
  ok = abs(((d - d.best + nb/2) %% nb) - nb/2) <= tol

  # the rotation point: the shift wraps around the end of b
  wrap = (j[ok] < i[ok])
  side = min(mean(wrap), 1 - mean(wrap))

  # a shift of nb - 4 is a shift of 4
  shift.circ = min(d.best, nb - d.best)

  res = list(shift = d.best, shift.circ = shift.circ, frac = mean(ok), side = side,
             perm = (mean(ok) >= min.frac) && (side >= min.side) &&
                    (shift.circ >= min.shift * nb))

  return(res)
}


#' Share of Rotated Pairs in a Family
#'
#' @param seqs A named vector of the members.
#' @param n.max Maximum number of members to compare pairwise.
#' @param ... Parameters of \code{\link{svPermuted}}.
#'
#' @return A list with the numbers of compared and rotated pairs and their share.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyPermuted <- function(seqs, n.max = 12, ...){

  s = seqs[1:min(length(seqs), n.max)]
  n = length(s)
  if(n < 2) return(list(n.pairs = 0, n.perm = 0, frac = 0))

  n.pairs = 0; n.perm = 0
  for(i in 1:(n - 1)) for(j in (i + 1):n){
    r = svPermuted(s[[i]], s[[j]], ...)
    if(is.null(r)) next
    n.pairs = n.pairs + 1
    if(r$perm) n.perm = n.perm + 1
  }

  frac = if(n.pairs > 0) n.perm / n.pairs else 0
  list(n.pairs = n.pairs, n.perm = n.perm, frac = frac, n.cmp = n)
}


#' Structural Order of a Family with Rotated Members
#'
#' This function classifies the consensus by \code{\link{svTeOrder}} and calls the
#' family `Rearranged` when its members are rotated, but only if the consensus has
#' shown nothing more specific: LTR > TIR > Helitron > Rearranged > LINE_like.
#'
#' @param seqs A named vector of the members, on one strand.
#' @param cons Consensus of the family.
#' @param max.perm Share of rotated pairs above which the family is rotated.
#' @param perm.par Parameters of \code{\link{svFamilyPermuted}}.
#' @param ... Parameters of \code{\link{svTeOrder}}.
#'
#' @return A one-row data frame of \code{\link{svTeOrder}} with the columns
#' `perm.frac` and `perm.pairs`.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyOrder <- function(seqs, cons, max.perm = 0.2, perm.par = list(), ...){

  pm = do.call(svFamilyPermuted, c(list(seqs = seqs), perm.par))

  res = svTeOrder(cons, name = 'cons', ...)
  res$perm.frac = round(pm$frac, 3)
  res$perm.pairs = pm$n.pairs

  if((pm$frac > max.perm) && (res$te.class %in% c('LINE_like', 'unknown'))){
    res$te.class = 'Rearranged'
  }
  if(pm$frac > max.perm){
    res$note = paste(c(res$note[nzchar(res$note)], 'rotated members'), collapse = ',')
  }

  return(res)
}


# ***********************************************************************
# ---- Subfamilies ----

#' Distance between Aligned Members
#'
#' This function compares two members only where both of them are. A mismatch is
#' one difference, and a run of gaps in one of the members is one difference too.
#'
#' @param mx A character matrix of the alignment.
#' @param min.overlap Minimum number of shared nucleotide columns; below it the distance is 1.
#'
#' @return A symmetric matrix of distances between the rows of `mx`.
#'
#' @author Anna A. Igolkina
#' @export
svAlnDist <- function(mx, min.overlap = 50){

  mx = toupper(mx)
  span = svAlnSpan(mx)
  is.nt = (mx != '-')
  is.acgt = matrix(mx %in% c('A', 'C', 'G', 'T'), nrow(mx))

  n = nrow(mx)
  d = matrix(0, n, n, dimnames = list(rownames(mx), rownames(mx)))
  if(n < 2) return(d)

  for(i in 1:(n - 1)) for(j in (i + 1):n){
    both = span[i, ] & span[j, ]
    nt.both = both & is.acgt[i, ] & is.acgt[j, ]
    n.nt = sum(nt.both)
    if(n.nt < min.overlap){
      d[i, j] = d[j, i] = 1
      next
    }
    n.mism = sum(mx[i, nt.both] != mx[j, nt.both])

    # columns where both have a gap do not break a run of an indel
    keep = both & (is.nt[i, ] | is.nt[j, ])
    x = xor(is.nt[i, keep], is.nt[j, keep])
    n.indel = sum(diff(c(F, x)) == 1)

    d[i, j] = d[j, i] = (n.mism + n.indel) / (n.nt + n.indel)
  }

  return(d)
}


#' Split a Family into Subfamilies
#'
#' This function clusters the aligned members by \code{\link{svAlnDist}}.
#'
#' @param mx A character matrix of the alignment.
#' @param max.dist Height to cut the tree.
#' @param min.size Minimum size of a subfamily; members of smaller clusters get NA.
#' @param min.overlap Parameter of \code{\link{svAlnDist}}.
#'
#' @return An integer vector named by the rows of `mx`: the subfamily of every
#' member, the largest one first.
#'
#' @author Anna A. Igolkina
#' @export
svFamilySplit <- function(mx, max.dist = 0.1, min.size = 2, min.overlap = 50){

  one = setNames(rep(1L, nrow(mx)), rownames(mx))
  if(nrow(mx) < 2 * min.size) return(one)

  d = svAlnDist(mx, min.overlap = min.overlap)
  cl = cutree(hclust(as.dist(d), method = 'average'), h = max.dist)

  n.cl = table(cl)
  big = as.integer(names(n.cl)[n.cl >= min.size])
  if(length(big) == 0) return(one)
  big = big[order(n.cl[as.character(big)], decreasing = T)]

  res = match(cl, big)
  names(res) = rownames(mx)

  return(res)
}


#' Align Sequences to a Reference with MAFFT
#'
#' This function adds sequences to the reference one by one (`--addfragments`),
#' they are not aligned to each other.
#'
#' @param ref A named reference sequence.
#' @param seqs A named vector of sequences.
#' @param path.work,args,bin Parameters of \code{\link{svAlnMafft}}.
#'
#' @return A character matrix of the alignment, the reference is the first row.
#'
#' @author Anna A. Igolkina
#' @export
svAlnMafftAdd <- function(ref, seqs, path.work = tempdir(), args = '--op 5 --ep 0.2 --quiet', bin = 'mafft'){

  if(length(ref) != 1) stop('There should be only one reference sequence')
  if(is.null(names(ref))) names(ref) = 'ref'
  if(is.null(names(seqs))) names(seqs) = paste0('seq_', seq_along(seqs))
  if(names(ref) %in% names(seqs)) stop('The reference has the same name as one of the sequences')

  pref = tempfile(pattern = 'sv_add_', tmpdir = path.work)
  file.ref = paste0(pref, '_ref.fasta')
  file.add = paste0(pref, '_add.fasta')
  file.out = paste0(pref, '_out.fasta')
  on.exit(unlink(c(file.ref, file.add, file.out)), add = T)

  writeFasta(ref, file.ref)
  writeFasta(seqs, file.add)
  status = system(paste(bin, '--addfragments', shQuote(file.add), args,
                        shQuote(file.ref), '>', shQuote(file.out)))
  if((status != 0) || !file.exists(file.out) || (file.size(file.out) == 0)){
    stop(paste0('MAFFT has failed, check that "', bin, '" is available'))
  }

  mx = aln2mx(readFasta(file.out))
  return(mx[c(names(ref), names(seqs)), , drop = F])
}


#' Identity to the Reference Row
#'
#' This function computes the identity of every member to the reference row,
#' only where both of them are; the part of the reference not covered goes to the coverage.
#'
#' @param mx A character matrix of the alignment.
#' @param ref Name of the reference row.
#'
#' @return A data frame with the identity `ident` and the coverage `cov` of the
#' reference for every member.
#'
#' @author Anna A. Igolkina
#' @export
svAlnIdent <- function(mx, ref){

  mx = toupper(mx)
  span = svAlnSpan(mx)
  r = mx[ref, ]
  r.nt = (r != '-')

  rows = setdiff(rownames(mx), ref)
  res = data.frame(sv = rows, ident = 0, cov = 0, stringsAsFactors = F)
  for(k in seq_along(rows)){
    s = mx[rows[k], ]
    keep = span[rows[k], ] & span[ref, ] & ((s != '-') | r.nt)
    if(sum(keep) == 0) next
    res$ident[k] = mean(s[keep] == r[keep])
    res$cov[k] = sum(span[rows[k], ] & r.nt) / sum(r.nt)
  }

  return(res)
}


#' Assign Members to Subfamilies
#'
#' @param seqs A named vector of the members, on one strand.
#' @param cons A named vector of the consensus sequences of subfamilies.
#' @param min.ident Minimum identity to the best consensus; below it the member stays unassigned.
#' @param path.work,mafft.args,mafft.bin Parameters of \code{\link{svAlnMafftAdd}}.
#'
#' @return A list with the table `best` (subfamily, identity and coverage of every
#' member) and the alignments `aln` to every consensus.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyAssign <- function(seqs, cons, min.ident = 0.7,
                           path.work = tempdir(), mafft.args = '--op 5 --ep 0.2 --quiet', mafft.bin = 'mafft'){

  name.ref = '__cons__'

  aln = list()
  tab = NULL
  for(k in names(cons)){
    mx = svAlnMafftAdd(setNames(cons[[k]], name.ref), seqs,
                       path.work = path.work, args = mafft.args, bin = mafft.bin)
    aln[[k]] = mx[rownames(mx) != name.ref, , drop = F]
    id = svAlnIdent(mx, name.ref)
    id$subfam = k
    tab = rbind(tab, id)
  }

  # the closest consensus wins, the more complete copy on a tie
  tab = tab[order(tab$sv, -tab$ident, -tab$cov), ]
  best = tab[!duplicated(tab$sv), ]
  best$subfam[best$ident < min.ident] = NA
  rownames(best) = best$sv

  return(list(best = best[names(seqs), ], aln = aln))
}


#' Consensus of Members Aligned to a Reference
#'
#' @param mx A character matrix from \code{\link{svAlnMafftAdd}}, without the reference row.
#' @param min.len Minimum length of the trimmed consensus; a shorter one is replaced by the untrimmed.
#' @param trim.cov,trim.wnd,trim.agree,use.gap Parameters of \code{\link{svAlnTrim}}.
#'
#' @return The consensus sequence.
#'
#' @author Anna A. Igolkina
#' @export
svAlnConsTrim <- function(mx, min.len = 40, trim.cov = 3, trim.wnd = 5, trim.agree = 0.7, use.gap = T){

  mx = mx[, colSums(mx != '-') > 0, drop = F]
  tr = svAlnTrim(mx, min.cov = trim.cov, wnd = trim.wnd, min.agree = trim.agree, use.gap = use.gap)
  s.cons = if(is.null(tr$mx)) '' else svAlnCons(tr$mx)$seq
  if(nchar(s.cons) < min.len) s.cons = svAlnCons(mx)$seq

  return(s.cons)
}


#' Refine Consensus Sequences of Subfamilies
#'
#' This function aligns all the members to every consensus, assigns them to the
#' closest one and calls the consensus again, until it does not change. A subfamily
#' with fewer than `min.members` members is dropped.
#'
#' @param seqs A named vector of the members, on one strand.
#' @param cons A named vector of the initial consensus sequences.
#' @param n.iter Maximum number of rounds.
#' @param n.max Maximum number of the longest members voting in a round.
#' @param min.members Minimum number of members in a subfamily.
#' @param min.ident Parameter of \code{\link{svFamilyAssign}}.
#' @param min.len,trim.cov,trim.wnd,trim.agree,use.gap Parameters of \code{\link{svAlnConsTrim}}.
#' @param path.work,mafft.args,mafft.bin Parameters of \code{\link{svAlnMafftAdd}}.
#'
#' @return A list with the consensus sequences `cons`, the table `best` for all
#' the members, the number of rounds `n.iter` and `converged`.
#'
#' @author Anna A. Igolkina
#' @export
svFamilyRefine <- function(seqs, cons, n.iter = 3, n.max = 100, min.members = 3, min.ident = 0.7,
                           min.len = 40, trim.cov = 3, trim.wnd = 5, trim.agree = 0.7, use.gap = T,
                           path.work = tempdir(), mafft.args = '--op 5 --ep 0.2 --quiet', mafft.bin = 'mafft'){

  seqs.vote = seqs[order(nchar(seqs), decreasing = T)]
  seqs.vote = seqs.vote[seq_len(min(length(seqs.vote), n.max))]

  min.members = min(min.members, length(seqs.vote))

  converged = F
  i.iter = 0
  for(i.iter in seq_len(n.iter)){
    as = svFamilyAssign(seqs.vote, cons, min.ident = min.ident,
                        path.work = path.work, mafft.args = mafft.args, mafft.bin = mafft.bin)

    cons.new = character(0)
    for(k in names(cons)){
      sv.k = as$best$sv[which(as$best$subfam == k)]
      if(length(sv.k) < min.members) next
      cons.new[k] = svAlnConsTrim(as$aln[[k]][sv.k, , drop = F], min.len = min.len,
                                  trim.cov = trim.cov, trim.wnd = trim.wnd,
                                  trim.agree = trim.agree, use.gap = use.gap)
    }
    if(length(cons.new) == 0) break

    converged = identical(cons.new, cons)
    cons = cons.new
    if(converged) break
  }

  as = svFamilyAssign(seqs, cons, min.ident = min.ident,
                      path.work = path.work, mafft.args = mafft.args, mafft.bin = mafft.bin)

  return(list(cons = cons, best = as$best, n.iter = i.iter, converged = converged))
}


# ***********************************************************************
# ---- Boundaries and TSD by copies in the genome ----

#' Boundaries of an Element among Its Copies
#'
#' This function finds the block of an alignment of copies with flanks, where the
#' copies agree. A column is good if it is covered by at least `min.cov` copies
#' (and `min.cov.frac` of all) and its dominant nucleotide has the share `min.agree`.
#' The element spans from the first to the last window of `wnd` columns with
#' `wnd.good` good ones.
#'
#' @param mx A character matrix of the alignment.
#' @param min.cov Minimum coverage of a column.
#' @param min.cov.frac Minimum coverage of a column, as a share of the copies.
#' @param min.agree Minimum share of the dominant nucleotide.
#' @param wnd Size of the window.
#' @param wnd.good Minimum number of good columns in the window.
#'
#' @return A list with the boundaries `beg` and `end`, the profiles `cov`, `agree`
#' and `good`, and the required coverage `min.cov`; or NULL.
#'
#' @author Anna A. Igolkina
#' @export
svAlnBounds <- function(mx, min.cov = 3, min.cov.frac = 0.5, min.agree = 0.75, wnd = 10, wnd.good = 8){

  mx = toupper(mx)
  min.cov = max(min(min.cov, nrow(mx)), ceiling(min.cov.frac * nrow(mx)))

  cov = svAlnCover(mx)
  mx[!svAlnSpan(mx)] = ''
  cnt = mx2profile(mx, gap.flag = F)
  agree = ifelse(cov > 0, apply(cnt, 2, max) / cov, 0)
  good = (cov >= min.cov) & (agree >= min.agree)

  n = ncol(mx)
  if(n < wnd) return(NULL)
  cs = cumsum(c(0, as.integer(good)))
  n.good = cs[(wnd + 1):(n + 1)] - cs[1:(n - wnd + 1)]
  w = which(n.good >= wnd.good)
  if(length(w) == 0) return(NULL)

  w1 = w[1]
  w2 = w[length(w)]
  beg = w1 - 1 + which(good[w1:(w1 + wnd - 1)])[1]
  end = w2 - 1 + max(which(good[w2:(w2 + wnd - 1)]))

  return(list(beg = beg, end = end, cov = cov, agree = agree, good = good, min.cov = min.cov))
}


#' Boundaries of an Element in Every Row
#'
#' @param mx A character matrix of the alignment.
#' @param beg,end Boundaries of the element (columns).
#'
#' @return A data frame with the first `beg` and the last `end` nucleotide of the
#' element in every sequence.
#'
#' @author Anna A. Igolkina
#' @export
svAlnRowBounds <- function(mx, beg, end){

  is.nt = (mx != '-')
  n.before = if(beg > 1) rowSums(is.nt[, 1:(beg - 1), drop = F]) else rep(0, nrow(mx))
  n.upto = rowSums(is.nt[, 1:end, drop = F])

  return(data.frame(sv = rownames(mx), beg = n.before + 1, end = n.upto, stringsAsFactors = F))
}


#' Target Site Duplication of a Family
#'
#' This function looks for a TSD: the same `k` nucleotides right before and right
#' after the element. Both boundaries are shifted by up to `max.shift`, all lengths
#' are tried, and the strongest TSD by the binomial test wins (the chance of a match
#' is taken from the composition of the flanks). Only different TSDs are counted:
#' a piece of the element is the same in all the copies, a true TSD is not.
#' A TSD of `k.mism` or more nucleotides may carry one internal mismatch.
#'
#' If nothing is found, a TSD of up to `k.same` nucleotides, the same in all the
#' copies (TA of Tc1/mariner, TWA of PIF/Harbinger, TTAA of piggyBac), is counted by
#' copies, if the `n.out` flank nucleotides outside of it agree on average less than
#' `max.out`. Such a TSD longer than 3 nucleotides has to be exact, and one motif
#' has to be found in at least `same.share` of the copies.
#'
#' @param seqs A named vector of the copies with flanks.
#' @param b5,b3 The first and the last nucleotide of the element in every copy.
#' @param k.min,k.max Range of the TSD length.
#' @param max.shift Maximum shift of a boundary.
#' @param k.mism Minimum length of a TSD with a mismatch.
#' @param min.n Minimum number of different TSDs (copies for a short TSD).
#' @param k.same Maximum length of a TSD the same in all the copies.
#' @param n.out Number of flank nucleotides checked outside of such a TSD.
#' @param max.out Maximum average agreement of these nucleotides.
#' @param alpha Threshold of the expected number of chance results.
#' @param same.share Minimum share of the copies with the motif of a TSD, the same
#' in the copies, longer than 3 nucleotides.
#'
#' @return A list with the length `k`, the shifts `shift5` and `shift3`, the most
#' frequent TSD `tsd`, the number `n.tsd` of different TSDs (copies for a short TSD),
#' the mismatches `n.mism`, the number of copies `n` and the expectation `e`; or NULL.
#'
#' @author Anna A. Igolkina
#' @export
svFindTSD <- function(seqs, b5, b3, k.min = 2, k.max = 20, max.shift = 3, k.mism = 4, min.n = 3,
                      k.same = 4, n.out = 3, max.out = 0.75, alpha = 0.01, same.share = 0.5){

  seqs = toupper(seqs)
  n = length(seqs)
  shifts = -max.shift:max.shift
  n.tests = length(shifts)^2 * sum(ifelse(k.min:k.max >= k.mism, 2, 1))

  # chance of two flank nucleotides to match
  fl = c(substr(seqs, 1, b5 - 1), substr(seqs, b3 + 1, nchar(seqs)))
  cnt = table(factor(unlist(strsplit(fl, '')), levels = c('A', 'C', 'G', 'T')))
  p.match = if(sum(cnt) > 0) sum((cnt / sum(cnt))^2) else 0.25

  # flanks outside of a TSD differ between the copies
  flankDiffers <- function(idx, from, step){
    top = numeric(n.out)
    for(j in 0:(n.out - 1)){
      x = substr(seqs[idx], from[idx] + step * j, from[idx] + step * j)
      x = x[x %in% c('A', 'C', 'G', 'T')]
      if(length(x) < length(idx)) return(F)
      top[j + 1] = max(table(x)) / length(idx)
    }
    mean(top) < max.out
  }

  best = NULL
  best.same = NULL
  for(s5 in shifts) for(s3 in shifts){
    e5 = b5 + s5
    e3 = b3 + s3
    for(k in k.min:k.max){
      l = substr(seqs, e5 - k, e5 - 1)
      r = substr(seqs, e3 + 1, e3 + k)
      ok = (e5 - k >= 1) & (nchar(l) == k) & (nchar(r) == k) & !grepl('[^ACGT]', l) & !grepl('[^ACGT]', r)

      # a mismatch only inside of the TSD
      max.mism = if(k >= k.mism) 1 else 0
      n.mism = rep(Inf, n)
      n.mism[ok] = vapply(which(ok), function(i){
        d = strsplit(l[i], '')[[1]] != strsplit(r[i], '')[[1]]
        if(d[1] || d[k]) Inf else sum(d)
      }, numeric(1))

      for(m in unique(c(0, max.mism))){
        ok.m = ok & (n.mism <= m)
        p.k = p.match^k + m * (k - 2) * p.match^(k - 1) * (1 - p.match)
        tb = table(l[ok.m])

        # ---- Different TSDs ----
        n.ok = length(unique(l[ok.m]))
        if(n.ok >= min.n){
          e = pbinom(n.ok - 1, n, p.k, lower.tail = F) * n.tests
          if(is.null(best) || (e < best$e))
            best = list(k = k, shift5 = s5, shift3 = s3, tsd = names(tb)[which.max(tb)],
                        n.tsd = n.ok, n.mism = m, n = n, e = e)
        }

        # ---- Short TSD, the same in the copies ----
        idx = which(ok.m)
        if((k <= k.same) && (length(idx) >= min.n) &&
           ((k <= 3) || ((m == 0) && (max(tb) >= same.share * n))) &&
           flankDiffers(idx, e5 - k - 1, -1) && flankDiffers(idx, e3 + k + 1, 1)){
          e = pbinom(length(idx) - 1, n, p.k, lower.tail = F) * n.tests
          if(is.null(best.same) || (e < best.same$e))
            best.same = list(k = k, shift5 = s5, shift3 = s3, tsd = names(tb)[which.max(tb)],
                             n.tsd = length(idx), n.mism = m, n = n, e = e)
        }
      }
    }
  }
  if(!is.null(best) && (best$e <= alpha)) return(best)
  if(!is.null(best.same) && (best.same$e <= alpha)) return(best.same)
  return(NULL)
}


#' Copies Overlapping in the Genome
#'
#' This function keeps one copy of every place in the genome: e.g., a TIR element
#' is found on both strands. A copy is dropped if it overlaps a kept one by more
#' than `min.ov` of the shorter of them.
#'
#' @param chr Sequences (chromosomes) of the copies.
#' @param beg,end Coordinates of the copies.
#' @param min.ov Minimum overlap, as a share of the shorter copy.
#'
#' @return Indices of the kept copies, in the order given.
#'
#' @author Anna A. Igolkina
#' @export
svCopiesOverlap <- function(chr, beg, end, min.ov = 0.5){

  keep = integer(0)
  for(i in seq_along(chr)){
    j = keep[chr[keep] == chr[i]]
    ov = pmin(end[j], end[i]) - pmax(beg[j], beg[i]) + 1
    len = pmin(end[j] - beg[j], end[i] - beg[i]) + 1
    if(!any(ov > min.ov * len)) keep = c(keep, i)
  }

  return(keep)
}


#' Copies at the Places of SVs
#'
#' This function gives the places of SVs to their own families. A copy matches
#' an SV if they overlap by at least `sv.ov` of the SV and of the copy. A copy of
#' the family of the SV, which matches it, is pinned to the family; the other
#' copies, which overlap the pinned one by more than `min.ov` of the shorter of
#' them, are removed. A copy of another family is kept, if the SV is nested into
#' it: the copy is at least `nest.len` times longer than the SV and goes beyond
#' the SV on both sides.
#'
#' @param chr,beg,end,fam Sequences (chromosomes), coordinates and families of the copies,
#' the best copies first.
#' @param sv.chr,sv.beg,sv.end,sv.fam Sequences, coordinates and families of the SVs.
#' @param sv.ov Minimum mutual overlap of a copy and an SV.
#' @param nest.len Minimum length of a copy of another family, relative to the SV, to keep it.
#' @param min.ov Minimum overlap with a pinned copy, as a share of the shorter copy.
#'
#' @return A list: `pin`, indices of the pinned copies; `keep`, indices of all the kept copies,
#' in the order given; `n.dup`, `n.other`, `n.nested`, numbers of the removed copies of the
#' same families, removed copies of other families and kept nested copies;
#' `hits`, SVs matched by copies of other families (`sv`, `fam.sv`, `fam.copy`, `pinned`).
#'
#' @author Anna A. Igolkina
#' @export
svCopiesPinSv <- function(chr, beg, end, fam, sv.chr, sv.beg, sv.end, sv.fam,
                          sv.ov = 0.8, nest.len = 1.5, min.ov = 0.5){

  len = end - beg + 1
  sv.len = sv.end - sv.beg + 1
  sv.copy = rep(NA, length(chr))   # SV matched by a copy
  hits = NULL
  for(s in seq_along(sv.chr)){
    j = which((chr == sv.chr[s]) & (beg <= sv.end[s]) & (end >= sv.beg[s]))
    ov = pmin(end[j], sv.end[s]) - pmax(beg[j], sv.beg[s]) + 1
    j = j[(ov >= sv.ov * sv.len[s]) & (ov >= sv.ov * len[j])]
    if(length(j) == 0) next
    # the first copy of the own family is the best one
    j.own = j[fam[j] == sv.fam[s]]
    if(length(j.own) > 0) sv.copy[j.own[1]] = s
    j.other = j[fam[j] != sv.fam[s]]
    if(length(j.other) > 0) hits = rbind(hits, data.frame(sv = s, fam.sv = sv.fam[s], fam.copy = unique(fam[j.other]),
                                                          pinned = length(j.own) > 0, stringsAsFactors = F))
  }

  pin = integer(0)
  rm = rep(F, length(chr))
  nest = rep(F, length(chr))
  n.dup = 0
  n.other = 0
  for(i in which(!is.na(sv.copy))){
    if(rm[i]) next
    pin = c(pin, i)
    s = sv.copy[i]
    j = setdiff(which((chr == chr[i]) & !rm), pin)
    ov = pmin(end[j], end[i]) - pmax(beg[j], beg[i]) + 1
    j = j[ov > min.ov * pmin(len[j], len[i])]
    # the SV is nested into a longer element of another family
    nested = (fam[j] != fam[i]) & (len[j] >= nest.len * sv.len[s]) & (beg[j] < sv.beg[s]) & (end[j] > sv.end[s])
    nest[j[nested]] = T
    j = j[!nested]
    n.dup = n.dup + sum(fam[j] == fam[i])
    n.other = n.other + sum(fam[j] != fam[i])
    rm[j] = T
  }

  if(is.null(hits)) hits = data.frame(sv = integer(0), fam.sv = character(0), fam.copy = character(0),
                                      pinned = logical(0), stringsAsFactors = F)

  return(list(pin = pin, keep = which(!rm), n.dup = n.dup, n.other = n.other, n.nested = sum(nest & !rm), hits = hits))
}


#' One Copy per Locus
#'
#' This function keeps one copy of every locus: copies of one locus in several
#' genomes, or of a segmental duplication, share both flanks. The flanks are also
#' compared on the opposite strand.
#'
#' @param seqs A named vector of the copies with flanks, the best ones first.
#' @param len5,len3 Lengths of the 5'- and 3'-flanks.
#' @param k Length of the k-mer.
#' @param min.share Minimum share of shared k-mers in both flanks.
#' @param n.max Maximum number of copies to keep.
#'
#' @return Indices of the kept copies in `seqs`.
#'
#' @author Anna A. Igolkina
#' @export
svCopiesUnique <- function(seqs, len5, len3, k = 12, min.share = 0.5, n.max = Inf){

  kmers <- function(s){
    n = nchar(s)
    if(n < k) return(character(0))
    unique(substring(s, 1:(n - k + 1), k:n))
  }
  share <- function(a, b){
    if((length(a) == 0) || (length(b) == 0)) return(0)
    length(intersect(a, b)) / min(length(a), length(b))
  }

  n = nchar(seqs)
  km5 = lapply(seq_along(seqs), function(i) kmers(substr(seqs[i], 1, len5[i])))
  km3 = lapply(seq_along(seqs), function(i) kmers(substr(seqs[i], n[i] - len3[i] + 1, n[i])))
  # flanks on the opposite strand
  km5.rc = lapply(seq_along(seqs), function(i) kmers(revCompl(substr(seqs[i], n[i] - len3[i] + 1, n[i]))))
  km3.rc = lapply(seq_along(seqs), function(i) kmers(revCompl(substr(seqs[i], 1, len5[i]))))

  keep = integer(0)
  for(i in seq_along(seqs)){
    same = F
    for(j in keep){
      same.dir = (share(km5[[i]], km5[[j]]) >= min.share) && (share(km3[[i]], km3[[j]]) >= min.share)
      same.rc = (share(km5[[i]], km5.rc[[j]]) >= min.share) && (share(km3[[i]], km3.rc[[j]]) >= min.share)
      if(same.dir || same.rc){
        same = T
        break
      }
    }
    if(!same) keep = c(keep, i)
    if(length(keep) >= n.max) break
  }

  return(keep)
}


#' TSD of Every Copy
#'
#' This function finds the TSD of the known length in every copy. The two halves
#' may differ by a mismatch or by one indel. The order of the search: at the
#' boundaries of the family exact, then with a mismatch; then the boundaries are
#' shifted by up to `jitter`; an indel is the last resort. A shift into the element
#' may not cut a conserved terminal nucleotide, a shift out of it has to keep the
#' termini of the family (`n.term` nucleotides, one mismatch).
#'
#' @param seqs A named vector of the copies with flanks.
#' @param b5,b3 The first and the last nucleotide of the element, by the family.
#' @param k Length of the TSD.
#' @param n.mism Number of differences between the halves (a mismatch or an indel).
#' @param jitter Maximum shift of a boundary.
#' @param n.term Length of the termini checked at a shift.
#' @param min.cons Share of the copies that makes a terminal position conserved.
#'
#' @return A data frame with `found`, the boundaries `beg` and `end` of the element,
#' the halves `tsd5` and `tsd3`, the number of differences `mism` and their kind
#' `diff`: exact, mismatch or indel.
#'
#' @author Anna A. Igolkina
#' @export
svCopyTSD <- function(seqs, b5, b3, k, n.mism = 1, jitter = 1, n.term = 6, min.cons = 0.8){

  seqs = toupper(seqs)
  n = nchar(seqs)

  # ---- Termini of the family ----
  termMx <- function(pos) sapply(pos, function(o) substr(seqs, o, o))
  mx5 = termMx(lapply(0:(n.term - 1), function(o) b5 + o))
  mx3 = termMx(lapply((n.term - 1):0, function(o) b3 - o))
  if(!is.matrix(mx5)) mx5 = matrix(mx5, nrow = 1)
  if(!is.matrix(mx3)) mx3 = matrix(mx3, nrow = 1)
  termTop <- function(v){
    v = v[v %in% c('A', 'C', 'G', 'T')]
    if(length(v) == 0) return(c(nt = '', share = 0))
    t = table(v)
    c(nt = names(which.max(t)), share = max(t) / length(v))
  }
  top5 = apply(mx5, 2, termTop)
  top3 = apply(mx3, 2, termTop)
  term5 = top5['nt', ]
  term3 = top3['nt', ]
  # conserved positions: from the first nucleotide at 5', from the last one at 3'
  cons5 = as.numeric(top5['share', ]) >= min.cons
  cons3 = rev(as.numeric(top3['share', ]) >= min.cons)
  back3 = rev(term3)
  nDiff <- function(x, ref) if(nchar(x) != n.term) Inf else sum(strsplit(x, '')[[1]] != ref)

  # ---- Shifts and halves of the TSD ----
  jit = expand.grid(j5 = -jitter:jitter, j3 = -jitter:jitter)
  jit$dist = abs(jit$j5) + abs(jit$j3)
  # halves of equal length, or one of them a nucleotide longer
  len = data.frame(k5 = k, k3 = k)
  if(n.mism > 0) len = rbind(len, data.frame(k5 = c(k - 1, k + 1, k, k), k3 = c(k, k, k - 1, k + 1)))
  len = len[(len$k5 > 0) & (len$k3 > 0), ]

  shiftOk <- function(s, b5.i, b3.i, e5, e3, j5, j3){
    # into the element: a conserved nucleotide is not cut
    if(j5 > 0){
      cut = strsplit(substr(s, b5.i, b5.i + j5 - 1), '')[[1]]
      if(any(cons5[1:j5] & (cut == term5[1:j5]))) return(F)
    }
    if(j3 < 0){
      cut = rev(strsplit(substr(s, b3.i + j3 + 1, b3.i), '')[[1]])
      if(any(cons3[1:(-j3)] & (cut == back3[1:(-j3)]))) return(F)
    }
    # out of the element: the termini are still those of the family
    if((j5 < 0) && (nDiff(substr(s, e5, e5 + n.term - 1), term5) > 1)) return(F)
    if((j3 > 0) && (nDiff(substr(s, e3 - n.term + 1, e3), term3) > 1)) return(F)
    return(T)
  }

  res = data.frame(sv = names(seqs), found = F, beg = b5, end = b3, tsd5 = '', tsd3 = '',
                   mism = NA, diff = '', stringsAsFactors = F)

  # equal halves at every shift, the closest shift first; then the indels
  steps = rbind(data.frame(dist = sort(unique(jit$dist)), indel = F),
                data.frame(dist = sort(unique(jit$dist)), indel = T))
  if(n.mism == 0) steps = steps[!steps$indel, ]

  for(i in seq_along(seqs)){
    best = NULL
    for(st in 1:nrow(steps)){
      dist = steps$dist[st]
      for(r in which(jit$dist == dist)){
        e5 = b5[i] + jit$j5[r]
        e3 = b3[i] + jit$j3[r]
        if(e3 < e5) next
        if((dist > 0) && !shiftOk(seqs[i], b5[i], b3[i], e5, e3, jit$j5[r], jit$j3[r])) next
        for(q in which((len$k5 != len$k3) == steps$indel[st])){
          k5 = len$k5[q]
          k3 = len$k3[q]
          if((e5 - k5 < 1) || (e3 + k3 > n[i])) next
          l = substr(seqs[i], e5 - k5, e5 - 1)
          r3 = substr(seqs[i], e3 + 1, e3 + k3)
          if(grepl('[^ACGT]', paste0(l, r3))) next
          if(k5 == k3){
            m = sum(strsplit(l, '')[[1]] != strsplit(r3, '')[[1]])
            diff = if(m == 0) 'exact' else 'mismatch'
          } else {
            # halves of different length: one indel and nothing else
            m = if(adist(l, r3)[1, 1] == 1) 1 else Inf
            diff = 'indel'
          }
          if(m > n.mism) next
          rank = match(diff, c('exact', 'mismatch', 'indel'))
          if(is.null(best) || (rank < best$rank))
            best = list(e5 = e5, e3 = e3, l = l, r = r3, m = m, diff = diff, rank = rank)
        }
      }
      # the closest shift with a TSD wins
      if(!is.null(best)) break
    }
    if(is.null(best)) next
    res$found[i] = T
    res$beg[i] = best$e5
    res$end[i] = best$e3
    res$tsd5[i] = best$l
    res$tsd3[i] = best$r
    res$mism[i] = best$m
    res$diff[i] = best$diff
  }

  return(res)
}


# ***********************************************************************
# ---- Alignment of a family in a project ----

#' Build the Alignment of an SV Family
#'
#' This function orients the members of a family by its graph (or by k-mers, if there
#' is no graph) and aligns the representatives by MAFFT, as sv_08 does.
#' Without two members nested into each other mutually the graph can not orient
#' the family: then the k-mers are used, if `use.kmer = T`, and nothing is aligned otherwise.
#'
#' @param seqs A named vector of sequences of the members.
#' @param nestedness The nestedness table of the family, see sv_03b; NULL if there is no graph.
#' @param n.repr Maximum number of the representatives (default is 20).
#' @param all Whether to align all members, not the representatives (default is FALSE).
#' @param use.kmer Whether to orient by k-mers a family without mutual members (default is FALSE).
#' @param path.work Directory for the temporary files of MAFFT.
#' @param mafft.args Arguments of MAFFT.
#'
#' @return A list with the alignment `mx` (NULL if nothing is aligned), the way
#' of orientation `ori.by` ('graph' or 'kmer'), the number of mutual members `n.mutual`
#' and the strand of every aligned member `strand`.
#'
#' @author Anna A. Igolkina
#' @export
buildFamilyAln <- function(seqs, nestedness = NULL, n.repr = 20, all = F, use.kmer = F,
                           path.work = tempdir(), mafft.args = '--op 5 --ep 0.2 --quiet'){

  sv = names(seqs)
  mutual = NULL
  n.mutual = NA

  if(!is.null(nestedness)){
    i.both = nestedness$in.graph & nestedness$in.graph.rev
    sv.both = unique(c(nestedness$name.query[i.both], nestedness$name.target[i.both]))
    mutual = setNames(sv %in% sv.both, sv)
    n.mutual = sum(mutual)
    if(n.mutual < 2){
      if(!use.kmer) return(list(mx = NULL, ori.by = 'graph', n.mutual = n.mutual, strand = NULL))
      mutual = NULL
    }
  }

  if(!is.null(mutual)){
    seqs.ori = getComponentSequences(sv, seqs, nestedness = nestedness)
    ori.by = 'graph'
  } else {
    seqs.ori = svFamilyOrient(seqs)$seqs
    ori.by = 'kmer'
  }

  if(all){
    idx = seq_along(seqs.ori)
  } else {
    idx = svFamilyRepr(nchar(seqs.ori), n.repr = n.repr,
                       mutual = if(is.null(mutual)) NULL else mutual[names(seqs.ori)])
  }
  if(length(idx) < 2) stop('less than two members to align')
  idx = idx[order(nchar(seqs.ori[idx]), decreasing = T)]

  mx = svAlnMafft(seqs.ori[idx], path.work = path.work, args = mafft.args)
  strand = ifelse(toupper(seqs.ori[idx]) == toupper(seqs[names(seqs.ori)[idx]]), '+', '-')

  return(list(mx = mx, ori.by = ori.by, n.mutual = n.mutual, strand = strand))
}


#' Consensus of an SV Family
#'
#' This function builds the consensus of a family from the alignment of its members,
#' as sv_08 does. The parts of the members, which differ from the majority, are masked
#' and do not vote: e.g., a foreign element at the end of a composite SV, or the second
#' unit of a dimer. The alignment is trimmed to the columns where the members agree.
#' In a small family every end is extended on its own up to the boundary with a lower coverage.
#'
#' @param mx A character matrix of the alignment, see \code{\link{buildFamilyAln}}.
#' @param n.mem Number of members of the family; it can be larger than the number of rows
#' of `mx`, when only the representatives are aligned (default is the number of rows).
#' @param mask Whether to mask the diverged parts of the members (default is TRUE).
#' @param mask.wnd,mask.id,mask.vote,mask.seg Parameters of \code{\link{svAlnMaskDiverged}}:
#' `wnd`, `min.id`, `min.vote` and `min.seg`.
#' @param trim.cov,trim.wnd,trim.agree,use.gap Parameters of \code{\link{svAlnTrim}}:
#' `min.cov`, `wnd`, `min.agree` and `use.gap`.
#' @param ends.mem.min,ends.mem.max Range of the number of members of a family with softer ends.
#' @param ends.cov Minimum coverage of a column at softer ends.
#' @param ends.good Minimum share of good columns in the extended part of an end.
#' @param min.len Minimum length of the consensus.
#'
#' @return A list with the consensus `seq`, the share of masked nucleotides `masked`,
#' and the boundaries of the trimmed alignment `beg` and `end` (NA if it is not trimmed).
#'
#' @author Anna A. Igolkina
#' @export
getFamilyCons <- function(mx, n.mem = nrow(mx), mask = T,
                          mask.wnd = 30, mask.id = 0.85, mask.vote = 3, mask.seg = 100,
                          trim.cov = 3, trim.wnd = 5, trim.agree = 0.7, use.gap = T,
                          ends.mem.min = 3, ends.mem.max = 4, ends.cov = 2, ends.good = 0.85,
                          min.len = 40){

  # ---- Diverged parts ----
  mx.init = mx
  masked = 0
  if(mask){
    mx = svAlnMaskDiverged(mx, wnd = mask.wnd, min.id = mask.id,
                           min.vote = mask.vote, min.seg = mask.seg)
    masked = round(1 - sum((mx != '-') & (mx != 'N')) / sum(mx.init != '-'), 3)
  }

  # ---- Trimming ----
  tr = svAlnTrim(mx, min.cov = trim.cov, wnd = trim.wnd,
                 min.agree = trim.agree, use.gap = use.gap)

  # Small family: every end is extended on its own up to the boundary with a lower coverage
  if(!is.null(tr$mx) && (n.mem >= ends.mem.min) && (n.mem <= ends.mem.max) && (nrow(mx) >= 3)){
    t2 = svAlnTrim(mx, min.cov = ends.cov, wnd = trim.wnd,
                   min.agree = trim.agree, use.gap = use.gap)
    if(!is.null(t2$mx)){
      good = (svAlnCover(mx) >= ends.cov) &
             (svAlnAgree(mx, use.gap = use.gap) >= trim.agree)
      beg = tr$beg
      end = tr$end
      if((t2$beg < beg) && (mean(good[t2$beg:(beg - 1)]) >= ends.good)) beg = t2$beg
      if((t2$end > end) && (mean(good[(end + 1):t2$end]) >= ends.good)) end = t2$end
      tr$beg = beg
      tr$end = end
      tr$mx = mx[, beg:end, drop = F]
    }
  }

  # ---- Consensus ----
  s.cons = if(is.null(tr$mx)) svAlnCons(mx)$seq else svAlnCons(tr$mx)$seq
  if(nchar(s.cons) < min.len) s.cons = svAlnCons(mx)$seq
  if(nchar(s.cons) < min.len) stop('the consensus is too short')

  beg = if(is.null(tr$mx)) NA else tr$beg
  end = if(is.null(tr$mx)) NA else tr$end

  return(list(seq = s.cons, masked = masked, beg = beg, end = end))
}


#' Alignment of an SV Family
#'
#' This function returns the alignment of the family, stored by sv_08. If it is absent
#' or older than the families, it is built in the same way and stored for sv_08.
#' By default only the representatives are aligned (up to 20).
#'
#' @param path.project Path to the project.
#' @param fam ID of the family.
#' @param aln.type Type of the alignment, as -aln_type of features (default is 'pan').
#' @param sim.cov Similarity and coverage of the families (default is '85_85').
#' @param all Whether to align all members of the family (default is FALSE).
#'
#' @return A character matrix of the alignment, rows are named by the SVs.
#'
#' @author Anna A. Igolkina
#' @export
getFamilyAln <- function(path.project, fam, aln.type = 'pan', sim.cov = '85_85', all = F){

  paths = getSvPaths(path.project, aln.type)
  file.fam = file.path(paths$sv, paste0('sv_families_', sim.cov, '.txt'))
  if(!file.exists(file.fam)) stop(paste('No families:', file.fam))

  fam.tab = read.table(file.fam, sep = '\t', header = F, quote = '', comment.char = '',
                       colClasses = 'character')
  sv = fam.tab[fam.tab[,2] == as.character(fam), 1]
  if(length(sv) == 0) stop(paste('No family', fam, 'in', file.fam))

  # The same place as sv_08 uses; the alignment of all members is kept apart,
  # so that sv_08 does not take it for the representatives
  path.aln = file.path(paths$inter, 'aln')
  file.aln = file.path(path.aln, paste0('fam_', fam, if(all) '_all' else '', '.rds'))

  # Saved alignments are valid only if they are newer than the families
  if(file.exists(file.aln) && (file.mtime(file.aln) > file.mtime(file.fam))){
    mx = readRDS(file.aln)$mx
  } else {
    file.seqs = file.path(paths$sv, 'seq_sv_large.fasta')
    if(!file.exists(file.seqs)) stop(paste('No SVs:', file.seqs))
    seqs = readFasta(file.seqs)
    seqs = seqs[sv[sv %in% names(seqs)]]

    g = readFamilyGraph(file.path(paths$sv, paste0('graphs_', sim.cov)), fam)

    st = buildFamilyAln(seqs, nestedness = g, all = all, use.kmer = T)
    dir.create(path.aln, showWarnings = F, recursive = T)
    saveRDS(st, file.aln)
    mx = st$mx
  }

  n.out = length(sv) - nrow(mx)
  if(n.out > 0){
    if(all){
      warning(paste0(n.out, ' of ', length(sv), ' members of the family ', fam, ' are not aligned'))
    } else {
      warning(paste0('Only ', nrow(mx), ' of ', length(sv), ' members of the family ', fam,
                     ' are aligned; use all = T to align all of them'))
    }
  }

  return(mx)
}
