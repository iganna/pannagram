# Exact boundaries of the consensus sequences of SV families by their copies in the genome.
# Copies are found by simsearch, taken with flanks (one per locus) and aligned; the element is
# the block where the copies agree. The boundaries are refined by TSD, the elements are cut out
# between the TSD of every copy, aligned again, and the consensus is taken.

suppressMessages({
  library(optparse)
  library(pannagram)
  library(parallel)
  library(data.table)
})

# ***********************************************************************
# ---- Command line arguments ----

args = commandArgs(trailingOnly = TRUE)

option_list = list(
  make_option("--path.sv",       type = "character", default = NULL, help = "Path to sv dir, with the results of sv_08"),
  make_option("--path.out",      type = "character", default = NULL, help = "Path for the results, default: sv dir"),
  make_option("--path.cons",     type = "character", default = NULL, help = "Path for the stored results, default: <path.out>/.cons/"),
  make_option("--aln.type",      type = "character", default = "pan", help = "Type of the alignment, a suffix of the results if it is not pan"),
  make_option("--target",        type = "character", default = "pan", help = "Where to search the copies: pan (consensus of the pangenome) or genomes"),
  make_option("--path.seq",      type = "character", default = NULL, help = "Path to the consensus of the pangenome seq_cons_*.fasta, for --target pan"),
  make_option("--seq.suff",      type = "character", default = "",   help = "Suffix of the seq_cons files"),
  make_option("--path.genomes",  type = "character", default = NULL, help = "Path to the fasta files of the genomes, for --target genomes"),
  make_option("--similarity",    type = "integer",   default = 85,   help = "Similarity of the families"),
  make_option("--coverage",      type = "integer",   default = 85,   help = "Coverage of the families"),
  make_option("--cores",         type = "integer",   default = 1,    help = "Number of cores"),
  make_option("--sim.copy",      type = "integer",   default = 85,   help = "Minimum similarity of a copy to the consensus"),
  make_option("--cov.copy",      type = "integer",   default = 90,   help = "Minimum coverage of the consensus by a copy"),
  make_option("--max.len",       type = "double",    default = NA,   help = "Maximum length of a copy relative to the consensus, default: 100 / coverage"),
  make_option("--sv.ov",         type = "double",    default = 0.8,  help = "Mutual overlap of a copy and an SV, which pins the place of the SV to its family"),
  make_option("--sv.nest",       type = "double",    default = 1.5,  help = "Minimum length of a copy of another family, relative to the SV, which keeps the SV nested into it"),
  make_option("--min.copies",    type = "integer",   default = 5,    help = "Minimum number of copies, one per locus"),
  make_option("--n.copies",      type = "integer",   default = 20,   help = "Maximum number of copies to align"),
  make_option("--n.cand",        type = "integer",   default = 100,  help = "Maximum number of candidate copies"),
  make_option("--locus.share",   type = "double",    default = 0.5,  help = "Share of k-mers of the flanks shared by copies of one locus"),
  make_option("--flank",         type = "integer",   default = 50,   help = "Initial length of the flanks"),
  make_option("--flank.step",    type = "integer",   default = 50,   help = "Extension of an open end of the element"),
  make_option("--flank.max",     type = "integer",   default = 500,  help = "Maximum length of the flanks"),
  make_option("--bnd.cov",       type = "integer",   default = 3,    help = "Minimum coverage of a column inside the element"),
  make_option("--bnd.cov.frac",  type = "double",    default = 0.5,  help = "Minimum coverage of a column inside the element, share of the copies"),
  make_option("--bnd.agree",     type = "double",    default = 0.75, help = "Minimum share of the dominant nucleotide inside the element"),
  make_option("--bnd.wnd",       type = "integer",   default = 10,   help = "Window at the boundary"),
  make_option("--bnd.good",      type = "integer",   default = 8,    help = "Minimum number of good columns in the window"),
  make_option("--tsd",           type = "logical",   default = T,    help = "Refine the boundaries by TSD"),
  make_option("--tsd.min",       type = "integer",   default = 2,    help = "Minimum length of TSD"),
  make_option("--tsd.max",       type = "integer",   default = 20,   help = "Maximum length of TSD"),
  make_option("--tsd.same",      type = "integer",   default = 4,    help = "Maximum length of TSD, the same in all the copies (TA, TWA, TTAA)"),
  make_option("--tsd.shift",     type = "integer",   default = 6,    help = "Maximum shift of a boundary of the family to TSD"),
  make_option("--tsd.jitter",    type = "integer",   default = 1,    help = "Maximum shift of a boundary of one copy to its TSD"),
  make_option("--tsd.mism",      type = "integer",   default = 4,    help = "Minimum length of TSD with one mismatch"),
  make_option("--tsd.cons",      type = "double",    default = 0.8,  help = "Share of the copies with one motif that makes TSD conserved"),
  make_option("--q.wnd",         type = "integer",   default = 20,   help = "Window for the sharpness of the boundaries"),
  make_option("--q.ident",       type = "double",    default = 0.8,  help = "Minimum median identity of the copies"),
  make_option("--q.contrast",    type = "double",    default = 0.3,  help = "Minimum drop of the agreement at a boundary"),
  make_option("--min.out",       type = "integer",   default = 20,   help = "Minimum flank outside of the element, otherwise the end is open"),
  make_option("--mafft.args",    type = "character", default = "--op 5 --ep 0.2 --quiet", help = "Arguments of MAFFT"),
  make_option("--mafft.el.args", type = "character", default = "--auto --quiet", help = "Arguments of MAFFT for the elements between TSD"),
  make_option("--force",         type = "logical",   default = F,    help = "Do not use the stored results"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level", type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list = option_list)
opt = parse_args(opt_parser, args = args)

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# A copy is longer than the consensus not more than the coverage of the families allows
if(is.na(opt$max.len)) opt$max.len = 100 / opt$coverage

# ***********************************************************************
# ---- Paths and files ----

path.sv = opt$path.sv
if(is.null(path.sv)) stop('Path to the SV dir is not provided')
if(!dir.exists(path.sv)) stop(paste0('No SV dir! ', path.sv))
path.sv = paste0(sub('/$', '', path.sv), '/')

path.out = ifelse(!is.null(opt$path.out), paste0(sub('/$', '', opt$path.out), '/'), path.sv)
path.cons = ifelse(!is.null(opt$path.cons), paste0(sub('/$', '', opt$path.cons), '/'), paste0(path.out, '.cons/'))
path.ext = paste0(path.cons, 'ext/')
path.sim = paste0(path.ext, 'simsearch_', opt$target, '/')
path.aln = paste0(path.ext, 'aln_', opt$target, '/')

# simsearch does not repeat the search, so the old results are removed
if(opt$force) unlink(path.sim, recursive = T)
for(p in c(path.out, path.ext, path.sim, path.aln)) dir.create(p, showWarnings = F, recursive = T)

if(opt$flank.max < opt$flank) stop('--flank.max should not be less than --flank')

suff = paste0(opt$similarity, '_', opt$coverage)
file.cons = paste0(path.cons, 'sv_families_cons_', suff, '.fasta')
# features of the previous version leaves the results of sv_08 in the sv dir
if(!file.exists(file.cons)) file.cons = paste0(path.sv, 'sv_families_cons_', suff, '.fasta')
if(!file.exists(file.cons)){
  pokazAttention('No consensus sequences of the families:', file.cons, file=file.log.main)
  quit(save = "no")
}

if(opt$target == 'pan'){
  if(is.null(opt$path.seq) || !dir.exists(opt$path.seq)) stop(paste0('No consensus of the pangenome! ', opt$path.seq))
  files.seq = list.files(opt$path.seq, pattern = paste0('^seq_cons_[0-9]+_[0-9]+', opt$seq.suff, '\\.fasta$'),
                         full.names = T)
} else if(opt$target == 'genomes'){
  if(is.null(opt$path.genomes) || !dir.exists(opt$path.genomes)) stop(paste0('No genomes! ', opt$path.genomes))
  files.seq = list.files(opt$path.genomes, pattern = '\\.(fasta|fa|fna|fas)$', full.names = T)
} else {
  stop(paste0('Wrong target: ', opt$target, ', should be pan or genomes'))
}
if(length(files.seq) == 0) stop('No sequences to search in')
pokaz('Number of files to search in:', length(files.seq), ', target:', opt$target, file=file.log.main, echo=echo.main)

# ***********************************************************************
# ---- Copies ----

cons.old = readFasta(file.cons)
fam.ids = sub('^fam_', '', sub('\\|.*', '', names(cons.old)))
names(cons.old) = fam.ids
pokaz('Number of consensus sequences:', length(cons.old), file=file.log.main, echo=echo.main)

file.query = paste0(path.ext, 'query.fasta')
writeFasta(setNames(cons.old, paste0('fam_', fam.ids)), file.query)

suff.sim = paste0(opt$sim.copy, '_', opt$cov.copy)
# Messages of simsearch go to the screen or to the log file
s.out = if(echo.main || is.null(file.log.main)) '' else paste('>>', shQuote(file.log.main), '2>&1')

copies = NULL
for(f in files.seq){
  pref = sub('\\..*', '', basename(f))
  file.tab = paste0(path.sim, pref, '_', suff.sim, '.table')
  # Always called: simsearch itself reuses its results only for the same query and genome,
  # and removes the results of another query
  status = system(paste('simsearch -in_seq', shQuote(file.query), '-on_genome', shQuote(f),
                        '-out', shQuote(path.sim), '-sim', opt$sim.copy, '-cov', opt$cov.copy,
                        '-cores', opt$cores, s.out))
  if(status != 0) stop(paste0('simsearch has failed on ', f))
  if(!file.exists(file.tab)) next   # no copies in this file
  x = read.table(file.tab, sep = '\t', header = T, stringsAsFactors = F)
  x$file = f
  x$pref = pref
  copies = rbind(copies, x)
}
# no copies at all: the families keep their consensus (status no_copies)
if(is.null(copies)) copies = data.frame(sequence = character(0), beg.genome = numeric(0), end.genome = numeric(0),
                                        strand = character(0), genome.chr = character(0), similarity = numeric(0),
                                        coverage = numeric(0), len.seq = numeric(0), file = character(0),
                                        pref = character(0), stringsAsFactors = F)
copies$family = sub('^fam_', '', copies$sequence)
pokaz('Number of copies:', nrow(copies), file=file.log.main, echo=echo.main)

# A copy should not be much longer than the consensus: otherwise a short family takes
# the copies of a longer element, which contains it, and its consensus grows to that element
len.copy = copies$end.genome - copies$beg.genome + 1
copies = copies[len.copy <= opt$max.len * copies$len.seq,]

# ---- One family per place in the genome ----
# The places of the SVs go to their own families first: the families are built by the graph
# of the SVs, which is more reliable than the search by the consensus
suff.out = paste0(suff, '_', opt$target)
file.cross = paste0(path.cons, 'sv_families_sv_cross_', suff.out, '.txt')
if(nrow(copies) > 0) copies = copies[order(-(copies$end.genome - copies$beg.genome), -copies$coverage, -copies$similarity),]
pin = integer(0)
keep.sv = seq_len(nrow(copies))
file.fam = paste0(path.sv, 'sv_families_', suff, '.txt')
file.sv.pos = paste0(path.sv, 'sv_pangen_pos.rds')
if(nrow(copies) == 0){
  # nothing to pin
} else if(opt$target != 'pan'){
  pokaz('Places of the SVs are not pinned: the SVs are in the coordinates of the pangenome, target:', opt$target,
        file=file.log.main, echo=echo.main)
} else if(!file.exists(file.fam) || !file.exists(file.sv.pos)){
  pokazAttention('Places of the SVs are not pinned, no file:', ifelse(file.exists(file.fam), file.sv.pos, file.fam),
                 file=file.log.main)
} else {
  sv.fam = read.table(file.fam, sep = '\t', header = F, stringsAsFactors = F, col.names = c('sv', 'family'))
  sv.fam$family = as.character(sv.fam$family)
  sv.pos = readRDS(file.sv.pos)
  sv.fam = sv.fam[sv.fam$sv %in% rownames(sv.pos),]
  # beg and end of an SV are its flanking positions
  sv.fam$beg = sv.pos[sv.fam$sv, 'beg'] + 1
  sv.fam$end = sv.pos[sv.fam$sv, 'end'] - 1
  sv.fam$chr = sub('_.*', '', sub('^SVgr_', '', sv.fam$sv))
  # copies: the chromosome of the file seq_cons_<chr>_<chr>
  chr.copy = sub('_.*', '', sub('^seq_cons_', '', copies$pref))
  pokaz('Number of SVs in the families:', nrow(sv.fam), file=file.log.main, echo=echo.main)

  pl = svCopiesPinSv(chr.copy, copies$beg.genome, copies$end.genome, copies$family,
                     sv.fam$chr, sv.fam$beg, sv.fam$end, sv.fam$family,
                     sv.ov = opt$sv.ov, nest.len = opt$sv.nest)
  pin = pl$pin
  keep.sv = pl$keep
  pokaz('Copies pinned to the families by their SVs:', length(pin), file=file.log.main, echo=echo.main)
  pokaz('Copies of other families at the places of the SVs, removed:', pl$n.other, file=file.log.main, echo=echo.main)
  pokaz('Copies of the same families at the places of the SVs, removed:', pl$n.dup, file=file.log.main, echo=echo.main)
  pokaz('Copies of other families with SVs nested into them, kept:', pl$n.nested, file=file.log.main, echo=echo.main)

  # Quality: SVs of a family found as copies of another family, i.e. the consensus of
  # the other family is chimeric, or the two families are one
  # n.pinned: the SV is also found by its own family, the copy of the other family is removed
  h = pl$hits
  h$sv = sv.fam$sv[h$sv]
  cross = data.frame(fam.sv = character(0), fam.copy = character(0), n.sv = integer(0),
                     n.pinned = integer(0), n.sv.fam = integer(0))
  if(nrow(h) > 0){
    cross = aggregate(cbind(n.sv = 1, n.pinned = h$pinned) ~ fam.sv + fam.copy, data = h, FUN = sum)
    cross$n.sv.fam = as.integer(table(sv.fam$family)[cross$fam.sv])
    cross = cross[order(-cross$n.sv, cross$fam.sv),]
  }
  write.table(cross, file.cross, sep = '\t', quote = F, row.names = F)
  pokaz('SVs found as copies of other families:', length(unique(h$sv)), 'in', length(unique(h$fam.sv)), 'families,',
        nrow(cross), 'pairs of families:', file.cross, file=file.log.main, echo=echo.main)
  if(nrow(cross) > 0){
    pokaz('Top pairs: (family of the SV, family of the copy) number of SVs', file=file.log.main, echo=echo.main)
    x = head(cross, 10)
    pokaz(paste0('(', x$fam.sv, ', ', x$fam.copy, ') ', x$n.sv, collapse = '; '), file=file.log.main, echo=echo.main)
  }
}

# Other places: the longest copy takes the place,
# a short family does not get the copies nested into the copies of a longer one
if(nrow(copies) > 0){
  loc = paste(copies$file, copies$genome.chr)
  i.rest = setdiff(keep.sv, pin)
  keep = unlist(lapply(split(i.rest, loc[i.rest]), function(i){
    i[svCopiesOverlap(loc[i], copies$beg.genome[i], copies$end.genome[i])]
  }))
  pokaz('Copies at the places of longer copies, removed:', length(i.rest) - length(keep),
        file=file.log.main, echo=echo.main)
  copies = copies[sort(c(pin, keep)),]
}
copies = copies[order(copies$family, -copies$coverage, -copies$similarity),]
n.full = table(factor(copies$family, levels = fam.ids))

copies = copies[ave(seq_len(nrow(copies)), copies$family, FUN = seq_along) <= opt$n.cand,]
# paste0() on zero-length vectors gives one string, not zero
copies$name = character(nrow(copies))
if(nrow(copies) > 0){
  copies$name = paste0(copies$genome.chr, ':', copies$beg.genome, '-', copies$end.genome, ':', copies$strand)
  if(opt$target == 'genomes') copies$name = paste0(copies$pref, ':', copies$name)
}
pokaz('Number of candidate copies:', nrow(copies), file=file.log.main, echo=echo.main)
if(nrow(copies) == 0) pokazAttention('No copies left after the filters, the families keep their consensus',
                                     file=file.log.main)

# ---- Copies with flanks ----
pokaz('Cut the copies with the flanks of', opt$flank.max, 'bp...', file=file.log.main, echo=echo.main)
seq.copy = character(nrow(copies))
copies$len5 = rep(0, nrow(copies))
copies$len3 = rep(0, nrow(copies))
for(f in unique(copies$file)){
  s.chr = readFasta(f)
  names(s.chr) = sub(' .*', '', names(s.chr))
  # Lengths once per file, not once per copy. nchar() with its default
  # type = 'chars' has to SCAN a string whose encoding is unknown, and a pangenome
  # consensus chromosome is 67 Mb: 117 ms per call, against 0.1 ms for the substr
  # it guards. Called inside the loop it made this step 136 min of single-threaded
  # work for 70 435 copies, with 47 of 48 cores idle; hoisted out it is one scan
  # per chromosome.
  len.chr = nchar(s.chr, type = 'bytes')
  idx = which(copies$file == f)
  for(i in idx){
    s = s.chr[[copies$genome.chr[i]]]
    b = max(1, copies$beg.genome[i] - opt$flank.max)
    e = min(len.chr[[copies$genome.chr[i]]], copies$end.genome[i] + opt$flank.max)
    x = substr(s, b, e)
    if(copies$strand[i] == '-'){
      seq.copy[i] = revCompl(x)
      copies$len5[i] = e - copies$end.genome[i]
      copies$len3[i] = copies$beg.genome[i] - b
    } else {
      seq.copy[i] = x
      copies$len5[i] = copies$beg.genome[i] - b
      copies$len3[i] = e - copies$end.genome[i]
    }
  }
  rm(s.chr)
}
seq.copy = setNames(toupper(seq.copy), copies$name)
copies.by.fam = split(seq_len(nrow(copies)), copies$family)

# copies with shorter flanks
cutFlanks <- function(i, f5, f3){
  len5 = pmin(copies$len5[i], f5)
  len3 = pmin(copies$len3[i], f3)
  s = seq.copy[i]
  x = substr(s, copies$len5[i] - len5 + 1, nchar(s) - copies$len3[i] + len3)
  list(seqs = setNames(x, names(s)), len5 = len5, len3 = len3)
}

# ***********************************************************************
# ---- One family ----

tsdTable <- function(f.id, copy.tsd, res){
  if(is.null(copy.tsd) || !('beg.genome' %in% colnames(copy.tsd))) return(NULL)
  data.frame(family = f.id, tsd.len = res$tsd.len,
             copy.tsd[, c('sv', 'chr', 'strand', 'beg.genome', 'end.genome', 'found', 'tsd5', 'tsd3', 'mism', 'diff')],
             stringsAsFactors = F)
}

# Options which change the result of a family (not the number of cores)
opt.key = opt[setdiff(names(opt), c('cores', 'force', 'help'))]

oneFamily <- function(f.id){

  copy.tsd = NULL

  # The stored result is valid for the same consensus, the same candidate copies
  # (positions and sequences with flanks) and the same options only
  idx.cand = copies.by.fam[[f.id]]
  key = list(cons = cons.old[[f.id]], cand = copies[idx.cand,], seqs = seq.copy[idx.cand], opt = opt.key)

  file.res = paste0(path.ext, 'fam_', f.id, '_', opt$target, '.rds')
  if(file.exists(file.res) && !opt$force){
    rf = readRDS(file.res)
    if(!is.null(rf$cons) && identical(rf$key, key)) return(list(res = rf$res, cons = rf$cons, tsd = tsdTable(f.id, rf$copy.tsd, rf$res)))
  }

  s.cons = cons.old[[f.id]]
  res = data.frame(family = f.id, len.old = nchar(s.cons), len.cons = NA,
                   n.full = as.integer(n.full[[f.id]]), n.cand = 0, n.aln = 0,
                   open5 = NA, open3 = NA, flank5 = NA, flank3 = NA, n.iter = NA, status = '', stringsAsFactors = F)
  cons = NULL

  idx = copies.by.fam[[f.id]]
  if(length(idx) == 0){
    res$status = 'no_copies'
    return(list(res = res, cons = NULL, tsd = NULL))
  }

  tryCatch({
    res$n.cand = length(idx)
    if(length(idx) < opt$min.copies) stop('few full-length copies')

    # ---- One copy per locus ----
    # the same place found twice (e.g., on both strands), then copies with the same flanks
    keep = svCopiesOverlap(paste(copies$file[idx], copies$genome.chr[idx]),
                           copies$beg.genome[idx], copies$end.genome[idx])
    idx = idx[keep]
    cp = cutFlanks(idx, opt$flank, opt$flank)
    keep = svCopiesUnique(cp$seqs, cp$len5, cp$len3,
                          min.share = opt$locus.share, n.max = opt$n.copies)
    idx = idx[keep]
    if(length(idx) < opt$min.copies) stop('few loci with full-length copies')
    res$n.aln = length(idx)

    # ---- Alignment of the copies with flanks ----
    # An end conserved up to the edge of the flank is open: its flank is extended and the copies
    # are aligned again. The whole alignment is stored (positions in the copies are read from it),
    # columns with only one copy are removed
    f5 = opt$flank
    f3 = opt$flank
    n.iter = 0
    files.iter = character()
    repeat {
      n.iter = n.iter + 1
      cp = cutFlanks(idx, f5, f3)
      file.aln = paste0(path.aln, 'fam_', f.id, '_', f5, '_', f3, '.rds')
      files.iter = c(files.iter, file.aln)
      mx.full = if(file.exists(file.aln) && !opt$force) readRDS(file.aln) else NULL
      # the stored alignment is valid for the same sequences (in the same order) and MAFFT arguments only
      if(is.list(mx.full) && !(identical(mx.full$seqs, cp$seqs) && identical(mx.full$args, opt$mafft.args))) mx.full = NULL
      if(!is.list(mx.full)){
        mx.full = list(mx = svAlnMafft(cp$seqs, path.work = tempdir(), args = opt$mafft.args),
                       seqs = cp$seqs, args = opt$mafft.args)
        saveRDS(mx.full, file.aln)
      }
      mx.full = mx.full$mx
      col.keep = colSums(mx.full != '-') > 1
      mx = mx.full[, col.keep, drop = F]

      bn = svAlnBounds(mx, min.cov = opt$bnd.cov, min.cov.frac = opt$bnd.cov.frac, min.agree = opt$bnd.agree,
                       wnd = opt$bnd.wnd, wnd.good = opt$bnd.good)
      if(is.null(bn)) stop('no block of agreement')

      # an end is open if the block of agreement reaches the end of the flanks
      cov.ok = (bn$cov >= bn$min.cov)
      res$open5 = sum(cov.ok[seq_len(bn$beg - 1)]) < opt$min.out
      res$open3 = sum(cov.ok[seq_along(cov.ok) > bn$end]) < opt$min.out

      ext5 = res$open5 && (f5 < opt$flank.max) && any(copies$len5[idx] > f5)
      ext3 = res$open3 && (f3 < opt$flank.max) && any(copies$len3[idx] > f3)
      if(!ext5 && !ext3) break
      if(ext5) f5 = min(f5 + opt$flank.step, opt$flank.max)
      if(ext3) f3 = min(f3 + opt$flank.step, opt$flank.max)
    }
    unlink(setdiff(files.iter, file.aln))
    res$flank5 = f5
    res$flank3 = f3
    res$n.iter = n.iter
    s.cp = setNames(toupper(apply(mx, 1, function(x) nt2seq(x[x != '-']))), rownames(mx))

    # position of a nucleotide of a row in the copy itself
    posInCopy <- function(sv, p){
      unlist(mapply(function(r, q){
        x = mx.full[r, ] != '-'
        pos.kept = cumsum(x)[x & col.keep]
        if(is.na(q) || (q < 1) || (q > length(pos.kept))) NA else pos.kept[q]
      }, match(sv, rownames(mx.full)), p, SIMPLIFY = F))
    }

    # ---- Boundaries and TSD ----
    cons.col = svAlnCons(mx)$cons
    col.nt = which(cons.col != '-')
    beg = bn$beg
    end = bn$end

    # shift of a boundary, in the nucleotides of the consensus
    shiftCol <- function(col, shift){
      i = which.min(abs(col.nt - col))
      col.nt[min(max(i + shift, 1), length(col.nt))]
    }

    res$tsd.len = 0; res$tsd.seq = ''; res$tsd.n = 0; res$tsd.mism = 0; res$tsd.shift5 = 0; res$tsd.shift3 = 0
    copy.tsd = NULL
    if(opt$tsd){
      rb = svAlnRowBounds(mx, beg, end)
      tsd = svFindTSD(s.cp, rb$beg, rb$end, k.min = opt$tsd.min, k.max = opt$tsd.max,
                      max.shift = opt$tsd.shift, k.mism = opt$tsd.mism, k.same = opt$tsd.same)
      if(!is.null(tsd)){
        res$tsd.len = tsd$k; res$tsd.seq = tsd$tsd; res$tsd.mism = tsd$n.mism
        res$tsd.shift5 = tsd$shift5; res$tsd.shift3 = tsd$shift3
        beg = shiftCol(beg, tsd$shift5)
        end = shiftCol(end, tsd$shift3)

        # TSD of every copy
        copy.tsd = svCopyTSD(s.cp, rb$beg + tsd$shift5, rb$end + tsd$shift3, k = tsd$k,
                             n.mism = if(tsd$k >= opt$tsd.mism) 1 else 0, jitter = opt$tsd.jitter)
        res$tsd.n = sum(copy.tsd$found)

        # elements of the copies with TSD in the genome
        i.cp = idx[match(copy.tsd$sv, copies$name[idx])]
        pos5 = posInCopy(copy.tsd$sv, ifelse(copy.tsd$found, copy.tsd$beg, NA))
        pos3 = posInCopy(copy.tsd$sv, ifelse(copy.tsd$found, copy.tsd$end, NA))
        len5 = cp$len5[match(i.cp, idx)]
        g0 = copies$beg.genome[i.cp] - len5
        g1 = copies$end.genome[i.cp] + len5
        plus = copies$strand[i.cp] == '+'
        copy.tsd$chr = copies$genome.chr[i.cp]
        copy.tsd$strand = copies$strand[i.cp]
        copy.tsd$beg.genome = ifelse(plus, g0 + pos5 - 1, g1 - pos3 + 1)
        copy.tsd$end.genome = ifelse(plus, g0 + pos3 - 1, g1 - pos5 + 1)
      }
    }

    # ---- Consensus ----
    # With TSD: elements of the copies with TSD are cut out and aligned again.
    # Without TSD: the consensus of the alignment with flanks.
    if(!is.null(copy.tsd)){
      ct = copy.tsd[copy.tsd$found,]
      el = setNames(substr(s.cp[ct$sv], ct$beg, ct$end), ct$sv)
      el = el[nchar(el) > 0]
      if(length(el) < 2) stop('less than two elements cut out by TSD')
      mx.el = svAlnMafft(el, path.work = tempdir(), args = opt$mafft.el.args)
      mx.el = mx.el[, colSums(mx.el != '-') > 1, drop = F]
      # a column votes only if it lies inside at least half of the elements:
      # terminal gaps do not vote, so a few long copies would otherwise add their overhang
      n.span = colSums(svAlnSpan(mx.el))
      mx.el = mx.el[, n.span >= max(opt$bnd.cov, opt$bnd.cov.frac * nrow(mx.el)), drop = F]
      cons.el = svAlnCons(mx.el)
      s.new = cons.el$seq
      mx.id = rbind(cons = cons.el$cons, mx.el)
    } else {
      mx.el = NULL
      s.new = nt2seq(cons.col[beg:end][cons.col[beg:end] != '-'])
      mx.id = rbind(cons = cons.col[beg:end], mx[, beg:end, drop = F])
    }
    res$len.cons = nchar(s.new)

    # ---- Quality ----
    id = svAlnIdent(mx.id, 'cons')
    res$ident.med = round(median(id$ident), 3)
    res$ident.q10 = round(unname(quantile(id$ident, 0.1)), 3)
    res$cov.med = round(median(id$cov), 3)

    # Sharpness: agreement inside vs outside, in the nucleotides of the consensus
    w = opt$q.wnd
    meanAgree <- function(i) if(length(i) == 0) NA else round(mean(bn$agree[i]), 3)
    res$agree.in5  = meanAgree(head(col.nt[(col.nt >= beg) & (col.nt <= end)], w))
    res$agree.out5 = meanAgree(tail(col.nt[col.nt < beg], w))
    res$agree.in3  = meanAgree(tail(col.nt[(col.nt >= beg) & (col.nt <= end)], w))
    res$agree.out3 = meanAgree(head(col.nt[col.nt > end], w))

    # change of the consensus
    mx.old = svAlnMafft(c(new = s.new, old = s.cons), path.work = tempdir(), args = opt$mafft.args)
    id.old = svAlnIdent(mx.old, 'new')
    res$old.ident = round(id.old$ident, 3)
    res$old.cov = round(id.old$cov, 3)

    flags = c(if(res$open5) 'open5', if(res$open3) 'open3',
              if(res$ident.med < opt$q.ident) 'low_ident',
              if(is.na(res$agree.out5) || (res$agree.in5 - res$agree.out5 < opt$q.contrast)) 'blurred5',
              if(is.na(res$agree.out3) || (res$agree.in3 - res$agree.out3 < opt$q.contrast)) 'blurred3')
    res$quality = if(length(flags) == 0) 'good' else paste(flags, collapse = ',')
    res$status = 'ok'

    cons = s.new
    saveRDS(list(copies = copies[idx,], mx = mx, bounds = c(beg = beg, end = end),
                 agree = bn$agree, cov = bn$cov, copy.tsd = copy.tsd, mx.el = mx.el,
                 ident = id, res = res, cons = cons, key = key),
            file.res)

  }, error = function(e){
    res$status <<- paste0('error: ', conditionMessage(e))
  })

  list(res = res, cons = cons, tsd = tsdTable(f.id, copy.tsd, res))
}

# ***********************************************************************
# ---- All the families ----

pokaz('Processing', length(fam.ids), 'families on', opt$cores, 'cores...', file=file.log.main, echo=echo.main)
out = mclapply(fam.ids, oneFamily, mc.cores = opt$cores, mc.preschedule = F)

tab = as.data.frame(rbindlist(lapply(out, function(x) x$res), fill = T))
tsd = as.data.frame(rbindlist(lapply(out, function(x) x$tsd), fill = T))

# a family that could not be refined keeps its consensus
cons = cons.old
for(x in out) if(!is.null(x$cons)) cons[[x$res$family]] = x$cons
tab$cons.src = ifelse(tab$status == 'ok', 'ext', 'old')

# ***********************************************************************
# ---- Saving ----

# TSD of the families: the length and, if the TSD is the same in the copies, its motif
colTSD <- function(x) if(x %in% colnames(tab)) ifelse(is.na(tab[[x]]), 0, tab[[x]]) else rep(0, nrow(tab))
tsd.fam = data.frame(family = tab$family, len.cons = unname(nchar(cons[tab$family])), n.copies = tab$n.aln,
                     tsd.len = colTSD('tsd.len'), tsd.n = colTSD('tsd.n'), tsd.conserved = F,
                     tsd.motif = '', tsd.motif.n = 0, stringsAsFactors = F)
if(nrow(tsd) > 0){
  x = tsd[tsd$found,]
  motif = split(toupper(x$tsd5), x$family)
  i = match(names(motif), tsd.fam$family)
  n.top = vapply(motif, function(m) as.numeric(max(table(m))), numeric(1))
  s.top = vapply(motif, function(m) names(which.max(table(m))), character(1))
  same = n.top >= opt$tsd.cons * tsd.fam$tsd.n[i]
  tsd.fam$tsd.motif.n[i] = n.top
  tsd.fam$tsd.conserved[i] = same
  tsd.fam$tsd.motif[i] = ifelse(same, s.top, '')
}

# Intermediate tables stay with the cache; the results are the consensus and TSD of the families
suff.res = paste0(suff, if(opt$aln.type != 'pan') paste0('_', opt$aln.type),
                  if(opt$target != 'pan') paste0('_', opt$target))
file.tab = paste0(path.cons, 'sv_families_cons_ext_', suff.out, '.txt')
file.tsd = paste0(path.cons, 'sv_families_tsd_', suff.out, '.txt')
file.fasta = paste0(path.out, 'sv_families_cons_', suff.res, '.fasta')
file.tsd.fam = paste0(path.out, 'sv_families_tsd_', suff.res, '.txt')

write.table(tab, file.tab, sep = '\t', quote = F, row.names = F)
writeFasta(setNames(cons, paste0('fam_', names(cons), '|', nchar(cons))), file.fasta)
if(nrow(tsd) > 0) write.table(tsd, file.tsd, sep = '\t', quote = F, row.names = F)
write.table(tsd.fam, file.tsd.fam, sep = '\t', quote = F, row.names = F)

pokaz('Table of families:', file.tab, file=file.log.main, echo=echo.main)
pokaz('Consensus sequences:', file.fasta, file=file.log.main, echo=echo.main)
pokaz('TSD of the families:', file.tsd.fam, file=file.log.main, echo=echo.main)
if(nrow(tsd) > 0) pokaz('TSD of the copies:', file.tsd, '-', sum(tsd$found), 'copies in', length(unique(tsd$family)), 'families',
                        file=file.log.main, echo=echo.main)
pokaz('Refined families:', sum(tab$cons.src == 'ext'), 'of', nrow(tab), file=file.log.main, echo=echo.main)

if('quality' %in% colnames(tab)){
  cnt = table(tab$quality[tab$cons.src == 'ext'])
  for(s in names(cnt)) pokaz('Quality', s, ':', cnt[[s]], file=file.log.main, echo=echo.main)
}
n.err = sum(tab$status != 'ok')
if(n.err > 0){
  pokazAttention('Families not refined:', n.err, file=file.log.main)
  if(echo.main) print(head(sort(table(sub('^error: ', '', tab$status[tab$status != 'ok'])), decreasing = T), 5))
}
