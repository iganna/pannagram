# Consensus sequences and SNPs in one pass (INTERVAL format)
# The same output as `-seq` + `-snp` (seq_cons_*.fasta, snps_*_pangen.vcf, snps_*_<acc>.vcf),
# but the sequences are built straight from the intervals and chromosomes:
#   Stage 1, parallel by (combination, accession): the sequence of the accession
#            on the pangenome axis is saved as a raw (1 byte per position) temporary file.
#   Stage 2, parallel by windows of the pangenome: counts of nucleotides, consensus
#            and SNP alleles for all accessions at once.
# seq_*.h5 files are not created.

suppressMessages({
  library(Biostrings)
  library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
})

source(system.file("utils/utils.R", package = "pannagram"))
source(system.file("analys/analys_func.R", package = "pannagram"))
source(system.file("utils/chunk_hdf5.R", package = "pannagram"))
source(system.file("utils/interval_func.R", package = "pannagram")) # interval codec + hdf5 layer

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option("--ref",               type = "character", default = "",           help = "Prefix of the reference file"),
  make_option("--path.chr",          type = "character", default = NULL,         help = "Path to directory with chromosomes"),
  make_option("--path.seq",          type = "character", default = NULL,         help = "Path to seq dir"),
  make_option("--path.snp",          type = "character", default = NULL,         help = "Path to snp dir"),
  make_option("--path.features.msa", type = "character", default = NULL,         help = "Path to msa dir (features)"),
  make_option("--path.tmp",          type = "character", default = NULL,         help = "Path to the folder for temporary raw sequences"),
  make_option("--aln.type",          type = "character", default = aln.type.msa, help = "Type of alignment ('pan', 'ref', 'extra1', etc)"),
  make_option("--acc",               type = "character", default = '',           help = "For which accession to generate the VCF file"),
  make_option("--singer",            type = "character", default = 'F',          help = "Also save the VCF for SINGER (singer_*.vcf)"),
  make_option("--len.win",           type = "integer",   default = 0,            help = "Length of the window in stage 2 (0 - automatic)"),
  make_option("--cores",             type = "integer",   default = 1,            help = "Number of cores to use for parallel processing"),
  make_option("--log.level",         type = "character", default = NULL,         help = "Level of log to be shown on the screen"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Variables ----

num.cores <- opt$cores

f.singer = as.logical(opt$singer)
acc.vcf = opt$acc

nts.raw = charToRaw('ACGT')
gap.raw = charToRaw('-')

# Complement of raw nucleotides (the same as in analys_02_seq_cons.R)
compl.raw = as.raw(0:255)
compl.raw[utf8ToInt('ACGTRYSWKMBDHVN') + 1] = charToRaw('TGCAYRSWMKVHDBN')

# ***********************************************************************
# ---- Paths ----

path.seq <- opt$path.seq
if (!dir.exists(path.seq)) dir.create(path.seq)
if (!dir.exists(path.seq)) stop(paste0('No path.seq dir found!'))

path.snp <- opt$path.snp
if (!dir.exists(path.snp)) dir.create(path.snp)
if (!dir.exists(path.snp)) stop("The output folder was not created")

path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop('features/msa dir does not exist')

path.chr <- opt$path.chr
if(!dir.exists(path.chr)) stop('intermediate/chromosomes dir does not exist')

path.tmp <- opt$path.tmp
if(is.null(path.tmp)) path.tmp = paste0(path.seq, 'tmp_seq_snp/')
if(!dir.exists(path.tmp)) dir.create(path.tmp, recursive = TRUE)
if(!dir.exists(path.tmp)) stop('Temporary folder was not created')

# ***********************************************************************
# ---- Combinations of chromosomes ----

aln.type = opt$aln.type

ref.name <- opt$ref
if(is.null(ref.name) || ref.name == "NULL") ref.name <- ''

source(system.file("utils/chunk_combinations.R", package = "pannagram"))

# Accession for the VCF-file in its own coordinates
acc = ref.name
if(acc.vcf != '') acc = acc.vcf

# ***********************************************************************
# ---- Accessions and lengths of the pangenome ----

combs = list()
for(s.comb in s.combinations){
  file.comb = paste0(path.features.msa, aln.pref, s.comb, ref.suff, '.h5')
  accessions = h5AccNames(file.comb)
  if(ref.name %in% accessions){
    accessions = c(ref.name, setdiff(accessions, ref.name))
  }
  len.pan = unique(sapply(accessions, function(acc.tmp) h5AccLen(file.comb, acc.tmp)))
  if(length(len.pan) != 1) stop(paste('Accessions have different lengths of the pangenome in', file.comb))
  if((acc != '') && !(acc %in% accessions)) stop(sprintf("Accession '%s' is not in %s", acc, file.comb))
  combs[[s.comb]] = list(file.comb = file.comb, accessions = accessions, len.pan = len.pan)
}

file.raw <- function(s.comb, acc.tmp) paste0(path.tmp, s.comb, ref.suff, seq.suff, '__', acc.tmp, '.raw')

# Cluster for all stages
if(num.cores > 1){
  myCluster <- makeCluster(num.cores, type = "PSOCK")
  registerDoParallel(myCluster)
  `%loop%` = `%dopar%`
} else {
  `%loop%` = `%do%`
}

# ***********************************************************************
# ---- Stage 1: sequences of accessions on the pangenome axis ----

pokaz('Stage 1: sequences of accessions..', file=file.log.main, echo=echo.main)

tasks = do.call(rbind, lapply(names(combs), function(s.comb)
  data.frame(s.comb = s.comb, acc = combs[[s.comb]]$accessions)))
tasks$file.raw = file.raw(tasks$s.comb, tasks$acc)

tmp = foreach(i.task = 1:nrow(tasks), .packages = c('rhdf5', 'crayon', 'pannagram')) %loop% {
  s.comb = tasks$s.comb[i.task]
  acc.tmp = tasks$acc[i.task]
  file.comb = combs[[s.comb]]$file.comb
  len.pan = combs[[s.comb]]$len.pan

  q.chrs = strsplit(s.comb, '_')[[1]]
  q.chr = if(acc.tmp == ref.name) q.chrs[2] else q.chrs[1]
  file.chr = paste0(path.chr, acc.tmp, '_chr', q.chr, '.fasta')
  if(!file.exists(file.chr)) stop(paste0('Chromosomal file was not found', file.chr))

  genome = charToRaw(toupper(readFasta(file.chr)))
  ivl = h5IvlRead(file.comb, acc.tmp)

  if((nrow(ivl) > 0) && (max(ivl$acc.beg + (ivl$delta > 0) * (ivl$len - 1)) > length(genome))) {
    stop('Length of the genome is shorter than the index involved')
  }

  # Reverse intervals go down the genome and are complemented
  s = rep(gap.raw, len.pan)
  x = genome[sequence(ivl$len, from = ivl$acc.beg, by = ivl$delta)]
  idx.mins = rep(ivl$delta < 0, ivl$len)
  x[idx.mins] = compl.raw[as.integer(x[idx.mins]) + 1]
  s[sequence(ivl$len, from = ivl$pan.beg)] = x

  writeBin(s, tasks$file.raw[i.task])

  rm(genome, ivl, s, x, idx.mins)
  gc()
  NULL
}

# ***********************************************************************
# ---- Stage 2: consensus and SNPs by windows ----

pokaz('Stage 2: consensus and SNPs..', file=file.log.main, echo=echo.main)

# Part of the raw sequence
readRawWin <- function(file, p.beg, p.end){
  con = file(file, 'rb')
  on.exit(close(con))
  seek(con, p.beg - 1)
  readBin(con, raw(), p.end - p.beg + 1)
}

# VCF-file saved in parallel: rows are independent, every core saves its part
# (the header only in the first one) and the parts are concatenated
saveVCFpar <- function(snp.val, snp.pos, chr.name, file.vcf, snp.ref, singer = F){
  n.part = min(num.cores, ceiling(nrow(snp.val) / 10^5))
  if(n.part <= 1){
    saveVCF2(snp.val, snp.pos, chr.name = chr.name, file.vcf = file.vcf,
             snp.ref = snp.ref, singer = singer)
    return(invisible(NULL))
  }
  idx.parts = split(1:nrow(snp.val), cut(1:nrow(snp.val), n.part, labels = F))
  files.part = paste0(file.vcf, '.part', 1:n.part)
  tmp = foreach(i.part = 1:n.part, .packages = c('pannagram'), .export = c('saveVCF2')) %loop% {
    idx = idx.parts[[i.part]]
    if(file.exists(files.part[i.part])) file.remove(files.part[i.part])
    saveVCF2(snp.val[idx, , drop = F], snp.pos[idx], chr.name = chr.name, file.vcf = files.part[i.part],
             append = (i.part > 1), snp.ref = snp.ref[idx], singer = singer)
    NULL
  }
  file.rename(files.part[1], file.vcf)
  file.append(file.vcf, files.part[-1])
  file.remove(files.part[-1])
  invisible(NULL)
}

for(s.comb in names(combs)){
  pokaz('* Combination', s.comb, file=file.log.main, echo=echo.loop)
  accessions = combs[[s.comb]]$accessions
  len.pan = combs[[s.comb]]$len.pan
  files.raw = file.raw(s.comb, accessions)

  # Window: all cores are busy, and not more than 5*10^7 positions x accessions in memory
  len.win = opt$len.win
  if(len.win <= 0) len.win = max(10^4, min(ceiling(5 * 10^7 / length(accessions)), ceiling(len.pan / num.cores)))
  w.beg = seq(1, len.pan, by = len.win)
  w.end = pmin(w.beg + len.win - 1, len.pan)

  res = foreach(i.w = seq_along(w.beg), .packages = c('pannagram')) %loop% {
    m = sapply(files.raw, readRawWin, w.beg[i.w], w.end[i.w])
    if(is.null(dim(m))) m = matrix(m, nrow = 1)

    # Consensus: the most frequent nucleotide, the first one in ties, N if no nucleotides
    cnt = sapply(nts.raw, function(nt) rowSums(m == nt))
    if(is.null(dim(cnt))) cnt = matrix(cnt, nrow = 1)
    s.cons = rep(charToRaw('N'), nrow(m))
    n.nt = rep(0, nrow(m))
    for(k in 1:4){
      idx.k = cnt[,k] > n.nt
      s.cons[idx.k] = nts.raw[k]
      n.nt[idx.k] = cnt[idx.k, k]
    }

    # SNPs: at least two different nucleotides
    idx.snp = which(rowSums(cnt > 0) >= 2)
    list(s.cons = s.cons,
         pos = idx.snp + w.beg[i.w] - 1,
         snp.val = m[idx.snp, , drop = F])
  }

  # ---- Consensus sequence ----
  i.chr = comb2ref(s.comb)
  s.cons = unlist(lapply(res, `[[`, 's.cons'))
  if(sum(s.cons == charToRaw('N')) > 0) pokazAttention('Some nucleotides are N:', sum(s.cons == charToRaw('N')),
                                                       file=file.log.main)
  s.cons.fasta = rawToChar(s.cons)
  names(s.cons.fasta) = paste0('PanGen_Chr', i.chr)
  file.seq.cons = paste0(path.seq, 'seq_cons_', s.comb, ref.suff, seq.suff, '.fasta')
  writeFasta(s.cons.fasta, file.seq.cons)
  rm(s.cons.fasta)

  # ---- SNPs ----
  pos = unlist(lapply(res, `[[`, 'pos'))
  snp.val = do.call(rbind, lapply(res, `[[`, 'snp.val'))
  snp.val = matrix(strsplit(rawToChar(as.vector(snp.val)), '')[[1]],
                   nrow = length(pos), ncol = length(accessions),
                   dimnames = list(NULL, accessions))
  # substring() of a long string is slow for millions of positions
  snp.ref = strsplit(rawToChar(s.cons[pos]), '')[[1]]
  rm(res, s.cons)

  if (length(pos) == 0) pokaz("No SNPs were found..", file=file.log.main, echo=echo.loop)
  pokaz('Number of SNPs:', length(pos), file=file.log.main, echo=echo.loop)

  file.vcf = paste0(path.snp, "snps_", s.comb, ref.suff, seq.suff, "_pangen.vcf")
  saveVCFpar(snp.val, pos, chr.name = paste0("PanGen_Chr", i.chr), file.vcf = file.vcf,
             snp.ref = snp.ref)

  if(f.singer){
    file.vcf = paste0(path.snp, "singer_", s.comb, ref.suff, seq.suff, "_pangen.vcf")
    saveVCFpar(snp.val, pos, chr.name = paste0("PanGen_Chr", i.chr), file.vcf = file.vcf,
               snp.ref = snp.ref, singer = T)
  }

  # ---- VCF-file in coordinates of the accession ----
  if(acc != ''){
    pokaz('Save VCF-file for the accession', acc, "...", file=file.log.main, echo=echo.loop)

    pos.acc = ivlAccAt(h5IvlRead(combs[[s.comb]]$file.comb, acc), pos)
    snp.val.acc = snp.val[pos.acc != 0, , drop = FALSE]
    pos.acc = pos.acc[pos.acc != 0]

    # Reverse strand of the accession: alleles are complemented
    idx.mins = pos.acc < 0
    if(any(idx.mins)){
      nts.compl = c(A = 'T', C = 'G', G = 'C', T = 'A')
      tmp = snp.val.acc[idx.mins, , drop = FALSE]
      idx.nt = tmp %in% names(nts.compl)
      tmp[idx.nt] = nts.compl[tmp[idx.nt]]
      snp.val.acc[idx.mins, ] = tmp
      rm(tmp, idx.nt)
    }
    snp.ref.acc = snp.val.acc[, acc]
    pos.acc = abs(pos.acc)

    ord = order(pos.acc)
    pos.acc = pos.acc[ord]
    snp.val.acc = snp.val.acc[ord, , drop = FALSE]
    snp.ref.acc = snp.ref.acc[ord]

    file.vcf.acc = paste0(path.snp, "snps_", s.comb, ref.suff, seq.suff, "_", acc, ".vcf")
    saveVCFpar(snp.val.acc, pos.acc, chr.name = paste0(acc, "_Chr", i.chr), file.vcf = file.vcf.acc,
               snp.ref = snp.ref.acc)

    if(f.singer){
      file.vcf.acc = paste0(path.snp, "singer_", s.comb, ref.suff, seq.suff, "_", acc, ".vcf")
      saveVCFpar(snp.val.acc, pos.acc, chr.name = paste0(acc, "_Chr", i.chr), file.vcf = file.vcf.acc,
                 snp.ref = snp.ref.acc, singer = T)
    }
    rm(pos.acc, snp.val.acc, snp.ref.acc, ord, idx.mins)
  }

  rm(pos, snp.val, snp.ref)
  gc()
}

if(num.cores > 1) stopCluster(myCluster)

# ---- Remove temporary files ----
invisible(file.remove(tasks$file.raw))
if(length(list.files(path.tmp)) == 0) unlink(path.tmp, recursive = TRUE)

pokaz('Done.', file=file.log.main, echo=echo.main)
