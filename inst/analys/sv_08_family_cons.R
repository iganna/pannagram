# Consensus of SV families.
# The members are oriented by the graph of the family, the representatives are aligned by MAFFT,
# the parts of the members that differ from the majority are masked,
# the alignment is trimmed and its consensus is taken.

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
  make_option("--path.sv",     type = "character", default = NULL, help = "Path to sv dir"),
  make_option("--path.out",    type = "character", default = NULL, help = "Path for the results, default: sv dir"),
  make_option("--path.cons",   type = "character", default = NULL, help = "Path for the stored alignments, default: <path.out>/.cons/"),
  make_option("--similarity",  type = "integer",   default = 85,   help = "Similarity of the families"),
  make_option("--coverage",    type = "integer",   default = 85,   help = "Coverage of the families"),
  make_option("--cores",       type = "integer",   default = 1,    help = "Number of cores"),
  make_option("--min.members", type = "integer",   default = 3,    help = "Minimum number of members in a family"),
  make_option("--n.repr",      type = "integer",   default = 20,   help = "Maximum number of members to align"),
  make_option("--mask",        type = "logical",   default = T,    help = "Mask the parts of the members, which differ from the majority"),
  make_option("--mask.wnd",    type = "integer",   default = 30,   help = "Window to mask, in nucleotides of a member"),
  make_option("--mask.id",     type = "double",    default = 0.85, help = "Minimum identity of a window to the majority consensus"),
  make_option("--mask.vote",   type = "integer",   default = 3,    help = "Minimum number of members that vote for the majority in a column"),
  make_option("--mask.seg",    type = "integer",   default = 100,  help = "Minimum length of a reliable segment at the ends of a member"),
  make_option("--trim.cov",    type = "integer",   default = 3,    help = "Minimum coverage of a column"),
  make_option("--trim.wnd",    type = "integer",   default = 5,    help = "Size of the clean window at the edge"),
  make_option("--trim.agree",  type = "double",    default = 0.7,  help = "Minimum share of the dominant nucleotide in a column"),
  make_option("--use.gap",     type = "logical",   default = T,    help = "Let a gap compete for the column"),
  make_option("--ends.mem.min", type = "integer",  default = 3,    help = "Minimum number of members in a family with softer ends"),
  make_option("--ends.mem.max", type = "integer",  default = 4,    help = "Maximum number of members in a family with softer ends"),
  make_option("--ends.cov",    type = "integer",   default = 2,    help = "Minimum coverage of a column at softer ends"),
  make_option("--ends.good",   type = "double",    default = 0.85, help = "Minimum share of good columns in the extended part of an end"),
  make_option("--mafft.args",  type = "character", default = "--op 5 --ep 0.2 --quiet", help = "Arguments of MAFFT"),
  make_option("--force",       type = "logical",   default = F,    help = "Do not use the stored alignments"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level", type = "character", default = NULL, help = "Level of log to be shown on the screen")
)

opt_parser = OptionParser(option_list = option_list)
opt = parse_args(opt_parser, args = args)

# ***********************************************************************
# ---- Logging ----

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Paths and files ----

path.sv = opt$path.sv
if(is.null(path.sv)) stop('Path to the SV dir is not provided')
if(!dir.exists(path.sv)) stop(paste0('No SV dir! ', path.sv))
path.sv = paste0(sub('/$', '', path.sv), '/')

path.out = ifelse(!is.null(opt$path.out), paste0(sub('/$', '', opt$path.out), '/'), path.sv)
path.cons = ifelse(!is.null(opt$path.cons), paste0(sub('/$', '', opt$path.cons), '/'), paste0(path.out, '.cons/'))
path.aln = paste0(path.cons, 'aln/')
for(p in c(path.out, path.aln)) dir.create(p, showWarnings = F, recursive = T)

suff = paste0(opt$similarity, '_', opt$coverage)
file.seqs = paste0(path.sv, 'seq_sv_large.fasta')
file.fam = paste0(path.sv, 'sv_families_', suff, '.txt')
path.graphs = paste0(path.sv, 'graphs_', suff, '/')

if(!file.exists(file.seqs)){
  pokazAttention('No SVs found:', file.seqs, file=file.log.main)
  quit(save = "no")
}
if(!file.exists(file.fam)){
  pokazAttention('No families found:', file.fam, file=file.log.main)
  pokazAttention('Please run the step -sv_families first', file=file.log.main)
  quit(save = "no")
}
if(!dir.exists(path.graphs)) stop(paste0('No graphs of the families: ', path.graphs, '. Please run the step -sv_families first'))
if(file.mtime(file.fam) < file.mtime(file.seqs)){
  stop(paste0('Families are older than SVs: ', file.fam, '. Please run the step -sv_families again'))
}
# Saved alignments of families are valid only if they are newer than the families
t.fam = file.mtime(file.fam)

# ***********************************************************************
# ---- Reading the data ----

seqs = readFasta(file.seqs)
pokaz('Number of SV sequences:', length(seqs), file=file.log.main, echo=echo.main)

fam = fread(file.fam, sep = '\t', header = F, data.table = F)
fam[[2]] = as.character(fam[[2]])
fam = fam[fam[[1]] %in% names(seqs),]
n.mem = table(fam[[2]])
fam.ids = names(n.mem)[n.mem >= opt$min.members]
pokaz('Number of families:', length(fam.ids), 'of', length(n.mem), 'with at least', opt$min.members, 'members',
      file=file.log.main, echo=echo.main)

sv.by.fam = split(fam[[1]], fam[[2]])

# ***********************************************************************
# ---- One family ----

oneFamily <- function(f.id){

  res = data.frame(family = f.id, n.members = length(sv.by.fam[[f.id]]),
                   n.aln = 0, len.cons = 0, aln.len = 0, masked = 0, trim.beg = NA, trim.end = NA,
                   ori.by = '', n.mutual = NA, status = '',
                   stringsAsFactors = F)
  cons = NULL

  tryCatch({
    sv = sv.by.fam[[f.id]]
    file.aln = paste0(path.aln, 'fam_', f.id, '.rds')

    # ---- Alignment ----
    # Strands come from the graph of the family; k-mers only if there is no graph.
    # The graph is read only when it is needed: for a new alignment, or to check an old one by k-mers
    st = if(file.exists(file.aln) && !opt$force && (file.mtime(file.aln) > t.fam)) readRDS(file.aln) else NULL
    g = if(is.null(st) || identical(st$ori.by, 'kmer')) readFamilyGraph(path.graphs, f.id) else NULL
    if(!is.null(st) && identical(st$ori.by, 'kmer') && !is.null(g)) st = NULL

    # Without two mutual members the family is a chain of nested SVs
    if(!is.null(st)){
      res$ori.by = st$ori.by
      res$n.mutual = st$n.mutual
      if(!is.na(st$n.mutual) && (st$n.mutual < 2)) stop('no mutual members')
    } else {
      st = buildFamilyAln(seqs[sv], nestedness = g, n.repr = opt$n.repr,
                          path.work = tempdir(), mafft.args = opt$mafft.args)
      res$n.mutual = st$n.mutual
      if(is.null(st$mx)) stop('no mutual members')
      saveRDS(st, file.aln)
      res$ori.by = st$ori.by
    }

    res$n.aln = nrow(st$mx)
    res$aln.len = ncol(st$mx)

    # ---- Consensus ----
    fc = getFamilyCons(st$mx, n.mem = length(sv.by.fam[[f.id]]), mask = opt$mask,
                       mask.wnd = opt$mask.wnd, mask.id = opt$mask.id,
                       mask.vote = opt$mask.vote, mask.seg = opt$mask.seg,
                       trim.cov = opt$trim.cov, trim.wnd = opt$trim.wnd,
                       trim.agree = opt$trim.agree, use.gap = opt$use.gap,
                       ends.mem.min = opt$ends.mem.min, ends.mem.max = opt$ends.mem.max,
                       ends.cov = opt$ends.cov, ends.good = opt$ends.good)
    res$masked = fc$masked
    res$len.cons = nchar(fc$seq)
    res$trim.beg = fc$beg
    res$trim.end = fc$end
    cons = setNames(fc$seq, paste0('fam_', f.id, '|', res$len.cons))

    res$status = 'ok'

  }, error = function(e){
    res$status <<- paste0('error: ', conditionMessage(e))
  })

  list(res = res, cons = cons)
}

# ***********************************************************************
# ---- All the families ----

pokaz('Processing', length(fam.ids), 'families on', opt$cores, 'cores...', file=file.log.main, echo=echo.main)
out = mclapply(fam.ids, oneFamily, mc.cores = opt$cores, mc.preschedule = F)

tab = as.data.frame(rbindlist(lapply(out, function(x) x$res), fill = T))
cons = unlist(lapply(out, function(x) x$cons))

# ***********************************************************************
# ---- Saving ----

file.status = paste0(path.out, 'sv_families_cons_status_', suff, '.txt')
write.table(tab[, c('family', 'n.members', 'n.mutual', 'ori.by', 'status')], file.status,
            sep = '\t', quote = F, row.names = F)

file.tab = paste0(path.out, 'sv_te_order_cons_', suff, '.txt')
file.fasta = paste0(path.out, 'sv_families_cons_', suff, '.fasta')
write.table(tab[tab$status == 'ok', setdiff(colnames(tab), 'status'), drop = F], file.tab,
            sep = '\t', quote = F, row.names = F)
if(length(cons) > 0) writeFasta(cons, file.fasta)

pokaz('Table of families:', file.tab, file=file.log.main, echo=echo.main)
pokaz('Status of families:', file.status, file=file.log.main, echo=echo.main)
pokaz('Consensus sequences:', file.fasta, '-', length(cons), file=file.log.main, echo=echo.main)
n.err = sum(tab$status != 'ok')
if(n.err > 0){
  pokazAttention('Families without a consensus:', n.err, file=file.log.main)
  if(echo.main) print(head(sort(table(sub('^error: ', '', tab$status[tab$status != 'ok'])), decreasing = T), 5))
}
