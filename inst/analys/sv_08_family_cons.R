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
  make_option("--force",       type = "logical",   default = F,    help = "Do not use the stored alignments")
)

opt_parser = OptionParser(option_list = option_list)
opt = parse_args(opt_parser, args = args)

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
  pokazAttention('No SVs found:', file.seqs)
  quit(save = "no")
}
if(!file.exists(file.fam)){
  pokazAttention('No families found:', file.fam)
  pokazAttention('Please run the step -sv_families first')
  quit(save = "no")
}
if(!dir.exists(path.graphs)) stop(paste0('No graphs of the families: ', path.graphs, '. Please run the step -sv_families first'))

# ***********************************************************************
# ---- Reading the data ----

seqs = readFasta(file.seqs)
pokaz('Number of SV sequences:', length(seqs))

fam = fread(file.fam, sep = '\t', header = F, data.table = F)
fam[[2]] = as.character(fam[[2]])
fam = fam[fam[[1]] %in% names(seqs),]
n.mem = table(fam[[2]])
fam.ids = names(n.mem)[n.mem >= opt$min.members]
pokaz('Number of families:', length(fam.ids), 'of', length(n.mem), 'with at least', opt$min.members, 'members')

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
    file.g = paste0(path.graphs, 'fam_', f.id, '.txt')

    # ---- Alignment ----
    # Strands come from the graph of the family; k-mers only if there is no graph
    st = if(file.exists(file.aln) && !opt$force) readRDS(file.aln) else NULL
    if(!is.null(st) && identical(st$ori.by, 'kmer') && file.exists(file.g)) st = NULL

    # Without two mutual members the family is a chain of nested SVs
    if(!is.null(st)){
      res$ori.by = st$ori.by
      res$n.mutual = st$n.mutual
      if(!is.na(st$n.mutual) && (st$n.mutual < 2)) stop('no mutual members')
    } else {
      mutual = NULL
      if(file.exists(file.g)){
        g = read.table(file.g, sep = '\t', header = T, stringsAsFactors = F, quote = '', comment.char = '')
        i.both = g$in.graph & g$in.graph.rev
        sv.both = unique(c(g$name.query[i.both], g$name.target[i.both]))
        mutual = setNames(sv %in% sv.both, sv)
        res$n.mutual = sum(mutual)
        if(sum(mutual) < 2) stop('no mutual members')
        seqs.ori = getComponentSequences(sv, seqs, nestedness = g)
        ori.by = 'graph'
      } else {
        seqs.ori = svFamilyOrient(seqs[sv])$seqs
        ori.by = 'kmer'
      }

      idx = svFamilyRepr(nchar(seqs.ori), n.repr = opt$n.repr,
                         mutual = if(is.null(mutual)) NULL else mutual[names(seqs.ori)])
      if(length(idx) < 2) stop('less than two members to align')
      idx = idx[order(nchar(seqs.ori[idx]), decreasing = T)]

      mx = svAlnMafft(seqs.ori[idx], path.work = tempdir(), args = opt$mafft.args)
      st = list(mx = mx, ori.by = ori.by, n.mutual = if(is.null(mutual)) NA else sum(mutual),
                strand = ifelse(toupper(seqs.ori[idx]) == toupper(seqs[names(seqs.ori)[idx]]), '+', '-'))
      saveRDS(st, file.aln)
      res$ori.by = ori.by
    }

    res$n.aln = nrow(st$mx)
    res$aln.len = ncol(st$mx)

    # ---- Diverged parts ----
    # The parts of the members, which differ from the majority, do not vote: e.g., a foreign
    # element at the end of a composite SV, or the second unit of a dimer
    mx = st$mx
    if(opt$mask){
      mx = svAlnMaskDiverged(mx, wnd = opt$mask.wnd, min.id = opt$mask.id,
                             min.vote = opt$mask.vote, min.seg = opt$mask.seg)
      res$masked = round(1 - sum((mx != '-') & (mx != 'N')) / sum(st$mx != '-'), 3)
    }

    # ---- Consensus ----
    tr = svAlnTrim(mx, min.cov = opt$trim.cov, wnd = opt$trim.wnd,
                   min.agree = opt$trim.agree, use.gap = opt$use.gap)

    # Small family: every end is extended on its own up to the boundary with a lower coverage
    n.mem = length(sv.by.fam[[f.id]])
    if(!is.null(tr$mx) && (n.mem >= opt$ends.mem.min) && (n.mem <= opt$ends.mem.max) && (nrow(mx) >= 3)){
      t2 = svAlnTrim(mx, min.cov = opt$ends.cov, wnd = opt$trim.wnd,
                     min.agree = opt$trim.agree, use.gap = opt$use.gap)
      if(!is.null(t2$mx)){
        good = (svAlnCover(mx) >= opt$ends.cov) &
               (svAlnAgree(mx, use.gap = opt$use.gap) >= opt$trim.agree)
        beg = tr$beg
        end = tr$end
        if((t2$beg < beg) && (mean(good[t2$beg:(beg - 1)]) >= opt$ends.good)) beg = t2$beg
        if((t2$end > end) && (mean(good[(end + 1):t2$end]) >= opt$ends.good)) end = t2$end
        tr$beg = beg
        tr$end = end
        tr$mx = mx[, beg:end, drop = F]
      }
    }

    s.cons = if(is.null(tr$mx)) svAlnCons(mx)$seq else svAlnCons(tr$mx)$seq
    if(nchar(s.cons) < 40) s.cons = svAlnCons(mx)$seq
    if(nchar(s.cons) < 40) stop('the consensus is too short')
    res$len.cons = nchar(s.cons)
    if(!is.null(tr$mx)){ res$trim.beg = tr$beg; res$trim.end = tr$end }
    cons = setNames(s.cons, paste0('fam_', f.id, '|', res$len.cons))

    res$status = 'ok'

  }, error = function(e){
    res$status <<- paste0('error: ', conditionMessage(e))
  })

  list(res = res, cons = cons)
}

# ***********************************************************************
# ---- All the families ----

pokaz('Processing', length(fam.ids), 'families on', opt$cores, 'cores...')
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

pokaz('Table of families:', file.tab)
pokaz('Status of families:', file.status)
pokaz('Consensus sequences:', file.fasta, '-', length(cons))
n.err = sum(tab$status != 'ok')
if(n.err > 0){
  pokazAttention('Families without a consensus:', n.err)
  print(head(sort(table(sub('^error: ', '', tab$status[tab$status != 'ok'])), decreasing = T), 5))
}
