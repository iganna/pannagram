# Consensus and structural order of SV families.
# The members are oriented by the graph of the family, the representatives are aligned by MAFFT,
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
  make_option("--min.votes",   type = "integer",   default = 2,    help = "Number of members that have to agree on the class"),
  make_option("--trim.cov",    type = "integer",   default = 3,    help = "Minimum coverage of a column"),
  make_option("--trim.wnd",    type = "integer",   default = 5,    help = "Size of the clean window at the edge"),
  make_option("--trim.agree",  type = "double",    default = 0.7,  help = "Minimum share of the dominant nucleotide in a column"),
  make_option("--use.gap",     type = "logical",   default = T,    help = "Let a gap compete for the column"),
  make_option("--mafft.args",  type = "character", default = "--op 5 --ep 0.2 --quiet", help = "Arguments of MAFFT"),
  make_option("--force",       type = "logical",   default = F,    help = "Do not use the stored alignments and votes")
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
path.vote = paste0(path.cons, 'votes/')
for(p in c(path.out, path.aln, path.vote)) dir.create(p, showWarnings = F, recursive = T)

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
                   n.aln = 0, len.cons = 0, aln.len = 0, trim.beg = NA, trim.end = NA,
                   cons.src = '', ori.by = '', n.mutual = NA, te.class = 'failed', status = '',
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

    # ---- Consensus ----
    tr = svAlnTrim(st$mx, min.cov = opt$trim.cov, wnd = opt$trim.wnd,
                   min.agree = opt$trim.agree, use.gap = opt$use.gap)
    s.cons = if(is.null(tr$mx)) svAlnCons(st$mx)$seq else svAlnCons(tr$mx)$seq
    if(nchar(s.cons) < 40) s.cons = svAlnCons(st$mx)$seq
    if(nchar(s.cons) < 40) stop('the consensus is too short')
    res$len.cons = nchar(s.cons)
    if(!is.null(tr$mx)){ res$trim.beg = tr$beg; res$trim.end = tr$end }
    cons = setNames(s.cons, paste0('fam_', f.id, '|', res$len.cons))

    # ---- Structural order: all the members vote ----
    lv = c('LTR', 'TIR', 'Helitron', 'LINE_like')
    file.v = paste0(path.vote, 'fam_', f.id, '.rds')
    if(file.exists(file.v) && !opt$force){
      v.m = readRDS(file.v)
    } else {
      v.m = rbindlist(lapply(names(seqs[sv]), function(nm){
        x = toupper(seqs[[nm]])
        if(nchar(x) < 40) data.frame(sv = nm, len = nchar(x), te.class = 'unknown')
        else svTeOrder(x, nm)
      }), fill = T)
      saveRDS(v.m, file.v)
    }
    cl.m = v.m$te.class
    n.cl = table(factor(cl.m, levels = c(lv, 'unknown')))
    res$n.vote = length(cl.m)

    # Both the full and the trimmed consensus are classified, the stronger one is kept
    rank.cls = c('LTR', 'TIR', 'Helitron', 'LINE_like', 'unknown')
    cand = list(full = svAlnCons(st$mx)$seq)
    if(!is.null(tr$mx)) cand$trim = s.cons
    o.cons = NULL
    for(nm in names(cand)){
      if(nchar(cand[[nm]]) < 40) next
      o = svTeOrder(cand[[nm]], name = paste0('fam_', f.id))
      if(is.null(o.cons) || match(o$te.class, rank.cls) < match(o.cons$te.class, rank.cls)){
        o.cons = o; res$cons.src = nm
      }
    }
    if(is.null(o.cons)) o.cons = svTeOrder(s.cons, name = paste0('fam_', f.id))
    res = cbind(res[, setdiff(colnames(res), 'te.class')], o.cons[, -(1:2)])
    colnames(res)[colnames(res) == 'te.class'] = 'cons.class'

    res$n.LTR = n.cl[['LTR']]; res$n.TIR = n.cl[['TIR']]
    res$n.Helitron = n.cl[['Helitron']]; res$n.LINE = n.cl[['LINE_like']]
    res$n.unknown = n.cl[['unknown']]

    # The class needs min.votes members and no tie with another class
    n.cls = sum(n.cl[lv])
    v = sort(as.integer(n.cl[lv]), decreasing = T)
    i.top = which.max(n.cl[lv])
    res$n.cls = n.cls
    res$te.class = if(n.cls == 0) 'cant_vote' else
                   if(v[1] >= opt$min.votes && v[1] > v[2]) lv[i.top] else 'unknown'
    res$support = if(res$te.class %in% lv) round(v[1] / n.cls, 3) else 0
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

if('te.class' %in% colnames(tab)){
  cnt = table(tab$te.class[tab$status == 'ok'])
  for(s.class in names(cnt)){
    pokaz('Families of the order', s.class, ':', cnt[[s.class]])
  }
}
n.err = sum(tab$status != 'ok')
if(n.err > 0){
  pokazAttention('Families without a consensus:', n.err)
  print(head(sort(table(sub('^error: ', '', tab$status[tab$status != 'ok'])), decreasing = T), 5))
}
