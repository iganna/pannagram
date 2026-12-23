# Get SV positions, GFF files, dencity files and consensys sequences
# Find SVs and create GFF file

suppressMessages({ library(Biostrings)
  library(rhdf5)
  library(foreach)
  library(doParallel)
  library(optparse)
  library(pannagram)
  library(crayon)
  library(ggplot2)
})

# ***********************************************************************
# ---- Alignment types ----

source(system.file("utils/chunk_hdf5.R", package = "pannagram")) 

# ***********************************************************************
args = commandArgs(trailingOnly=TRUE)

option_list = list(
  make_option(c("--ref"),  type = "character", default = NULL, help = "prefix of the reference file"),
  make_option(c("--aln.type"),  type = "character", default = aln.type.msa, help = "type of alignment ('pan', 'ref', etc.)"),
  make_option("--path.features.msa", type = "character", default = NULL, help = "Path to msa dir (features)"),
  make_option("--path.sv", type = "character", default = NULL, help = "Path to sv dir"),
  make_option("--path.figures", type = "character", default = "",   help = "Path to folder with figures"),
  make_option("--cores",     type = "integer",   default = 1, help = "number of cores to use for parallel processing"),
  make_option("--len.min",     type = "integer",   default = 15, help = "Minimal length for plotting"),
  make_option("--path.log", type = "character", default = NULL, help = "Path for log files"),
  make_option("--log.level", type = "character", default = NULL, help = "Level of log to be shown on the screen")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser, args = args);

# print(opt)

# ***********************************************************************
# Paths

path.features.msa <- opt$path.features.msa
if(!dir.exists(path.features.msa)) stop(paste0('Consensus folder does nto exist', path.features.msa))

path.sv = opt$path.sv
if(!dir.exists(path.sv)) stop(paste0('SV folder does nto exist', path.sv))

path.figures = opt$path.figures
if(!dir.exists(path.figures)) stop(paste0('Folder for SV figures does nto exist', path.figures))

len.min <- opt$len.min

# ***********************************************************************
# Variables 

# Binning
len.bins <- c(0, 100, 200, 400, 800, 1000, 3000, 5000, 7000, 12000, Inf)
len.labels <- c("0-100", "100-200", "200-400", "400-800", "800-1k", "1k-3k", "3k-5k", "5k-7k", "7k-12k", "12k+")

color.len <- c(
  "0-100" = "#1f77b4",
  "100-200" = "#50B498",
  "200-400" = "#2ca02c",
  "400-800" = "#bcbd22",
  "800-1k" = "#ff7f0e",
  "1k-3k" = "#d62728",
  "3k-5k" = "#9467bd",
  "5k-7k" = "#e377c2",
  "7k-12k" = "#8c564b",
  "12k+" = "#7f7f7f"
)

source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

# ***********************************************************************
# ---- Combinations of chromosomes query-base to create the alignments ----

# Alignment prefix
if (!is.null(opt$aln.type)) {
  aln.type = opt$aln.type
} else {
  aln.type = aln.type.msa
}

# Reference genome
ref.name <- opt$ref
if(is.null(ref.name) || ref.name == "NULL") ref.name <- ''

# Common code for aln.pref, ref.suffix and s.combinations
source(system.file("utils/chunk_combinations.R", package = "pannagram")) 

# ***********************************************************************
# ---- Separate paths with figures for ref-base approach ----

if(ref.suff != ''){
  path.figures = paste0(path.figures, ref.name, '/')
  dir.create(path.figures)
}

# ***********************************************************************
# ---- Reading the data ----

file.sv.pos = paste0(path.sv, 'sv_pangen_pos',ref.suff,'.rds')
if(!file.exists(file.sv.pos)){
  pokazAttention('SVs were not generated.', file=file.log.main)
  quit(save = "no")
}
sv.all = readRDS(file.sv.pos)
sv.all$chr = as.numeric(sv.all$chr)

sv.se = sv.all[sv.all$single == 1,, drop=F]
sv.se$len.gr =  cut(sv.se$len, breaks = len.bins, right = FALSE, labels = len.labels)

f.max = max(sv.se$freq.max)

# ***********************************************************************
# ---- Simple-Complex pie chart ----

# Print stat
res.len = c()

thresholds = c(0,15,50,100, 1000)
for(thresh in thresholds){
  cnt = c(table(factor(sv.all$single[sv.all$len > thresh], levels = c(0, 1))))
  
  tmp = c(sum(sv.all$len >thresh), cnt, as.numeric(sprintf("%.2f",cnt[2]/cnt[1])))  
  
  res.len = rbind(res.len, tmp)
}
colnames(res.len) = c('all', 'complex', 'simple', 'ratio')
rownames(res.len) = paste('len >', thresholds, 'bp', sep = '')
rownames(res.len)[1] = 'all SVs'

print(res.len) # prints table DO NOT TOUCH

df = reshape2::melt(t(apply(res.len[,2:3], 1, function(x) x/sum(x))))
df$group = factor(rep(rownames(res.len), 2), levels = rev(rownames(res.len)))

# Create nested pie chart using ggplot
p = ggplot(df, aes(x = factor(group), y = value, fill = factor(Var2))) +
  geom_col() +
  scale_x_discrete(limits = rev(unique(df$group))) +
  coord_polar("y")  + labs(fill = "") +
  labs(fill = "SVs:") +
  scale_fill_manual(values = c('#F48484', '#B5D5C5'),
                    labels = c("complex", "simple")) +
  theme_minimal() + 
  geom_text(data = df[1:length(thresholds),], aes(x = factor(group), y = 0, 
                                                  # label = gsub(">=", "≥ ",group)), 
                                                  label = group), 
            size = 3, hjust = -0.05, color = '#454545') +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = c(0.05, 0.05),
    legend.justification = c("left", "bottom")
  ) +
  geom_text(aes(label = round(value, 2)), position = position_stack(vjust = 0.5)) +
  ylab('')+ xlab('') + theme(plot.margin = unit(c(-1, -1, -1, -1), "cm"))

savePDF(p, path=path.figures, name='sv_pie_chart', width = 4, height = 4)

write.table(df, paste0(path.figures, 'sv_pie_chart.txt'), row.names = F, sep = '\t')
saveRDS(df, paste0(path.figures, 'sv_pie_chart.rds'))
saveRDS(res.len, paste0(path.figures, 'sv_pie_chart_num.rds'))


# ***********************************************************************
# ---- Chromosomal distribution ----

if(sum(sv.all$len > len.min) > 0){
g <- ggplot(sv.all[sv.all$len > len.min,], aes(x=beg, fill = as.factor(single))) + 
  geom_histogram(bins = 50, color='grey20') + 
  theme_minimal() + 
  facet_grid(rows = vars(chr)) + 
  theme(panel.border = element_rect(colour = "black", fill=NA),
        strip.text.y = element_text(angle = 0)) +
  labs(x = "Pangenome coordinate", y = "Count", fill = "SVs:") + 
  scale_fill_manual(values = c('#F48484', '#B5D5C5'), labels = c("complex", "simple"))

savePDF(g, path=path.figures, name=paste0('sv_chr_minlen',len.min, '_pangen'), 
        width = 6, height = 3/5 * max(sv.all$chr) + 1)
}



# ***********************************************************************
# ---- Length distribution ----

cnt = as.matrix(table(sv.se$freq.max[sv.se$len>=len.min], sv.se$len.gr[sv.se$len>=len.min]))

if((nrow(sv.se) > 0) && (f.max != 1)){
  cnt = rowSums(cnt)
  df = data.frame(Var1 = seq_along(cnt), value = cnt)
  g <- ggplot(df, aes(Var1, value)) +
    # annotate(geom = "rect",xmin = -Inf, xmax = 3, ymin = -Inf, ymax = Inf,
    #          fill = 'grey60', alpha = 0.5) +
    # annotate(geom = "rect",xmin = 25, xmax = Inf, ymin = -Inf, ymax = Inf,
    #          fill = 'grey60', alpha = 0.5) +
    geom_line(linewidth = 2) + theme_minimal() + 
    theme(legend.position='none',
          strip.text.y = element_text(angle = 0)) + 
    # geom_segment(aes(x = 1, y = 15000, xend = f.max, yend = 15000), 
    #              arrow = arrow(type = "closed", length = unit(0.2, "cm"), ends = "both"), 
    #              color = "grey20") +
    # annotate("text", x = 2.5, y = 14000, label = "Singleton\ninsertions", hjust = "left", vjust = 1, color = "grey20", 
    #          size = 2.5) +
    # annotate("text", x = 25.5, y = 14000, label = "Singleton\ndeletions", hjust = "right", vjust = 1, color = "grey20",
    #          size = 2.5)+
    # viridis::scale_color_viridis() +
    xlab('Frequency of presence') + 
    ylab('Absolute number') +
    theme(
      panel.background = element_rect(fill = "white", color = 'white'),
      plot.background = element_rect(fill = "white", color = 'white')
    ) 
  
  savePDF(g, path=path.figures, name='sv_freq_hist',
          width = max(2, 5/27*max(sv.se$freq.max)) + 1, height = 3)
  
}


# ***********************************************************************
# ---- Length distribution bins ----

# save(list = ls(), file = "tmp_workspace_good.RData")

if(sum(sv.se$len > len.min) == 0){
  pokazAttention('No simple SVs longer than', len.min, 'bp, length distributions are not plotted.', file=file.log.main)
  quit(save = "no")
}

tbl = table(sv.se[(sv.se$len > len.min), c('len.gr', 'freq.max')])
tbl = tbl[rowSums(tbl) != 0,,drop=F]
tbl = unclass(prop.table(tbl, 2))
df = reshape2::melt(tbl)
p <- ggplot(data=df, aes(x=freq.max, y = value, fill=len.gr)) +
  geom_bar(stat="identity") + theme_minimal()  + xlab('Frequency of presence') + ylab('Absolute number') + 
  scale_fill_manual(values=color.len,  name ='Length of\nsimple SVs\n(bp)') +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0))  +
  theme(legend.key.size = unit(0.3, "cm"),
        # legend.position=c(1,1),
        # legend.justification=c(1,1),
        # legend.direction="vertical",
        # legend.box="horizontal",
        # legend.box.just = c("top"), 
        # legend.background = element_rect(fill=alpha('white', 0.75)),
        # legend.margin = margin(2, 2, 2, 2)
        )

savePDF(p, path=path.figures, name=paste0('sv_freq_hist_length_minlen', len.min ,'_norm'),
        width = max(2, 5/27*max(sv.se$freq.max)) + 2, height = 3)



# ---- Unormalised
tbl = table(sv.se[(sv.se$len > len.min), c('len.gr', 'freq.max')])
tbl = tbl[rowSums(tbl) != 0,,drop=F]
df.abs = reshape2::melt(tbl)
p <- ggplot(data=df.abs, aes(x=freq.max, y = value, fill=len.gr)) +
  geom_bar(stat="identity") + theme_minimal()  + xlab('Frequency of presence') + ylab('Proportion') + 
  scale_fill_manual(values=color.len,  name ='Length of\nsimple SVs\n(bp)') +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0))  +
  theme(legend.key.size = unit(0.3, "cm"),
        # legend.position=c(1,1),
        # legend.justification=c(1,1),
        # legend.direction="vertical",
        # legend.box="horizontal",
        # legend.box.just = c("top"), 
        # legend.background = element_rect(fill=alpha('white', 0.75)),
        # legend.margin = margin(2, 2, 2, 2)
        )
savePDF(p, path=path.figures, name=paste0('sv_freq_hist_length_minlen', len.min ,'_abs'),
        width = max(2, 5/27*max(sv.se$freq.max)) + 2, height = 3)

df$value.abs = df.abs$value
write.table(df, paste0(path.figures, 'sv_freq_hist_length_minlen', len.min ,'.txt'),sep = '\t', row.names = F)


