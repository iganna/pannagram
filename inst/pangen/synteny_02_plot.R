### imports
source(system.file("visualisation/visualisation.R", package = "pannagram"))
source(system.file("pangen/synteny_func_plot.R", package = "pannagram"))
source(system.file("utils/utils.R", package = "pannagram"))

suppressMessages({
  library(foreach)
  library(doParallel)
  library(optparse)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)

option_list <- list(
  
  make_option(c("--path.plot"),   type = "character", default = NULL, help = "Path to the output directory"),
  make_option(c("--path.chr"),    type = "character", default = NULL, help = "Path to chromosomes"),
  make_option(c("--path.aln"),    type = "character", default = NULL, help = "Path to the alignment directory"),
  
  make_option(c("--ref"),           type = "character", default = NULL, help = "Name of the reference genome"),
  make_option(c("--accessions"),    type = "character", default = NULL, help = "File containing accessions to analyze"),
  
  make_option(c("--path.log"),    type = "character", default = NULL, help = "Path for log files"),
  make_option(c("--log.level"),   type = "character", default = NULL, help = "Level of log to be shown on the screen"),
  make_option(c("--cores"),       type = "integer",   default = 1,    help = "Number of cores to use")
)



opt <- parse_args(OptionParser(option_list=option_list))

# Logging
source(system.file("utils/chunk_logging.R", package = "pannagram")) # a common code for all R logging

if (
    is.null(opt$ref) ||
    is.null(opt$path.chr) ||
    is.null(opt$path.plot) ||
    is.null(opt$path.aln)
) stop("All mandatory arguments must be provided.")

path.chr <- opt$path.chr
path.plot <- opt$path.plot
path.aln <- opt$path.aln
ref <- opt$ref
num.cores <- opt$cores

pokaz('Reference genome:', ref, 
      file=file.log.main, echo=echo.main)


# ***********************************************************************
# ---- Accessions ----

file.acc <- ifelse(!is.null(opt$accessions), opt$accessions, stop("File with accessions are not specified"))
tmp <- read.table(file.acc, stringsAsFactors = F, colClasses = 'character', quote = "", comment.char = "")
accessions <- as.character(tmp[,1])
accessions = setdiff(accessions, ref)
pokaz('Names of genomes for the analysis:', accessions, 
      file=file.log.main, echo=echo.main)

if(length(accessions) == 0){
  pokaz('No accessions other than the reference, nothing to plot', file=file.log.main, echo=echo.main)
  quit(save = "no")
}

# ***********************************************************************
# ---- MAIN program body ----

loop.function <- function(acc,
                          done.set = character(0),
                          echo.loop=T){

  # ---- Checkpoint: skip already completed accessions ----
  if(acc %in% done.set){
    return(NULL)
  }

  # One log file per worker (bounded number of files); also the checkpoint ledger
  file.log.loop = initLoopLog(path.log)

  pokaz('Accession', acc, file=file.log.loop, echo=echo.loop)
  
  # Lengths of chromosomes for the accession and reference
  chr.len = c()
  for(id in c(ref, acc)){
    file.chr.len = paste0(path.chr, id, '_chr_len.txt')  
    # pokaz(file.chr.len)
    if(file.exists(file.chr.len)){
      chr.len.id = read.table(file.chr.len, header=T)
      chr.len = rbind(chr.len, chr.len.id)  
    } else {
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
  
  # ---- Plot ----
  # Get ggplot with the synteny
  p <- plotSynAllChr(path.aln,
                     acc=acc,
                     ref=ref,
                     chr.len=chr.len)
  
  # Save
  pdf.name <- paste0(ref, "-", acc)
  # savePDF(p, path = path.plot, name = pdf.name)
  savePNG(p, path = path.plot, name = pdf.name)
  # saveRDS(p, paste0(path.plot, pdf.name, '.rds'))

  # ---- Checkpoint marker: accession fully processed ----
  markDone(acc, file=file.log.loop, echo=echo.loop)
}

# Rebuild the set of completed items from all worker logs (any core count)
done.set <- getDoneSet(path.log)
if(length(done.set) > 0){
  pokaz('Skip already done:', length(done.set), file=file.log.main, echo=echo.main)
}

if(num.cores == 1){
  assign('.worker.id', 1, envir = .GlobalEnv)   # stable single file core_1.log
  for(acc in accessions){
    loop.function(acc,
                  done.set = done.set,
                  echo.loop=echo.loop)
  }
} else {
  batch.size <- 2 * num.cores  # Define the batch size
  
  # Initialize a temporary list to store results
  tmp <- list()
  
  # Loop through accessions in batches
  for (start in seq(1, length(accessions), by = batch.size)) {
    
    end <- min(start + batch.size - 1, length(accessions))  # Define the end of the current batch
    batch.accessions <- accessions[start:end]  # Subset accessions for the current batch
    
    pokaz(batch.accessions, file=file.log.main, echo=echo.main)
    
    # Create and register a new cluster for the current batch
    myCluster <- makeCluster(num.cores, type = "PSOCK")
    registerDoParallel(myCluster)

    # Assign a stable worker id (1..N) to each worker -> bounded, reused file names
    parallel::clusterApply(myCluster, seq_len(num.cores),
                           function(i) assign('.worker.id', i, envir = .GlobalEnv))

    # Run parallel loop for accessions in the current batch
    batch.results <- foreach(acc = batch.accessions, .packages = c('crayon', 'ggplot2'), .verbose = FALSE) %dopar% {
      loop.function(acc, done.set = done.set, echo.loop = echo.loop)
    }
    
    tmp <- c(tmp, batch.results)  # Store the batch results in the main list
    
    stopCluster(myCluster)  # Stop the cluster after completing the batch
  }
}


pokaz('Done.',
      file=file.log.main, echo=echo.main)

