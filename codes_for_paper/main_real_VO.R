###############################################################################
# Project: SumHEM
# Task: validation
# Sub-task: Viking/Orcades
###############################################################################

## SNP information
df_map = readRDS("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/map.rds")
df_snp = readRDS("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/snp.info.rds")
df = df_snp %>% 
  left_join(df_map %>% 
              rename("CHROM"="chr",
                     "POS"="pos",
                     "POS_hg17"="pos_hg17",
                     "POS_hg18"="pos_hg18",
                     "POS_hg38"="pos_hg38") %>% 
              mutate(POS_hg37 = POS) %>% 
              select(CHROM,POS,rsid,POS_hg17,POS_hg18,POS_hg37,POS_hg38))
saveRDS(df, file = "/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/snp.info.new.rds")

df_snp = readRDS("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/snp.info.new.rds")
EAF.b = readRDS("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/EAF.b.100-phes.rds")
df_EAF <- df_snp %>% select(CHROM,POS,rsid) %>% 
  mutate(EAF = EAF.b[,"EAF"])
saveRDS(df_EAF, file = "/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/df_EAF.rds")

##### estimation (SumHEM)
require(dplyr)
df_pheno_UKBEDI <- readRDS("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/df_pheno_UKBEDI.rds") %>% 
  distinct(UKB_ID, .keep_all = TRUE)
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
sex = "both_sexes"
for (i in 1:nrow(df_pheno_UKBEDI)) {
  phenoID = df_pheno_UKBEDI$UKB_ID[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/res_est_",sex,"/df_est_SumHEM.",sex,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.R", 
               " phenoID=",phenoID, " sex=",sex, 
               " file_est=",file_est, " file_out=",file_out, 
               " ws=",ws, " NCORES=",NCORES, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### estimation (LDpred)
require(dplyr)
df_pheno_UKBEDI <- readRDS("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/df_pheno_UKBEDI.rds") %>% 
  distinct(UKB_ID, .keep_all = TRUE)
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
sex = "both_sexes"
for (i in 1:nrow(df_pheno_UKBEDI)) {
  phenoID = df_pheno_UKBEDI$UKB_ID[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/res_est_",sex,"/df_est_LDpred.",sex,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.R", 
               " phenoID=",phenoID, " sex=",sex, 
               " file_est=",file_est, " file_out=",file_out, 
               " NCORES=",NCORES, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### UKB SNP effects
require(dplyr)
df_EAF <- readRDS("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/EAF_b/df_EAF.rds")
df_map <- readRDS("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/EAF_b/snp.info.new.rds") %>%
  inner_join(df_EAF)

UKB_ID <- unique(df_pheno_UKBEDI$UKB_ID)
EAF.b.path = "/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/EAF_b"
EAFb_SumHEM = EAFb_LDpred = EAFb_SumRR <- NULL
for (i in 1:length(UKB_ID)) {
  print(paste0("b matrix | i=",i,"/",length(UKB_ID)))
  phenoID <- UKB_ID[i]
  df_est_SumHEM <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/res_est_both_sexes/df_est_SumHEM.both_sexes.",phenoID,".rds"))
  df_est_LDpred <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_eddie/res_est_both_sexes/df_est_LDpred.both_sexes.",phenoID,".rds"))
  
  df_est <- df_map %>% 
    inner_join(df_est_SumHEM %>% 
                 rename("CHROM"="chr",
                        "POS"="pos") %>% 
                 select(CHROM,POS,rsid,scale,b_SumRR,b_SumHEM)) %>% 
    inner_join(df_est_LDpred %>% 
                 rename("CHROM"="chr",
                        "POS"="pos") %>% 
                 select(CHROM,POS,rsid,b_auto_LDpred))
  
  EAFb_SumHEM <- cbind(EAFb_SumHEM, matrix(df_est$b_SumHEM, ncol = 1))
  EAFb_LDpred <- cbind(EAFb_LDpred, matrix(df_est$b_auto_LDpred, ncol = 1))
  EAFb_SumRR <- cbind(EAFb_SumRR, matrix(df_est$b_SumRR, ncol = 1))
}
## b
{
  EAFb_SumHEM <- cbind(matrix(df_est$EAF, ncol = 1), EAFb_SumHEM)
  colnames(EAFb_SumHEM) <- c("EAF",UKB_ID)
  saveRDS(EAFb_SumHEM, file = paste0(EAF.b.path,"/EAFb_SumHEM.rds"))
  
  EAFb_LDpred <- cbind(matrix(df_est$EAF, ncol = 1), EAFb_LDpred)
  colnames(EAFb_LDpred) <- c("EAF",UKB_ID)
  saveRDS(EAFb_LDpred, file = paste0(EAF.b.path,"/EAFb_LDpred.rds"))
  
  EAFb_SumRR <- cbind(matrix(df_est$EAF, ncol = 1), EAFb_SumRR)
  colnames(EAFb_SumRR) <- c("EAF",UKB_ID)
  saveRDS(EAFb_SumRR, file = paste0(EAF.b.path,"/EAFb_SumRR.rds"))
}

##### functions of PRS calculation
{
  check.plink.files <- function(cur.chrom, bed.file.pattern='./chr@.bed'){
    if(cur.chrom==23 || cur.chrom=='23' || cur.chrom=='X'){
      bed.file.23 <- gsub('@', '23', bed.file.pattern)
      bed.file.X <- gsub('@', 'X', bed.file.pattern)
      cur.chrom <- 23
      if(file.exists(bed.file.23)){
        bed.file <- bed.file.23
      }else if(file.exists(bed.file.X)){
        bed.file <- bed.file.X
      }else{
        bed.file <- NA
      }
    }else{
      cur.chrom <- as.numeric(cur.chrom)
      bed.file <- gsub('@', cur.chrom, bed.file.pattern)
      if(!file.exists(bed.file)){
        bed.file <- NA
      }
    }
    
    ## check .bim file
    bim.file <- gsub('.bed$', '.bim', bed.file)
    fam.file <- gsub('.bed$', '.fam', bed.file)
    if(!file.exists(bim.file)) bim.file <- NA
    if(!file.exists(fam.file)) fam.file <- NA
    if(any(is.na(c(bed.file, bim.file, fam.file)))){
      return(NULL)
    }
    return(bed.file)
  }
  
  calc.PRS <- function(kept.snps, bed.file, fill.missing=c('mean', 'EAF')){
    ## bed.file.pattern: path to the bed file
    ## kept.snps: a data.frame with columns of 'rsid', 'EA', 'OA', 'EAF', and 'b1', 'b2', 'b3', ...
    ## fill.missing: a string of 'EAF' and/or 'mean' to fill missing genotype with 'EAF' column or mean frequency from genotype data
    fill.missing <- match.arg(fill.missing)
    
    ## remove duplicated rsids
    idx.dup <- duplicated(kept.snps$rsid)
    if(any(idx.dup)){
      message('Duplicated rsids in kept.snps are removed.')
      kept.snps <- kept.snps[!idx.dup, ]
    }
    row.names(kept.snps) <- kept.snps$rsid
    
    direc <- rep(c(1, -1), each=nrow(kept.snps))
    names(direc) <- c(
      paste0(kept.snps$rsid, ':', kept.snps$EA, ':', kept.snps$OA),
      paste0(kept.snps$rsid, ':', kept.snps$OA, ':', kept.snps$EA)
    )
    
    bim <- read.table(gsub('.bed$', '.bim', bed.file), header = FALSE, stringsAsFactors = FALSE) # match SNP with POS
    colnames(bim) <- c('CHROM','snp','cm','POS','A1','A2')
    bim$i <- seq_len(nrow(bim))
    bim <- merge(bim,kept.snps[,c("CHROM","POS","rsid")])
    bim <- bim[,c('rsid', 'A1', 'A2', 'i')]
    bim <- bim[bim$rsid %in% kept.snps$rsid, ]
    
    ## remove duplicated rsids
    idx.dup <- duplicated(bim$rsid)
    if(any(idx.dup)){
      message('Duplicated rsids in .bim file are removed.')
      bim <- bim[!idx.dup, ]
    }
    bim$snp <- paste0(bim$rsid, ':', bim$A1, ':', bim$A2)
    bim <- bim[bim$snp %in% names(direc), ]
    bim$direc <- direc[bim$snp]
    
    ## remove duplicated rsids
    idx.dup <- duplicated(bim$rsid)
    if(any(idx.dup)){
      message('Duplicated rsids in .bim file are removed.')
      bim <- bim[!idx.dup, ]
    }
    
    i.snps <- bim$i
    if(nrow(bim)==0){
      warning('No SNPs for PRS are found in the bed file: ', bed.file)
      return(NULL)
    }
    ## read bed file
    bed <- suppressMessages(BEDMatrix::BEDMatrix(bed.file, simple_names = TRUE))
    X <- as.matrix(bed[, i.snps, drop=F])  # N samples x M SNPs
    colnames(X) <- bim$rsid
    rownames(X) <- rownames(bed)
    idx.change.col <- bim$direc==-1
    X[, idx.change.col] <- 2 - X[, idx.change.col]
    
    ## fill missing genotypes
    if(fill.missing=='EAF'){
      fill.cnt <- kept.snps$EAF * 2
      names(fill.cnt) <- kept.snps$rsid
      fill.cnt <- fill.cnt[bim$rsid]
    }else if(fill.missing=='mean'){
      fill.cnt <- colMeans(X, na.rm=TRUE)
      fill.cnt[is.na(fill.cnt)] <- 0
    }else{
      stop('fill.missing should be either "EAF" or "mean".')
    }
    fill.mat <- t(t(is.na(X)) * fill.cnt)
    X[is.na(X)] <- 0
    X <- X + fill.mat
    
    b <- kept.snps[colnames(X), , drop=F]
    b <- b[, setdiff(colnames(b), c('CHROM', 'POS', 'rsid', 'EA', 'OA', 'EAF')), drop=FALSE] # M SNPs x K traits
    b <- as.matrix(b)
    b[is.na(b)] <- 0
    
    PRS <- X %*% b # N samples x K traits
    return(PRS)
  }
  
  match.PRS.samples <- function(PRS, samples){
    PRS <- PRS[intersect(samples, rownames(PRS)), , drop=FALSE]
    PRS.match <- matrix(NA, nrow=length(samples), ncol=ncol(PRS))
    rownames(PRS.match) <- samples
    colnames(PRS.match) <- colnames(PRS)
    PRS.match[rownames(PRS), ] <- PRS
    PRS.match[is.na(PRS.match)] <- mean(PRS.match, na.rm=TRUE)
    return(PRS.match)
  }
  
  PRS.chr <- function(cur.chrom, kept.snps, kept.samples=NULL, bed.file.pattern='./chr@.bed', fill.missing=c('mean', 'EAF'), chunk.size=1000, mc.cores=1){
    kept.snps <- kept.snps[kept.snps$CHROM==cur.chrom, ]
    
    bed.file <- check.plink.files(cur.chrom, bed.file.pattern)
    if(is.null(bed.file)){
      warning('PLINK files (.bed + .bim + .fam) are missing for chr', cur.chrom, '. Skip this chromosome.')
      return(NULL)
    }
    if(is.null(kept.samples)){
      kept.samples <- read.table(gsub('.bed$', '.fam', bed.file), header = FALSE, stringsAsFactors = FALSE)[,1]
    }
    kept.samples <- as.character(unlist(kept.samples))
    
    bim.rsids <- read.table(gsub('.bed$', '.bim', bed.file), header = FALSE, stringsAsFactors = FALSE)
    colnames(bim.rsids) <- c('CHROM','snp','cm','POS','A1','A2')
    bim.rsids <- merge(bim.rsids,kept.snps[,c("CHROM","POS","rsid")])
    bim.rsids <- as.character(unlist(bim.rsids$rsid))
    
    kept.snps <- kept.snps[kept.snps$rsid %in% bim.rsids, ]
    M <- nrow(kept.snps)
    if(M==0){
      warning('No SNPs for PRS are found on chromosome ', cur.chrom)
      return(NULL)
    }
    chunks <- seq_len(ceiling(M/chunk.size))
    
    PRS <- parallel::mclapply(
      chunks,
      function(i){
        idx.start <- (i-1) * chunk.size + 1
        idx.end <- min(i * chunk.size, M)
        kept.snps.cur <- kept.snps[idx.start:idx.end, ]
        message('Calculating PRS for ', idx.start, '-', idx.end, ' SNPs on chromosome ', cur.chrom)
        PRS.cur <- calc.PRS(kept.snps.cur, bed.file, fill.missing)
        match.PRS.samples(PRS.cur, kept.samples)
      },
      mc.cores=mc.cores
    )
    if(all(sapply(PRS, is.null))){
      return(NULL)
    }
    PRS <- Reduce('+', PRS)
    if(!is.matrix(PRS)) PRS <- matrix(PRS, ncol=1)
    rownames(PRS) <- kept.samples
    return(PRS)
  }
  
  PRS.wg <- function(
    EAF.b.rds='./data/EAF.b.100-phes.rds',
    snp.info.rds='./data/snp.info.rds',
    bed.file.pattern='./test-bed/test-chr@.bed',
    fill.missing=c('mean', 'EAF'),
    chunk.size=1000, mc.cores=1, PRS.name=NULL){
    #### PRS for whole genome ####
    ## EAF.b.rds: path to the RDS file with EAF and b for PRS calculation
    ## snp.info.rds: path to the RDS file with SNP information
    ## bed.file.pattern: a pattern of bed file names, e.g., './chr@.bed', where '@' is replaced by chromosome number
    ## fill.missing: a string of 'EAF' and/or 'mean' to fill missing genotype with 'EAF' column or mean frequency from genotype data
    ## chunk.size: max number of SNPs to be read from bed file in each chunk
    ## mc.cores: number of cores for parallel computing
    ## PRS.name: name of the PRS column in the output
    
    snp.info <- readRDS(snp.info.rds)
    snp.info$POS <- snp.info$POS_hg38 # match SNP with POS_hg38
    snp.info <- snp.info[,c("CHROM","POS","rsid","EA","OA")]
    
    kept.snps <- cbind(snp.info, readRDS(EAF.b.rds))
    chroms <- unique(kept.snps$CHROM)
    
    bed.files <- lapply(chroms, check.plink.files, bed.file.pattern)
    idx.null <- sapply(bed.files, is.null)
    if(any(idx.null)){
      missing.chroms <- paste0(chroms[idx.null], collapse=', ')
      warning('Skip chromosomes [', missing.chroms, '] due to missing PLINK files.')
      chroms <- chroms[!idx.null]
      bed.files <- bed.files[!idx.null]
    }
    
    kept.samples <- read.table(gsub('.bed$', '.fam', bed.files[1]), header = FALSE, stringsAsFactors = FALSE)[,1]
    kept.samples <- as.character(unlist(kept.samples))
    
    PRS <- NULL
    for(cur.chrom in chroms){
      PRS.cur <- PRS.chr(cur.chrom, kept.snps, kept.samples, bed.file.pattern, fill.missing, chunk.size, mc.cores)
      if(is.null(PRS.cur)){
        next
      }
      PRS.cur <- match.PRS.samples(PRS.cur, kept.samples)
      if(is.null(PRS)){
        PRS <- PRS.cur
      }else{
        PRS <- PRS + PRS.cur
      }
    }
    if(is.null(PRS)){
      warning('No SNP is found for PRS calculation.')
      return(NULL)
    }
    if(!is.null(PRS.name)) colnames(PRS) <- PRS.name
    return(PRS)
  }
}
# install.packages("BEDMatrix")
# install.packages("parallel")
# require(BEDMatrix)
# require(parallel)

##### PRS calculation
snp.info.rds = "/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/EAF_b/snp.info.rds"
fill.missing = "EAF"
chunk.size = 1e4
mc.cores = 1
EAF.b.path = "/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/EAF_b"
PRS.path = "/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/res_PRS"
for (cohort in c("orcades","viking")) {
  cohort = "viking"
  bed.file.pattern = paste0("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/",cohort,"/mybed/",cohort,"_chr_@.bed")
  for (method in c("SumHEM","LDpred","SumRR")) {
    print(paste0("PRS calculation | ",cohort," | ",method))
    EAF.b.rds = paste0(EAF.b.path,"/EAFb_",method,".rds")
    t0 <- Sys.time()
    PRS <- NULL
    PRS <- PRS.wg(
      EAF.b.rds = EAF.b.rds,
      snp.info.rds = snp.info.rds,
      bed.file.pattern = bed.file.pattern,
      fill.missing = fill.missing,
      chunk.size = chunk.size,
      mc.cores = mc.cores,
      PRS.name = NULL
    )
    saveRDS(PRS, file = paste0(PRS.path,"/PRS_",cohort,"_",method,".rds"))
    t1 <- Sys.time()
    print(t1-t0)
  }
}

##### PRS results
require(dplyr)
PRS.path = "/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/res_PRS"
output.path = "/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/output"
df_PRS <- NULL
for (cohort in c("orcades","viking")) {
  for (method in c("SumHEM","LDpred","SumRR")) {
    PRS <- readRDS(paste0(PRS.path,"/PRS_",cohort,"_",method,".rds"))
    df <- as.data.frame(PRS, row.names = FALSE) %>% 
      mutate(ID = rownames(PRS), 
             cohort = cohort, 
             method = method)
    df_PRS <- rbind(df_PRS, df)
  }
}
saveRDS(df_PRS, file = paste0(output.path,"/df_PRS.rds"))

##### r2 results
require(dplyr)
df_pheno_UKBEDI <- readRDS(paste0("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/df_pheno_UKBEDI.rds"))
df_pheno_info_orcades <- readRDS("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/output/df_pheno_info_orcades.rds")
df_pheno_info_viking <- readRDS("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/output/df_pheno_info_viking.rds")
df_pheno_orcades <- data.table::fread("/gpfs/igmmfs01/eddie/wilson-lab/data/base_data/orcades/phenotypes/orcades_base_phenotypes.tsv")
df_pheno_viking <- data.table::fread("/gpfs/igmmfs01/eddie/wilson-lab/data/base_data/viking/phenotypes/viking_base_phenotypes.tsv")
df_PRS <- readRDS("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/output/df_PRS.rds")
df_r2 <- NULL
for (cohortID in c("orcades","viking")) {
  df_pheno_info <- NULL
  {
    if (cohortID=="orcades") {
      df_pheno_info <- df_pheno_info_orcades
    } else if (cohortID=="viking") {
      df_pheno_info <- df_pheno_info_viking
    }
    df_pheno_info <- df_pheno_info %>% 
      rename("EDI_ID"="phenotype", 
             "EDI_N"="n_complete_samples") %>% 
      select(EDI_ID,EDI_N) %>% 
      filter(EDI_N!=0) %>% 
      inner_join(df_pheno_UKBEDI)
  }
  df_pheno <- NULL
  {
    if (cohortID=="orcades") {
      df_pheno <- df_pheno_orcades
    } else if (cohortID=="viking") {
      df_pheno <- df_pheno_viking
    }
    df_pheno <- df_pheno %>% 
      rename("ID"="iid") %>% 
      select(ID,sex,age,all_of(unique(df_pheno_info$EDI_ID)),
             all_of(paste0("pc",1:10)))
  }
  for (methodID in c("SumHEM","LDpred","SumRR")) {
    for (i in 1:nrow(df_pheno_info)) {
      print(paste0("r2 | ",cohortID," | ",methodID," | i=",i,"/",nrow(df_pheno_info)))
      
      UKB_ID <- df_pheno_info$UKB_ID[i]
      EDI_ID <- df_pheno_info$EDI_ID[i]
      df_data <- df_PRS %>% filter(cohort==cohortID & method==methodID) %>% 
        rename("PRS" = all_of(UKB_ID)) %>% 
        select(ID,cohort,method,PRS) %>% 
        inner_join(df_pheno %>% rename("y" = all_of(EDI_ID)) %>% 
                     select(ID,sex,age,y,all_of(paste0("pc",1:10)))) %>% 
        na.omit()
      
      model0 <- lm(y ~ 1 + sex + age + I(age^2) + sex*age + sex*I(age^2) + 
                     pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10, 
                   data = df_data)
      model <- lm(model0$residuals ~ 1 + df_data$PRS)
      model1 <- lm(y ~ 1 + sex + age + I(age^2) + sex*age + sex*I(age^2) + 
                     pc1 + pc2 + pc3 + pc4 + pc5 + pc6 + pc7 + pc8 + pc9 + pc10 + PRS, 
                   data = df_data)
      RSS0 <- sum(residuals(model0)^2)
      RSS1 <- sum(residuals(model1)^2)
      
      df_r2 <- rbind(df_r2,
                     data.frame(cohort = cohortID,
                                method = methodID,
                                UKB_ID = UKB_ID,
                                EDI_ID = EDI_ID,
                                EDI_N = nrow(df_data),
                                r2_null = ifelse(nrow(df_data)==0,NA,summary(model0)$r.squared),
                                r2 = ifelse(nrow(df_data)==0,NA,summary(model)$r.squared),
                                r2_partial = ifelse(nrow(df_data)==0,NA,as.numeric((RSS0-RSS1)/RSS0)),
                                cor_PRS = ifelse(nrow(df_data)==0,NA,cor(df_data$y,df_data$PRS)),
                                cor = ifelse(nrow(df_data)==0,NA,cor(model0$residuals, df_data$PRS)),
                                stringsAsFactors = FALSE
                     ))
    }
  }
}
df_r2 <- as.data.frame(df_r2)
saveRDS(df_r2, file = paste0("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/output/df_r2.rds"))

##### GWAS pheno
require(dplyr)
df_pheno_orcades <- data.table::fread("/gpfs/igmmfs01/eddie/wilson-lab/data/base_data/orcades/phenotypes/orcades_base_phenotypes.tsv")
df_pheno_viking <- data.table::fread("/gpfs/igmmfs01/eddie/wilson-lab/data/base_data/viking/phenotypes/viking_base_phenotypes.tsv")
df_pheno_info <- readRDS("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/output/df_r2.rds") %>% 
  distinct(cohort,EDI_ID)
for (i in 1:nrow(df_pheno_info)) {
  cohortID = df_pheno_info$cohort[i]
  phenoID = df_pheno_info$EDI_ID[i]
  df_pheno <- NULL
  {
    if (cohortID=="orcades") {
      df_pheno <- df_pheno_orcades
    } else if (cohortID=="viking") {
      df_pheno <- df_pheno_viking
    }
    df_pheno <- df_pheno %>% 
      rename("y" = all_of(phenoID)) %>% 
      select(iid,sex,age,y,all_of(paste0("pc",1:10))) %>% 
      na.omit()
  }
  df_pheno$y <- scale(df_pheno$y)
  write.table(df_pheno %>% select(iid,y), row.names = FALSE, col.names = TRUE,
              file = paste0("/gpfs/igmmfs01/eddie/wilson-lab/projects/prj_977_SumHEM/res_pheno/pheno_file/pheno.",cohortID,".",phenoID,".txt"))
}

##### summary-level r2
require(dplyr)
df_pheno_info <- readRDS("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/output/df_r2.rds") %>% distinct(cohort,UKB_ID,EDI_ID)
df_map <- readRDS(paste0("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/EAF_b/snp.info.rds"))
df_r2 <- NULL
for (i in 1:nrow(df_pheno_info)) {
  paste0("Eddie summary-level r2 | i = ",i,"/",nrow(df_pheno_info))
  cohortID = df_pheno_info$cohort[i]
  UKB_ID = df_pheno_info$UKB_ID[i]
  EDI_ID = df_pheno_info$EDI_ID[i]
  ## estimates & gwas
  df_est_SumHEM <- readRDS(paste0("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/res_est_both_sexes/df_est_SumHEM.both_sexes.",UKB_ID,".rds"))
  df_est_LDpred <- readRDS(paste0("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/res_est_both_sexes/df_est_LDpred.both_sexes.",UKB_ID,".rds"))
  df_est <- df_est_SumHEM %>% rename("hv_SumHEM"="hv") %>% 
    select(rsid,chr,pos,sbeta,b_SumRR,Rb_SumRR,b_SumHEM,Rb_SumHEM,hv_SumHEM) %>% 
    inner_join(df_est_LDpred %>% select(rsid,chr,pos,b_auto_LDpred,Rb_auto_LDpred)) %>% 
    inner_join(df_map %>% rename("chr"="CHROM","pos"="POS") %>% 
                 select(rsid,chr,pos)) %>% 
    arrange(chr,pos)
  ## validation gwas
  df_gwas_val <- data.table::fread(paste0("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/res_gwas/",cohortID,".",EDI_ID,".tsv.gz"))
  df_val <- df_gwas_val %>% 
    rename("MAF"="freq1",
           "beta"="beta1",
           "N"="n") %>% 
    select(rsid,chr,pos,a0,a1,MAF,beta,se,N) %>% 
    inner_join(df_map %>% 
                 rename("chr"="CHROM",
                        "pos"="POS") %>% 
                 select(rsid,chr,pos,OA,EA)) %>% 
    arrange(chr,pos) %>% 
    mutate(beta_dire = case_when(a1==EA & a0==OA ~ 1,
                                 a0==EA & a1==OA ~ -1,
                                 TRUE ~ NA),
           beta = beta*beta_dire) %>% 
    mutate(beta = ifelse(is.na(beta),0,beta), 
           se = ifelse(is.na(se),1,se), 
           N = ifelse(is.na(N),median(df_gwas_val$N,na.rm = TRUE),N), 
           scale = sqrt(beta^2+N*se^2), 
           sbeta = beta/scale)
  ## combined data
  df_data <- df_est %>% rename("b_gwas_est"="sbeta") %>% 
    select(rsid,chr,pos,b_gwas_est,
           b_SumRR,Rb_SumRR,
           b_SumHEM,Rb_SumHEM,hv_SumHEM,
           b_auto_LDpred,Rb_auto_LDpred) %>% 
    inner_join(df_val %>% rename("b_gwas_val"="sbeta") %>% select(rsid,chr,pos,b_gwas_val))
  ## summary-level r2
  df <- data.frame(cohort = cohortID, UKB_ID = UKB_ID, EDI_ID = EDI_ID, method = "SumHEM", 
                   r2 = as.numeric(df_data$b_SumHEM %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_SumHEM %*% df_data$Rb_SumHEM)) %>% 
    add_row(cohort = cohortID, UKB_ID = UKB_ID, EDI_ID = EDI_ID, method = "SumRR", 
            r2 = as.numeric(df_data$b_SumRR %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_SumRR %*% df_data$Rb_SumRR)) %>% 
    add_row(cohort = cohortID, UKB_ID = UKB_ID, EDI_ID = EDI_ID, method = "LDpred2-auto", 
            r2 = as.numeric(df_data$b_auto_LDpred %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_auto_LDpred %*% df_data$Rb_auto_LDpred))
  df_r2 <- rbind(df_r2,df)
  rm(df_est_SumHEM,df_est_LDpred,df_est,df_gwas_val,df_val,df_data)
}
saveRDS(df_r2, file = paste0("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_eddie/output/df_r2_summary_level.rds"))
