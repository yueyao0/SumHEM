###############################################################################
# Project: SumHEM
# Task: simulation | GWAS with different sample sizes
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
workpath <- gsub(x = args[grep(x = args, pattern = "workpath=")], pattern = "workpath=", replacement = "")
file_ind_train <- gsub(x = args[grep(x = args, pattern = "file_ind_train=")], pattern = "file_ind_train=", replacement = "")
file_ind_test <- gsub(x = args[grep(x = args, pattern = "file_ind_test=")], pattern = "file_ind_test=", replacement = "")

##### dependencies
require(dplyr)
require(Matrix)
if (length(file_ind_train)!=0) {
  ind_train <- readRDS(file_ind_train)
} else {
  ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
}
if (length(file_ind_test)!=0) {
  ind_test <- readRDS(file_ind_test)
} else {
  ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_test.rds"))
}
nSNP = readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/nSNP.rds"))
N_train = length(ind_train)
N_test = length(ind_test)
M = sum(nSNP)

##### parameters
h2 <- as.numeric(h2)
pi <- as.numeric(pi)
simID <- as.numeric(simID)

##### create direction
if (!fs::dir_exists(workpath)) fs::dir_create(workpath)

##### GWAS
st_ID = Sys.time()
{
  cat(paste0("========== GWAS | h2=",h2," pi=",pi," simID=",simID," ==========","\n"))
  # load the data
  y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
  # gwas
  b_gwas_train = b_gwas_se_train = b_gwas_test = b_gwas_se_test = NULL
  for (CHR in 1:22) {
    cat(paste0("GWAS CHR ", CHR, "/22","\t"))
    st_chr = Sys.time()
    obj.bigSNP <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".rds"))
    obj.bigSNP$genotypes$backingfile <- paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".bk")
    obj.bigSNP$genotypes$code256 <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed_codes/chr_",CHR,".rds"))$code256
    # train
    df_train <- bigstatsr::big_univLinReg(X = obj.bigSNP$genotypes, y.train = y_sim[ind_train], ind.train = ind_train, ncores = 1)
    b_gwas_train <- c(b_gwas_train, ifelse(is.na(df_train$estim), 0, df_train$estim))
    b_gwas_se_train <- c(b_gwas_se_train, ifelse(is.na(df_train$std.err), 1, df_train$std.err))
    # test
    df_test <- bigstatsr::big_univLinReg(X = obj.bigSNP$genotypes, y.train = y_sim[ind_test], ind.train = ind_test, ncores = 1)
    b_gwas_test <- c(b_gwas_test, ifelse(is.na(df_test$estim), 0, df_test$estim))
    b_gwas_se_test <- c(b_gwas_se_test, ifelse(is.na(df_test$std.err), 1, df_test$std.err))
    
    rm(obj.bigSNP,df_train,df_test)
    ed_chr = Sys.time()
    cat(paste0("Done !!! Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
  }
  # save
  if (!fs::dir_exists(paste0(workpath,"/res_gwas"))) fs::dir_create(paste0(workpath,"/res_gwas"))
  saveRDS(list(b_gwas = b_gwas_train, b_gwas_se = b_gwas_se_train), 
          file = paste0(workpath,"/res_gwas/ls_gwas_train_simID",simID,".rds"))
  saveRDS(list(b_gwas = b_gwas_test, b_gwas_se = b_gwas_se_test), 
          file = paste0(workpath,"/res_gwas/ls_gwas_test_simID",simID,".rds"))
  
  rm(y_sim,b_gwas_train,b_gwas_se_train,b_gwas_test,b_gwas_se_test)
}
ed_ID = Sys.time()
cat(paste0("GWAS is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))



