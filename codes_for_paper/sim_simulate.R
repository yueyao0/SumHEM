###############################################################################
# Project: SumHEM
# Task: simulation | simulate SNP effects and phenotype & GWAS
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
SNP_model <- gsub(x = args[grep(x = args, pattern = "SNP_model=")], pattern = "SNP_model=", replacement = "")
workpath <- gsub(x = args[grep(x = args, pattern = "workpath=")], pattern = "workpath=", replacement = "")

##### dependencies
require(dplyr)
require(Matrix)
ind_train = readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
ind_test = readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_test.rds"))
nSNP = readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/nSNP.rds"))
N_train = length(ind_train)
N_test = length(ind_test)
M = sum(nSNP)

##### parameters
h2 <- as.numeric(h2)
pi <- as.numeric(pi)
simID <- as.numeric(simID)
if (length(SNP_model)==0) SNP_model <- "GCTA"

##### create direction
if (!fs::dir_exists(workpath)) fs::dir_create(workpath)

##### simulation
st_ID = Sys.time()
{
  cat(paste0("========== simulate effects and phenotype | h2=",h2," pi=",pi," simID=",simID," ==========","\n"))
  if (SNP_model=="LDAK") {
    ## true SNP effects (LDAK)
    df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM/map.rds"))
    alpha <- -0.25
    maf <- df_map$maf
    ld <- df_map$ld
    var_beta <- (maf*(1-maf))^alpha/ld
    b_true <- numeric(M)
    Mcausal <- round(M*pi)
    ind_causal <- sort(sample(1:M, size = Mcausal))
    b_true[ind_causal] <- rnorm(n = Mcausal, mean = 0, sd = sqrt(h2*var_beta[ind_causal]/sum(var_beta[ind_causal])))
  } else {
    ## true SNP effects (GCTA)
    b_true <- numeric(M)
    Mcausal <- M*pi
    ind_causal <- sort(sample(1:M, size = Mcausal))
    b_true[ind_causal] <- rnorm(n = Mcausal, mean = 0, sd = sqrt(h2/Mcausal))
  }
  df_beta <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds")) %>%
    mutate(b_true = b_true)
  # genetic components
  y_gen <- numeric(N_train+N_test)
  for (CHR in 1:22) {
    cat(paste0("simulation CHR ", CHR, "/22","\t"))
    st_chr = Sys.time()
    obj.bigSNP <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".rds"))
    obj.bigSNP$genotypes$backingfile <- paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".bk")
    obj.bigSNP$genotypes$code256 <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed_codes/chr_",CHR,".rds"))$code256
    sG_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_scaled/sG_train_chr", CHR, ".rds"))
    sG_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_scaled/sG_test_chr", CHR, ".rds"))
    df_beta_chr <- df_beta %>% filter(chr == CHR)
    y_gen[ind_train] <- y_gen[ind_train] + 
      bigstatsr::big_prodVec(X = obj.bigSNP$genotypes, ind.row = ind_train, y.col = df_beta_chr$b_true, 
                             center = sG_train$center, scale = sG_train$scale, ncores = 1)
    y_gen[ind_test] <- y_gen[ind_test] + 
      bigstatsr::big_prodVec(X = obj.bigSNP$genotypes, ind.row = ind_test, y.col = df_beta_chr$b_true, 
                             center = sG_test$center, scale = sG_test$scale, ncores = 1)
    rm(obj.bigSNP,sG_train,sG_test,df_beta_chr)
    ed_chr = Sys.time()
    cat(paste0("Done !!! Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
  }
  # phenotype
  y_env <- rnorm(n = length(y_gen), mean = 0, sd = sqrt(1-h2))
  y_sim <- y_gen + y_env
  # save
  if (!fs::dir_exists(paste0(workpath,"/res_true"))) fs::dir_create(paste0(workpath,"/res_true"))
  saveRDS(ind_causal, file = paste0(workpath,"/res_true/ind_causal_simID",simID,".rds"))
  saveRDS(b_true, file = paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
  saveRDS(y_sim, file = paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
  saveRDS(y_gen, file = paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
  saveRDS(y_env, file = paste0(workpath,"/res_true/y_env_simID",simID,".rds"))
  
  rm(df_beta,ind_causal,b_true,y_sim,y_gen,y_env)
}
ed_ID = Sys.time()
cat(paste0("Simulation is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))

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



