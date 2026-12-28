###############################################################################
# Project: SumHEM
# Task: UKB validation | evaluate r2 and h2 in summary statistics
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
phenoID <- gsub(x = args[grep(x = args, pattern = "phenoID=")], pattern = "phenoID=", replacement = "")
sex_est <- gsub(x = args[grep(x = args, pattern = "sex_est=")], pattern = "sex_est=", replacement = "")
sex_val <- gsub(x = args[grep(x = args, pattern = "sex_val=")], pattern = "sex_val=", replacement = "")
file_est <- gsub(x = args[grep(x = args, pattern = "file_est=")], pattern = "file_est=", replacement = "")
file_eval <- gsub(x = args[grep(x = args, pattern = "file_eval=")], pattern = "file_eval=", replacement = "")

require(dplyr)
st = Sys.time()
# data
cat(paste0("(",phenoID,") Adding info ...\n"))
df_est <- readRDS(file_est) %>% select(rsid,chr,pos,N,h2input,time)
df_eval <- readRDS(file_eval)
# add info
df_pheno_info <- data.table::fread(paste0("/opt/ShaoYa/UKBB/BenNeale.ukb.round2/phenotypes.",sex_val,".tsv.gz")) %>% 
  filter(phenotype==phenoID)
if (df_pheno_info$variable_type[1]=="binary") {
  df_eval <- df_eval %>% 
    mutate(N_val = 4/(1/df_pheno_info$n_controls[1]+1/df_pheno_info$n_cases[1]))
} else {
  df_eval <- df_eval %>% 
    mutate(N_val = df_pheno_info$n_non_missing[1])
}
df_eval <- df_eval %>% 
  mutate(N_est = df_est$N[1], h2input = df_est$h2input[1], time = df_est$time[1]) %>% 
  select(phenotype,sex_est,sex_val,N_est,N_val,h2input,time,h2_est,r2_est,r2_val)
# save
saveRDS(df_eval, file = file_eval)

ed = Sys.time()
cat(paste0("(",phenoID,") Evaluation is Done !!! Time ",difftime(ed,st,units="mins")," min \n"))














