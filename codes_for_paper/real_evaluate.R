###############################################################################
# Project: SumHEM
# Task: UKB validation | evaluate r2 and h2 in summary statistics
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
phenoID <- gsub(x = args[grep(x = args, pattern = "phenoID=")], pattern = "phenoID=", replacement = "")
sex_est <- gsub(x = args[grep(x = args, pattern = "sex_est=")], pattern = "sex_est=", replacement = "")
sex_val <- gsub(x = args[grep(x = args, pattern = "sex_val=")], pattern = "sex_val=", replacement = "")
file_est <- gsub(x = args[grep(x = args, pattern = "file_est=")], pattern = "file_est=", replacement = "")
col_b_est <- gsub(x = args[grep(x = args, pattern = "col_b_est=")], pattern = "col_b_est=", replacement = "")
file_val <- gsub(x = args[grep(x = args, pattern = "file_val=")], pattern = "file_val=", replacement = "")
file_out <- gsub(x = args[grep(x = args, pattern = "file_out=")], pattern = "file_out=", replacement = "")
LD_path <- gsub(x = args[grep(x = args, pattern = "LD_path=")], pattern = "LD_path=", replacement = "")
matchEA <- gsub(x = args[grep(x = args, pattern = "matchEA=")], pattern = "matchEA=", replacement = "")

require(dplyr)
st = Sys.time()
## parameter
if (length(LD_path)==0) LD_path <- "/opt/working/projects/prj_035_LDpredRR/ldref_hm3"
if (length(matchEA)!=0) {
  matchEA <- as.logical(matchEA)
} else {
  matchEA <- FALSE
}

## data
cat(paste0("(",phenoID,") Loading estimation results ...\n"))
{
  df_est <- readRDS(file_est) %>% 
    select(rsid,chr,pos,N,h2input,time,sbeta,
           all_of(col_b_est),all_of(paste0("R",col_b_est))) %>% 
    rename("b_est" = all_of(col_b_est), 
           "Rb_est" = all_of(paste0("R",col_b_est)))
}
cat(paste0("(",phenoID,") Loading validation GWAS ...\n"))
{
  df_val <- readRDS(file_val)
  df_pheno_info <- data.table::fread(paste0("/opt/ShaoYa/UKBB/BenNeale.ukb.round2/phenotypes.",sex_val,".tsv.gz")) %>% 
    filter(phenotype==phenoID)
  if (df_pheno_info$variable_type[1]=="binary") {
    df_val <- df_val %>% 
      mutate(N = 4/(1/df_pheno_info$n_controls[1]+1/df_pheno_info$n_cases[1]))
  } else {
    df_val <- df_val %>% 
      mutate(N = n_complete_samples)
  }
  if (matchEA==TRUE) {
    df_map <- readRDS(paste0(LD_path,"/map.rds"))
    df_val <- df_val %>% 
      inner_join(df_map %>% select(rsid,chr,pos,dire_gwas)) %>% 
      mutate(beta = beta*dire_gwas) %>% 
      select(-c("dire_gwas"))
    # df_val <- df_val %>% 
    #   select(rsid,chr,pos,beta,se,N,EA,OA) %>% 
    #   inner_join(df_map %>% select(rsid,chr,pos,A1,A2)) %>% 
    #   mutate(beta_dire = case_when(A2==EA & A1==OA ~ 1,
    #                                A1==EA & A2==OA ~ -1,
    #                                TRUE ~ NA), 
    #          beta = beta*beta_dire)
  }
  df_val <- df_val %>% 
    select(rsid,chr,pos,beta,se,N) %>% 
    right_join(df_est %>% select(rsid,chr,pos)) %>% 
    mutate(na_SNP = is.na(beta), 
           beta = ifelse(is.na(beta),0,beta), 
           se = ifelse(is.na(se),1,se), 
           N = ifelse(is.na(N),median(df_val$N,na.rm=TRUE),N), 
           scale = sqrt(beta^2+N*se^2), 
           sbeta = beta/scale)
}
## r2 & h2
cat(paste0("(",phenoID,") Evaluating ...\n"))
df_eval <- data.frame(phenotype = phenoID, 
                      sex_est = sex_est, sex_val = sex_val, 
                      N_est = df_est$N[1], N_val = df_val$N[1], 
                      h2input = df_est$h2input[1], time = df_est$time[1], 
                      h2_est = as.numeric(df_est$b_est %*% df_est$Rb_est), 
                      r2_val = as.numeric(df_est$b_est %*% df_val$sbeta)^2/as.numeric(df_est$b_est %*% df_est$Rb_est))
## save
saveRDS(df_eval, file = file_out)
rm(df_est,df_val)
ed = Sys.time()
cat(paste0("(",phenoID,") Evaluation is Done !!! Time ",difftime(ed,st,units="mins")," min \n"))














