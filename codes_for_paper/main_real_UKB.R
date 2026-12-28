###############################################################################
# Project: SumHEM
# Task: validation
# Sub-task: UKB prediction
###############################################################################

##### match allele GWAS to LD
df_variants <- readRDS(paste0("/opt/ShaoYa/UKBB/BenNeale.ukb.round2/variants.rds"))
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/ldref_hm3/map.rds")) %>% 
  inner_join(df_variants %>% mutate(chr = as.integer(chr)) %>% 
               filter(chr%in%c(1:22)) %>% 
               rename("EA_gwas"="alt", "OA_gwas"="ref") %>% 
               select(rsid,chr,pos,EA_gwas,OA_gwas)) %>% 
  mutate(dire_gwas = case_when(a1==EA_gwas & a0==OA_gwas ~ 1,
                               a0==EA_gwas & a1==OA_gwas ~ -1,
                               TRUE ~ NA)) %>% 
  arrange(chr,pos) %>% 
  select()

##### estimation (SumHEM)
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
sex = "female"
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,"/df_est_SumHEM.",sex,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.R", 
               " phenoID=",phenoID, " sex=",sex, 
               " file_est=",file_est, " file_out=",file_out, 
               " ws=",ws, " NCORES=",NCORES, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### evaluation (SumHEM)
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
sex_est = "female"
sex_val = "male"
for (i in 1:nrow(df_pheno)) {
  # phenoID = "20002_1065"
  phenoID = df_pheno$phenotype[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex_est,"/df_est_SumHEM.",sex_est,".",phenoID,".rds")
  file_val = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex_val,"/df_gwas.",sex_val,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex_est,"/df_eval_SumHEM.",sex_est,".",phenoID,".rds")
  col_b_est = "b_SumHEM"
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate.R", 
               " phenoID=",phenoID, 
               " sex_est=",sex_est, " sex_val=",sex_val, 
               " file_est=",file_est, " col_b_est=",col_b_est, 
               " file_val=",file_val, " file_out=",file_out,
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### estimation (LDpred)
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
sex = "female"
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,"/df_est_LDpred.",sex,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.R", 
               " phenoID=",phenoID, " sex=",sex, 
               " file_est=",file_est, " file_out=",file_out, 
               " NCORES=",NCORES, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### evaluation (LDpred)
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
sex_est = "female"
sex_val = "male"
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex_est,"/df_est_LDpred.",sex_est,".",phenoID,".rds")
  file_val = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex_val,"/df_gwas.",sex_val,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex_est,"/df_eval_LDpred.",sex_est,".",phenoID,".rds")
  col_b_est = "b_auto_LDpred"
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate.R", 
               " phenoID=",phenoID, 
               " sex_est=",sex_est, " sex_val=",sex_val, 
               " file_est=",file_est, " col_b_est=",col_b_est, 
               " file_val=",file_val, " file_out=",file_out,
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### evaluation (adding info)
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate_add.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
sex_est = "female"
sex_val = "male"
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  ## LDpred
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex_est,"/df_est_LDpred.",sex_est,".",phenoID,".rds")
  file_eval = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex_est,"/df_eval_LDpred.",sex_est,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate_add.R", 
               " phenoID=",phenoID, 
               " sex_est=",sex_est, " sex_val=",sex_val, 
               " file_est=",file_est, " file_eval=",file_eval, 
               "\n")
  cat(cm, file = filename, append = TRUE)
  ## SumHEM
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex_est,"/df_est_SumHEM.",sex_est,".",phenoID,".rds")
  file_eval = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex_est,"/df_eval_SumHEM.",sex_est,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate_add.R", 
               " phenoID=",phenoID, 
               " sex_est=",sex_est, " sex_val=",sex_val, 
               " file_est=",file_est, " file_eval=",file_eval, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### summary pi
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
sex = "female"
df_pi_chr_sum <- NULL
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,"/df_est_LDpred.",sex,".",phenoID,".rds")
  if (!file.exists(file_est)) next
  df <- readRDS(file_est) %>% select(chr,M_chr,pi_auto_LDpred) %>% 
    distinct(chr, .keep_all = TRUE) %>% 
    mutate(Mcausal_chr = round(M_chr*pi_auto_LDpred))
  df_pi_chr_sum <- rbind(df_pi_chr_sum, 
                         data.frame(phenotype = phenoID, 
                                    pi_est = sum(df$Mcausal_chr)/sum(df$M_chr)))
}
saveRDS(df_pi_chr_sum, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pi_chr_sum.",sex,".rds"))

##### summary r2 h2
require(dplyr)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv"))
sex = "female"
df_eval_sum <- NULL
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  file_SumHEM = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex,"/df_eval_SumHEM.",sex,".",phenoID,".rds")
  file_LDpred = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex,"/df_eval_LDpred.",sex,".",phenoID,".rds")
  if (!file.exists(file_SumHEM) | !file.exists(file_LDpred)) next
  df_eval_SumHEM <- readRDS(file_SumHEM) %>% mutate(method = "SumHEM")
  df_eval_LDpred <- readRDS(file_LDpred) %>% mutate(method = "LDpred")
  df_eval_sum <- rbind(df_eval_sum, rbind(df_eval_SumHEM,df_eval_LDpred))
  rm(df_eval_SumHEM,df_eval_LDpred)
}
df_eval_sum <- df_eval_sum %>% mutate_if(is.factor,as.character)
saveRDS(df_eval_sum, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_eval_sum.",sex,".rds"))


