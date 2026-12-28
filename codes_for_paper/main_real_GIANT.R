###############################################################################
# Project: SumHEM
# Task: validation
# Sub-task: GIANT
###############################################################################

##### estimation (SumHEM)
require(dplyr)
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
sex = "male" # female, male, both_esxes
pheno = c("50_irnt","49_irnt","48_irnt","21001_irnt")
for (i in 1:length(pheno)) {
  phenoID = pheno[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,"/df_est_SumHEM.",sex,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.R", 
               " phenoID=",phenoID, " sex=",sex, 
               " file_est=",file_est, " file_out=",file_out, 
               " ws=",ws, " NCORES=",NCORES, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

##### estimation (LDpred)
require(dplyr)
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
sex = "male" # female, male, both_esxes
pheno = c("50_irnt","49_irnt","48_irnt","21001_irnt")
for (i in 1:length(pheno)) {
  phenoID = pheno[i]
  file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
  file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,"/df_est_LDpred.",sex,".",phenoID,".rds")
  cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.R", 
               " phenoID=",phenoID, " sex=",sex, 
               " file_est=",file_est, " file_out=",file_out, 
               " NCORES=",NCORES, 
               "\n")
  cat(cm, file = filename, append = TRUE)
}

## phenotype
# 50_irnt: Standing height
# 49_irnt: Hip circumference
# 48_irnt: Waist circumference
# 21001_irnt: Body mass index (BMI)
require(dplyr)
df_pheno_UKBGIANT <- data.frame(phenotype = "50_irnt", sex = "both_sexes", pheno_name = "Height", 
                                GIANT_file = "GIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR_excluding_UKB.gz") %>% 
  add_row(phenotype = "49_irnt", sex = "both_sexes", pheno_name = "Hip circumference", 
          GIANT_file = "GIANT_2015_HIP_COMBINED_EUR.txt.gz") %>% 
  add_row(phenotype = "49_irnt", sex = "female", pheno_name = "Hip circumference", 
          GIANT_file = "GIANT_2015_HIP_FEMALES_EUR.txt.gz") %>% 
  add_row(phenotype = "49_irnt", sex = "male", pheno_name = "Hip circumference", 
          GIANT_file = "GIANT_2015_HIP_MALES_EUR.txt.gz") %>% 
  add_row(phenotype = "48_irnt", sex = "both_sexes", pheno_name = "Waist circumference", 
          GIANT_file = "GIANT_2015_WC_COMBINED_EUR.txt.gz") %>% 
  add_row(phenotype = "48_irnt", sex = "female", pheno_name = "Waist circumference", 
          GIANT_file = "GIANT_2015_WC_FEMALES_EUR.txt.gz") %>% 
  add_row(phenotype = "48_irnt", sex = "male", pheno_name = "Waist circumference", 
          GIANT_file = "GIANT_2015_WC_MALES_EUR.txt.gz") %>% 
  add_row(phenotype = "21001_irnt", sex = "both_sexes", pheno_name = "BMI", 
          GIANT_file = "gwas_anthropometric_2015_BMI_EUR_combined.gz") %>% 
  add_row(phenotype = "21001_irnt", sex = "female", pheno_name = "BMI", 
          GIANT_file = "gwas_anthropometric_2015_BMI_EUR_females.gz") %>% 
  add_row(phenotype = "21001_irnt", sex = "male", pheno_name = "BMI", 
          GIANT_file = "gwas_anthropometric_2015_BMI_EUR_males.gz")
saveRDS(df_pheno_UKBGIANT, file = paste0("/Users/yyds/Documents/Projects/PRS/RRpred/UKBB/validation/res_for_GIANT/df_pheno_UKBGIANT.rds"))

## summary-level r2
require(dplyr)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/ldref_hm3/map.rds"))
df_pheno_UKBGIANT <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_GIANT/df_pheno_UKBGIANT.rds"))
df_r2 <- NULL
for (i in 1:nrow(df_pheno_UKBGIANT)) {
  paste0("GIANT r2 | i=",i,"/",nrow(df_pheno_UKBGIANT))
  phenoID = df_pheno_UKBGIANT$phenotype[i]
  sexID = df_pheno_UKBGIANT$sex[i]
  fileID = df_pheno_UKBGIANT$GIANT_file[i]
  ## UKB estimates
  require(dplyr)
  df_SumHEM_UKB <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sexID,"/df_est_SumHEM.",sexID,".",phenoID,".rds"))
  df_LDpred_UKB <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sexID,"/df_est_LDpred.",sexID,".",phenoID,".rds"))
  df_est <- df_SumHEM_UKB %>% rename("hv_SumHEM"="hv") %>% 
    select(rsid,chr,pos,sbeta,b_SumRR,Rb_SumRR,b_SumHEM,Rb_SumHEM,hv_SumHEM) %>% 
    inner_join(df_LDpred_UKB %>% select(rsid,chr,pos,b_inf_LDpred,Rb_inf_LDpred,b_auto_LDpred,Rb_auto_LDpred))
  ## GIANT gwas
  if (stringr::str_detect(fileID,"YENGO_2022")) {
    df_gwas_GIANT <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/GIANT/",fileID))
    df_gwas_GIANT <- df_gwas_GIANT %>% 
      rename("rsid"="RSID", "chr"="CHR", "pos"="POS", 
             "EA"="EFFECT_ALLELE", "OA"="OTHER_ALLELE", "MAF" = "EFFECT_ALLELE_FREQ", 
             "beta"="BETA", "se"="SE", "N"="N") %>% 
      select(rsid,chr,pos,EA,OA,MAF,beta,se,N)
  } else if (stringr::str_detect(fileID,"anthropometric_2015")) {
    df_gwas_GIANT <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/GIANT/",fileID))
    df_gwas_GIANT <- df_gwas_GIANT %>% 
      rename("rsid"="SNP", 
             "EA"="A1", "OA"="A2", "MAF" = "Freq1.Hapmap", 
             "beta"="b", "se"="se", "N"="N") %>% 
      select(rsid,EA,OA,MAF,beta,se,N)
  } else if (stringr::str_detect(fileID,"GIANT_2015")) {
    # df_gwas_GIANT <- readLines(gzfile(paste0("/opt/working/projects/prj_035_LDpredRR/GIANT/",fileID)))
    df_gwas_GIANT <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/GIANT/",fileID), skip = 8, 
                                       col.names = c("MarkerName","Allele1","Allele2","FreqAllele1HapMapCEU","b","se","p","N")) %>% 
      filter(!stringr::str_detect(MarkerName,"chr")) %>% 
      rename("rsid"="MarkerName", 
             "EA"="Allele1", "OA"="Allele2", "MAF" = "FreqAllele1HapMapCEU", 
             "beta"="b", "se"="se", "N"="N") %>% 
      select(rsid,EA,OA,MAF,beta,se,N)
    # 98 MarkerName Allele1 Allele2 FreqAllele1HapMapCEU b se p N
  }
  df_val <- df_gwas_GIANT %>% 
    inner_join(df_map %>% select(rsid,chr,pos,a0,a1)) %>% 
    arrange(chr,pos) %>% 
    mutate(beta_dire = case_when(a1==EA & a0==OA ~ 1,
                                 a0==EA & a1==OA ~ -1,
                                 TRUE ~ NA),
           beta = beta*beta_dire) %>% 
    mutate(beta = ifelse(is.na(beta),0,beta), 
           se = ifelse(is.na(se),1,se), 
           N = ifelse(is.na(N),median(df_gwas_GIANT$N,na.rm = TRUE),N), 
           scale = sqrt(beta^2+N*se^2), 
           sbeta = beta/scale)
  ## combined data
  df_data <- df_est %>% rename("b_gwas_est"="sbeta") %>% 
    select(rsid,chr,pos,b_gwas_est,b_SumRR,Rb_SumRR,b_SumHEM,Rb_SumHEM,hv_SumHEM,b_inf_LDpred,Rb_inf_LDpred,b_auto_LDpred,Rb_auto_LDpred) %>% 
    inner_join(df_val %>% rename("b_gwas_val"="sbeta") %>% select(rsid,chr,pos,b_gwas_val))
  ## summary-level r2
  df <- data.frame(phenotype = phenoID, sex = sexID, method = "SumHEM", 
                   r2 = as.numeric(df_data$b_SumHEM %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_SumHEM %*% df_data$Rb_SumHEM)) %>% 
    add_row(phenotype = phenoID, sex = sexID, method = "SumRR", 
            r2 = as.numeric(df_data$b_SumRR %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_SumRR %*% df_data$Rb_SumRR)) %>% 
    add_row(phenotype = phenoID, sex = sexID, method = "LDpred2-auto", 
            r2 = as.numeric(df_data$b_auto_LDpred %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_auto_LDpred %*% df_data$Rb_auto_LDpred)) %>% 
    add_row(phenotype = phenoID, sex = sexID, method = "LDpred2-inf", 
            r2 = as.numeric(df_data$b_inf_LDpred %*% df_data$b_gwas_val)^2/as.numeric(df_data$b_inf_LDpred %*% df_data$Rb_inf_LDpred))
  df_r2 <- rbind(df_r2,df)
  ## save
  # saveRDS(df_data, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_GIANT/combined_data/df_est_combined.",sexID,".",phenoID,".rds"))
}
saveRDS(df_r2, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_for_GIANT/df_r2.rds"))

