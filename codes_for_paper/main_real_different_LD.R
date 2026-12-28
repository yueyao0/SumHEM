###############################################################################
# Project: SumHEM
# Task: validation
# Sub-task: different LD
###############################################################################

##### SNP info for LD (female)
require(dplyr)
ls_file <- list.files("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/genotype", pattern = ".bim")
df_map <- NULL
for (i in 1:length(ls_file)) {
  df <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/genotype/",ls_file[i]))
  colnames(df) <- c("chr","rsid","genetic.dist","pos","A1","A2")
  df_map <- rbind(df_map,df)
}
df_map <- df_map %>% arrange(chr,pos)
saveRDS(df_map, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_map_LD_UKB.rds"))

##### construct LD for UKB (female)
require(dplyr)
df_fam <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/genotype/G_chr22.fam"))
colnames(df_fam) <- c("family.ID","sample.ID","paternal.ID","maternal.ID","sex","affection")
ind_female <- which(df_fam$sex==2)
ind_male <- which(df_fam$sex==1)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_map_LD_UKB.rds")) %>% 
  select(rsid,chr,pos)
df_map_female <- NULL
for (CHR in 1:22) {
  print(paste0("===== preparation LD matrix | CHR=", CHR, "/22"," ====="))
  st_chr = Sys.time()
  ## loading genotype
  obj.bed <- bigsnpr::bed(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/genotype/G_chr",CHR,".bed"))
  ## select SNP
  df_map_chr <- df_map %>% filter(chr==CHR) %>% 
    mutate(mapID = rank(pos)) %>% 
    arrange(chr,pos)
  ## computing LD matrix
  R_female <- bigsnpr::bed_cor(obj.bed = obj.bed, ind.row = ind_female, ind.col = df_map_chr$mapID, 
                               size = 500, ncores = 50)
  R_female@x[is.na(R_female@x)] <- 1e-10
  saveRDS(R_female, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKBfemale/LD_chr",CHR,".rds"))
  ## LD score
  df_map_female <- rbind(
    df_map_female, 
    df_map_chr %>% select(rsid,chr,pos,A1,A2) %>% mutate(ld = Matrix::colSums(R_female^2))
  )
  saveRDS(df_map_female, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKBfemale/map.rds"))
  
  rm(obj.bed,df_map_chr,R_female)
  ed_chr = Sys.time()
  print(ed_chr-st_chr)
}
saveRDS(df_map_female, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKBfemale/map.rds"))

##### match GWAS allele (female)
df_variants <- readRDS(paste0("/opt/ShaoYa/UKBB/BenNeale.ukb.round2/variants.rds"))
{
  df_map_female <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKBfemale/map.rds")) %>% 
    inner_join(df_variants %>% mutate(chr = as.integer(chr)) %>% 
                 filter(chr%in%c(1:22)) %>% 
                 rename("EA_gwas"="alt", "OA_gwas"="ref") %>% 
                 select(rsid,chr,pos,EA_gwas,OA_gwas)) %>% 
    mutate(dire_gwas = case_when(A2==EA_gwas & A1==OA_gwas ~ 1,
                                 A1==EA_gwas & A2==OA_gwas ~ -1,
                                 TRUE ~ NA)) %>% 
    arrange(chr,pos)
}
saveRDS(df_map_female, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKBfemale/map.rds"))

##### phenotype
require(dplyr)
df_r2val_real <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_eval_sum.female.rds")) %>% 
  select(phenotype,method,myr2_val) %>% 
  mutate(method = paste0("r2_val_",method)) %>% 
  reshape2::dcast(phenotype ~ method, value.var = "myr2_val") %>% 
  mutate(r2_diff = r2_val_SumHEM-r2_val_LDpred, 
         winner = ifelse(r2_diff>0,"SumHEM","LDpred2-auto"))
df <- df_r2val_real %>% arrange(desc(r2_diff))
pheno_SumHEM <- df$phenotype[1:10]
df <- df_r2val_real %>% arrange(r2_diff)
pheno_LDpred <- df$phenotype[1:10]
mypheno <- c(pheno_SumHEM,pheno_LDpred)

##### estimation (SumHEM & LDpred with LD female)
require(dplyr)
mypheno <- c(pheno_SumHEM,pheno_LDpred)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv")) %>% 
  filter(phenotype%in%mypheno)
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
ws = 500
NCORES = 10
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  sex = "female"
  {
    LD_path = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKB",sex)
    file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex,"/df_gwas.",sex,".",phenoID,".rds")
    ## SumHEM
    file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,".LD",sex,"/df_est_SumHEM.",sex,".",phenoID,".rds")
    cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_SumHEM.R",
                 " phenoID=",phenoID, " sex=",sex,
                 " LD_path=",LD_path,
                 " file_est=",file_est, " file_out=",file_out,
                 " matchEA=",TRUE,
                 " ws=",ws, " NCORES=",NCORES,
                 "\n")
    cat(cm, file = filename, append = TRUE)
    ## LDpred
    file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex,".LD",sex,"/df_est_LDpred.",sex,".",phenoID,".rds")
    cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_estimate_LDpred.R",
                 " phenoID=",phenoID, " sex=",sex,
                 " LD_path=",LD_path,
                 " file_est=",file_est, " file_out=",file_out,
                 " matchEA=",TRUE,
                 " NCORES=",NCORES,
                 "\n")
    cat(cm, file = filename, append = TRUE)
  }
}

##### evaluation (SumHEM & LDpred with LD female)
require(dplyr)
mypheno <- c(pheno_SumHEM,pheno_LDpred)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv")) %>% 
  filter(phenotype%in%mypheno)
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  sex_est = "female"
  sex_val = "male"
  {
    LD_path = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/LD_UKB",sex_val)
    ## SumHEM
    file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex_est,".LD",sex_est,"/df_est_SumHEM.",sex_est,".",phenoID,".rds")
    file_val = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex_val,"/df_gwas.",sex_val,".",phenoID,".rds")
    file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex_est,".LD",sex_est,"/df_eval_SumHEM.",sex_est,".",phenoID,".rds")
    col_b_est = "b_SumHEM"
    cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate.R",
                 " phenoID=",phenoID,
                 " sex_est=",sex_est, " sex_val=",sex_val,
                 " file_est=",file_est, " col_b_est=",col_b_est,
                 " file_val=",file_val, " file_out=",file_out,
                 " LD_path=",LD_path, " matchEA=",TRUE,
                 "\n")
    cat(cm, file = filename, append = TRUE)
    ## LDpred
    file_est = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_est_",sex_est,".LD",sex_est,"/df_est_LDpred.",sex_est,".",phenoID,".rds")
    file_val = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_gwas_",sex_val,"/df_gwas.",sex_val,".",phenoID,".rds")
    file_out = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex_est,".LD",sex_est,"/df_eval_LDpred.",sex_est,".",phenoID,".rds")
    col_b_est = "b_auto_LDpred"
    cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/real_evaluate.R",
                 " phenoID=",phenoID,
                 " sex_est=",sex_est, " sex_val=",sex_val,
                 " file_est=",file_est, " col_b_est=",col_b_est,
                 " file_val=",file_val, " file_out=",file_out,
                 " LD_path=",LD_path, " matchEA=",TRUE,
                 "\n")
    cat(cm, file = filename, append = TRUE)
  }
}

##### summary r2 h2 (with LD female)
require(dplyr)
mypheno <- c(pheno_SumHEM,pheno_LDpred)
df_pheno <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_pheno.csv")) %>% 
  filter(phenotype%in%mypheno)
df_eval_sum <- NULL
for (i in 1:nrow(df_pheno)) {
  phenoID = df_pheno$phenotype[i]
  sex = "female"
  file_SumHEM = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex,".LD",sex,"/df_eval_SumHEM.",sex,".",phenoID,".rds")
  file_LDpred = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/res_eval_",sex,".LD",sex,"/df_eval_LDpred.",sex,".",phenoID,".rds")
  if (!file.exists(file_SumHEM) | !file.exists(file_LDpred)) next
  df_eval_SumHEM <- readRDS(file_SumHEM) %>% mutate(method = "SumHEM")
  df_eval_LDpred <- readRDS(file_LDpred) %>% mutate(method = "LDpred")
  df_eval_sum <- rbind(df_eval_sum, rbind(df_eval_SumHEM,df_eval_LDpred))
  rm(df_eval_SumHEM,df_eval_LDpred)
}
df_eval_sum <- df_eval_sum %>% mutate_if(is.factor,as.character)
saveRDS(df_eval_sum, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/df_eval_sum.all.rds"))


