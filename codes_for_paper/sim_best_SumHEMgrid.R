###############################################################################
# Project: SumHEM
# Task: simulation | find the best estimates for SumHEM-grid
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
workpath <- gsub(x = args[grep(x = args, pattern = "workpath=")], pattern = "workpath=", replacement = "")

##### dependencies
require(dplyr)
require(Matrix)
ind_test_vali <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_test_vali.rds"))
N_test_vali = length(ind_test_vali)

##### parameters
h2 <- as.numeric(h2)
pi <- as.numeric(pi)
simID <- as.numeric(simID)

##### load the data
{
  y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
  df_grid_param <- readRDS(paste0(workpath,"/res_grid_param/df_grid_param_SumHEMgrid.rds"))
  df_est <- readRDS(paste0(workpath,"/res_est/df_est_SumHEMgrid_simID",simID,".rds")) %>% 
    select(rsid,chr,pos,sbeta,scale,M,winSize,winID,all_of(paste0("b_SumHEMgrid.V",1:nrow(df_grid_param))),time)
}

##### find best estimates
st_ID = Sys.time()
{
  cat(paste0("========== Best SumHEMgrid | h2=",h2," pi=",pi," simID=",simID," ==========","\n"))
  y_mat <- matrix(data = 0, nrow = length(ind_test_vali), ncol = nrow(df_grid_param))
  for (CHR in sort(unique(df_est$chr))) {
    cat(paste0("Best CHR ", CHR, "/22","\t"))
    st_chr = Sys.time()
    obj.bigSNP <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".rds"))
    obj.bigSNP$genotypes$backingfile <- paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".bk")
    obj.bigSNP$genotypes$code256 <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed_codes/chr_",CHR,".rds"))$code256
    df_est_chr <- df_est %>% filter(chr==CHR)
    y_mat_chr <- bigstatsr::big_prodMat(X = obj.bigSNP$genotypes, ind.row = ind_test_vali, 
                                        A.col = as.matrix(df_est_chr %>% select(-c("rsid","chr","pos","sbeta","scale","M","winSize","winID","time")))*df_est_chr$scale)
    y_mat <- y_mat + y_mat_chr
    
    rm(obj.bigSNP,df_est_chr,y_mat_chr)
    ed_chr = Sys.time()
    cat(paste0("Done !!! Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
  }
  ## best estimates
  df_grid_param$score <- apply(y_mat,2,function(x) {
    if (all(is.na(x))) return(NA)
    summary(lm(y_sim[ind_test_vali] ~ x))$coef["x",3]
  })
  best_param <- df_grid_param %>%
    mutate(id = row_number()) %>%
    arrange(desc(score)) %>% 
    slice(1) %>%
    pull(id)
  df_best_est <- df_est %>% 
    rename("b_SumHEMgridbest" = paste0("b_SumHEMgrid.V",best_param)) %>% 
    select(rsid,chr,pos,sbeta,scale,M,winSize,winID,b_SumHEMgridbest,time)
  ## save
  if (!fs::dir_exists(paste0(workpath,"/res_vali"))) fs::dir_create(paste0(workpath,"/res_vali"))
  saveRDS(y_mat, file = paste0(workpath,"/res_vali/y_mat_SumHEMgrid_simID",simID,".rds"))
  if (!fs::dir_exists(paste0(workpath,"/res_est"))) fs::dir_create(paste0(workpath,"/res_est"))
  saveRDS(df_best_est, file = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds"))
  rm(df_est,y_mat,best_param,df_best_est)
}
ed_ID = Sys.time()
cat(paste0("Best is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))

