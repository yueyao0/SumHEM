###############################################################################
# Project: SumHEM
# Task: simulation | estimate SNP effects with LDpred2-grid
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
h2input <- gsub(x = args[grep(x = args, pattern = "h2input=")], pattern = "h2input=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
NCORES <- gsub(x = args[grep(x = args, pattern = "NCORES=")], pattern = "NCORES=", replacement = "")
workpath <- gsub(x = args[grep(x = args, pattern = "workpath=")], pattern = "workpath=", replacement = "")

##### dependencies
require(dplyr)
require(Matrix)
ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
nSNP <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/nSNP.rds"))
N_train <- length(ind_train)
M <- sum(nSNP)

##### parameters
h2 <- as.numeric(h2)
pi <- as.numeric(pi)
if (length(h2input)!=0) {
  h2input <- as.numeric(h2input)
} else {
  h2input <- h2
}
simID <- as.numeric(simID)
NCORES <- as.numeric(NCORES)

##### load the data
{
  df_gwas <- as.data.frame(readRDS(paste0(workpath,"/res_gwas/ls_gwas_train_simID",simID,".rds")))
  df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds")) %>% 
    rename("rsid"="SNP")
  df_gwas <- cbind(df_map %>% select(rsid,chr,pos),df_gwas) %>% 
    rename("beta"="b_gwas", "se"="b_gwas_se") %>% 
    mutate(N = N_train)
  df_grid_param <- expand.grid(p = signif(bigsnpr::seq_log(1e-5,1,length.out=15),2), 
                               h2 = round(h2input*c(0.3,0.7,1,1.4),4), 
                               sparse = c(FALSE,TRUE))
  if (!fs::dir_exists(paste0(workpath,"/res_grid_param"))) fs::dir_create(paste0(workpath,"/res_grid_param"))
  saveRDS(df_grid_param, file = paste0(workpath,"/res_grid_param/df_grid_param_ldpredgrid.rds"))
}

##### estimation
ldpredgridest <-
  function(df_gwas, df_map, df_grid_param, NCORES=1, 
           LD_path="/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM"){
    ## dependencies
    require(dplyr)
    require(Matrix)
    ## SNP info in LD
    df_map <- df_map %>% select(rsid,chr,pos)
    ## GWAS
    df_gwas <- df_gwas %>%
      select(rsid,chr,pos,beta,se,N) %>%
      mutate(beta = ifelse(is.na(beta),0,beta), 
             se = ifelse(is.na(se),1,se), 
             N = ifelse(is.na(N),median(df_gwas$N,na.rm = TRUE),N), 
             scale = sqrt(beta^2+N*se^2), 
             sbeta = beta/scale) %>% 
      inner_join(df_map, by = c("rsid","chr","pos")) %>% 
      arrange(chr,pos)
    ## function: estimation per chromosome
    estimation_chr <- function(df_gwas_chr,df_map_chr,R_chr=NULL,M,NCORES,
                               SFBM_file=NULL,df_grid_param){
      if (!is.null(SFBM_file)) {
        R_SFBM <- readRDS(SFBM_file)
      } else {
        R_chr <- R_chr[df_map_chr$mapID, df_map_chr$mapID]
        R_SFBM <- bigsparser::as_SFBM(R_chr)
      }
      res_chr <- list(M = M, M_chr = ncol(R_SFBM))
      df_param <- df_grid_param %>% mutate(h2 = h2*ncol(R_SFBM)/M)
      ## ldpredgrid
      model <- bigsnpr::snp_ldpred2_grid(corr = R_SFBM, 
                                         df_beta = df_gwas_chr %>% 
                                           rename("beta_se"="se","n_eff"="N"), 
                                         grid_param = df_param, 
                                         ncores = NCORES)
      if (sum(colSums(model, na.rm = TRUE)!=0)<30) {
        model <- bigsnpr::snp_ldpred2_grid(corr = R_SFBM, 
                                           df_beta = df_gwas_chr %>% 
                                             rename("beta_se"="se","n_eff"="N"), 
                                           grid_param = df_param, 
                                           ncores = NCORES, 
                                           burn_in = 5,
                                           num_iter = 10)
      }
      res_chr$b_ldpredgrid <- as.data.frame(model)
      
      rm(model)
      
      return(as.data.frame(res_chr))
    }
    ## estimate genetic effects
    st = Sys.time()
    cat(paste0("Estimating genetic effects ...\n"))
    df_est <- NULL
    for (CHR in sort(unique(intersect(df_gwas$chr, df_map$chr)))) {
      st_chr = Sys.time()
      cat(paste0("Estimating in chromosome ",CHR," ...\t"))
      ## data
      df_gwas_chr <- df_gwas %>% filter(chr==CHR)
      df_map_chr <- df_map %>% filter(chr==CHR) %>% 
        mutate(mapID = rank(pos)) %>% 
        inner_join(df_gwas_chr, by = c("rsid","chr","pos"))
      # R_chr <- readRDS(paste0(LD_path,"/LD_chr",CHR,".rds"))
      # R_chr@x[is.na(R_chr@x)] <- 1e-10
      ## computation
      df_est_chr <- estimation_chr(df_gwas_chr = df_gwas_chr, df_map_chr = df_map_chr, 
                                   # R_chr = R_chr, 
                                   M = nrow(df_gwas), NCORES = NCORES, 
                                   SFBM_file = paste0(LD_path,"_SFBM/R_chr",CHR,".rds"), 
                                   df_grid_param = df_grid_param)
      df_est_chr <- cbind(df_gwas_chr %>% select(rsid,chr,pos,sbeta,scale), df_est_chr)
      df_est <- rbind(df_est, df_est_chr)
      rm(df_gwas_chr,df_map_chr,df_est_chr)
      ed_chr = Sys.time()
      cat(paste0("Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
    }
    ed = Sys.time()
    df_est$time <- as.numeric(difftime(ed,st,units="mins"))
    cat(paste0("ldpred2-grid estimation is DONE with Time ",difftime(ed,st,units="mins")," min \n"))
    
    return(df_est)
}

cat(paste0("========== estimation ldpred2-grid | h2=",h2," pi=",pi," simID=",simID," ==========","\n"))
st_ID = Sys.time()
df_est <- ldpredgridest(df_gwas = df_gwas, df_map = df_map, df_grid_param = df_grid_param, 
                        NCORES = NCORES, 
                        LD_path = "/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM")
# save
if (!fs::dir_exists(paste0(workpath,"/res_est"))) fs::dir_create(paste0(workpath,"/res_est"))
saveRDS(df_est, file = paste0(workpath,"/res_est/df_est_ldpredgrid_simID",simID,".rds"))
rm(df_est)

ed_ID = Sys.time()
cat(paste0("Estimation is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))



























