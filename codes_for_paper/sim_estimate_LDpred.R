###############################################################################
# Project: SumHEM
# Task: simulation | estimate SNP effects with LDpred2-auto
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
h2input <- gsub(x = args[grep(x = args, pattern = "h2input=")], pattern = "h2input=", replacement = "")
piinput <- gsub(x = args[grep(x = args, pattern = "piinput=")], pattern = "piinput=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
NCORES <- gsub(x = args[grep(x = args, pattern = "NCORES=")], pattern = "NCORES=", replacement = "")
workpath <- gsub(x = args[grep(x = args, pattern = "workpath=")], pattern = "workpath=", replacement = "")
file_ind_train <- gsub(x = args[grep(x = args, pattern = "file_ind_train=")], pattern = "file_ind_train=", replacement = "")

##### dependencies
require(dplyr)
require(Matrix)
if (length(file_ind_train)!=0) {
  ind_train <- readRDS(file_ind_train)
} else {
  ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
}
nSNP <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/nSNP.rds"))
N_train <- length(ind_train)
M <- sum(nSNP)

##### parameters
h2 <- as.numeric(h2)
pi <- as.numeric(pi)
Mcausal <- round(M*pi)
h2input <- as.numeric(h2input)
if (length(piinput)!=0) {
  piinput <- as.numeric(piinput)
} else {
  piinput <- NULL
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
}

##### estimation
LDpredest <-
  function(df_gwas, df_map, h2input, piinput=NULL, NCORES=1, 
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
    estimation_chr <- function(df_gwas_chr,df_map_chr,R_chr,h2input,piinput=NULL,M,NCORES,
                               SFBM_file=NULL){
      if (!is.null(SFBM_file)) {
        R_SFBM <- readRDS(SFBM_file)
      } else {
        R_chr <- R_chr[df_map_chr$mapID, df_map_chr$mapID]
        R_SFBM <- bigsparser::as_SFBM(R_chr)
      }
      res_chr <- list(h2input = h2input, M = M, M_chr = ncol(R_chr))
      
      ## LDpred2-inf
      res_chr$b_inf_LDpred <- bigsnpr::snp_ldpred2_inf(corr = R_SFBM, df_beta = df_gwas_chr %>% rename("beta_se"="se","n_eff"="N"), 
                                                       h2 = h2input*nrow(df_gwas_chr)/M) / df_gwas_chr$scale
      res_chr$Rb_inf_LDpred <- as.numeric(R_chr %*% res_chr$b_inf_LDpred)
      ## LDpred2-auto
      if (is.null(piinput)) {
        vec_p_init <- bigsnpr::seq_log(1e-5,0.9,length.out=30)
      } else {
        vec_p_init <- piinput
      }
      model <- bigsnpr::snp_ldpred2_auto(corr = R_SFBM, df_beta = df_gwas_chr %>% rename("beta_se"="se","n_eff"="N"), 
                                         h2_init = h2input*nrow(df_gwas_chr)/M, ncores = NCORES, 
                                         vec_p_init = vec_p_init, use_MLE = TRUE, 
                                         allow_jump_sign = FALSE, shrink_corr = 0.95)
      if (is.null(piinput)) {
        range <- sapply(model, function(auto) diff(range(auto$corr_est)))
        keep <- which(range > (0.95*quantile(range,0.95,na.rm=TRUE)))
      } else {
        range <- 0
        keep <- 1
      }
      tmp <- mean(sapply(model[keep], function(auto) auto$h2_est))
      if (is.na(tmp)) {
        # convergence issues: set use_MLE = FALSE
        model <- bigsnpr::snp_ldpred2_auto(corr = R_SFBM, df_beta = df_gwas_chr %>% rename("beta_se"="se","n_eff"="N"), 
                                           h2_init = h2input*nrow(df_gwas_chr)/M, ncores = NCORES, 
                                           vec_p_init = vec_p_init, use_MLE = FALSE, 
                                           allow_jump_sign = FALSE, shrink_corr = 0.95)
        if (is.null(piinput)) {
          range <- sapply(model, function(auto) diff(range(auto$corr_est)))
          keep <- which(range > (0.95*quantile(range,0.95,na.rm=TRUE)))
        } else {
          range <- 0
          keep <- 1
        }
      }
      res_chr$b_auto_LDpred <- rowMeans(sapply(model[keep], function(auto) auto$beta_est)) / df_gwas_chr$scale
      res_chr$pp_auto_LDpred <- rowMeans(sapply(model[keep], function(auto) auto$postp_est))
      res_chr$h2_auto_LDpred <- mean(sapply(model[keep], function(auto) auto$h2_est))
      res_chr$pi_auto_LDpred <- mean(sapply(model[keep], function(auto) auto$p_est))
      res_chr$alpha_auto_LDpred <- mean(sapply(model[keep], function(auto) auto$alpha_est))
      res_chr$Rb_auto_LDpred <- as.numeric(R_chr %*% res_chr$b_auto_LDpred)
      rm(model,range,keep)
      
      return(as.data.frame(res_chr))
    }
    ## estimate genetic effects
    st = Sys.time()
    cat(paste0("Estimating genetic effects ...\n"))
    df_est <- NULL
    for (CHR in sort(unique(intersect(df_gwas$chr,df_map$chr)))) {
      st_chr = Sys.time()
      cat(paste0("Estimating in chromosome ",CHR," ...\t"))
      ## data
      df_gwas_chr <- df_gwas %>% filter(chr==CHR)
      df_map_chr <- df_map %>% filter(chr==CHR) %>% 
        mutate(mapID = rank(pos)) %>% 
        inner_join(df_gwas_chr, by = c("rsid","chr","pos"))
      R_chr <- readRDS(paste0(LD_path,"/R_chr",CHR,".rds"))
      R_chr@x[is.na(R_chr@x)] <- 1e-10
      ## computation
      df_est_chr <- estimation_chr(df_gwas_chr = df_gwas_chr, df_map_chr = df_map_chr, 
                                   R_chr = R_chr, h2input = h2input, piinput = piinput, 
                                   M = nrow(df_gwas), NCORES = NCORES, 
                                   SFBM_file = paste0(LD_path,"_SFBM/R_chr",CHR,".rds"))
      df_est_chr <- cbind(df_gwas_chr %>% select(rsid,chr,pos,sbeta,scale), df_est_chr)
      df_est <- rbind(df_est, df_est_chr)
      rm(df_gwas_chr,df_map_chr,R_chr,df_est_chr)
      ed_chr = Sys.time()
      cat(paste0("Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
    }
    ed = Sys.time()
    df_est$time <- as.numeric(difftime(ed,st,units="mins"))
    cat(paste0("LDpred-auto estimation is DONE with Time ",difftime(ed,st,units="mins")," min \n"))
    
    return(df_est)
}

cat(paste0("========== estimation LDpred-auto | h2=",h2," pi=",pi," h2input=",h2input," simID=",simID," ==========","\n"))
st_ID = Sys.time()
df_est <- LDpredest(df_gwas = df_gwas, df_map = df_map, 
                    h2input = h2input, piinput = piinput, NCORES = NCORES, 
                    LD_path = "/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM")
# save
if (!fs::dir_exists(paste0(workpath,"/res_est"))) fs::dir_create(paste0(workpath,"/res_est"))
saveRDS(df_est, file = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds"))
rm(df_est)

ed_ID = Sys.time()
cat(paste0("Estimation is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))


