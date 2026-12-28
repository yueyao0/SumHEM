###############################################################################
# Project: SumHEM
# Task: simulation | estimate SNP effects with SumHEM-grid
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
h2input <- gsub(x = args[grep(x = args, pattern = "h2input=")], pattern = "h2input=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
ws <- gsub(x = args[grep(x = args, pattern = "ws=")], pattern = "ws=", replacement = "")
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
Mcausal <- round(M*pi)
h2input <- as.numeric(h2input)
ws <- as.numeric(ws)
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
  df_grid_param <- expand.grid(h2 = round(h2input*c(0.2,0.4,0.6,0.8,1,1.2,1.4,1.6,1.8),4))
  if (!fs::dir_exists(paste0(workpath,"/res_grid_param"))) fs::dir_create(paste0(workpath,"/res_grid_param"))
  saveRDS(df_grid_param, file = paste0(workpath,"/res_grid_param/df_grid_param_SumHEMgrid.rds"))
}

##### estimation
SumHEMgridest <-
  function(df_gwas, df_map, df_grid_param, ws=500, NCORES=1, 
           LD_path="/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM"){
    # colnames(df_gwas) = c("rsid","chr","pos","beta","se","N")
    # colnames(df_map) = c("rsid","chr","pos","ld")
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
    ## function: estimation in a window
    estimation_ws <- function(j,ws,df_gwas_chr,df_map_chr,R_chr,df_grid_param,M){
      # cat(paste0("estimation winID ", j, "/", ceiling(nrow(df_gwas_chr)/ws)))
      st_BP <- ws*(j-1) + 1
      ed_BP <- ifelse(ws*j>=(nrow(df_gwas_chr)-round(ws/2)), nrow(df_gwas_chr), ws*j)
      if (j!=1 & (ed_BP-st_BP+1) <= (ws-round(ws/2))) return(NULL)
      df_gwas_ws <- df_gwas_chr[st_BP:ed_BP, ]
      R_ws <- R_chr[df_map_chr$mapID[st_BP:ed_BP], df_map_chr$mapID[st_BP:ed_BP]]
      R_SFBM <- bigsparser::as_SFBM(R_ws)
      res_ws <- data.frame(M = rep(M,ncol(R_ws)), winSize = rep(ncol(R_ws),ncol(R_ws)), winID = rep(j,ncol(R_ws)))
      for (i in 1:nrow(df_grid_param)) {
        h2input_i <- df_grid_param$h2[i]
        ## step1: SumRR estimates
        sig2e <- 1-h2input_i*ncol(R_SFBM)/M
        sig2b_SumRR <- h2input_i/M
        lambda_SumRR <- sig2e / sig2b_SumRR
        b_SumRR <- bigsparser::sp_solve_sym(A = R_SFBM, b = df_gwas_ws$sbeta, add_to_diag = lambda_SumRR/df_gwas_ws$N)
        ## step2: SumHEM estimates
        Q <- R_ws*median(df_gwas_ws$N) + Matrix::.symDiagonal(ncol(R_ws), x = lambda_SumRR)
        hv <- lambda_SumRR * diag(solve(Q))
        hv <- ifelse(hv>(1-1e-10), 1-1e-10, hv)
        sig2b_SumHEM <- b_SumRR^2 / (1-hv)
        sig2b_SumHEM <- ifelse(sig2b_SumHEM<1e-10, 1e-10, sig2b_SumHEM)
        lambda_SumHEM <- sig2e / sig2b_SumHEM
        b_SumHEM <- bigsparser::sp_solve_sym(A = R_SFBM, b = df_gwas_ws$sbeta, add_to_diag = lambda_SumHEM/df_gwas_ws$N)
        ## save
        res_ws_i <- data.frame("b_SumRRgrid.V" = b_SumRR, 
                               "b_SumHEMgrid.V" = b_SumHEM)
        colnames(res_ws_i) <- paste0(colnames(res_ws_i),i)
        res_ws <- cbind(res_ws, res_ws_i)
      }
      return(as.data.frame(res_ws))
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
      df_est_chr <- do.call(rbind, parallel::mclapply(
        1:ceiling(nrow(df_gwas_chr)/ws), estimation_ws,
        ws = ws, df_gwas_chr = df_gwas_chr, df_map_chr = df_map_chr, R_chr = R_chr, df_grid_param = df_grid_param, M = nrow(df_gwas), 
        mc.cores = NCORES
      ))
      df_est_chr <- cbind(df_gwas_chr %>% select(rsid,chr,pos,sbeta,scale), df_est_chr)
      df_est <- rbind(df_est, df_est_chr)
      rm(df_gwas_chr,df_map_chr,R_chr,df_est_chr)
      ed_chr = Sys.time()
      cat(paste0("Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
    }
    ed = Sys.time()
    df_est$time <- as.numeric(difftime(ed,st,units="mins"))
    cat(paste0("SumHEM-grid estimation is DONE with Time ",difftime(ed,st,units="mins")," min \n"))
    
    return(df_est)
}

cat(paste0("========== estimation SumHEM-grid | h2=",h2," pi=",pi," h2input=",h2input," ws=",ws," simID=",simID," ==========","\n"))
st_ID = Sys.time()
df_est <- SumHEMgridest(df_gwas = df_gwas, df_map = df_map, 
                        df_grid_param = df_grid_param, ws = ws, NCORES = NCORES, 
                        LD_path = "/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM")
# save
if (!fs::dir_exists(paste0(workpath,"/res_est"))) fs::dir_create(paste0(workpath,"/res_est"))
saveRDS(df_est, file = paste0(workpath,"/res_est/df_est_SumHEMgrid_simID",simID,".rds"))
rm(df_est)

ed_ID = Sys.time()
cat(paste0("Estimation is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))




