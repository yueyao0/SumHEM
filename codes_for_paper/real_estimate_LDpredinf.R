###############################################################################
# Project: SumHEM
# Task: UKB validation | estimate SNP effects with LDpred-inf
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
phenoID <- gsub(x = args[grep(x = args, pattern = "phenoID=")], pattern = "phenoID=", replacement = "")
sex <- gsub(x = args[grep(x = args, pattern = "sex=")], pattern = "sex=", replacement = "")
LD_path <- gsub(x = args[grep(x = args, pattern = "LD_path=")], pattern = "LD_path=", replacement = "")
file_est <- gsub(x = args[grep(x = args, pattern = "file_est=")], pattern = "file_est=", replacement = "")
file_out <- gsub(x = args[grep(x = args, pattern = "file_out=")], pattern = "file_out=", replacement = "")
h2input <- gsub(x = args[grep(x = args, pattern = "h2input=")], pattern = "h2input=", replacement = "")
ws <- gsub(x = args[grep(x = args, pattern = "ws=")], pattern = "ws=", replacement = "")
NCORES <- gsub(x = args[grep(x = args, pattern = "NCORES=")], pattern = "NCORES=", replacement = "")
matchEA <- gsub(x = args[grep(x = args, pattern = "matchEA=")], pattern = "matchEA=", replacement = "")

## parameters
require(dplyr)
require(Matrix)
if (length(h2input)!=0) {
  h2input <- as.numeric(h2input)
} else {
  h2input <- ""
}
ws <- as.numeric(ws)
NCORES <- as.numeric(NCORES)
if (length(LD_path)==0) LD_path <- "/opt/working/projects/prj_035_LDpredRR/ldref_hm3"
if (length(matchEA)!=0) {
  matchEA <- as.logical(matchEA)
} else {
  matchEA <- FALSE
}

cat(paste0("(",phenoID,") LDpredws estimation begins","\n"))
st = Sys.time()

## gwas
cat(paste0("Loading data ...\t"))
st_chr = Sys.time()
{
  df_pheno_info <- data.table::fread(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/validation/phenotypes.",sex,".tsv.gz")) %>% 
    filter(phenotype==phenoID)
  if (df_pheno_info$variable_type[1]=="binary") {
    df_gwas <- readRDS(file_est) %>% 
      mutate(N = 4/(1/df_pheno_info$n_controls[1]+1/df_pheno_info$n_cases[1]))
  } else {
    df_gwas <- readRDS(file_est) %>% 
      mutate(N = n_complete_samples)
  }
  df_map <- readRDS(paste0(LD_path,"/map.rds"))
  if (matchEA==TRUE) {
    df_gwas <- df_gwas %>% 
      inner_join(df_map %>% select(rsid,chr,pos,dire_gwas)) %>% 
      mutate(beta = beta*dire_gwas)
    # df_gwas <- df_gwas %>% 
    #   select(rsid,chr,pos,beta,se,N,EA,OA) %>% 
    #   inner_join(df_map %>% select(rsid,chr,pos,A1,A2)) %>% 
    #   mutate(beta_dire = case_when(A2==EA & A1==OA ~ 1,
    #                                A1==EA & A2==OA ~ -1,
    #                                TRUE ~ NA), 
    #          beta = beta*beta_dire) %>% 
    #   select(rsid,chr,pos,beta,se,N)
  }
}
ed_chr = Sys.time()
cat(paste0("Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))

## estimation
LDpredwsest <- 
  function(df_gwas, df_map, LD_path, 
           h2input="", ws=500, NCORES=1){
    # colnames(df_gwas) = c("rsid","chr","pos","beta","se","N")
    # colnames(df_map) = c("rsid","chr","pos","ld")
    ## dependencies
    require(dplyr)
    require(Matrix)
    ## estimate LDSC heritability if missing "h2input"
    if (h2input == "") {
      st = Sys.time()
      cat(paste0("Estimating LDSC heritability ...\t"))
      df = df_gwas %>% inner_join(df_map)
      LDscore = df$ld
      res_ldsc <- with(df, bigsnpr::snp_ldsc(LDscore, length(LDscore), chi2 = (beta/se)^2, sample_size = N, blocks = NULL))
      h2input = res_ldsc[["h2"]]
      ed = Sys.time()
      cat(paste0("Time ",difftime(ed,st,units="mins")," min \n"))
      cat(paste0("LDSC estimates of heritability = ",round(h2input,8),"\n"))
    }
    if(is.na(h2input) | h2input<0 | h2input>1){
      error.message <- "The input of h2input has to be a number between 0 and 1. \n"
      stop(error.message)
    }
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
    estimation_ws <- function(j,ws,df_gwas_chr,df_map_chr,R_chr,h2input,M){
      st_BP <- ws*(j-1) + 1
      ed_BP <- ifelse(ws*j>=(nrow(df_gwas_chr)-round(ws/2)), nrow(df_gwas_chr), ws*j)
      if (j!=1 & (ed_BP-st_BP+1) <= (ws-round(ws/2))) return(NULL)
      df_gwas_ws <- df_gwas_chr[st_BP:ed_BP, ]
      R_ws <- R_chr[df_map_chr$mapID[st_BP:ed_BP], df_map_chr$mapID[st_BP:ed_BP]]
      R_SFBM <- bigsparser::as_SFBM(R_ws)
      res_ws <- list(h2input = h2input, M = M, winSize = ncol(R_ws), winID = j)
      {
        ## LDpred2-inf
        res_ws$b_inf_LDpred <- bigsnpr::snp_ldpred2_inf(corr = R_SFBM, df_beta = df_gwas_ws %>% rename("beta_se"="se","n_eff"="N"), 
                                                        h2 = h2input*nrow(df_gwas_ws)/M) / df_gwas_ws$scale
        res_ws$Rb_inf_LDpred <- as.numeric(R_ws %*% res_ws$b_inf_LDpred)
      }
      return(as.data.frame(res_ws))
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
      R_chr <- readRDS(paste0(LD_path,"/LD_chr",CHR,".rds"))
      R_chr@x[is.na(R_chr@x)] <- 1e-10
      ## computation
      df_est_chr <- do.call(rbind, parallel::mclapply(
        1:ceiling(nrow(df_gwas_chr)/ws), estimation_ws,
        ws = ws, df_gwas_chr = df_gwas_chr, df_map_chr = df_map_chr, R_chr = R_chr, h2input = h2input, M = nrow(df_gwas), 
        mc.cores = NCORES
      ))
      df_est_chr <- cbind(df_gwas_chr, df_est_chr)
      df_est <- rbind(df_est, df_est_chr)
      rm(df_gwas_chr, df_map_chr, R_chr, df_est_chr)
      ed_chr = Sys.time()
      cat(paste0("Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
    }
    ed = Sys.time()
    cat(paste0("LDpred-inf estimation is DONE with Time ",difftime(ed,st,units="mins")," min \n"))
    
    return(df_est)
  }
st_est = Sys.time()
df_res <- LDpredwsest(df_gwas = df_gwas, 
                      df_map = df_map %>% select(rsid,chr,pos,ld), 
                      LD_path = LD_path, 
                      h2input = h2input, ws = ws, NCORES = NCORES)
ed_est = Sys.time()
df_res$time <- as.numeric(difftime(ed_est,st_est,units="mins"))

## save
saveRDS(df_res, file = file_out)

ed = Sys.time()
cat(paste0("(",phenoID,") Estimation is Done !!! Time ",difftime(ed,st,units="mins")," min \n"))


