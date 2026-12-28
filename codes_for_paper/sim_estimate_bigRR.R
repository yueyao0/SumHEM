###############################################################################
# Project: SumHEM
# Task: simulation in chr22 | estimate SNP effects with bigRR
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
Ntrain <- gsub(x = args[grep(x = args, pattern = "Ntrain=")], pattern = "Ntrain=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
workpath <- gsub(x = args[grep(x = args, pattern = "workpath=")], pattern = "workpath=", replacement = "")

##### dependencies
require(dplyr)

##### parameters
h2 <- as.numeric(h2)
pi <- as.numeric(pi)
Ntrain <- as.numeric(Ntrain)
simID <- as.numeric(simID)

##### load the data
{
  # workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBchr22")
  ind_train <- readRDS(paste0(workpath,"/Ntrain",Ntrain,"/ind_train.rds"))
  G_train <- readRDS(paste0(workpath,"/Ntrain",Ntrain,"/G_train_chr22.rds"))
  df_map <- readRDS(paste0(workpath,"/Ntrain",Ntrain,"/map_train_chr22.rds"))
  y_sim <- readRDS(paste0(workpath,"/Ntrain",Ntrain,"/h2",h2,"_pi",pi,"/res_true/y_sim_simID",simID,".rds"))
}

##### estimation
bigRRest <- function(y,G,df_map){
  ## dependencies
  require(dplyr)
  ## sacle genotype
  sG <- scale(G)
  ## estimate genetic effects
  st = Sys.time()
  cat(paste0("Estimating genetic effects (BLUP) ...\n"))
  res_BLUP <- bigRR::bigRR(y=y, X=matrix(1,length(y),1), Z=sG, family=gaussian(link="identity"))
  cat(paste0("Estimating genetic effects (HEM) ...\n"))
  res_HEM <- bigRR::bigRR_update(obj = res_BLUP, Z=sG, family=gaussian(link="identity"))
  ed = Sys.time()
  df_est <- df_map %>% 
    select(rsid,chr,pos) %>% 
    mutate(phi_BLUP = res_BLUP$phi, 
           lambda_BLUP = res_BLUP$lambda, 
           beta_BLUP = as.numeric(res_BLUP$beta), 
           b_BLUP = as.numeric(res_BLUP$u), 
           leverage_BLUP = res_BLUP$leverage, 
           phi_HEM = res_HEM$phi, 
           lambda_HEM = res_HEM$lambda, 
           beta_HEM = as.numeric(res_HEM$beta), 
           b_HEM = as.numeric(res_HEM$u), 
           leverage_HEM = res_HEM$leverage)
  df_est$time <- as.numeric(difftime(ed,st,units="mins"))
  cat(paste0("bigRR estimation is DONE with Time ",difftime(ed,st,units="mins")," min \n"))
  
  return(df_est)
}

cat(paste0("========== estimation bigRR | h2=",h2," pi=",pi," Ntrain=",Ntrain," simID=",simID," ==========","\n"))
st_ID = Sys.time()
df_est <- bigRRest(y=y_sim[ind_train], G=G_train, df_map=df_map)

# save
if (!fs::dir_exists(paste0(workpath,"/Ntrain",Ntrain,"/h2",h2,"_pi",pi,"/res_est"))) fs::dir_create(paste0(workpath,"/Ntrain",Ntrain,"/h2",h2,"_pi",pi,"/res_est"))
saveRDS(df_est, file = paste0(workpath,"/Ntrain",Ntrain,"/h2",h2,"_pi",pi,"/res_est/df_est_bigRR_simID",simID,".rds"))

rm(df_est)

ed_ID = Sys.time()
cat(paste0("Estimation is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))




