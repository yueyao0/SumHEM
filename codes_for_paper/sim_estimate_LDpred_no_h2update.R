###############################################################################
# Project: SumHEM
# Task: simulation | LDpred2-auto without h2-updating
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
h2 <- gsub(x = args[grep(x = args, pattern = "h2=")], pattern = "h2=", replacement = "")
pi <- gsub(x = args[grep(x = args, pattern = "pi=")], pattern = "pi=", replacement = "")
h2input <- gsub(x = args[grep(x = args, pattern = "h2input=")], pattern = "h2input=", replacement = "")
piinput <- gsub(x = args[grep(x = args, pattern = "piinput=")], pattern = "piinput=", replacement = "")
simID <- gsub(x = args[grep(x = args, pattern = "simID=")], pattern = "simID=", replacement = "")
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
if (length(piinput)!=0) {
  piinput <- as.numeric(piinput)
} else {
  piinput <- pi
}
simID <- as.numeric(simID)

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
myLDpredest <-
  function(df_gwas, df_map, h2input, piinput, 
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
    estimation_chr <- function(df_gwas_chr,df_map_chr,R_chr,h2input,piinput=NULL,M,
                               SFBM_file=NULL){
      R_chr <- R_chr[df_map_chr$mapID, df_map_chr$mapID]
      res_chr <- list(h2input = h2input, M = M, M_chr = ncol(R_chr))
      
      ## LDpred2-auto without h2-update
      myLDpred2auto <- function(R_chr, df_beta, h2_init, vec_p_init = 0.1, shrink_corr = 1, 
                                allow_jump_sign = TRUE, update_h2 = TRUE){
        # bigsnpr::snp_ldpred2_auto
        burn_in = 500
        num_iter = 200
        report_step = num_iter+1
        scale <- sqrt(df_beta$n_eff*df_beta$beta_se^2 + df_beta$beta^2)
        beta_hat <- df_beta$beta/scale
        # ldpred2_gibbs_auto
        beta_init = rep(0, length(beta_hat))
        n_vec = df_beta$n_eff
        p_init = vec_p_init[1]
        MIN_P = 1e-5
        MIN_H2 = 1e-4
        m = length(beta_init)
        curr_beta = beta_init
        avg_beta = avg_postp = avg_beta_hat <- numeric(m)
        next_k_reported = burn_in - 1 + report_step
        num_iter_tot = burn_in + num_iter
        path_p_est = path_h2_est <- numeric(num_iter_tot)
        cur_h2_est = 0
        pipi = p_init
        h2h2 = h2_init
        avg_p = 0
        avg_h2 = 0
        for (kk in 1:num_iter_tot) {
          st_kk = Sys.time()
          cat(paste0("kk=",kk,"/",num_iter_tot,"\t"))
          
          nb_causal = 0
          h2_per_var = h2h2 / (m * pipi)
          inv_odd_p = (1 - pipi) / pipi
          for (jj in 1:m) {
            dotprod = as.numeric(curr_beta[-jj] %*% R_chr[-jj,jj])
            res_beta_hat_j = as.numeric(beta_hat[jj] + shrink_corr * (curr_beta[jj] - dotprod)) # residualised marginal effect
            C1 = h2_per_var * n_vec[jj]
            C2 = 1 / (1 + 1 / C1)
            C3 = C2 * res_beta_hat_j
            C4 = sqrt(C2 / n_vec[jj])
            postp = 1 / (1 + inv_odd_p * sqrt(1+C1) * exp(-(C3/C4)^2/2)) # probability that variant j is causal
            prev_beta = curr_beta[jj]
            dotprod_shrunk = shrink_corr*dotprod + (1-shrink_corr)*prev_beta
            if (kk >= burn_in) {
              avg_postp[jj] = avg_postp[jj] + postp;
              avg_beta[jj] = avg_beta[jj] + C3 * postp;
              avg_beta_hat[jj] = avg_beta_hat[jj] + dotprod_shrunk;
            }
            diff = -prev_beta
            if (postp>runif(1)) { # causal variant with probability postp
              samp_beta = rnorm(1, mean = C3, sd = C4) # sample beta with posterior estimate
              if (!allow_jump_sign & (samp_beta*prev_beta)<0) {
                curr_beta[jj] = 0
                if (kk >= burn_in) {
                  avg_postp[jj] = avg_postp[jj] - postp;
                  avg_beta[jj] = avg_beta[jj] - C3 * postp;
                }
              } else {
                curr_beta[jj] = samp_beta
                diff = diff + samp_beta
                nb_causal = nb_causal + 1
              }
            } else {
              curr_beta[jj] = 0
            }
            cur_h2_est = cur_h2_est + diff*(2*dotprod_shrunk+diff)
          }
          pipi = max(rbeta(1, 1+nb_causal, 1+m-nb_causal), MIN_P) # update posterior estimate of polygenicity
          if (update_h2) {
            h2h2 = max(cur_h2_est, MIN_H2) # update heritability
          } else {
            h2h2 = h2_init # no update heritability
          }
          if (kk >= burn_in) {
            avg_p = avg_p + pipi
            avg_h2 = avg_h2 + h2h2
            if (kk == next_k_reported) {
              next_k_reported = next_k_reported + report_step;
            }
          }
          path_p_est[kk] = pipi
          path_h2_est[kk] = h2h2
          
          ed_kk = Sys.time()
          cat(paste0("Time ",difftime(ed_kk,st_kk,units="mins")," min \n"))
        }
        est_p  = avg_p  / num_iter
        est_h2 = avg_h2 / num_iter
        
        return(list(beta_est = avg_beta / num_iter * scale, 
                    postp_est = avg_postp / num_iter, 
                    corr_est = avg_beta_hat / num_iter, 
                    p_est = est_p, 
                    h2_est = est_h2, 
                    path_p_est = path_p_est, 
                    path_h2_est = path_h2_est))
      }
      model <- myLDpred2auto(R_chr = R_chr, df_beta = df_gwas_chr %>% rename("beta_se"="se","n_eff"="N"), 
                             vec_p_init = piinput, 
                             h2_init = h2input*nrow(df_gwas_chr)/M, 
                             allow_jump_sign = FALSE, update_h2 = FALSE)
      res_chr$b_my_LDpred <- model$beta_est / df_gwas_chr$scale
      res_chr$pp_my_LDpred <- model$postp_est
      res_chr$h2_my_LDpred <- model$h2_est
      res_chr$pi_my_LDpred <- model$p_est
      res_chr$Rb_my_LDpred <- as.numeric(R_chr %*% res_chr$b_my_LDpred)
      rm(model)
      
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
                                   M = nrow(df_gwas), 
                                   SFBM_file = NULL)
      df_est_chr <- cbind(df_gwas_chr %>% select(rsid,chr,pos,sbeta,scale), df_est_chr)
      df_est <- rbind(df_est, df_est_chr)
      rm(df_gwas_chr,df_map_chr,R_chr,df_est_chr)
      ed_chr = Sys.time()
      cat(paste0("Time ",difftime(ed_chr,st_chr,units="mins")," min \n"))
    }
    ed = Sys.time()
    df_est$time <- as.numeric(difftime(ed,st,units="mins"))
    cat(paste0("LDpred-no-h2update estimation is DONE with Time ",difftime(ed,st,units="mins")," min \n"))
    
    return(df_est)
}

cat(paste0("========== estimation LDpred-no-h2update | h2=",h2," pi=",pi," simID=",simID," ==========","\n"))
st_ID = Sys.time()
df_est <- myLDpredest(df_gwas = df_gwas, df_map = df_map, 
                      h2input = h2input, piinput = piinput, 
                      LD_path = "/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM")
# save
if (!fs::dir_exists(paste0(workpath,"/res_est"))) fs::dir_create(paste0(workpath,"/res_est"))
saveRDS(df_est, file = paste0(workpath,"/res_est/df_est_myLDpred_simID",simID,".rds"))
rm(df_est)

ed_ID = Sys.time()
cat(paste0("Estimation is done !!! Time ",difftime(ed_ID,st_ID,units="mins")," min \n"))



























