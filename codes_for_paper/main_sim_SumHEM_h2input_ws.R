###############################################################################
# Project: SumHEM
# Task: simulation with UKB genotype
# Sub-task: SumHEM h2input & window size
###############################################################################

##### estimate (SumHEM h2input)
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM_h2input.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      ws = 500
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM.R", 
                     " h2=",h2, " pi=",pi, " h2input=",h2input, 
                     " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### predict (SumHEM h2input)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM_h2input.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      ws = 500
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM.R", 
                     " h2=",h2, " pi=",pi, " simID=",simID, 
                     " h2input=",h2input, " ws=",ws, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### estimate (SumHEM window size)
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM_ws.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      h2input = h2
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM.R", 
                     " h2=",h2, " pi=",pi, " h2input=",h2input, 
                     " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### predict (SumHEM window size)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM_ws.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      h2input = h2
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM.R", 
                     " h2=",h2, " pi=",pi, " simID=",simID, 
                     " h2input=",h2input, " ws=",ws, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### evaluation r2 (SumHEM h2input)
require(dplyr)
ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
Nsim = 20
df_eval_r2_h2input <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation r2 (h2input) | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_pred_h2input",h2input,"/ls_y_pred_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
          y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
          ls_y_pred_SumHEM <- readRDS(file_SumHEM)
          df_y_pred <- data.frame(y_sim = y_sim, y_true = y_gen, 
                                  y_SumRR = ls_y_pred_SumHEM$y_SumRR, 
                                  y_SumHEM = ls_y_pred_SumHEM$y_SumHEM)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           h2input = h2input, 
                           
                           r2val_true = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_true[ind_test]))$r.squared, 
                           r2val_SumRR = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumRR[ind_test]))$r.squared, 
                           r2val_SumHEM = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumHEM[ind_test]))$r.squared)
        }
        df_eval_r2_h2input <- rbind(df_eval_r2_h2input, df)
      }
    }
  }
}
saveRDS(df_eval_r2_h2input, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_r2_h2input.rds"))

##### evaluation: h2 (SumHEM h2input)
require(dplyr)
Nsim = 20
df_eval_h2_h2input <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation h2 (h2input) | h2=",h2," pi=",pi," h2input=",h2input," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_h2input",h2input,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          # b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          # Rb_true <- readRDS(paste0(workpath,"/res_true/Rb_true_simID",simID,".rds"))
          y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
          y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           h2input = h2input, 
                           h2_sim = as.numeric(var(y_gen[ind_train])/var(y_sim[ind_train])), 
                           # h2_true = as.numeric(b_true %*% Rb_true), 
                           h2_SumRR = as.numeric(df_est_SumHEM$b_SumRR %*% df_est_SumHEM$Rb_SumRR), 
                           h2_SumHEM = as.numeric(df_est_SumHEM$b_SumHEM %*% df_est_SumHEM$Rb_SumHEM))
        }
        df_eval_h2_h2input <- rbind(df_eval_h2_h2input, df)
      }
    }
  }
}
saveRDS(df_eval_h2_h2input, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_h2_h2input.rds"))

##### evaluation: f1-score (SumHEM h2input)
require(dplyr)
mythreshold = 2e-4
Nsim = 20
con_mat <- function(b1,b2,threshold=1e-5){
  mat <- matrix(NA, nrow = 3, ncol = 3) # col: b1 (ref), row: b2 (pred)
  mat[1,1] <- sum(b1<(-threshold) & b2<(-threshold))
  mat[2,1] <- sum(b1<(-threshold) & b2>(-threshold) & b2<threshold)
  mat[3,1] <- sum(b1<(-threshold) & b2>threshold)
  mat[1,2] <- sum(b1>(-threshold) & b1<threshold & b2<(-threshold))
  mat[2,2] <- sum(b1>(-threshold) & b1<threshold & b2>(-threshold) & b2<threshold)
  mat[3,2] <- sum(b1>(-threshold) & b1<threshold & b2>threshold)
  mat[1,3] <- sum(b1>threshold & b2<(-threshold))
  mat[2,3] <- sum(b1>threshold & b2>(-threshold) & b2<threshold)
  mat[3,3] <- sum(b1>threshold & b2>threshold)
  return(mat)
}
f1_score <- function(mat){
  # class 1
  TP_1 <- mat[1,1]
  FP_1 <- mat[1,2] + mat[1,3]
  FN_1 <- mat[2,1] + mat[3,1]
  TN_1 <- mat[2,2] + mat[2,3] + mat[3,2] + mat[3,3]
  P_1 <- TP_1/(TP_1+FP_1)
  R_1 <- TP_1/(TP_1+FN_1)
  f1_1 <- 2*P_1*R_1/(P_1+R_1)
  # class 2
  TP_2 <- mat[2,2]
  FP_2 <- mat[2,1] + mat[2,3]
  FN_2 <- mat[1,2] + mat[3,2]
  TN_2 <- mat[1,1] + mat[1,3] + mat[3,1] + mat[3,3]
  P_2 <- TP_2/(TP_2+FP_2)
  R_2 <- TP_2/(TP_2+FN_2)
  f1_2 <- 2*P_2*R_2/(P_2+R_2)
  # class 3
  TP_3 <- mat[3,3]
  FP_3 <- mat[3,1] + mat[3,2]
  FN_3 <- mat[1,3] + mat[2,3]
  TN_3 <- mat[1,1] + mat[1,2] + mat[2,1] + mat[2,2]
  P_3 <- TP_3/(TP_3+FP_3)
  R_3 <- TP_3/(TP_3+FN_3)
  f1_3 <- 2*P_3*R_3/(P_3+R_3)
  # micro
  micro_P <- (TP_1+TP_2+TP_3)/(TP_1+TP_2+TP_3+FP_1+FP_2+FP_3)
  micro_R <- (TP_1+TP_2+TP_3)/(TP_1+TP_2+TP_3+FN_1+FN_2+FN_3)
  micro_f1 <- 2*micro_P*micro_R/(micro_P+micro_R)
  # macro
  macro_f1 <- (f1_1+f1_2+f1_3)/3
  # weighted
  weighted_f1 <- (sum(mat[,1])*f1_1+sum(mat[,2])*f1_2+sum(mat[,3])*f1_3)/sum(mat)
  # summarise
  f1 <- list(micro_f1 = micro_f1, macro_f1 = macro_f1, weighted_f1 = weighted_f1)
  return(f1)
}
df_eval_f1_h2input <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      ls_mat_b_true = ls_mat_b_SumRR = ls_mat_b_SumHEM <- vector(mode="list", length=Nsim)
      ls_f1_b_true = ls_f1_b_SumRR = ls_f1_b_SumHEM <- vector(mode="list", length=Nsim)
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation f1-score (h2input) | h2=",h2," pi=",pi," h2input=",h2input," mythreshold=",mythreshold," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_h2input",h2input,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # confusion matrix of b_est vs true
        {
          ls_mat_b_true[[simID]] <- con_mat(b1 = b_true, b2 = b_true, threshold = mythreshold)
          ls_mat_b_SumRR[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumRR, threshold = mythreshold)
          ls_mat_b_SumHEM[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumHEM, threshold = mythreshold)
        }
        # f1-score of b_est vs true
        {
          ls_f1_b_true[[simID]] <- f1_score(mat = ls_mat_b_true[[simID]])
          ls_f1_b_SumRR[[simID]] <- f1_score(mat = ls_mat_b_SumRR[[simID]])
          ls_f1_b_SumHEM[[simID]] <- f1_score(mat = ls_mat_b_SumHEM[[simID]])
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           h2input = h2input, 
                           mythreshold = mythreshold, 
                           
                           micro_f1_true = ls_f1_b_true[[simID]]$micro_f1, 
                           micro_f1_SumRR = ls_f1_b_SumRR[[simID]]$micro_f1, 
                           micro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$micro_f1, 
                           
                           weighted_f1_true = ls_f1_b_true[[simID]]$weighted_f1, 
                           weighted_f1_SumRR = ls_f1_b_SumRR[[simID]]$weighted_f1, 
                           weighted_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$weighted_f1, 
                           
                           macro_f1_true = ls_f1_b_true[[simID]]$macro_f1, 
                           macro_f1_SumRR = ls_f1_b_SumRR[[simID]]$macro_f1, 
                           macro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$macro_f1)
        }
        df_eval_f1_h2input <- rbind(df_eval_f1_h2input, df)
      }
    }
  }
}
saveRDS(df_eval_f1_h2input, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_f1_h2input.rds"))

##### evaluation: correlation (SumHEM h2input)
require(dplyr)
Nsim = 20
df_eval_cor_h2input <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation correlation (h2input) | h2=",h2," pi=",pi," h2input=",h2input," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_h2input",h2input,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # dataframe
        {
          ind_causal <- b_true!=0
          ind_noncausal <- b_true==0
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           h2input = h2input, 
                           
                           cor_SumRR = as.numeric(cor(b_true,df_est_SumHEM$b_SumRR)), 
                           cor_SumHEM = as.numeric(cor(b_true,df_est_SumHEM$b_SumHEM)), 
                           
                           slope_SumRR = as.numeric(lm(b_true ~ df_est_SumHEM$b_SumRR)$coefficients[2]), 
                           slope_SumHEM = as.numeric(lm(b_true ~ df_est_SumHEM$b_SumHEM)$coefficients[2]))
        }
        df_eval_cor_h2input <- rbind(df_eval_cor_h2input, df)
      }
    }
  }
}
saveRDS(df_eval_cor_h2input, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_cor_h2input.rds"))

##### evaluation: beta distribution (SumHEM h2input)
require(dplyr)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds")) %>% 
  rename("rsid"="SNP")
Nsim = 20
n_bins = 11
df_eval_meanbins_h2input <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (h2input in c(0.01,0.05,0.15,0.2)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation beta distribution (h2input) | h2=",h2," pi=",pi," h2input=",h2input," simID=",simID,"/",Nsim," ====="))
        ## load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_h2input",h2input,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        ## beta in bins
        {
          df_betadist <- df_map %>% select(rsid,chr,pos) %>% 
            mutate(n_bins = n_bins, bins = NA) %>% 
            mutate(b_true = b_true, 
                   b_SumRR = df_est_SumHEM$b_SumRR, 
                   b_SumHEM = df_est_SumHEM$b_SumHEM)
          # when true beta < 0
          bins <- seq(from = 0, to = 1, by = 1/((n_bins-1)/2))
          qt <- quantile(b_true[b_true<0], probs = bins)
          for (k in 1:((n_bins-1)/2)) {
            if (k==1) {
              bin_st = qt[k]-1e-10
            } else {
              bin_st = qt[k]
            }
            bin_ed = qt[k+1]
            df_betadist$bins[df_betadist$b_true>bin_st & df_betadist$b_true<=bin_ed] <- paste0("bin_",k)
          }
          # when true beta = 0
          df_betadist$bins[df_betadist$b_true==0] <- paste0("bin_",(n_bins-1)/2+1)
          # when true beta > 0
          bins <- seq(from = 0, to = 1, by = 1/((n_bins-1)/2))
          qt <- quantile(b_true[b_true>0], probs = bins)
          for (k in 1:((n_bins-1)/2)) {
            if (k==1) {
              bin_st = qt[k]-1e-10
            } else {
              bin_st = qt[k]
            }
            bin_ed = qt[k+1]
            df_betadist$bins[df_betadist$b_true>bin_st & df_betadist$b_true<=bin_ed] <- paste0("bin_",k+(n_bins-1)/2+1)
          }
        }
        ## statistic in bins
        {
          M_bins <- numeric(n_bins)
          meanbins_true = meanbins_SumRR = meanbins_SumHEM <- numeric(n_bins)
          for (k in 1:n_bins) {
            tmp <- df_betadist %>% filter(bins==paste0("bin_",k))
            M_bins[k] <- nrow(tmp)
            meanbins_true[k] <- mean(tmp$b_true)
            meanbins_SumRR[k] <- mean(tmp$b_SumRR)
            meanbins_SumHEM[k] <- mean(tmp$b_SumHEM)
          }
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           n_bins = n_bins, bins = paste0("bin_",1:n_bins), M_bins = M_bins, 
                           h2input = h2input, 
                           meanbins_true = meanbins_true, 
                           meanbins_SumRR = meanbins_SumRR, 
                           meanbins_SumHEM = meanbins_SumHEM)
        }
        df_eval_meanbins_h2input <- rbind(df_eval_meanbins_h2input, df)
      }
    }
  }
}
saveRDS(df_eval_meanbins_h2input, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_meanbins_h2input.rds"))

##### evaluation r2 (SumHEM window size)
require(dplyr)
ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
Nsim = 20
df_eval_r2_ws <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation r2 (ws) | h2=",h2," pi=",pi," ws=",ws," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_pred_ws",ws,"/ls_y_pred_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
          y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
          ls_y_pred_SumHEM <- readRDS(file_SumHEM)
          df_y_pred <- data.frame(y_sim = y_sim, y_true = y_gen, 
                                  y_SumRR = ls_y_pred_SumHEM$y_SumRR, 
                                  y_SumHEM = ls_y_pred_SumHEM$y_SumHEM)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           ws = ws, 
                           
                           r2val_true = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_true[ind_test]))$r.squared, 
                           r2val_SumRR = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumRR[ind_test]))$r.squared, 
                           r2val_SumHEM = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumHEM[ind_test]))$r.squared)
        }
        df_eval_r2_ws <- rbind(df_eval_r2_ws, df)
      }
    }
  }
}
saveRDS(df_eval_r2_ws, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_r2_ws.rds"))

##### evaluation: h2 (SumHEM window size)
require(dplyr)
Nsim = 20
df_eval_h2_ws <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation h2 (ws) | h2=",h2," pi=",pi," ws=",ws," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_ws",ws,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          # b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          # Rb_true <- readRDS(paste0(workpath,"/res_true/Rb_true_simID",simID,".rds"))
          y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
          y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           ws = ws, 
                           h2_sim = as.numeric(var(y_gen[ind_train])/var(y_sim[ind_train])), 
                           # h2_true = as.numeric(b_true %*% Rb_true), 
                           h2_SumRR = as.numeric(df_est_SumHEM$b_SumRR %*% df_est_SumHEM$Rb_SumRR), 
                           h2_SumHEM = as.numeric(df_est_SumHEM$b_SumHEM %*% df_est_SumHEM$Rb_SumHEM))
        }
        df_eval_h2_ws <- rbind(df_eval_h2_ws, df)
      }
    }
  }
}
saveRDS(df_eval_h2_ws, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_h2_ws.rds"))

##### evaluation: f1-score (SumHEM window size)
require(dplyr)
mythreshold = 2e-4
Nsim = 20
con_mat <- function(b1,b2,threshold=1e-5){
  mat <- matrix(NA, nrow = 3, ncol = 3) # col: b1 (ref), row: b2 (pred)
  mat[1,1] <- sum(b1<(-threshold) & b2<(-threshold))
  mat[2,1] <- sum(b1<(-threshold) & b2>(-threshold) & b2<threshold)
  mat[3,1] <- sum(b1<(-threshold) & b2>threshold)
  mat[1,2] <- sum(b1>(-threshold) & b1<threshold & b2<(-threshold))
  mat[2,2] <- sum(b1>(-threshold) & b1<threshold & b2>(-threshold) & b2<threshold)
  mat[3,2] <- sum(b1>(-threshold) & b1<threshold & b2>threshold)
  mat[1,3] <- sum(b1>threshold & b2<(-threshold))
  mat[2,3] <- sum(b1>threshold & b2>(-threshold) & b2<threshold)
  mat[3,3] <- sum(b1>threshold & b2>threshold)
  return(mat)
}
f1_score <- function(mat){
  # class 1
  TP_1 <- mat[1,1]
  FP_1 <- mat[1,2] + mat[1,3]
  FN_1 <- mat[2,1] + mat[3,1]
  TN_1 <- mat[2,2] + mat[2,3] + mat[3,2] + mat[3,3]
  P_1 <- TP_1/(TP_1+FP_1)
  R_1 <- TP_1/(TP_1+FN_1)
  f1_1 <- 2*P_1*R_1/(P_1+R_1)
  # class 2
  TP_2 <- mat[2,2]
  FP_2 <- mat[2,1] + mat[2,3]
  FN_2 <- mat[1,2] + mat[3,2]
  TN_2 <- mat[1,1] + mat[1,3] + mat[3,1] + mat[3,3]
  P_2 <- TP_2/(TP_2+FP_2)
  R_2 <- TP_2/(TP_2+FN_2)
  f1_2 <- 2*P_2*R_2/(P_2+R_2)
  # class 3
  TP_3 <- mat[3,3]
  FP_3 <- mat[3,1] + mat[3,2]
  FN_3 <- mat[1,3] + mat[2,3]
  TN_3 <- mat[1,1] + mat[1,2] + mat[2,1] + mat[2,2]
  P_3 <- TP_3/(TP_3+FP_3)
  R_3 <- TP_3/(TP_3+FN_3)
  f1_3 <- 2*P_3*R_3/(P_3+R_3)
  # micro
  micro_P <- (TP_1+TP_2+TP_3)/(TP_1+TP_2+TP_3+FP_1+FP_2+FP_3)
  micro_R <- (TP_1+TP_2+TP_3)/(TP_1+TP_2+TP_3+FN_1+FN_2+FN_3)
  micro_f1 <- 2*micro_P*micro_R/(micro_P+micro_R)
  # macro
  macro_f1 <- (f1_1+f1_2+f1_3)/3
  # weighted
  weighted_f1 <- (sum(mat[,1])*f1_1+sum(mat[,2])*f1_2+sum(mat[,3])*f1_3)/sum(mat)
  # summarise
  f1 <- list(micro_f1 = micro_f1, macro_f1 = macro_f1, weighted_f1 = weighted_f1)
  return(f1)
}
df_eval_f1_ws <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      ls_mat_b_true = ls_mat_b_SumRR = ls_mat_b_SumHEM <- vector(mode="list", length=Nsim)
      ls_f1_b_true = ls_f1_b_SumRR = ls_f1_b_SumHEM <- vector(mode="list", length=Nsim)
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation f1-score (ws) | h2=",h2," pi=",pi," ws=",ws," mythreshold=",mythreshold," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_ws",ws,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # confusion matrix of b_est vs true
        {
          ls_mat_b_true[[simID]] <- con_mat(b1 = b_true, b2 = b_true, threshold = mythreshold)
          ls_mat_b_SumRR[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumRR, threshold = mythreshold)
          ls_mat_b_SumHEM[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumHEM, threshold = mythreshold)
        }
        # f1-score of b_est vs true
        {
          ls_f1_b_true[[simID]] <- f1_score(mat = ls_mat_b_true[[simID]])
          ls_f1_b_SumRR[[simID]] <- f1_score(mat = ls_mat_b_SumRR[[simID]])
          ls_f1_b_SumHEM[[simID]] <- f1_score(mat = ls_mat_b_SumHEM[[simID]])
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           ws = ws, 
                           mythreshold = mythreshold, 
                           
                           micro_f1_true = ls_f1_b_true[[simID]]$micro_f1, 
                           micro_f1_SumRR = ls_f1_b_SumRR[[simID]]$micro_f1, 
                           micro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$micro_f1, 
                           
                           weighted_f1_true = ls_f1_b_true[[simID]]$weighted_f1, 
                           weighted_f1_SumRR = ls_f1_b_SumRR[[simID]]$weighted_f1, 
                           weighted_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$weighted_f1, 
                           
                           macro_f1_true = ls_f1_b_true[[simID]]$macro_f1, 
                           macro_f1_SumRR = ls_f1_b_SumRR[[simID]]$macro_f1, 
                           macro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$macro_f1)
        }
        df_eval_f1_ws <- rbind(df_eval_f1_ws, df)
      }
    }
  }
}
saveRDS(df_eval_f1_ws, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_f1_ws.rds"))

##### evaluation: correlation (SumHEM window size)
require(dplyr)
Nsim = 20
df_eval_cor_ws <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation correlation (ws) | h2=",h2," pi=",pi," ws=",ws," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_ws",ws,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # dataframe
        {
          ind_causal <- b_true!=0
          ind_noncausal <- b_true==0
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           ws = ws, 
                           
                           cor_SumRR = as.numeric(cor(b_true,df_est_SumHEM$b_SumRR)), 
                           cor_SumHEM = as.numeric(cor(b_true,df_est_SumHEM$b_SumHEM)), 
                           
                           slope_SumRR = as.numeric(lm(b_true ~ df_est_SumHEM$b_SumRR)$coefficients[2]), 
                           slope_SumHEM = as.numeric(lm(b_true ~ df_est_SumHEM$b_SumHEM)$coefficients[2]))
        }
        df_eval_cor_ws <- rbind(df_eval_cor_ws, df)
      }
    }
  }
}
saveRDS(df_eval_cor_ws, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_cor_ws.rds"))

##### evaluation: beta distribution (SumHEM window size)
require(dplyr)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds")) %>% 
  rename("rsid"="SNP")
Nsim = 20
n_bins = 11
df_eval_meanbins_ws <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,1000,2000)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation beta distribution (ws) | h2=",h2," pi=",pi," ws=",ws," simID=",simID,"/",Nsim," ====="))
        ## load the data
        {
          file_SumHEM = paste0(workpath,"/res_est_ws",ws,"/df_est_SumHEM_simID",simID,".rds")
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        ## beta in bins
        {
          df_betadist <- df_map %>% select(rsid,chr,pos) %>% 
            mutate(n_bins = n_bins, bins = NA) %>% 
            mutate(b_true = b_true, 
                   b_SumRR = df_est_SumHEM$b_SumRR, 
                   b_SumHEM = df_est_SumHEM$b_SumHEM)
          # when true beta < 0
          bins <- seq(from = 0, to = 1, by = 1/((n_bins-1)/2))
          qt <- quantile(b_true[b_true<0], probs = bins)
          for (k in 1:((n_bins-1)/2)) {
            if (k==1) {
              bin_st = qt[k]-1e-10
            } else {
              bin_st = qt[k]
            }
            bin_ed = qt[k+1]
            df_betadist$bins[df_betadist$b_true>bin_st & df_betadist$b_true<=bin_ed] <- paste0("bin_",k)
          }
          # when true beta = 0
          df_betadist$bins[df_betadist$b_true==0] <- paste0("bin_",(n_bins-1)/2+1)
          # when true beta > 0
          bins <- seq(from = 0, to = 1, by = 1/((n_bins-1)/2))
          qt <- quantile(b_true[b_true>0], probs = bins)
          for (k in 1:((n_bins-1)/2)) {
            if (k==1) {
              bin_st = qt[k]-1e-10
            } else {
              bin_st = qt[k]
            }
            bin_ed = qt[k+1]
            df_betadist$bins[df_betadist$b_true>bin_st & df_betadist$b_true<=bin_ed] <- paste0("bin_",k+(n_bins-1)/2+1)
          }
        }
        ## statistic in bins
        {
          M_bins <- numeric(n_bins)
          meanbins_true = meanbins_SumRR = meanbins_SumHEM <- numeric(n_bins)
          for (k in 1:n_bins) {
            tmp <- df_betadist %>% filter(bins==paste0("bin_",k))
            M_bins[k] <- nrow(tmp)
            meanbins_true[k] <- mean(tmp$b_true)
            meanbins_SumRR[k] <- mean(tmp$b_SumRR)
            meanbins_SumHEM[k] <- mean(tmp$b_SumHEM)
          }
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           n_bins = n_bins, bins = paste0("bin_",1:n_bins), M_bins = M_bins, 
                           ws = ws, 
                           meanbins_true = meanbins_true, 
                           meanbins_SumRR = meanbins_SumRR, 
                           meanbins_SumHEM = meanbins_SumHEM)
        }
        df_eval_meanbins_ws <- rbind(df_eval_meanbins_ws, df)
      }
    }
  }
}
saveRDS(df_eval_meanbins_ws, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_meanbins_ws.rds"))

##### evaluation: time (SumHEM window size)
require(dplyr)
Nsim = 20
df_eval_time_ws <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (ws in c(250,500,1000,2000)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
      ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation time (ws) | h2=",h2," pi=",pi," ws=",ws," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          if (ws==500) {
            file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
          } else {
            file_SumHEM = paste0(workpath,"/res_est_ws",ws,"/df_est_SumHEM_simID",simID,".rds")
          }
          if (!(file.exists(file_SumHEM))) {
            print("missing file !!!")
            next
          }
          df_est_SumHEM <- readRDS(file_SumHEM)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                           ws = ws, 
                           time_SumHEM = as.numeric(df_est_SumHEM$time[1]))
        }
        df_eval_time_ws <- rbind(df_eval_time_ws, df)
      }
    }
  }
}
saveRDS(df_eval_time_ws, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_time_ws.rds"))

