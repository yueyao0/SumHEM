###############################################################################
# Project: SumHEM
# Task: simulation with UKB genotype
# Sub-task: small GWAS
###############################################################################

##### sample size
ind_train = readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      if (!fs::dir_exists(workpath)) fs::dir_create(workpath)
      ind_train_train <- sort(sample(ind_train, size = N_train))
      saveRDS(ind_train_train, file = paste0(workpath,"/ind_train_train.rds"))
    }
  }
}

##### copy true values
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_copy_true.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      cm <- paste0("cp -a", 
                   " /opt/working/projects/prj_035_LDpredRR/UKBB/simulation/continuous/","h2",h2,"_pi",pi,"/res_true/.", 
                   " /opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train,"/res_true/", 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### GWAS
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_gwas.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      file_ind_train = paste0(workpath,"/ind_train_train.rds")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_gwas.R", 
                     " h2=",h2, " pi=",pi, " simID=",simID, 
                     " file_ind_train=",file_ind_train, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### estimate (SumHEM)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM_small.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      h2input = h2
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      file_ind_train = paste0(workpath,"/ind_train_train.rds")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM.R", 
                     " h2=",h2, " pi=",pi, " h2input=",h2input, 
                     " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                     " file_ind_train=",file_ind_train, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### estimate (LDpred)
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpred_small.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      h2input = h2
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      file_ind_train = paste0(workpath,"/ind_train_train.rds")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpred.R", 
                     " h2=",h2, " pi=",pi, " h2input=",h2input, 
                     " simID=",simID, " NCORES=",NCORES, 
                     " file_ind_train=",file_ind_train, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### estimate (SuSiE)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SuSiE_small.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      file_ind_train = paste0(workpath,"/ind_train_train.rds")
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SuSiE.R", 
                     " h2=",h2, " pi=",pi, 
                     " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                     " file_ind_train=",file_ind_train, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### predict (SumHEM)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM_small.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM.R", 
                     " h2=",h2, " pi=",pi, " simID=",simID, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### predict (LDpred)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_LDpred_small.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_LDpred.R", 
                     " h2=",h2, " pi=",pi, " simID=",simID, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### predict (SuSiE)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SuSiE_small.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(84000,42000,21000,10500,5250,2625)) {
      workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
      for (simID in 1:Nsim) {
        cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SuSiE.R", 
                     " h2=",h2, " pi=",pi, " simID=",simID, 
                     " workpath=",workpath, 
                     "\n")
        cat(cm, file = filename, append = TRUE)
      }
    }
  }
}

##### evaluation r2
require(dplyr)
ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
Nsim = 20
df_eval_r2_small <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(168000,84000,42000,21000,10500,5250,2625)) {
      if (N_train==168000) {
        workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi)
        ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      } else {
        workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
        ind_train <- readRDS(paste0(workpath,"/ind_train_train.rds"))
      }
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation r2 | h2=",h2," pi=",pi," N_train=",N_train," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_pred/ls_y_pred_SumHEM_simID",simID,".rds")
          file_SuSiE = paste0(workpath,"/res_pred/ls_y_pred_SuSiE_simID",simID,".rds")
          file_LDpred = paste0(workpath,"/res_pred/ls_y_pred_LDpred_simID",simID,".rds")
          y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
          y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
          ls_y_pred_SumHEM <- readRDS(file_SumHEM)
          ls_y_pred_SuSiE <- readRDS(file_SuSiE)
          ls_y_pred_LDpred <- readRDS(file_LDpred)
          df_y_pred <- data.frame(y_sim = y_sim, y_true = y_gen, 
                                  y_SumRR = ls_y_pred_SumHEM$y_SumRR, y_SumHEM = ls_y_pred_SumHEM$y_SumHEM, 
                                  y_SuSiE = ls_y_pred_SuSiE$y_SuSiE, 
                                  y_inf_LDpred = ls_y_pred_LDpred$y_inf_LDpred, y_auto_LDpred = ls_y_pred_LDpred$y_auto_LDpred)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, N_train = N_train, 
                           
                           r2est_true = summary(lm(df_y_pred$y_true[ind_train] ~ df_y_pred$y_sim[ind_train]))$r.squared, 
                           r2est_SumRR = summary(lm(df_y_pred$y_SumRR[ind_train] ~ df_y_pred$y_sim[ind_train]))$r.squared, 
                           r2est_SumHEM = summary(lm(df_y_pred$y_SumHEM[ind_train] ~ df_y_pred$y_sim[ind_train]))$r.squared, 
                           r2est_SuSiE = summary(lm(df_y_pred$y_SuSiE[ind_train] ~ df_y_pred$y_sim[ind_train]))$r.squared, 
                           r2est_inf_LDpred = summary(lm(df_y_pred$y_inf_LDpred[ind_train] ~ df_y_pred$y_sim[ind_train]))$r.squared, 
                           r2est_auto_LDpred = summary(lm(df_y_pred$y_auto_LDpred[ind_train] ~ df_y_pred$y_sim[ind_train]))$r.squared, 
                           
                           r2val_true = summary(lm(df_y_pred$y_true[ind_test] ~ df_y_pred$y_sim[ind_test]))$r.squared, 
                           r2val_SumRR = summary(lm(df_y_pred$y_SumRR[ind_test] ~ df_y_pred$y_sim[ind_test]))$r.squared, 
                           r2val_SumHEM = summary(lm(df_y_pred$y_SumHEM[ind_test] ~ df_y_pred$y_sim[ind_test]))$r.squared, 
                           r2val_SuSiE = summary(lm(df_y_pred$y_SuSiE[ind_test] ~ df_y_pred$y_sim[ind_test]))$r.squared, 
                           r2val_inf_LDpred = summary(lm(df_y_pred$y_inf_LDpred[ind_test] ~ df_y_pred$y_sim[ind_test]))$r.squared, 
                           r2val_auto_LDpred = summary(lm(df_y_pred$y_auto_LDpred[ind_test] ~ df_y_pred$y_sim[ind_test]))$r.squared)
        }
        df_eval_r2_small <- rbind(df_eval_r2_small, df)
      }
    }
  }
}
saveRDS(df_eval_r2_small, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_r2_small.rds"))

##### evaluation: h2
require(dplyr)
Nsim = 20
df_eval_h2_small <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(168000,84000,42000,21000,10500,5250,2625)) {
      if (N_train==168000) {
        workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi)
        ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      } else {
        workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
        ind_train <- readRDS(paste0(workpath,"/ind_train_train.rds"))
      }
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation h2 | h2=",h2," pi=",pi," N_train=",N_train," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
          file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
          file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
          # b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          # Rb_true <- readRDS(paste0(workpath,"/res_true/Rb_true_simID",simID,".rds"))
          y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
          y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
          df_est_SuSiE <- readRDS(file_SuSiE)
          df_est_LDpred <- readRDS(file_LDpred)
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, N_train = N_train, 
                           h2_sim = as.numeric(var(y_gen[ind_train])/var(y_sim[ind_train])), 
                           # h2_true = as.numeric(b_true %*% Rb_true), 
                           h2_SumRR = as.numeric(df_est_SumHEM$b_SumRR %*% df_est_SumHEM$Rb_SumRR), 
                           h2_SumHEM = as.numeric(df_est_SumHEM$b_SumHEM %*% df_est_SumHEM$Rb_SumHEM),
                           h2_SuSiE = as.numeric(df_est_SuSiE$b_SuSiE %*% df_est_SuSiE$Rb_SuSiE),
                           h2_inf_LDpred = as.numeric(df_est_LDpred$b_inf_LDpred %*% df_est_LDpred$Rb_inf_LDpred), 
                           h2_auto_LDpred = as.numeric(df_est_LDpred$b_auto_LDpred %*% df_est_LDpred$Rb_auto_LDpred))
        }
        df_eval_h2_small <- rbind(df_eval_h2_small, df)
      }
    }
  }
}
saveRDS(df_eval_h2_small, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_h2_small.rds"))

##### evaluation: f1-score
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
df_eval_f1_small <- NULL
for (h2 in c(0.1)) {
  for (pi in c(0.1)) {
    for (N_train in c(168000,84000,42000,21000,10500,5250,2625)) {
      if (N_train==168000) {
        workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi)
        ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
      } else {
        workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_N",N_train)
        ind_train <- readRDS(paste0(workpath,"/ind_train_train.rds"))
      }
      ls_mat_b_true = ls_mat_b_SumRR = ls_mat_b_SumHEM = 
        ls_mat_b_SuSiE = 
        ls_mat_b_inf_LDpred = ls_mat_b_auto_LDpred <- vector(mode="list", length=Nsim)
      ls_f1_b_true = ls_f1_b_SumRR = ls_f1_b_SumHEM = 
        ls_f1_b_SuSiE = 
        ls_f1_b_inf_LDpred = ls_f1_b_auto_LDpred  <- vector(mode="list", length=Nsim)
      for (simID in 1:Nsim) {
        print(paste0("===== evaluation f1-score | h2=",h2," pi=",pi," N_train=",N_train," simID=",simID,"/",Nsim," ====="))
        # load the data
        {
          file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
          file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
          file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
          b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
          df_est_SumHEM <- readRDS(file_SumHEM)
          df_est_SuSiE <- readRDS(file_SuSiE)
          df_est_LDpred <- readRDS(file_LDpred)
        }
        # confusion matrix of b_est vs true
        {
          ls_mat_b_true[[simID]] <- con_mat(b1 = b_true, b2 = b_true, threshold = mythreshold)
          ls_mat_b_SumRR[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumRR, threshold = mythreshold)
          ls_mat_b_SumHEM[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumHEM, threshold = mythreshold)
          ls_mat_b_SuSiE[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SuSiE$b_SuSiE, threshold = mythreshold)
          ls_mat_b_inf_LDpred[[simID]] <- con_mat(b1 = b_true, b2 = df_est_LDpred$b_inf_LDpred, threshold = mythreshold)
          ls_mat_b_auto_LDpred[[simID]] <- con_mat(b1 = b_true, b2 = df_est_LDpred$b_auto_LDpred, threshold = mythreshold)
        }
        # f1-score of b_est vs true
        {
          ls_f1_b_true[[simID]] <- f1_score(mat = ls_mat_b_true[[simID]])
          ls_f1_b_SumRR[[simID]] <- f1_score(mat = ls_mat_b_SumRR[[simID]])
          ls_f1_b_SumHEM[[simID]] <- f1_score(mat = ls_mat_b_SumHEM[[simID]])
          ls_f1_b_SuSiE[[simID]] <- f1_score(mat = ls_mat_b_SuSiE[[simID]])
          ls_f1_b_inf_LDpred[[simID]] <- f1_score(mat = ls_mat_b_inf_LDpred[[simID]])
          ls_f1_b_auto_LDpred[[simID]] <- f1_score(mat = ls_mat_b_auto_LDpred[[simID]])
        }
        # dataframe
        {
          df <- data.frame(simID = simID, h2 = h2, pi = pi, N_train = N_train, 
                           
                           micro_f1_true = ls_f1_b_true[[simID]]$micro_f1, 
                           micro_f1_SumRR = ls_f1_b_SumRR[[simID]]$micro_f1, 
                           micro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$micro_f1, 
                           micro_f1_SuSiE = ls_f1_b_SuSiE[[simID]]$micro_f1, 
                           micro_f1_inf_LDpred = ls_f1_b_inf_LDpred[[simID]]$micro_f1, 
                           micro_f1_auto_LDpred = ls_f1_b_auto_LDpred[[simID]]$micro_f1, 
                           
                           weighted_f1_true = ls_f1_b_true[[simID]]$weighted_f1, 
                           weighted_f1_SumRR = ls_f1_b_SumRR[[simID]]$weighted_f1, 
                           weighted_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$weighted_f1, 
                           weighted_f1_SuSiE = ls_f1_b_SuSiE[[simID]]$weighted_f1, 
                           weighted_f1_inf_LDpred = ls_f1_b_inf_LDpred[[simID]]$weighted_f1, 
                           weighted_f1_auto_LDpred = ls_f1_b_auto_LDpred[[simID]]$weighted_f1, 
                           
                           macro_f1_true = ls_f1_b_true[[simID]]$macro_f1, 
                           macro_f1_SumRR = ls_f1_b_SumRR[[simID]]$macro_f1, 
                           macro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$macro_f1, 
                           macro_f1_SuSiE = ls_f1_b_SuSiE[[simID]]$macro_f1, 
                           macro_f1_inf_LDpred = ls_f1_b_inf_LDpred[[simID]]$macro_f1, 
                           macro_f1_auto_LDpred = ls_f1_b_auto_LDpred[[simID]]$macro_f1, )
        }
        df_eval_f1_small <- rbind(df_eval_f1_small, df)
      }
    }
  }
}
saveRDS(df_eval_f1_small, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_f1_small.rds"))

