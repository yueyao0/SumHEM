###############################################################################
# Project: SumHEM
# Task: simulation with UKB genotype
# Sub-task: rare & common variants
###############################################################################

##### select causal SNP: rare & common variants
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/LD_train/map.rds"))
ind_causal_rare <- which(df_map$maf<0.05) # pi = 2401/1029892 = 0.002331312
saveRDS(ind_causal_rare, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/ind_causal_rare.rds"))
ind_causal_common <- sort(sample(setdiff(1:nrow(df_map),ind_causal_rare), size = length(ind_causal_rare)))
saveRDS(ind_causal_common, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/ind_causal_common.rds"))

##### simulate & GWAS
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_simulate.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    SNP_model = "LDAK"
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_simulate.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, " simID=",simID, 
                   " SNP_model=",SNP_model, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### GWAS
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_gwas.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    SNP_model = "LDAK"
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_gwas.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, " simID=",simID, 
                   " SNP_model=",SNP_model, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (SumHEM)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_estimate_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    h2input = h2
    ws = 500
    NCORES = 5
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 16:20) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_estimate_SumHEM.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, 
                   " h2input=",h2input, " ws=",ws, " NCORES=",NCORES, 
                   " simID=",simID, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (SumHEM)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_predict_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    NCORES = 1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_predict_SumHEM.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, 
                   " simID=",simID, " NCORES=",NCORES, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (LDpred)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/LD_train/map.rds"))
ind_causal_rare <- which(df_map$maf<0.05) # pi = 2401/1029892 = 0.002331312
piinput <- length(ind_causal_rare)/nrow(df_map)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_estimate_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    h2input = h2
    piinput = piinput
    NCORES = 5
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_estimate_LDpred.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, 
                   " h2input=",h2input, " piinput=",piinput, " NCORES=",NCORES, 
                   " simID=",simID, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (LDpred)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_predict_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    NCORES = 1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_predict_LDpred.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, 
                   " simID=",simID, " NCORES=",NCORES, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (LDpred2-inf)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_estimate_LDpredinf.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    h2input = h2
    ws = 500
    NCORES = 5
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_estimate_LDpredinf.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, 
                   " h2input=",h2input, " ws=",ws, " NCORES=",NCORES, 
                   " simID=",simID, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (LDpred2-inf)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_predict_LDpredinf.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    NCORES = 1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim/sim_predict_LDpredinf.R", 
                   " h2=",h2, " SNP_causal=",SNP_causal, 
                   " simID=",simID, " NCORES=",NCORES, " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### evaluation: r2
require(dplyr)
ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/ind_train.rds"))
ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/ind_test.rds"))
Nsim = 20
df_eval_r2_sum <- NULL
for (h2 in c(0.1)) {
  for (SNP_causal in c("rare","common")) {
    # h2 = 0.1
    # SNP_causal = "rare"
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/","h2",h2,"_",SNP_causal)
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation r2 | h2=",h2," SNP_causal=",SNP_causal," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
        y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
        ls_y_pred_SumHEM <- readRDS(paste0(workpath,"/res_pred/ls_y_pred_SumHEM_simID",simID,".rds"))
        ls_y_pred_LDpred <- readRDS(paste0(workpath,"/res_pred/ls_y_pred_LDpred_simID",simID,".rds"))
        df_y_pred <- data.frame(y_sim = y_sim, y_true = y_gen, 
                                y_SumRR = ls_y_pred_SumHEM$y_SumRR, 
                                y_SumHEM = ls_y_pred_SumHEM$y_SumHEM, 
                                y_inf_LDpred = ls_y_pred_LDpred$y_inf_LDpred, 
                                y_auto_LDpred = ls_y_pred_LDpred$y_auto_LDpred)
      }
      # dataframe
      {
        df <- data.frame(simID = simID, h2 = h2, SNP_causal = SNP_causal, 
                         
                         r2est_true = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_true[ind_train]))$r.squared, 
                         r2est_SumRR = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_SumRR[ind_train]))$r.squared, 
                         r2est_SumHEM = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_SumHEM[ind_train]))$r.squared, 
                         r2est_inf_LDpred = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_inf_LDpred[ind_train]))$r.squared, 
                         r2est_auto_LDpred = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_auto_LDpred[ind_train]))$r.squared, 
                         
                         r2val_true = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_true[ind_test]))$r.squared, 
                         r2val_SumRR = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumRR[ind_test]))$r.squared, 
                         r2val_SumHEM = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumHEM[ind_test]))$r.squared, 
                         r2val_inf_LDpred = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_inf_LDpred[ind_test]))$r.squared, 
                         r2val_auto_LDpred = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_auto_LDpred[ind_test]))$r.squared)
      }
      df_eval_r2_sum <- rbind(df_eval_r2_sum, df)
    }
  }
}
saveRDS(df_eval_r2_sum, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim/df_eval_r2_sum.rds"))
