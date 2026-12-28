###############################################################################
# Project: SumHEM
# Task: simulation with UKB genotype
# Sub-task: LDAK & GCTA
###############################################################################

##### split dataset for grid of models
ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_test.rds"))
N_vali <- 68000
ind_test_vali <- sort(sample(ind_test, size = N_vali))
ind_test_test <- sort(setdiff(ind_test,ind_test_vali))
saveRDS(ind_test_vali, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_test_vali.rds"))
saveRDS(ind_test_test, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_test_test.rds"))

##### LD matrix (train) convert to SFBM
for (CHR in 1:22) {
  print(paste0("===== convert LD matrix (train) to SFBM | CHR=", CHR, "/22"," ====="))
  st_chr = Sys.time()
  
  R_chr <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM/R_chr",CHR,".rds"))
  R_chr@x[is.na(R_chr@x)] <- 1e-10
  R_SFBM <- bigsparser::as_SFBM(R_chr, backingfile = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM_SFBM/R_chr",CHR))
  R_SFBM$save()
  
  ed_chr = Sys.time()
  print(ed_chr-st_chr)
}

##### compute LD score & MAF
ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds"))
df_map <- NULL
for (CHR in 1:22) {
  print(paste0("compute LD score & MAF CHR ", CHR, "/22"))
  st_chr = Sys.time()
  obj.bigSNP <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".rds"))
  obj.bigSNP$genotypes$backingfile <- paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed/chr_",CHR,".bk")
  obj.bigSNP$genotypes$code256 <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_imputed_codes/chr_",CHR,".rds"))$code256
  R_chr <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM/R_chr",CHR,".rds"))
  df_map <- rbind(df_map, 
                  obj.bigSNP$map %>% 
                    rename("rsid"="marker.ID", "chr"="chromosome", "pos"="physical.pos", 
                           "A1"="allele1", "A2"="allele2") %>% 
                    mutate(maf = bigsnpr::snp_MAF(G = obj.bigSNP$genotypes, ind.row = ind_train, ncores = 10),
                           ld = Matrix::colSums(R_chr^2)) %>% 
                    select(rsid,chr,pos,maf,ld)
  )
}
saveRDS(df_map, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/R_dsCM/map.rds"))

##### simulate & GWAS
SNP_model = "LDAK" # GCTA,LDAK
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_simulate.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_simulate.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " SNP_model=",SNP_model, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### LDSC heritability
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_ldsch2.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_ldsch2.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (SumHEM)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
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

##### predict (SumHEM)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEM.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (LDpred-auto)
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    h2input = h2
    piinput = pi
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpred.R", 
                   " h2=",h2, " pi=",pi, " h2input=",h2input, " piinput=",piinput, 
                   " simID=",simID, " NCORES=",NCORES, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (LDpred-auto)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_LDpred.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_LDpred.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (LDpred-inf)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpredinf.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    h2input = h2
    piinput = pi
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpredinf.R", 
                   " h2=",h2, " pi=",pi, " h2input=",h2input, " piinput=",piinput, 
                   " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (LDpred-inf)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_LDpredinf.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_LDpredinf.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}
# parallel -j 20 < /opt/working/projects/prj_035_LDpredRR/UKBB/mysim_predict_LDpredws.sh

##### estimate (LDpred without h2-update)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpred_no_h2update.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.5)) {
  for (pi in c(0.1)) {
    # h2 = 0.5
    # pi = 0.1
    h2input = h2
    piinput = pi
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_LDpred_no_h2update.R", 
                   " h2=",h2, " pi=",pi, " h2input=",h2input, " piinput=",piinput, 
                   " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (SuSiE)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SuSiE.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SuSiE.R", 
                   " h2=",h2, " pi=",pi, 
                   " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (SuSiE)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SuSiE.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SuSiE.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (lassosum)
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_lassosum.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_lassosum.R", 
                   " h2=",h2, " pi=",pi, 
                   " simID=",simID, " NCORES=",NCORES, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### grid parameters (lassosum)
require(dplyr)
Nsim = 20
ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/ind_train.rds"))
N_train <- length(ind_train)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds")) %>% 
  rename("rsid"="SNP")
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      print(paste0("grid parameters lassosum | h2=",h2," pi=",pi," simID=",simID,"/",Nsim))
      ## data
      df_gwas <- as.data.frame(readRDS(paste0(workpath,"/res_gwas/ls_gwas_train_simID",simID,".rds")))
      df_gwas <- cbind(df_map %>% select(rsid,chr,pos),df_gwas) %>% 
        rename("beta"="b_gwas", "se"="b_gwas_se") %>% 
        mutate(N = N_train) %>%
        select(rsid,chr,pos,beta,se,N) %>%
        mutate(beta = ifelse(is.na(beta),0,beta), 
               se = ifelse(is.na(se),1,se), 
               scale = sqrt(beta^2+N*se^2), 
               sbeta = beta/scale) %>% 
        arrange(chr,pos)
      ## grid parameters
      lambda.min.ratio = 0.01
      nlambda = 30
      delta = c(0.001, 0.01, 0.1, 1)
      pf <- sqrt(max(df_gwas$N)/df_gwas$N)
      lambda0 <- max(abs(df_gwas$sbeta/pf))
      seq_lam <- bigsnpr::seq_log(lambda0, lambda.min.ratio * lambda0, nlambda + 1)[-1]
      grid_param <- expand.grid(lambda = seq_lam, delta = delta)
      ## save
      if (!fs::dir_exists(paste0(workpath,"/res_grid_param"))) fs::dir_create(paste0(workpath,"/res_grid_param"))
      saveRDS(grid_param, file = paste0(workpath,"/res_grid_param/df_grid_param_lassosum_simID",simID,".rds"))
    }
  }
}

##### best (lassosum)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_best_lassosum.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_best_lassosum.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (lassosum)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_lassosum.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_lassosum.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### Rb (lassosum)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_compute_Rb_lassosum.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.1
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      file_b = paste0(workpath,"/res_est/df_est_lassosumbest_simID",simID,".rds")
      b_name = "b_lassosumbest"
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_compute_Rb.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   " file_b=",file_b, " b_name=",b_name, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (ldpredgrid)
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_ldpredgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    h2input = h2
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_ldpredgrid.R", 
                   " h2=",h2, " pi=",pi, " h2input=",h2input, 
                   " simID=",simID, " NCORES=",NCORES, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### best (ldpredgrid)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_best_ldpredgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_best_ldpredgrid.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (ldpredgrid)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_ldpredgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    h2input = h2
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_ldpredgrid.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### Rb (ldpredgrid)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_compute_Rb_ldpredgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      file_b = paste0(workpath,"/res_est/df_est_ldpredgridbest_simID",simID,".rds")
      b_name = "b_ldpredgridbest"
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_compute_Rb.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   " file_b=",file_b, " b_name=",b_name, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (SumHEMgrid)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEMgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    h2input = h2
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEMgrid.R", 
                   " h2=",h2, " pi=",pi, " h2input=",h2input, 
                   " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### best (SumHEMgrid)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_best_SumHEMgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_best_SumHEMgrid.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### predict (SumHEMgrid)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEMgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_predict_SumHEMgrid.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### Rb (SumHEMgrid)
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_compute_Rb_SumHEMgrid.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    # h2 = 0.5
    # pi = 0.1
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      file_b = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds")
      b_name = "b_SumHEMgridbest"
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_compute_Rb.R", 
                   " h2=",h2, " pi=",pi, " simID=",simID, 
                   " workpath=",workpath, 
                   " file_b=",file_b, " b_name=",b_name, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### estimate (SumHEM h2se)
ws = 500
NCORES = 5
Nsim = 20
filename = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM_h2se.sh")
if(file.exists(filename)) system(paste0("rm ",filename))
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    h2se = TRUE
    h2input = h2
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/","h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      cm <- paste0("Rscript /opt/working/projects/prj_035_LDpredRR/UKBB/sim_estimate_SumHEM_h2se.R", 
                   " h2=",h2, " pi=",pi, " h2input=",h2input, 
                   " ws=",ws, " simID=",simID, " NCORES=",NCORES, 
                   " h2se=",h2se, 
                   " workpath=",workpath, 
                   "\n")
      cat(cm, file = filename, append = TRUE)
    }
  }
}

##### evaluation r2
require(dplyr)
ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
Nsim = 20
df_eval_r2_LDAK <- NULL
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
    ind_test <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_test.rds"))
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation r2 | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        file_SumHEM = paste0(workpath,"/res_pred/ls_y_pred_SumHEM_simID",simID,".rds")
        file_SuSiE = paste0(workpath,"/res_pred/ls_y_pred_SuSiE_simID",simID,".rds")
        file_LDpred = paste0(workpath,"/res_pred/ls_y_pred_LDpred_simID",simID,".rds")
        file_lassosum = paste0(workpath,"/res_pred/ls_y_pred_lassosumbest_simID",simID,".rds")
        file_ldpredgrid = paste0(workpath,"/res_pred/ls_y_pred_ldpredgridbest_simID",simID,".rds")
        file_SumHEMgrid = paste0(workpath,"/res_pred/ls_y_pred_SumHEMgridbest_simID",simID,".rds")
        
        y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
        y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
        ls_y_pred_SumHEM <- readRDS(file_SumHEM)
        ls_y_pred_SuSiE <- readRDS(file_SuSiE)
        ls_y_pred_LDpred <- readRDS(file_LDpred)
        ls_y_pred_lassosum <- readRDS(file_lassosum)
        ls_y_pred_ldpredgrid <- readRDS(file_ldpredgrid)
        ls_y_pred_SumHEMgrid <- readRDS(file_SumHEMgrid)
        df_y_pred <- data.frame(y_sim = y_sim, y_true = y_gen, 
                                y_SumRR = ls_y_pred_SumHEM$y_SumRR, 
                                y_SumHEM = ls_y_pred_SumHEM$y_SumHEM, 
                                y_SuSiE = ls_y_pred_SuSiE$y_SuSiE, 
                                y_inf_LDpred = ls_y_pred_LDpred$y_inf_LDpred, 
                                y_auto_LDpred = ls_y_pred_LDpred$y_auto_LDpred, 
                                y_lassosum = ls_y_pred_lassosum$y_lassosum, 
                                y_ldpredgrid = ls_y_pred_ldpredgrid$y_ldpredgrid, 
                                y_SumHEMgrid = ls_y_pred_SumHEMgrid$y_SumHEMgrid)
      }
      # dataframe
      {
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         
                         r2est_true = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_true[ind_train]))$r.squared, 
                         r2est_SumRR = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_SumRR[ind_train]))$r.squared, 
                         r2est_SumHEM = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_SumHEM[ind_train]))$r.squared, 
                         r2est_SuSiE = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_SuSiE[ind_train]))$r.squared, 
                         r2est_inf_LDpred = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_inf_LDpred[ind_train]))$r.squared, 
                         r2est_auto_LDpred = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_auto_LDpred[ind_train]))$r.squared, 
                         r2est_lassosum = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_lassosum[ind_train]))$r.squared, 
                         r2est_ldpredgrid = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_ldpredgrid[ind_train]))$r.squared, 
                         r2est_SumHEMgrid = summary(lm(df_y_pred$y_sim[ind_train] ~ df_y_pred$y_SumHEMgrid[ind_train]))$r.squared, 
                         
                         r2val_true = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_true[ind_test]))$r.squared, 
                         r2val_SumRR = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumRR[ind_test]))$r.squared, 
                         r2val_SumHEM = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumHEM[ind_test]))$r.squared, 
                         r2val_SuSiE = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SuSiE[ind_test]))$r.squared, 
                         r2val_inf_LDpred = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_inf_LDpred[ind_test]))$r.squared, 
                         r2val_auto_LDpred = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_auto_LDpred[ind_test]))$r.squared, 
                         r2val_lassosum = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_lassosum[ind_test]))$r.squared, 
                         r2val_ldpredgrid = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_ldpredgrid[ind_test]))$r.squared, 
                         r2val_SumHEMgrid = summary(lm(df_y_pred$y_sim[ind_test] ~ df_y_pred$y_SumHEMgrid[ind_test]))$r.squared)
      }
      df_eval_r2_LDAK <- rbind(df_eval_r2_LDAK, df)
    }
  }
}
saveRDS(df_eval_r2_LDAK, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_r2_LDAK.rds"))

##### evaluation: h2
require(dplyr)
Nsim = 20
df_eval_h2_LDAK <- NULL
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation h2 | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
        file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
        file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
        file_lassosum = paste0(workpath,"/res_est/df_est_lassosumbest_simID",simID,".rds")
        file_ldpredgrid = paste0(workpath,"/res_est/df_est_ldpredgridbest_simID",simID,".rds")
        file_SumHEMgrid = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds")
        # b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
        # Rb_true <- readRDS(paste0(workpath,"/res_true/Rb_true_simID",simID,".rds"))
        y_sim <- readRDS(paste0(workpath,"/res_true/y_sim_simID",simID,".rds"))
        y_gen <- readRDS(paste0(workpath,"/res_true/y_gen_simID",simID,".rds"))
        df_est_SumHEM <- readRDS(file_SumHEM)
        df_est_SuSiE <- readRDS(file_SuSiE)
        df_est_LDpred <- readRDS(file_LDpred)
        df_est_lassosum <- readRDS(file_lassosum)
        df_est_ldpredgrid <- readRDS(file_ldpredgrid)
        df_est_SumHEMgrid <- readRDS(file_SumHEMgrid)
      }
      # dataframe
      {
        df_h2_LDpred <- df_est_LDpred %>% distinct(chr, .keep_all = TRUE)
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         h2_sim = as.numeric(var(y_gen[ind_train])/var(y_sim[ind_train])), 
                         # h2_true = as.numeric(b_true %*% Rb_true), 
                         h2_ldpredmodel = as.numeric(sum(df_h2_LDpredpi$h2_auto_LDpredpi)), 
                         h2_SumRR = as.numeric(df_est_SumHEM$b_SumRR %*% df_est_SumHEM$Rb_SumRR), 
                         h2_SumHEM = as.numeric(df_est_SumHEM$b_SumHEM %*% df_est_SumHEM$Rb_SumHEM),
                         h2_SuSiE = as.numeric(df_est_SuSiE$b_SuSiE %*% df_est_SuSiE$Rb_SuSiE), 
                         h2_inf_LDpred = as.numeric(df_est_LDpred$b_inf_LDpred %*% df_est_LDpred$Rb_inf_LDpred), 
                         h2_auto_LDpred = as.numeric(df_est_LDpred$b_auto_LDpred %*% df_est_LDpred$Rb_auto_LDpred),
                         h2_lassosum = as.numeric(df_est_lassosum$b_lassosum %*% df_est_lassosum$Rb_lassosum), 
                         h2_ldpredgrid = as.numeric(df_est_ldpredgrid$b_ldpredgrid %*% df_est_ldpredgrid$Rb_ldpredgrid), 
                         h2_SumHEMgrid = as.numeric(df_est_SumHEMgrid$b_SumHEMgrid %*% df_est_SumHEMgrid$Rb_SumHEMgrid))
      }
      df_eval_h2_LDAK <- rbind(df_eval_h2_LDAK, df)
    }
  }
}
saveRDS(df_eval_h2_LDAK, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_h2_LDAK.rds"))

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
df_eval_f1_LDAK <- NULL
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
    ls_mat_b_true = ls_mat_b_SumRR = ls_mat_b_SumHEM = ls_mat_b_SuSiE = 
      ls_mat_b_inf_LDpred = ls_mat_b_auto_LDpred = 
      ls_mat_b_lassosum = ls_mat_b_ldpredgrid = ls_mat_b_SumHEMgrid <- vector(mode="list", length=Nsim)
    ls_f1_b_true = ls_f1_b_SumRR = ls_f1_b_SumHEM = ls_f1_b_SuSiE = 
      ls_f1_b_inf_LDpred = ls_f1_b_auto_LDpred = 
      ls_f1_b_lassosum = ls_f1_b_ldpredgrid = ls_f1_b_SumHEMgrid <- vector(mode="list", length=Nsim)
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation f1-score | h2=",h2," pi=",pi," mythreshold=",mythreshold," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
        file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
        file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
        file_lassosum = paste0(workpath,"/res_est/df_est_lassosumbest_simID",simID,".rds")
        file_ldpredgrid = paste0(workpath,"/res_est/df_est_ldpredgridbest_simID",simID,".rds")
        file_SumHEMgrid = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds")
        b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
        df_est_SumHEM <- readRDS(file_SumHEM)
        df_est_SuSiE <- readRDS(file_SuSiE)
        df_est_LDpred <- readRDS(file_LDpred)
        df_est_lassosum <- readRDS(file_lassosum)
        df_est_ldpredgrid <- readRDS(file_ldpredgrid)
        df_est_SumHEMgrid <- readRDS(file_SumHEMgrid)
      }
      # confusion matrix of b_est vs true
      {
        ls_mat_b_true[[simID]] <- con_mat(b1 = b_true, b2 = b_true, threshold = mythreshold)
        ls_mat_b_SumRR[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumRR, threshold = mythreshold)
        ls_mat_b_SumHEM[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEM$b_SumHEM, threshold = mythreshold)
        ls_mat_b_SuSiE[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SuSiE$b_SuSiE, threshold = mythreshold)
        ls_mat_b_inf_LDpred[[simID]] <- con_mat(b1 = b_true, b2 = df_est_LDpred$b_inf_LDpred, threshold = mythreshold)
        ls_mat_b_auto_LDpred[[simID]] <- con_mat(b1 = b_true, b2 = df_est_LDpred$b_auto_LDpred, threshold = mythreshold)
        ls_mat_b_lassosum[[simID]] <- con_mat(b1 = b_true, b2 = df_est_lassosum$b_lassosum, threshold = mythreshold)
        ls_mat_b_ldpredgrid[[simID]] <- con_mat(b1 = b_true, b2 = df_est_ldpredgrid$b_ldpredgrid, threshold = mythreshold)
        ls_mat_b_SumHEMgrid[[simID]] <- con_mat(b1 = b_true, b2 = df_est_SumHEMgrid$b_SumHEMgrid, threshold = mythreshold)
      }
      # f1-score of b_est vs true
      {
        ls_f1_b_true[[simID]] <- f1_score(mat = ls_mat_b_true[[simID]])
        ls_f1_b_SumRR[[simID]] <- f1_score(mat = ls_mat_b_SumRR[[simID]])
        ls_f1_b_SumHEM[[simID]] <- f1_score(mat = ls_mat_b_SumHEM[[simID]])
        ls_f1_b_SuSiE[[simID]] <- f1_score(mat = ls_mat_b_SuSiE[[simID]])
        ls_f1_b_inf_LDpred[[simID]] <- f1_score(mat = ls_mat_b_inf_LDpred[[simID]])
        ls_f1_b_auto_LDpred[[simID]] <- f1_score(mat = ls_mat_b_auto_LDpred[[simID]])
        ls_f1_b_lassosum[[simID]] <- f1_score(mat = ls_mat_b_lassosum[[simID]])
        ls_f1_b_ldpredgrid[[simID]] <- f1_score(mat = ls_mat_b_ldpredgrid[[simID]])
        ls_f1_b_SumHEMgrid[[simID]] <- f1_score(mat = ls_mat_b_SumHEMgrid[[simID]])
      }
      # dataframe
      {
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         mythreshold = mythreshold, 
                         
                         micro_f1_true = ls_f1_b_true[[simID]]$micro_f1, 
                         micro_f1_SumRR = ls_f1_b_SumRR[[simID]]$micro_f1, 
                         micro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$micro_f1, 
                         micro_f1_SuSiE = ls_f1_b_SuSiE[[simID]]$micro_f1, 
                         micro_f1_inf_LDpred = ls_f1_b_inf_LDpred[[simID]]$micro_f1, 
                         micro_f1_auto_LDpred = ls_f1_b_auto_LDpred[[simID]]$micro_f1, 
                         micro_f1_lassosum = ls_f1_b_lassosum[[simID]]$micro_f1, 
                         micro_f1_ldpredgrid = ls_f1_b_ldpredgrid[[simID]]$micro_f1, 
                         micro_f1_SumHEMgrid = ls_f1_b_SumHEMgrid[[simID]]$micro_f1, 
                         
                         weighted_f1_true = ls_f1_b_true[[simID]]$weighted_f1, 
                         weighted_f1_SumRR = ls_f1_b_SumRR[[simID]]$weighted_f1, 
                         weighted_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$weighted_f1, 
                         weighted_f1_SuSiE = ls_f1_b_SuSiE[[simID]]$weighted_f1, 
                         weighted_f1_inf_LDpred = ls_f1_b_inf_LDpred[[simID]]$weighted_f1, 
                         weighted_f1_auto_LDpred = ls_f1_b_auto_LDpred[[simID]]$weighted_f1, 
                         weighted_f1_lassosum = ls_f1_b_lassosum[[simID]]$weighted_f1, 
                         weighted_f1_ldpredgrid = ls_f1_b_ldpredgrid[[simID]]$weighted_f1, 
                         weighted_f1_SumHEMgrid = ls_f1_b_SumHEMgrid[[simID]]$weighted_f1, 
                         
                         macro_f1_true = ls_f1_b_true[[simID]]$macro_f1, 
                         macro_f1_SumRR = ls_f1_b_SumRR[[simID]]$macro_f1, 
                         macro_f1_SumHEM = ls_f1_b_SumHEM[[simID]]$macro_f1, 
                         macro_f1_SuSiE = ls_f1_b_SuSiE[[simID]]$macro_f1, 
                         macro_f1_inf_LDpred = ls_f1_b_inf_LDpred[[simID]]$macro_f1, 
                         macro_f1_auto_LDpred = ls_f1_b_auto_LDpred[[simID]]$macro_f1, 
                         macro_f1_lassosum = ls_f1_b_lassosum[[simID]]$macro_f1, 
                         macro_f1_ldpredgrid = ls_f1_b_ldpredgrid[[simID]]$macro_f1, 
                         macro_f1_SumHEMgrid = ls_f1_b_SumHEMgrid[[simID]]$macro_f1)
      }
      df_eval_f1_LDAK <- rbind(df_eval_f1_LDAK, df)
    }
  }
}
saveRDS(df_eval_f1_LDAK, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_f1_LDAK_th",mythreshold,".rds"))

##### evaluation: correlation
require(dplyr)
Nsim = 20
df_eval_cor_LDAK <- NULL
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation correlation | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
        file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
        file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
        file_lassosum = paste0(workpath,"/res_est/df_est_lassosumbest_simID",simID,".rds")
        file_ldpredgrid = paste0(workpath,"/res_est/df_est_ldpredgridbest_simID",simID,".rds")
        file_SumHEMgrid = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds")
        b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
        df_est_SumHEM <- readRDS(file_SumHEM)
        df_est_SuSiE <- readRDS(file_SuSiE)
        df_est_LDpred <- readRDS(file_LDpred)
        df_est_lassosum <- readRDS(file_lassosum)
        df_est_ldpredgrid <- readRDS(file_ldpredgrid)
        df_est_SumHEMgrid <- readRDS(file_SumHEMgrid)
      }
      # dataframe
      {
        ind_causal <- b_true!=0
        ind_noncausal <- b_true==0
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         cor_SumRR = as.numeric(cor(b_true,df_est_SumHEM$b_SumRR)), 
                         cor_SumHEM = as.numeric(cor(b_true,df_est_SumHEM$b_SumHEM)),
                         cor_SuSiE = as.numeric(cor(b_true,df_est_SuSiE$b_SuSiE)), 
                         cor_inf_LDpred = as.numeric(cor(b_true,df_est_LDpred$b_inf_LDpred)), 
                         cor_auto_LDpred = as.numeric(cor(b_true,df_est_LDpred$b_auto_LDpred)),
                         cor_lassosum = as.numeric(cor(b_true,df_est_lassosum$b_lassosum)), 
                         cor_ldpredgrid = as.numeric(cor(b_true,df_est_ldpredgrid$b_ldpredgrid)), 
                         cor_SumHEMgrid = as.numeric(cor(b_true,df_est_SumHEMgrid$b_SumHEMgrid)), 
                         
                         slope_SumRR = as.numeric(lm(b_true ~ df_est_SumHEM$b_SumRR)$coefficients[2]), 
                         slope_SumHEM = as.numeric(lm(b_true ~ df_est_SumHEM$b_SumHEM)$coefficients[2]),
                         slope_SuSiE = as.numeric(lm(b_true ~ df_est_SuSiE$b_SuSiE)$coefficients[2]), 
                         slope_inf_LDpred = as.numeric(lm(b_true ~ df_est_LDpred$b_inf_LDpred)$coefficients[2]), 
                         slope_auto_LDpred = as.numeric(lm(b_true ~ df_est_LDpred$b_auto_LDpred)$coefficients[2]),
                         slope_lassosum = as.numeric(lm(b_true ~ df_est_lassosum$b_lassosum)$coefficients[2]), 
                         slope_ldpredgrid = as.numeric(lm(b_true ~ df_est_ldpredgrid$b_ldpredgrid)$coefficients[2]), 
                         slope_SumHEMgrid = as.numeric(lm(b_true ~ df_est_SumHEMgrid$b_SumHEMgrid)$coefficients[2]))
      }
      df_eval_cor_LDAK <- rbind(df_eval_cor_LDAK, df)
    }
  }
}
saveRDS(df_eval_cor_LDAK, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_cor_LDAK.rds"))

df_eval_cor_LDAK <- readRDS(paste0(workpath,"/UKBB/mysim/df_eval_cor_LDAK.rds"))


##### evaluation: beta distribution
require(dplyr)
df_map <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/simulation/G_map/df_map.rds")) %>% 
  rename("rsid"="SNP")
Nsim = 20
n_bins = 11
df_eval_meanbins_LDAK <- NULL
for (h2 in c(0.01,0.1,0.5)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation beta distribution | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
      ## load the data
      {
        file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
        file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
        file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
        file_lassosum = paste0(workpath,"/res_est/df_est_lassosumbest_simID",simID,".rds")
        file_ldpredgrid = paste0(workpath,"/res_est/df_est_ldpredgridbest_simID",simID,".rds")
        file_SumHEMgrid = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds")
        b_true <- readRDS(paste0(workpath,"/res_true/b_true_simID",simID,".rds"))
        df_est_SumHEM <- readRDS(file_SumHEM)
        df_est_SuSiE <- readRDS(file_SuSiE)
        df_est_LDpred <- readRDS(file_LDpred)
        df_est_lassosum <- readRDS(file_lassosum)
        df_est_ldpredgrid <- readRDS(file_ldpredgrid)
        df_est_SumHEMgrid <- readRDS(file_SumHEMgrid)
      }
      ## beta in bins
      {
        df_betadist <- df_map %>% select(rsid,chr,pos) %>% 
          mutate(n_bins = n_bins, bins = NA) %>% 
          mutate(b_true = b_true, 
                 b_SuSiE = df_est_SuSiE$b_SuSiE, 
                 b_SumRR = df_est_SumHEM$b_SumRR, 
                 b_SumHEM = df_est_SumHEM$b_SumHEM, 
                 b_inf_LDpred = df_est_LDpred$b_inf_LDpred, 
                 b_auto_LDpred = df_est_LDpred$b_auto_LDpred, 
                 b_lassosum = df_est_lassosum$b_lassosumbest, 
                 b_ldpredgrid = df_est_ldpredgrid$b_ldpredgridbest, 
                 b_SumHEMgrid = df_est_SumHEMgrid$b_SumHEMgridbest)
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
        meanbins_true = meanbins_SuSiE = 
          meanbins_SumRR = meanbins_SumHEM = 
          meanbins_inf_LDpred = meanbins_auto_LDpred = 
          meanbins_lassosum = meanbins_ldpredgrid = meanbins_SumHEMgrid <- numeric(n_bins)
        for (k in 1:n_bins) {
          tmp <- df_betadist %>% filter(bins==paste0("bin_",k))
          M_bins[k] <- nrow(tmp)
          meanbins_true[k] <- mean(tmp$b_true)
          meanbins_SuSiE[k] <- mean(tmp$b_SuSiE)
          meanbins_SumRR[k] <- mean(tmp$b_SumRR)
          meanbins_SumHEM[k] <- mean(tmp$b_SumHEM)
          meanbins_inf_LDpred[k] <- mean(tmp$b_inf_LDpred)
          meanbins_auto_LDpred[k] <- mean(tmp$b_auto_LDpred)
          meanbins_lassosum[k] <- mean(tmp$b_lassosum)
          meanbins_ldpredgrid[k] <- mean(tmp$b_ldpredgrid)
          meanbins_SumHEMgrid[k] <- mean(tmp$b_SumHEMgrid)
        }
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         n_bins = n_bins, bins = paste0("bin_",1:n_bins), M_bins = M_bins, 
                         meanbins_true = meanbins_true, 
                         meanbins_SuSiE = meanbins_SuSiE, 
                         meanbins_SumRR = meanbins_SumRR, 
                         meanbins_SumHEM = meanbins_SumHEM, 
                         meanbins_inf_LDpred = meanbins_inf_LDpred, 
                         meanbins_auto_LDpred = meanbins_auto_LDpred, 
                         meanbins_lassosum = meanbins_lassosum, 
                         meanbins_ldpredgrid = meanbins_ldpredgrid, 
                         meanbins_SumHEMgrid = meanbins_SumHEMgrid)
      }
      df_eval_meanbins_LDAK <- rbind(df_eval_meanbins_LDAK, df)
    }
  }
}
saveRDS(df_eval_meanbins_LDAK, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_meanbins_LDAK.rds"))

##### evaluation: summary-level r2
require(dplyr)
Nsim = 20
df_eval_eqr2_LDAK <- NULL
for (h2 in c(0.1)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation summary-level r2 | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        file_SumHEM = paste0(workpath,"/res_est/df_est_SumHEM_simID",simID,".rds")
        file_SuSiE = paste0(workpath,"/res_est/df_est_SuSiE_simID",simID,".rds")
        file_LDpred = paste0(workpath,"/res_est/df_est_LDpred_simID",simID,".rds")
        file_lassosum = paste0(workpath,"/res_est/df_est_lassosumbest_simID",simID,".rds")
        file_ldpredgrid = paste0(workpath,"/res_est/df_est_ldpredgridbest_simID",simID,".rds")
        file_SumHEMgrid = paste0(workpath,"/res_est/df_est_SumHEMgridbest_simID",simID,".rds")
        
        df_est_SumHEM <- readRDS(file_SumHEM)
        df_est_SuSiE <- readRDS(file_SuSiE)
        df_est_LDpred <- readRDS(file_LDpred)
        df_est_lassosum <- readRDS(file_lassosum)
        df_est_ldpredgrid <- readRDS(file_ldpredgrid)
        df_est_SumHEMgrid <- readRDS(file_SumHEMgrid)
        df_gwas <- readRDS(paste0(workpath,"/res_gwas/ls_gwas_test_simID",simID,".rds")) %>% 
          as.data.frame() %>% 
          rename("beta"="b_gwas", "se"="b_gwas_se") %>% 
          mutate(na_SNP = is.na(beta), 
                 beta = ifelse(is.na(beta),0,beta), 
                 se = ifelse(is.na(se),1,se), 
                 N = length(ind_train), 
                 scale = sqrt(beta^2+N*se^2), 
                 sbeta = beta/scale)
      }
      # dataframe
      {
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         
                         myr2_SumRR = as.numeric(df_est_SumHEM$b_SumRR %*% df_gwas$sbeta)^2/as.numeric(df_est_SumHEM$b_SumRR %*% df_est_SumHEM$Rb_SumRR), 
                         myr2_SumHEM = as.numeric(df_est_SumHEM$b_SumHEM %*% df_gwas$sbeta)^2/as.numeric(df_est_SumHEM$b_SumHEM %*% df_est_SumHEM$Rb_SumHEM), 
                         myr2_SuSiE = as.numeric(df_est_SuSiE$b_SuSiE %*% df_gwas$sbeta)^2/as.numeric(df_est_SuSiE$b_SuSiE %*% df_est_SuSiE$Rb_SuSiE), 
                         myr2_inf_LDpred = as.numeric(df_est_LDpred$b_inf_LDpred %*% df_gwas$sbeta)^2/as.numeric(df_est_LDpred$b_inf_LDpred %*% df_est_LDpred$Rb_inf_LDpred), 
                         myr2_auto_LDpred = as.numeric(df_est_LDpred$b_auto_LDpred %*% df_gwas$sbeta)^2/as.numeric(df_est_LDpred$b_auto_LDpred %*% df_est_LDpred$Rb_auto_LDpred), 
                         myr2_lassosum = as.numeric(df_est_lassosum$b_lassosumbest %*% df_gwas$sbeta)^2/as.numeric(df_est_lassosum$b_lassosumbest %*% df_est_lassosum$Rb_lassosumbest), 
                         myr2_ldpredgrid = as.numeric(df_est_ldpredgrid$b_ldpredgridbest %*% df_gwas$sbeta)^2/as.numeric(df_est_ldpredgrid$b_ldpredgridbest %*% df_est_ldpredgrid$Rb_ldpredgridbest), 
                         myr2_SumHEMgrid = as.numeric(df_est_SumHEMgrid$b_SumHEMgridbest %*% df_gwas$sbeta)^2/as.numeric(df_est_SumHEMgrid$b_SumHEMgridbest %*% df_est_SumHEMgrid$Rb_SumHEMgridbest))
      }
      df_eval_eqr2_LDAK <- rbind(df_eval_eqr2_LDAK, df)
    }
  }
}
saveRDS(df_eval_eqr2_LDAK, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_eqr2_LDAK.rds"))

##### evaluation: SumHEM h2se
require(dplyr)
Nsim = 20
df_eval_h2se <- NULL
for (h2 in c(0.1)) {
  for (pi in c(1e-4,0.001,0.01,0.1,0.3)) {
    workpath = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/h2",h2,"_pi",pi,"_LDAK")
    ind_train <- readRDS(paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/ind_train.rds"))
    for (simID in 1:Nsim) {
      print(paste0("===== evaluation h2se | h2=",h2," pi=",pi," simID=",simID,"/",Nsim," ====="))
      # load the data
      {
        file_SumHEM = paste0(workpath,"/res_est_h2se/df_est_SumHEM_simID",simID,".rds")
        if (!(file.exists(file_SumHEM))) {
          print("missing file !!!")
          next
        }
        df_est_SumHEM <- readRDS(file_SumHEM)
      }
      # dataframe
      {
        df_h2var <- df_est_SumHEM %>% distinct(chr,winID, .keep_all = TRUE)
        df <- data.frame(simID = simID, h2 = h2, pi = pi, 
                         h2_SumHEM = as.numeric(df_est_SumHEM$b_SumHEM %*% df_est_SumHEM$Rb_SumHEM), 
                         h2se_SumHEM = sqrt(sum(df_h2var$h2var_SumHEM)))
      }
      df_eval_h2se <- rbind(df_eval_h2se, df)
    }
  }
}
saveRDS(df_eval_h2se, file = paste0("/opt/working/projects/prj_035_LDpredRR/UKBB/mysim/df_eval_h2se.rds"))


