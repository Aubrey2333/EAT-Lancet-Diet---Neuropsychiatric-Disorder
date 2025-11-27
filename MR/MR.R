library(dplyr)
library(TwoSampleMR)
library(tidyr)
library(MRPRESSO)
library(ieugwasr)
library(tidyverse)
library(RadialMR)
library(data.table)

setwd("F:/PHD/MR/")

exp <- fread("PHD_summary.txt")
exp1 <- filter(exp, P < 1e-06)

exp <- exp[,c(1:3,5,4,7:8,10:11,6)]
fwrite(exp1,"MR/PHD_1e6_sig.csv")

expose <- read_exposure_data(
  filename = "MR/PHD_1e6_sig.csv",
  sep = ",",
  snp_col = "SNP",
  beta_col = "BETA",
  se_col = "SE",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "MAF",
  pval_col = "P",    
  samplesize_col = "N",
  clump=T
)

expose$F_val <- (expose$beta.exposure^2)/(expose$se.exposure^2)
exp_dat <- filter(expose,F_val > 10)


#------------------------------ outcome ------------------------------------------
# MDD
outcome <- fread("mdd2025_nouk.gz")
outcome[,1:5]
outcome$N <- outcome$NCAS  + outcome$NCON
outcome <- outcome[,c(1:8,18)]  
colnames(outcome) <- c("CHR", "POS", "SNP", "A1",
                       "A2", "BETA", "SE", "P","N")

fwrite(outcome,"mdd2025_nouk_outcome.txt")

# Anxiety
outcome <- fread("anxiety.meta.full.cc.tbl.gz")
outcome[1:5,]

colnames(outcome) <- c("SNP", "CHR", "POS", "A1",
                       "A2", "MAF","BETA","SE", "P","N")

fwrite(outcome,"anxietycc_outcome.txt")

# SCZ
outcome <- fread("scz2022.gz")
outcome[,1:5]
outcome$N <- outcome$Nca  + outcome$Nco
outcome <- outcome[,c(1:6,9:11,20)]
colnames(outcome) <- c("CHR",  "SNP", "POS","A1",
                       "A2", "MAF","OR", "SE", "P","N")
outcome$BETA <- log(outcome$OR)

fwrite(outcome,"scz2022_outcome.txt")

# BD
outcome <- fread("BD2024.gz")
outcome[,1:5]

outcome$N <- outcome$Nca  + outcome$Nco
outcome <- outcome[,c(1:6,9:11,20)]
colnames(outcome) <- c("CHR", "SNP", "POS", "A1",
                       "A2","MAF", "OR", "SE", "P","N")
outcome$BETA <- log(outcome$OR)
fwrite(outcome,"BD2024_outcome.txt")


# PTSD
outcome <- fread("PTSD2024_cc_eur.gz")
outcome[1:5,]
outcome$N <- outcome$NCASE  + outcome$NCON
outcome <- outcome[,c(1:9,12,14)]
colnames(outcome) <- c("CHR",  "SNP", "POS","A1",
                       "A2", "MAF","BETA", "SE", "P","NEFF","N")
outcome$BETA <- log(outcome$OR)
fwrite(outcome,"PTSD2019_PLACO.txt", sep = "\t", quote = FALSE)

# PKD
outcome_dat <- extract_outcome_data(snps=exp_dat$SNP, outcomes = "ieu-b-7")
dat <- harmonise_data(exp_dat, outcome_dat)
res <- mr(dat)
res$outcome <- "ieu-b-7"
fwrite(res,"PKD_res.csv")

# AD
outcome_dat <- extract_outcome_data(snps=exp_dat$SNP, outcomes = "ieu-b-5067")
dat <- harmonise_data(exp_dat, outcome_dat)
res <- mr(dat)
res$outcome <- "ieu-b-5067"
fwrite(res,"AD_res.csv")


#----------------------------- MR ------------------------------------------

res_result <- data.frame()
no_sig <- data.frame()
x1 <- list.files("PHD_MR",pattern = "*.txt") 
for (i in 1:length(x1)) {
  res <- try({
    setwd("F:/PHD/MR/PHD_MR/")
    
    outcome_dat <- read_outcome_data(
      snps = exp_dat$SNP,
      filename = x1[i],
      sep = ",",
      snp_col = "SNP",
      beta_col = "BETA",
      se_col = "SE",
      effect_allele_col = "A1",
      other_allele_col = "A2",
      eaf_col = "EAF", #mdd2025 没有
      pval_col = "P",
      #units_col = "Units",
      #gene_col = "Gene",
      samplesize_col = "N")
    
    
    dat <- harmonise_data(exp_dat, outcome_dat)
    res <- mr(dat,
              method_list = c("mr_raps",
                              "mr_egger_regression",
                              "mr_weighted_median",
                              "mr_ivw",
                              "mr_weighted_mode",
                              "mr_simple_mode"))
    
    
    p1 <- mr_scatter_plot(res, dat)
    ggsave(p1[[1]], file = paste0(x1[i],"_scatter_plot.png"),
           width = 7, height = 7)
    
    ORCI <- generate_odds_ratios(res)
    
    
    res_loo <- mr_leaveoneout(dat)
    SNP <- res_loo[,6]
    SNP <- as.data.frame(SNP)
    b <- right_join(dat,SNP,by="SNP")
    write.csv(res_loo,row.names=FALSE,quote=FALSE,file=paste0(x1[i],"_loo.csv"))
    
    write.csv(b,row.names=FALSE,quote=FALSE,file=paste0(x1[i],"_leave_one_out.csv"))
    
    p2 <- mr_leaveoneout_plot(res_loo)
    ggsave(p2[[1]], file = paste0(x1[i],"_loo_plot.png"),
           width = 7, height = 7)
    
    
    res_single <- mr_singlesnp(dat)
    p3 <- mr_funnel_plot(res_single)
    ggsave(p3[[1]], file = paste0(x1[i],"_funnel_plot.png"),
           width = 7, height = 7)
    
    mr_heterogeneity <- mr_heterogeneity(dat)
    ORCI$MR_Egger_Q <- mr_heterogeneity[1,6]
    ORCI$MR_Egger_Q_pval <- mr_heterogeneity[1,8]
    ORCI$IVW_Q <- mr_heterogeneity[2,6]
    ORCI$IVW_Q_pval <- mr_heterogeneity[2,8]
    
    mr_pleiotropy <- mr_pleiotropy_test(dat)
    ORCI$pleiotropy_egger_intercept <-  mr_pleiotropy[1,5]
    ORCI$pleiotropy_SE <-  mr_pleiotropy[1,6]
    ORCI$pleiotropy_pval <-  mr_pleiotropy[1,7]
    
    
    ste <- directionality_test(dat)
    
    ORCI$steiger <- ste[1,8]
    
    
    ORCI$out <- x1[i]
    res_result <- rbind(res_result, ORCI)
  })
  
  
}

fwrite(res_result, "1e6_res.csv")
fwrite(no_sig, "no_sig.csv")

