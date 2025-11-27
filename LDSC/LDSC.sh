#!/bin/bash
# LDSC analysis pipeline for EAT-Lancet diet and neuropsychiatric disorders

# ========== Munge summary statistics ==========

# EAT-Lancet diet
./munge_sumstats.py \
  --out /data/LDSC_R/PHD \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 140289 \
  --sumstats /data/LDSC_R/PHD_summary.txt

# MDD
./munge_sumstats.py \
  --out /data/LDSC_R/mdd2025 \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 1639572 \
  --sumstats /data/LDSC_R/ldsc_disease/mdd2025_summary.txt

# Anxiety
./munge_sumstats.py \
  --out /data/ldsc_disease/anxiety \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 17310 \
  --sumstats /data/LDSC_R/ldsc_disease/anxiety_summary.txt

# PTSD
./munge_sumstats.py \
  --out /data/LDSC_R/ldsc_disease/PTSD \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 1249840 \
  --ignore OR \
  --sumstats /data/LDSC_R/ldsc_disease/PTSD2024_summary.txt

# SCZ
./munge_sumstats.py \
  --out /data/LDSC_R/ldsc_disease/SCZ \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 160779 \
  --ignore OR \
  --sumstats /data/LDSC_R/ldsc_disease/scz2022_summary.txt

# BP
./munge_sumstats.py \
  --out /data/LDSC_R/ldsc_disease/BP \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 1249840 \
  --ignore OR \
  --sumstats /data/LDSC_R/ldsc_disease/bp2025_nouk_summary.txt

# AD
./munge_sumstats.py \
  --out /data/LDSC_R/ldsc_disease/AD \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 488285 \
  --sumstats /data/LDSC_R/ldsc_disease/AD_ieu-b-5067_summary.txt

# PKD
./munge_sumstats.py \
  --out /data/LDSC_R/ldsc_disease/PKD \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000 \
  --N 482730 \
  --sumstats /data/LDSC_R/ldsc_disease/PKDieu-b-7_summary.txt

# ========== LD Score Regression ==========

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/mdd2025.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_MDD

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/anxiety.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_anxiety

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/PTSD.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_PTSD

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/SCZ.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_SCZ

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/BP.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_BP

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/AD.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_AD

./ldsc.py \
  --rg /data/LDSC_R/PHD.sumstats.gz,/data/LDSC_R/ldsc_disease/PKD.sumstats.gz \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out /data/LDSC_R/ldsc_disease/PHD_PKD
