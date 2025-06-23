#MR
rm(list=ls())
library(tidyverse)
library(data.table)
library(readr)
library(readxl)
library(plinkbinr)
library(dplyr)
library(ieugwasr)
library(gwasvcf)
library(TwoSampleMR)
library(VariantAnnotation)
library(MRInstruments)
library(MRPRESSO)
set_plink("/home/data/t060532/MR_HF/resource/reference_clump/plink")
ldfile <- "/home/data/t060532/MR_HF/resource/reference_clump/EUR"
source("~/MR_HF/scripts/ld_clump_local补丁.R")
####1.GWAS vitiligo (exposure)####
data_ng <- read_xlsx("/home/data/t060532/vitiligo_nature_genetics_final.xlsx")
data_ng <- data_ng %>% .[1:48,] %>% column_to_rownames(var = "Variant")
data <- read_tsv("/home/data/t060532/MR_AS/dermatology/Vitiligo-gwas-association-downloaded_2025-02-14-accessionId_GCST004785.tsv") %>% 
  column_to_rownames(var = "SNPS" )

data_ng <- data_ng %>%  separate(`Minor/Major Allele`, 
                                 into = c("Minor_alle", "Major_alle"), sep = "/")
#获得 ref和alt
data_ng <- data_ng %>% rownames_to_column(var = "SNPS")
min(data_ng$`P value` )
data_ng <- data_ng %>% filter(`P value`<5e-8)
library(MungeSumstats)
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)# hg19
library(SNPlocs.Hsapiens.dbSNP144.GRCh37)# hg38
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(BSgenome.Hsapiens.1000genomes.hs37d5)
library(BSgenome.Hsapiens.UCSC.hg19)
#  GRCh37  SNPs
gr37 <- snpsById(SNPlocs.Hsapiens.dbSNP144.GRCh37, 
                 data_ng$SNPS, ifnotfound = "drop")

genome(gr37) <- "hs37d5"
ref_bases <- getSeq(BSgenome.Hsapiens.1000genomes.hs37d5, gr37)

# 获取 ALT（通过解析 alleles_as_ambig 并去掉 ref）
ref <- as.character(ref_bases)
ambig <- gr37$alleles_as_ambig

# 用 IUPAC 代码转换为等位基因组合
alts <- lapply(ambig, function(code) {
  alleles <- unlist(strsplit(IUPAC_CODE_MAP[[code]], split = ""))
  alleles
})

# 移除 REF，得到 ALT
alt_cleaned <- mapply(function(alt_set, ref_allele) {
  setdiff(alt_set, ref_allele)
}, alts, ref, SIMPLIFY = FALSE)

# 整理结果
result_df <- data.frame(
  rsid = gr37$RefSNP_id,
  chr = as.character(seqnames(gr37)),
  pos = start(gr37),
  REF = ref,
  ALT = sapply(alt_cleaned, function(x) paste(x, collapse = ","))
)

result_df <- result_df %>% column_to_rownames(var = "rsid")
data_ng1 <- data_ng %>% column_to_rownames(var = "SNPS") %>% 
  .[rownames(result_df),]
data_ng1$REF <- result_df$REF
data_ng1$ALT <- result_df$ALT
data_ng1$eaf <- if_else(data_ng1$Major_alle==data_ng1$REF,
                        data_ng1$MAF,
                        1-data_ng1$MAF)
data_ng2 <- data_ng %>% column_to_rownames(var = "SNPS") 
data_ng2$REF <- data_ng2$Major_alle
data_ng2$ALT <- data_ng2$Minor_alle
data_ng2$eaf <- data_ng2$MAF

data1 <- rbind(data_ng1,data_ng2)
data1 <- data1 %>% rownames_to_column(var = "SNPS")
data1 <- data_ng
data1$beta <- log(data1$OR)
data1$p_value <- data1$`P value`
data1$Z <- qnorm(data1$`P value`/ 2, lower.tail = FALSE)
data1$SE_beta <- abs(data1$beta / data1$Z )


data1$phenotyp <- "Vitiligo"
data1$bp <- data1$`Location (nt)`
mydata <- format_data(
  data1,
  type = "exposure",
  snps = NULL,
  header = TRUE,
  phenotype_col = "phenotyp",
  snp_col = "SNPS",
  beta_col = "beta",
  se_col = "SE_beta",
  eaf_col = "MAF",
  effect_allele_col = "Major_alle",
  other_allele_col = "Minor_alle",
  pval_col = "p_value",
  #units_col = "units",
  ncase_col = 4680,
  ncontrol_col = 39586,
  samplesize_col = 44266,
  chr_col = "Chr",
  pos_col = "bp",
  log_pval = FALSE
)
#####local clump#####
d <- data.frame(rsid = mydata$SNP, pval = mydata$pval.exposure, 
                id = mydata$id.exposure)
a <- ld_clump_local_YT(d,clump_r2=0.001,clump_kb=10000,clump_p=1,
                       bfile="/home/data/t060532/MR_HF/resource/reference_clump/EUR", ## 欧洲的EUR
                       plink_bin="/home/data/t060532/MR_HF/resource/reference_clump/plink")

mydata <- mydata[mydata$SNP%in%a$rsid,]
#calculate F statistics
mydata$r2 <- 2*(1-mydata$eaf.exposure)*mydata$eaf.exposure*mydata$beta.exposure*mydata$beta.exposure

mydata$F_statistic <- mydata$r2/(1-mydata$r2)*40258
#F value>=10
mydata <- mydata %>% filter(F_statistic>=10)

mydata_ng <- mydata

mydata_ng$cohort <- "Nature_genetics"
save(mydata_ng, file =  "processed_vitiligo_snp_gwas_ng.Rdata")

#####2. vitilogo and outcomes######
rm(list = ls())
load("processed_vitiligo_snp_gwas_ng.Rdata")
load("processed_vitiligo_snp_gwas.Rdata")
load( '/home/data/t060532/MR_HF/resource/dermatology/outcome_gwas_snp_final.Rdata')

outcome_final <- outcome_final %>% filter(id.outcome %in%
                                            c("finngen_R12_K11_IBD_STRICT"))
#                  c("finngen_R12_C3_CANCER_EXALLC"))
outcome_final <- outcome_final %>% filter(SNP %in% mydata_ng$SNP)
#####SNP hg19 and hg38 conversion#####
pheno_id <- gwasinfos_final %>% filter(build=="HG38/GRCh38") %>% pull(id)
outcom_38 <- outcome_final[outcome_final$id.outcome%in%pheno_id,]
colnames(outcom_38)
# 读取 GRCh37版本 中的 SNPs
gr37 <- snpsById(SNPlocs.Hsapiens.dbSNP144.GRCh37, 
                 outcom_38$SNP, ifnotfound = "drop")
genome(gr37) <- "hs37d5"
# 获取参考碱基（REF）
# 现在再提取序列
ref_bases <- getSeq(BSgenome.Hsapiens.1000genomes.hs37d5, gr37)

# 获取 ALT（通过解析 alleles_as_ambig 并去掉 ref）
ref <- as.character(ref_bases)
ambig <- gr37$alleles_as_ambig

# 用 IUPAC 代码转换为等位基因组合
alts <- lapply(ambig, function(code) {
  alleles <- unlist(strsplit(IUPAC_CODE_MAP[[code]], split = ""))
  alleles
})

# get ALT
alt_cleaned <- mapply(function(alt_set, ref_allele) {
  setdiff(alt_set, ref_allele)
}, alts, ref, SIMPLIFY = FALSE)

result_df <- data.frame(
  rsid = gr37$RefSNP_id,
  chr = as.character(seqnames(gr37)),
  pos = start(gr37),
  REF = ref,
  ALT = sapply(alt_cleaned, function(x) paste(x, collapse = ","))
)
pheno_id <- gwasinfos_final %>% filter(build=="HG19/GRCh37") %>% pull(id)
outcom_37 <- outcome_final[outcome_final$id.outcome%in%pheno_id,]
outcom_38_1 <- outcom_38[outcom_38$SNP%in%result_df$rsid,]

outcom_38_1 <- outcom_38_1 %>% arrange(SNP)
result_df <- result_df %>% arrange(rsid)
outcom_38_1$pos <- result_df$pos
outcom_38_1$effect_allele.outcome <- result_df$REF
outcom_38_1$other_allele.outcome <- result_df$ALT
outcom <- rbind(outcom_37,outcom_38_1)
dat <- harmonise_data(mydata_ng,outcom)
res <- mr(dat)
res
# Scatter plot of IV estimates and outcome
mr_scatter_plot(res,dat)

# 3. MR-Egger 截距检验：检测多重效应
pleio_test <- mr_pleiotropy_test(dat)
print(pleio_test)

# Cochran’s Q statistic to evaluate heterogeneity
heterogeneity_test <- mr_heterogeneity(dat)
print(heterogeneity_test)


mr_presso(
  BetaOutcome = "beta.outcome", 
  BetaExposure = "beta.exposure", 
  SdOutcome = "se.outcome", 
  SdExposure = "se.exposure", 
  OUTLIERtest = TRUE,
  DISTORTIONtest = TRUE, 
  data = dat, 
  NbDistribution = 1000,  
  SignifThreshold = 0.05, 
  seed = 6
)


single <- mr_leaveoneout(dat)

mr_leaveoneout_plot(single)

write.csv(res,file = "vitiligo_as_exposure_5_8_IBD.csv")
write.csv(dat,file = "vitiligo_as_exposure_5_8_IBD_dat.csv")

load("res_ukb_outcome.Rdata")

#####3.exposure and vitilogo (MVP)######
#读取数据
rm(list=ls())
set_plink("/home/data/t060532/MR_HF/resource/reference_clump/plink")
ldfile <- "/home/data/t060532/MR_HF/resource/reference_clump/EUR"
setwd("/home/data/t060532/MR_HF/resource/dermatology")
source("~/MR_HF/scripts/ld_clump_local补丁.R")
#读取数据
Asso <- data.table::fread("/home/data/t060532/summary_data/gwas-association-downloaded_2025-06-22-accessionId_GCST012078.tsv")

#获得 ref和alt
data_ng <- Asso 
min(data_ng$`P-VALUE`)
data_ng <- data_ng %>% filter(`P-VALUE`<5e-8)
#####查看对应的ref和alt######
library(MungeSumstats)
library(SNPlocs.Hsapiens.dbSNP144.GRCh38)# hg19
library(SNPlocs.Hsapiens.dbSNP144.GRCh37)# hg38
library(BSgenome.Hsapiens.NCBI.GRCh38)
library(BSgenome.Hsapiens.1000genomes.hs37d5)
library(BSgenome.Hsapiens.UCSC.hg19)
# 读取 GRCh37 中的 SNPs
gr37 <- snpsById(SNPlocs.Hsapiens.dbSNP144.GRCh37, 
                 data_ng$SNPS, ifnotfound = "drop")

genome(gr37) <- "hs37d5"
# 获取参考碱基（REF）
# 现在再提取序列
ref_bases <- getSeq(BSgenome.Hsapiens.1000genomes.hs37d5, gr37)

# 获取 ALT（通过解析 alleles_as_ambig 并去掉 ref）
ref <- as.character(ref_bases)
ambig <- gr37$alleles_as_ambig

# 用 IUPAC 代码转换为等位基因组合
alts <- lapply(ambig, function(code) {
  alleles <- unlist(strsplit(IUPAC_CODE_MAP[[code]], split = ""))
  alleles
})

# 移除 REF，得到 ALT
alt_cleaned <- mapply(function(alt_set, ref_allele) {
  setdiff(alt_set, ref_allele)
}, alts, ref, SIMPLIFY = FALSE)

# 整理结果
result_df <- data.frame(
  rsid = gr37$RefSNP_id,
  chr = as.character(seqnames(gr37)),
  pos = start(gr37),
  REF = ref,
  ALT = sapply(alt_cleaned, function(x) paste(x, collapse = ","))
)

result_df <- result_df %>% column_to_rownames(var = "rsid")
data_ng1 <- data_ng %>% column_to_rownames(var = "SNPS") %>% 
  .[rownames(result_df),]
data_ng1$REF <- result_df$REF
data_ng1$ALT <- result_df$ALT
data_ng1 <- data_ng1 %>% separate(col = `STRONGEST SNP-RISK ALLELE`,
                                  sep = "-",into = c("SNP","risk_alle"))
data_ng1$other_alle <- if_else(data_ng1$risk_alle==data_ng1$ALT,
                               data_ng1$REF,
                               data_ng1$ALT)
data_ng1$eaf <- data_ng1$`RISK ALLELE FREQUENCY`
data_ng1$phenotype <- "FBG"

# 提取 beta 值
data_ng1$beta <- as.numeric(data_ng1$`OR or BETA`)

# 提取 CI 数值并计算 SE
data_ng1$se <- sapply(data_ng1$`95% CI (TEXT)`, function(ci_text) {
  # 提取括号中内容
  ci_numbers <- sub(".*\\[(.*)\\].*", "\\1", ci_text)  # e.g. "0.027-0.035"
  ci_split <- strsplit(ci_numbers, "-")[[1]]
  
  # 转成数值
  lower <- as.numeric(ci_split[1])
  upper <- as.numeric(ci_split[2])
  
  # 计算 SE（基于 beta ± 1.96 * SE）
  se <- (upper - lower) / (2 * 1.96)
  return(se)
})

data_ng1$other_alle <- sub(",.*", "", data_ng1$other_alle)


#
mydata <- format_data(
  data_ng1,
  type = "exposure",
  snps = NULL,
  header = TRUE,
  phenotype_col = "phenotype",
  snp_col = "SNP",
  beta_col = "beta",
  se_col = "se",
  eaf_col = "eaf",
  effect_allele_col = "risk_alle",
  other_allele_col = "other_alle",
  pval_col = "P-VALUE",
  #units_col = "units",
  #ncase_col = 4680,
  #ncontrol_col = 39586,
  samplesize_col = 140595,
  #gene_col = "gene",
  #id_col = "id",
  #min_pval = 1e-10,
  #z_col = "z",
  #info_col = "info",
  #chr_col = "Chr",
  # pos_col = "bp",
  log_pval = FALSE
)
#####本地clump
d <- data.frame(rsid = mydata$SNP, pval = mydata$pval.exposure, 
                id = mydata$id.exposure)
a <- ld_clump_local_YT(d,clump_r2=0.001,clump_kb=10000,clump_p=1,
                       bfile="/home/data/t060532/MR_HF/resource/reference_clump/EUR", #
                       plink_bin="/home/data/t060532/MR_HF/resource/reference_clump/plink")
#提取clumping后的id
mydata <- mydata[mydata$SNP%in%a$rsid,]
#计算F值
mydata$r2 <- 2*(1-mydata$eaf.exposure)*mydata$eaf.exposure*mydata$beta.exposure*mydata$beta.exposure

mydata$F_statistic <- mydata$r2/(1-mydata$r2)*140595
#筛选F值大于等于于10
mydata <- mydata %>% filter(F_statistic>=10)

mydta_temp_no_location <- mydata
##提取MVP
vitili <- data.table::fread('~/vitiligoasoutcome/GCST90476174.tsv.gz')
data <- vitili

data$SNP <- str_match(data$rsid,pattern = "[A-Z0-9a-z]*")[,1]

data <- data %>%  .[!duplicated(data$SNP),]
data$phenotyp <- "Vitiligo"
# Step 1: 计算 coef
data$coef <- log(data$odds_ratio )

# Step 2: 根据 p-value 计算 Z 值（注意：双尾）
data$z_value <- qnorm(1 - data$p_value / 2)

# Step 3: 计算 SE（标准误）
data$se <-  abs(data$coef / data$z_value)

# Step 4: 计算 95% 置信区间（coef）
data$ci_lower_coef <- data$coef - 1.96 * data$se
data$ci_upper_coef <- data$coef + 1.96 * data$se

# Step 5: 计算 95% 置信区间（OR）
data$ci_lower_or <- exp(data$ci_lower_coef)
data$ci_upper_or <- exp(data$ci_upper_coef)

data1 <- data[data$rsid%in%mydta_temp_no_location$SNP,]
data1$phenotype <- "vitiligo"
######
data1 <- data1 %>% as.data.frame()
mydata <- format_data(
  data1,
  type = "outcome",
  snps = NULL,
  header = TRUE,
  phenotype_col = "phenotype",
  snp_col = "rsid",
  beta_col = "coef",
  se_col = "se",
  eaf_col = "effect_allele_frequency",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  pval_col = "p_value",
  #units_col = "units",
  #ncase_col = "sample_size",
  #ncontrol_col = "ncontrol",
  samplesize_col = 367706,
  #gene_col = "gene",
  #id_col = "id",
  #min_pval = 1e-10,
  #z_col = "z",
  #info_col = "info",
  chr_col = "chromosome",
  pos_col = "base_pair_location",
  log_pval = FALSE
)


dat <- harmonise_data(mydta_temp_no_location,mydata)
res <- mr(dat)
res

# 3. MR-Egger pleiotropy
pleio_test <- mr_pleiotropy_test(dat)
print(pleio_test)

# Cochran’s Q statistic to evaluate heterogeneity
heterogeneity_test <- mr_heterogeneity(dat)
print(heterogeneity_test)

dat <- dat %>% filter(mr_keep=="TRUE")
mr_presso(
  BetaOutcome = "beta.outcome", 
  BetaExposure = "beta.exposure", 
  SdOutcome = "se.outcome", 
  SdExposure = "se.exposure", 
  OUTLIERtest = TRUE,
  DISTORTIONtest = TRUE, 
  data = dat, 
  NbDistribution = 1000,  
  SignifThreshold = 0.05, 
  seed = 6
)

single <- mr_leaveoneout(dat)

write_csv(res,file = "vitiligo_as_outcome_FBG.csv")
write.csv(dat,file = "vitiligo_as_outcome_FBG_dat.csv")
