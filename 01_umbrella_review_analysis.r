
rm(list = ls())
library(readxl)
rawdata <- read_excel("739.Se_SMD.xlsx")
rawdata$SE <- (rawdata$UL-rawdata$LL)/(2*1.96)

# Load necessary libraries
library(meta)
library(metan)
library(metafor)
# Conduct meta-analysis
meta <- metagen(
  TE = ES,
  seTE = SE,
  studlab = paste(rawdata$Studlab,rawdata$Year,sep ="-"),
  data = rawdata,
  sm = "SMD", 
  fixed = FALSE,
  random = TRUE,
  comb.random = TRUE
)
#PI
meta <- update(meta, prediction = TRUE)
forest(meta,col.predict="black")

funnel(meta)

#Egger’s test
egger_test<-metabias(meta,method.bias="linreg",k.min = 3)
print(egger_test$p.value,digits=3)

# Find outliers
#install.packages("devtools")
library(devtools)
library(dmetar)
outliers <- find.outliers(
  meta, 
  control = list(maxiter = 10000, stepadj = 0.5)
)
outliers


# Excess significance test
m.rma <- rma(
  yi = meta$TE,
  sei = meta$seTE,
  method = meta$method.tau,
  control = list(maxiter = 100000)
)
es <- tes(m.rma)
print(es$pval,digits=3)

# Calculate p-values under different credibility ceilings
credibility_ceilings <- c(0.05, 0.10, 0.15, 0.20)
p_values <- numeric(length(credibility_ceilings))

for (i in seq_along(credibility_ceilings)) {
  cc <- credibility_ceilings[i]
  vi <- meta$seTE^2
  wi <- 1 / vi
  cc_weights <- (1 - cc) / (cc * (length(meta$TE) - 1))
  wi[wi > cc_weights] <- cc_weights
  res <- rma(
    yi = meta$TE, 
    sei = meta$seTE, 
    weights = wi, 
    method = meta$method.tau
  )
  p_values[i] <- coef(summary(res))[1, 4]
}
print(p_values,digits=3)

dataL <- rawdata[10,]
dataL$SE <- (dataL$UL-dataL$LL)/(2*1.96)
# Conduct meta-analysis
metaL <- metagen(
  TE = ES,
  seTE = SE,
  studlab = paste(dataL$Studlab,dataL$Year,sep ="-"),
  data = dataL,
  sm = "SMD", 
  fixed = FALSE,
  random = TRUE,
  comb.random = TRUE
)
print(metaL$pval,digits=3)

#meta regression
colnames(rawdata)
meta_regression <- metareg(meta,~Year)
summary(meta_regression)

# FSN
fsn(rawdata$ES,rawdata$vi, rawdata, type="Rosenberg")