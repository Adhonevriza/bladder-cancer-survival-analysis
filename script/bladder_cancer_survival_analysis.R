##################################################
# FINAL PROJECT PENGANTAR ANALISIS SURVIVAL B
# KELOMPOK 8
# EVRIZA RAMADHAN MAULANA / 5003241004
# SHAH BRAHMA / 5003241030
# STANISLAUS WISNU PUTRA YOVIANTO / 5003241170
# DATASET : bladder2 (Filter Kekambuhan Pertama)
##################################################

#=========================================
# 1. LOAD PACKAGE DAN DATA
#=========================================

library(survival)
library(survminer)
library(dplyr)

# Ambil observasi kekambuhan pertama agar memenuhi asumsi Cox
# (Dataset bladder2 dari Package R)
bladder_first <- bladder2 %>% filter(enum == 1)

# Ubah variabel rx menjadi factor dengan label yang jelas
bladder_first$rx <- factor(bladder_first$rx, levels = c(1, 2), labels = c("Placebo", "Thiotepa"))

View(bladder_first)
str(bladder_first)
summary(bladder_first)

#=========================================
# 2. STATISTIK DESKRIPTIF
#=========================================

dim(bladder_first)
names(bladder_first)
str(bladder_first)
summary(bladder_first)

# Frekuensi Treatment
treatment_table <- table(bladder_first$rx)
cat("\nDistribusi Treatment:\n")
print(treatment_table)
cat("\nPersentase Treatment (%):\n")
print(prop.table(treatment_table)*100)

# Pie Chart Treatment
pie(
  treatment_table,
  labels = paste0(
    names(treatment_table),
    " (",
    round(prop.table(treatment_table)*100,1),
    "%)"
  ),
  col = c("red","blue"),
  main = "Distribusi Treatment Pasien Bladder Cancer"
)

# Frekuensi Event Kambuh/Tidak
event_table <- table(bladder_first$event)
names(event_table) <- c(
  "Tidak Kambuh",
  "Kambuh"
)

cat("\nDistribusi Status Kekambuhan:\n")
print(event_table)

cat("\nPersentase Status Kekambuhan (%):\n")
print(prop.table(event_table)*100)


# Pie Chart Event
pie(
  event_table,
  labels = paste0(
    names(event_table),
    " (",
    round(prop.table(event_table)*100,1),
    "%)"
  ),
  col = c("green","orange"),
  main = "Distribusi Status Kekambuhan Pasien"
)

#=========================================
# 3. MEMBENTUK OBJEK SURVIVAL
#=========================================

surv_obj <- Surv(
  time = bladder_first$stop,
  event = bladder_first$event
)

surv_obj

#=========================================
# 4. KAPLAN-MEIER KESELURUHAN
#=========================================

km_all <- survfit(
  Surv(stop, event) ~ 1,
  data = bladder_first
)

summary(km_all)

plot(
  km_all,
  lwd = 1.5,
  col = "blue",
  xlab = "Waktu (Bulan)",
  ylab = "Probabilitas Survival",
  main = "Kurva Kaplan-Meier Keseluruhan"
)

#=========================================
# 5. KAPLAN-MEIER BERDASARKAN TREATMENT
#=========================================

km_rx <- survfit(
  Surv(stop, event) ~ rx,
  data = bladder_first
)

summary(km_rx)

# Plot Kaplan-Meier Berdasarkan Treatment
ggsurvplot(
  km_rx,
  data = bladder_first,
  palette = c("red", "blue"),
  size = 1,
  conf.int = TRUE,
  pval = TRUE,
  risk.table = TRUE,
  xlab = "Waktu (Bulan)",
  ylab = "Probabilitas Survival",
  title = "Kaplan-Meier Berdasarkan Treatment",
  legend.title = "Treatment",
  legend.labs = c("Placebo", "Thiotepa"),
  ggtheme = theme_minimal()
)

# Plot Gabungan Overall + Treatment
plot(
  km_all,
  col = "black",
  lwd = 1.5,
  xlab = "Waktu (Bulan)",
  ylab = "Probabilitas Survival",
  main = "Kaplan-Meier Overall dan Treatment"
)

lines(
  km_rx,
  col = c("red", "blue"),
  lwd = 1
)

legend(
  "bottomleft",
  legend = c(
    "Overall",
    "Placebo",
    "Thiotepa"
  ),
  col = c("black", "red", "blue"),
  lwd = c(1.5, 1, 1),
  bty = "n"
)
#=========================================
# 6. UJI LOG-RANK
#=========================================

logrank <- survdiff(
  Surv(stop,event) ~ rx,
  data = bladder_first
)

logrank

# Hitung p-value
pvalue_logrank <- 1 - pchisq(
  logrank$chisq,
  df = length(logrank$n)-1
)

cat("\nP-value Log-Rank =", pvalue_logrank, "\n")
cat("\nP-value Log-Rank =", pvalue_logrank, "\n")

# Interpretasi Uji Log-Rank
cat("\nHipotesis Uji Log-Rank:\n")
cat("H0 : Tidak terdapat perbedaan fungsi survival antara treatment Placebo dan Thiotepa\n")
cat("H1 : Terdapat perbedaan fungsi survival antara treatment Placebo dan Thiotepa\n")

alpha <- 0.05

if(pvalue_logrank < alpha){
  cat("\nKeputusan: Tolak H0\n")
  cat("Interpretasi: Maka terdapat perbedaan signifikan pada kurva survival antara treatment Placebo dan Thiotepa.\n")
}else{
  cat("\nKeputusan: Gagal menolak H0\n")
  cat("Interpretasi: Maka tidak terdapat perbedaan signifikan pada kurva survival antara treatment Placebo dan Thiotepa.\n")
}

#=========================================
# 7. MODEL COX PROPORTIONAL HAZARD
#=========================================

cox_model <- coxph(
  Surv(stop,event) ~ rx + number + size,
  data = bladder_first
)

summary(cox_model)

# Interpretasi Model Cox PH
cox_result <- summary(cox_model)$coefficients

cat("\nHipotesis Uji Cox PH:\n")
cat("H0 : Variabel prediktor tidak berpengaruh terhadap hazard terjadinya event\n")
cat("H1 : Variabel prediktor berpengaruh terhadap hazard terjadinya event\n")


cat("\nInterpretasi berdasarkan p-value:\n")

print(
  data.frame(
    Variabel = rownames(cox_result),
    P_value = cox_result[,5],
    Keputusan = ifelse(
      cox_result[,5] < 0.05,
      "Signifikan",
      "Tidak Signifikan"
    )
  )
)

#=========================================
# 8. HAZARD RATIO
#=========================================

HR <- exp(coef(cox_model))
CI <- exp(confint(cox_model))

hasil_cox <- data.frame(
  Variabel = names(HR),
  Beta = coef(cox_model),
  HR = HR,
  Lower95 = CI[,1],
  Upper95 = CI[,2],
  Pvalue = summary(cox_model)$coefficients[,5]
)

print(hasil_cox)

# Interpretasi Hazard Ratio
cat("\nInterpretasi Hazard Ratio:\n")

for(i in 1:nrow(hasil_cox)){
  
  if(hasil_cox$HR[i] > 1){
    cat(
      hasil_cox$Variabel[i],
      ": meningkatkan risiko terjadinya event sebesar",
      round(hasil_cox$HR[i],3),
      "kali\n"
    )
    
  }else{
    cat(
      hasil_cox$Variabel[i],
      ": menurunkan risiko terjadinya event menjadi",
      round(hasil_cox$HR[i],3),
      "kali\n"
    )
  }
}

#=========================================
# 9. UJI ASUMSI PH
#=========================================

ph_test <- cox.zph(cox_model)
print(ph_test)

# Interpretasi Uji PH
cat("\nHipotesis Uji Proportional Hazard:\n")
cat("H0 : Asumsi proportional hazard terpenuhi\n")
cat("H1 : Asumsi proportional hazard tidak terpenuhi\n")

ph_pvalue <- ph_test$table[,"p"]

cat("\nKeputusan:\n")

print(
  data.frame(
    Variabel = names(ph_pvalue),
    P_value = ph_pvalue,
    Keputusan = ifelse(
      ph_pvalue < 0.05,
      "Asumsi PH tidak terpenuhi (dilanggar)",
      "Asumsi PH terpenuhi"
    )
  )
)

# Plot Schoenfeld Residual
plot(ph_test)

#=========================================
# 10. KURVA SURVIVAL MODEL COX
#=========================================

cox_surv <- survfit(cox_model)

plot(
  cox_surv,
  col = "blue",
  lwd = 1.5,
  xlab = "Waktu (Bulan)",
  ylab = "Probabilitas Survival",
  main = "Kurva Survival Berdasarkan Model Cox"
)

#=========================================
# 11. ACCELERATED FAILURE TIME (AFT)
#=========================================

# Model AFT Weibull
aft_weibull <- survreg(
  Surv(stop, event) ~ rx + number + size,
  data = bladder_first,
  dist = "weibull"
)

aft_summary <- summary(aft_weibull)
aft_coef <- aft_summary$table

hasil_aft <- data.frame(
  Variabel = rownames(aft_coef),
  Estimate = aft_coef[,1],
  P_value = aft_coef[,"p"],
  Keputusan = ifelse(
    aft_coef[,"p"] < 0.05,
    "Signifikan",
    "Tidak Signifikan"
  )
)

cat("\n====================================\n")
cat("UJI SIGNIFIKANSI PARAMETER AFT\n")
cat("====================================\n")

cat("\nHipotesis:\n")
cat("H0 : beta_i = 0 (variabel tidak berpengaruh terhadap waktu survival)\n")
cat("H1 : beta_i ≠ 0 (variabel berpengaruh terhadap waktu survival)\n\n")

print(hasil_aft)

#=========================================
# 12. ESTIMASI ACCELERATION FACTOR
#=========================================

AF <- exp(coef(aft_weibull))

hasil_aft <- data.frame(
  Variabel = names(AF),
  Acceleration_Factor = AF
)

print(hasil_aft)

# INTERPRETASI ACCELERATION FACTOR
cat("\n====================================\n")
cat("INTERPRETASI ACCELERATION FACTOR\n")
cat("====================================\n")

for(i in 1:nrow(hasil_aft)){
  
  if(hasil_aft$Variabel[i] != "(Intercept)"){
    
    if(hasil_aft$Acceleration_Factor[i] > 1){
      
      cat("\n",
        hasil_aft$Variabel[i],
        ": AF =",
        round(hasil_aft$Acceleration_Factor[i],3),
        "\n"
      )
      
      cat(
        "Interpretasi: Variabel ini memperpanjang waktu waktu survival (event terjadi lebih lambat) sebesar ",
        round((hasil_aft$Acceleration_Factor[i]-1)*100,2),
        "%.\n"
      )
      
    } else {
      
      cat("\n",
        hasil_aft$Variabel[i],
        ": AF =",
        round(hasil_aft$Acceleration_Factor[i],3),
        "\n"
      )
      
      cat(
        "Interpretasi: Variabel ini memperpendek waktu survival (event terjadi lebih cepat) sebesar ",
        round((1-hasil_aft$Acceleration_Factor[i])*100,2),
        "%.\n"
      )
    }
  }
}

#=========================================
# 13. AIC MODEL
#=========================================

cat("\n==============================\n")
cat("PERBANDINGAN MODEL\n")
cat("==============================\n")

cat("AIC Cox PH    :", AIC(cox_model), "\n")
cat("AIC AFT Weibull:", AIC(aft_weibull), "\n")

# Pemilihan Model Terbaik
if(AIC(cox_model) < AIC(aft_weibull)){
  
  cat("\nModel terbaik berdasarkan AIC adalah model Cox PH\n")
  cat("Karena memiliki nilai AIC lebih kecil.\n")
  
}else{
  
  cat("\nModel terbaik berdasarkan AIC adalah model AFT Weibull\n")
  cat("Karena memiliki nilai AIC lebih kecil.\n")
}