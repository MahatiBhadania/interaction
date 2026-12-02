
#####################################################################################
# Interaction or Synergistic effects of temperature-pollution on all-cause mortality
# Option 02: Based on different quantile levels --> Analysed on full temperature range and not on P75 to P99
# unidirectional only 
######################################################################################

#======================================================================================================================================================== 
# Identifying the threshold from EEA-WHO guidelines
# Pollutant	Low	Medium	High # Percentile in dataset
# PM2.5 =	0 – 15 μg/m³,	16 – 50 μg/m³,	> 50 μg/m³: Percentiles in dataset -> 65, 95, 100
# PM10= 0- 45 μg/m³,	46 – 120 μg/m³, 	> 120 μg/m³: Percentiles in dataset -> 75, 90, 100, but no high PM10 levels in dataset so using std. cutoffs
# NO2	= 0 – 25 μg/m³,	26 – 60 μg/m³,	> 60 μg/m³: Percentiles in dataset ->	25, 80, 99
# O3	= 0 – 100 μg/m³,	101 – 120 μg/m³,	> 120 μg/m³: Percentiles in dataset -> whole dataset is low o3 levels, so set std: 25, 75, 99
# SO2	= 0 – 40 μg/m³,	41 – 125 μg/m³,	> 125 μg/m³, 	Percentiles in dataset -> whole dataset is low SO2 levels, so set std: 25, 75, 99
#======================================================================================================================================================== 


# setting increasing percentile for temperature range
#percentltemp <- quantile(data$tmean,c(75,90:100)/100,na.rm=T)
percentltemp <- seq(-3, 31, by = 0.3)

# setting the reference temperature at 75th percentile for plotting
ref_temp <- mmt
print(ref_temp)

# Defining individual threshold for pm2.5 at all three levels
# as done in the TS practical session (referred to the R file I had)
thrpm25low   <- quantile(data$pm25_mean_ma, 0.65, na.rm = TRUE)
print(thrpm25low)

thrpm25medium   <- quantile(data$pm25_mean_ma, 0.95, na.rm = TRUE)
print(thrpm25medium)

thrpm25high   <- quantile(data$pm25_mean_ma, 0.99, na.rm = TRUE)
print(thrpm25high)

#___________________________________________________________________________
# Model 1: Low PM2.5
#___________________________________________________________________________

# Centering PM2.5 exactly at the 65th percentile 
pm25low <- data$pm25_mean_ma - thrpm25low

# defining interaction term
interactionlow <- cbtemp * pm25low

# fitting interaction in the model
model <- glm(all ~ cbtemp + interactionlow + pm25_mean_ma + spl + dow, 
             family = quasipoisson(), 
             data = data)

pred <- crosspred(cbtemp, model, at = percentltemp, cen=ref_temp)

rrtab <- data.frame(
  RR     = pred$allRRfit,
  ci.low = pred$allRRlow,
  ci.hi  = pred$allRRhigh
)
# extracting RR at different temperature range
summary(rrtab)
head(rrtab)
tail(rrtab)
print(rrtab)
# finding mmt at low PM2.5 levels mapped for full temp range 
mmt_low  <- pred$predvar[which.min(pred$allRRfit)]
min_rr_low  <- min(pred$allRRfit)
print(paste("MMT Low PM2.5:", round(mmt_low, 2), "°C"))

#___________________________________________________________________________
# MODEL 2: Medium PM2.5
#___________________________________________________________________________
# Centering PM2.5 exactly at the 95th percentile 
pm25med <- data$pm25_mean_ma - thrpm25medium

# defining interaction term
interactionmed <- cbtemp * pm25med

# fitting interaction in the model
model_med <- glm(all ~ cbtemp + interactionmed + pm25_mean_ma + spl + dow, 
                 data = data, family = quasipoisson())

# predicting from model_med
predmed <- crosspred(cbtemp, model_med, at = percentltemp, cen=ref_temp)

rrtabmed <- data.frame(
  RR     = predmed$allRRfit,
  ci.low = predmed$allRRlow,
  ci.hi  = predmed$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabmed)
head(rrtabmed)
tail(rrtabmed)
print(rrtabmed)

# finding mmt at medium PM2.5 levels mapped for full temp range 
mmt_med  <- predmed$predvar[which.min(predmed$allRRfit)]
min_rr_med  <- min(predmed$allRRfit)
print(paste("MMT Medium PM2.5:", round(mmt_med, 2), "°C"))

#___________________________________________________________________________
# MODEL 3: High PM2.5
#___________________________________________________________________________
# Centering PM2.5 exactly at the 95th percentile 
pm25high <- data$pm25_mean_ma - thrpm25high

# defining interaction term
interactionhigh <- cbtemp * pm25high

# fitting interaction in the model
model_high <- glm(all ~ cbtemp + interactionhigh + pm25_mean_ma + spl + dow, 
                 data = data, family = quasipoisson())

# predicting from model_high
predhigh <- crosspred(cbtemp, model_high, at = percentltemp, cen=ref_temp)

rrtabhigh <- data.frame(
  RR     = predhigh$allRRfit,
  ci.low = predhigh$allRRlow,
  ci.hi  = predhigh$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabhigh)
head(rrtabhigh)
tail(rrtabhigh)
print(rrtabhigh)

# finding mmt at high PM2.5 levels mapped for full temp range 
mmt_high <- predhigh$predvar[which.min(predhigh$allRRfit)]
min_rr_high <- min(predhigh$allRRfit)
print(paste("MMT High PM2.5:", round(mmt_high, 1), "°C"))

# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(pred, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & PM2.5 on All-Cause Mortality")
axis(1, at = seq(-3, 31, by = 3))
lines(predmed, "overall", ci = "n", lwd = 2, col = "darkorange")
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

# adding points at the exact predicted MMTs
points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_med, min_rr_med, pch = 19, col = "darkorange", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

# plotting reference line 
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low PM2.5 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("Med PM2.5 (MMT: ", round(mmt_med, 1), "°C)"),
                  paste0("High PM2.5 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkorange", "darkred"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)


#########################################################################################################
# NO2
#########################################################################################################

# Setting NO2 cut-off threshold levels

thrno2low   <- quantile(data$no2_mean_ma, 0.25, na.rm = TRUE)
print(thrno2low)

thrno2medium   <- quantile(data$no2_mean_ma, 0.80, na.rm = TRUE)
print(thrno2medium)

thrno2high   <- quantile(data$no2_mean_ma, 0.99, na.rm = TRUE)
print(thrno2high)

#___________________________________________________________________________
# Model 1: Low NO2
#___________________________________________________________________________

# Centering PM2.5 exactly at the 65th percentile 
no2low <- data$no2_mean_ma - thrno2low

# defining interaction term
interactionlow <- cbtemp * no2low

# fitting interaction in the model
model <- glm(all ~ cbtemp + interactionlow + no2_mean_ma + spl + dow, 
             family = quasipoisson(), 
             data = data)

pred <- crosspred(cbtemp, model, at = percentltemp, cen=ref_temp)

rrtab <- data.frame(
  RR     = pred$allRRfit,
  ci.low = pred$allRRlow,
  ci.hi  = pred$allRRhigh
)
# extracting RR at different temperature range
summary(rrtab)
head(rrtab)
tail(rrtab)
print(rrtab)
# finding mmt at low NO2 levels mapped for full temp range 
mmt_low  <- pred$predvar[which.min(pred$allRRfit)]
min_rr_low  <- min(pred$allRRfit)
print(paste("MMT Low NO2:", round(mmt_low, 2), "°C"))

#___________________________________________________________________________
# MODEL 2: Medium NO2
#___________________________________________________________________________
# Centering NO2 exactly at the 95th percentile 
no2med <- data$no2_mean_ma - thrno2medium

# defining interaction term
interactionmed <- cbtemp * no2med

# fitting interaction in the model
model_med <- glm(all ~ cbtemp + interactionmed + no2_mean_ma + spl + dow, 
                 data = data, family = quasipoisson())

# predicting from model_med
predmed <- crosspred(cbtemp, model_med, at = percentltemp, cen=ref_temp)

rrtabmed <- data.frame(
  RR     = predmed$allRRfit,
  ci.low = predmed$allRRlow,
  ci.hi  = predmed$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabmed)
head(rrtabmed)
tail(rrtabmed)
print(rrtabmed)

# finding mmt at medium NO2 levels mapped for full temp range 
mmt_med  <- predmed$predvar[which.min(predmed$allRRfit)]
min_rr_med  <- min(predmed$allRRfit)
print(paste("MMT Medium NO2:", round(mmt_med, 2), "°C"))

#___________________________________________________________________________
# MODEL 3: High NO2
#___________________________________________________________________________
# Centering NO2 exactly at the 95th percentile 
no2high <- data$no2_mean_ma - thrno2high

# defining interaction term
interactionhigh <- cbtemp * no2high

# fitting interaction in the model
model_high <- glm(all ~ cbtemp + interactionhigh + no2_mean_ma + spl + dow, 
                  data = data, family = quasipoisson())

# predicting from model_high
predhigh <- crosspred(cbtemp, model_high, at = percentltemp, cen=ref_temp)

rrtabhigh <- data.frame(
  RR     = predhigh$allRRfit,
  ci.low = predhigh$allRRlow,
  ci.hi  = predhigh$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabhigh)
head(rrtabhigh)
tail(rrtabhigh)
print(rrtabhigh)
# finding mmt at high NO2 levels mapped for full temp range 
mmt_high <- predhigh$predvar[which.min(predhigh$allRRfit)]
min_rr_high <- min(predhigh$allRRfit)
print(paste("MMT High NO2:", round(mmt_high, 1), "°C"))

# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(pred, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & NO2 on All-Cause Mortality")
axis(1, at = seq(-3, 31, by = 3))
lines(predmed, "overall", ci = "n", lwd = 2, col = "darkorange")
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

# adding points at the exact predicted MMTs
points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_med, min_rr_med, pch = 19, col = "darkorange", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

# plotting reference line 
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low NO2 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("Med NO2 (MMT: ", round(mmt_med, 1), "°C)"),
                  paste0("High NO2 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkorange", "darkred"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)

#########################################################################################################
# PM10
#########################################################################################################

# Defining individual threshold for pm10 at all three levels

thrpm10low   <- quantile(data$pm10_mean_ma, 0.75, na.rm = TRUE)
print(thrpm10low)

thrpm10medium   <- quantile(data$pm10_mean_ma, 0.95, na.rm = TRUE)
print(thrpm10medium)

thrpm10high   <- quantile(data$pm10_mean_ma, 0.99, na.rm = TRUE)
print(thrpm10high)

#___________________________________________________________________________
# Model 1: Low PM10
#___________________________________________________________________________

# Centering PM10 exactly at the 65th percentile 
pm10low <- data$pm10_mean_ma - thrpm10low

# defining interaction term
interactionlow <- cbtemp * pm10low

# fitting interaction in the model
model <- glm(all ~ cbtemp + interactionlow + pm10_mean_ma + spl + dow, 
             family = quasipoisson(), 
             data = data)

pred <- crosspred(cbtemp, model, at = percentltemp, cen=ref_temp)

rrtab <- data.frame(
  RR     = pred$allRRfit,
  ci.low = pred$allRRlow,
  ci.hi  = pred$allRRhigh
)
# extracting RR at different temperature range
summary(rrtab)
head(rrtab)
tail(rrtab)
print(rrtab)
# finding mmt at low PM10 levels mapped for full temp range 
mmt_low  <- pred$predvar[which.min(pred$allRRfit)]
min_rr_low  <- min(pred$allRRfit)
print(paste("MMT Low PM10:", round(mmt_low, 2), "°C"))

#___________________________________________________________________________
# MODEL 2: Medium PM10
#___________________________________________________________________________
# Centering PM10 exactly at the 95th percentile 
pm10med <- data$pm10_mean_ma - thrpm10medium

# defining interaction term
interactionmed <- cbtemp * pm10med

# fitting interaction in the model
model_med <- glm(all ~ cbtemp + interactionmed + pm10_mean_ma + spl + dow, 
                 data = data, family = quasipoisson())

# predicting from model_med
predmed <- crosspred(cbtemp, model_med, at = percentltemp, cen=ref_temp)

rrtabmed <- data.frame(
  RR     = predmed$allRRfit,
  ci.low = predmed$allRRlow,
  ci.hi  = predmed$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabmed)
head(rrtabmed)
tail(rrtabmed)
print(rrtab)

# finding mmt at medium PM10 levels mapped for full temp range 
mmt_med  <- predmed$predvar[which.min(predmed$allRRfit)]
min_rr_med  <- min(predmed$allRRfit)
print(paste("MMT Medium PM10:", round(mmt_med, 2), "°C"))

#___________________________________________________________________________
# MODEL 3: High PM10
#___________________________________________________________________________
# Centering PM10 exactly at the 95th percentile 
pm10high <- data$pm10_mean_ma - thrpm10high

# defining interaction term
interactionhigh <- cbtemp * pm10high

# fitting interaction in the model
model_high <- glm(all ~ cbtemp + interactionhigh + pm10_mean_ma + spl + dow, 
                  data = data, family = quasipoisson())

# predicting from model_high
predhigh <- crosspred(cbtemp, model_high, at = percentltemp, cen=ref_temp)

rrtabhigh <- data.frame(
  RR     = predhigh$allRRfit,
  ci.low = predhigh$allRRlow,
  ci.hi  = predhigh$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabhigh)
head(rrtabhigh)
tail(rrtabhigh)
print(rrtabhigh)

# finding mmt at high PM10 levels mapped for full temp range 
mmt_high <- predhigh$predvar[which.min(predhigh$allRRfit)]
min_rr_high <- min(predhigh$allRRfit)
print(paste("MMT High PM10:", round(mmt_high, 1), "°C"))

# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(pred, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & PM10 on All-Cause Mortality")
axis(1, at = seq(-3, 31, by = 3))
lines(predmed, "overall", ci = "n", lwd = 2, col = "darkorange")
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

# adding points at the exact predicted MMTs
points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_med, min_rr_med, pch = 19, col = "darkorange", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

# plotting reference line 
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low PM10 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("Med PM10 (MMT: ", round(mmt_med, 1), "°C)"),
                  paste0("High PM10 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkorange", "darkred"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)

