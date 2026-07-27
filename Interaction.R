
#####################################################################################
# Interaction or Synergistic effects of temperature-pollution on all-cause mortality
# Analysed on full temperature range and not on P75 to P99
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


######################################################################################
# Testing interaction for PM2.5 only by centering at low, medium and high levels 
# based on different quantile levels
# unidirectional only 
######################################################################################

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

#___________________________________________________________________________
# Interpretation
#___________________________________________________________________________
# Cold Effect (at -3°C) is Stable: extreme cold effect at -3°C, RR is remarkably similar across all three models:
# Low PM2.5: RR = 2.31 (95% CI: 1.96 - 2.72), Medium PM2.5: RR = 2.23 (95% CI: 1.74 - 2.86), 
# High PM2.5: RR = 2.18 (95% CI: 1.53 - 3.11)
# This stability indicates that extreme cold is a massive driver of mortality in Rome on its own, and 
# the concurrent level of PM2.5 does not drastically modify that risk.

# Heat Effect (at 31°C) Shows Clear Interaction: extreme heat effect at 31°C, we see the interaction
# effect clearly emerging: Low PM2.5: RR = 1.56 (95% CI: 1.30 - 1.87), Medium PM2.5: RR = 1.85 (95% CI: 0.91 - 3.75)
# High PM2.5: RR = 2.07 (95% CI: 0.69 - 6.15)
# As PM2.5 levels rise from Low to High, the mortality risk associated with extreme heat (31°C) jumps from 1.56 to 2.07. 
# This suggests a synergistic effect during summer heatwaves—the combination of severe heat and high particulate matter
# puts significantly more physiological strain on the population than heat alone.
########################################################


# Setting threshold for other pollutants
#thrpm10   <- quantile(data$pm10_mean_ma, c(0.75, 0.95, 0.99), na.rm = TRUE)
#print(thrpm10)

#thrno2   <- quantile(data$no2_mean_ma, c(0.25, 0.80, 0.99), na.rm = TRUE)
#print(thrno2)

#thrso2   <- quantile(data$so2_mean_ma, c(0.25, 0.95, 0.99), na.rm = TRUE)
#print(thrso2)

#thro3   <- quantile(data$o3_mean_ma, c(0.25, 0.95, 0.99), na.rm = TRUE)
#print(thro3)