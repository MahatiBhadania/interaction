#======================================================================================================================================================== 
# Identifying the threshold from EEA-WHO guidelines
# Pollutant	Low	Medium	High # Percentile in dataset
# PM2.5 =	0 – 15 μg/m³,	16 – 50 μg/m³,	> 50 μg/m³: Percentiles in dataset -> 65, 95, 100
# PM10	0 = 45 μg/m³,	46 – 120 μg/m³, 	> 120 μg/m³: Percentiles in dataset -> 75, 90, 100, but no high PM10 levels in dataset so using std. cutoffs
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
percentltemp <- seq(-3, 31, by = 0.1)


# setting the reference temperature at 75th percentile for plotting
ref_temp <- mmt
print(ref_temp)

# Defining individual threshold for pm2.5 at all three levels
# as done in the TS practical session (referred to the R file I had)
thrso2low   <- quantile(data$so2_mean_ma, 0.95, na.rm = TRUE)
print(thrso2low)


#___________________________________________________________________________
# Model 1: Low PM2.5
#___________________________________________________________________________

# Centering PM2.5 exactly at the 65th percentile 
so2low <- data$so2_mean_ma - thrso2low

# defining interaction term
interactionlow <- cbtemp * so2low

# fitting interaction in the model
model <- glm(all ~ cbtemp + interactionlow + so2_mean_ma + spl + dow, 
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
print(paste("MMT Low SO2:", round(mmt_low, 2), "°C"))


# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(pred, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & SO2 on All-Cause Mortality")
axis(1, at = seq(-3, 31, by = 3))


# adding points at the exact predicted MMTs
points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)

# plotting reference line 
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low SO2 (MMT: ", round(mmt_low, 1), "°C)")),
       col = c("blue"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)



#SO2
# 1. Define the typical/median day threshold
thrso2_median <- quantile(data$so2_mean_ma, 0.50, na.rm = TRUE)
print(paste("Median SO2:", round(thrso2_median, 2)))

# 2. Center SO2 exactly at the 50th percentile
so2_centered <- data$so2_mean_ma - thrso2_median

# 3. Define interaction term
interaction_med <- cbtemp * so2_centered

# 4. Fit the model (using the centered SO2 as the main effect)
model_median <- glm(all ~ cbtemp + interaction_med + so2_centered + spl + dow, 
                    family = quasipoisson(), 
                    data = data)

# 5. Predict the risk across the temperature range
pred_median <- crosspred(cbtemp, model_median, at = percentltemp, cen = ref_temp)

rrtab_median <- data.frame(
  RR     = pred_median$allRRfit,
  ci.low = pred_median$allRRlow,
  ci.hi  = pred_median$allRRhigh
)

# Extract and review
summary(rrtab_median)
print(rrtab_median)

# Find the MMT (Minimum Mortality Temperature) for a typical SO2 day
mmt_median  <- pred_median$predvar[which.min(pred_median$allRRfit)]
min_rr_median  <- min(pred_median$allRRfit)
print(paste("MMT at Median SO2:", round(mmt_median, 1), "°C"))


# ---------------------------------------------------------------------------
# Plotting the Single Spectrum
# ---------------------------------------------------------------------------
plot(pred_median, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "purple", xaxt = "n", 
     main = "Effect of Temp on Mortality (At Median SO2 Levels)")

axis(1, at = seq(-3, 31, by = 3))

# add point at the exact predicted MMT
points(mmt_median, min_rr_median, pch = 19, col = "purple", cex = 1.5)

# plot reference line 
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = paste0("Median SO2 (MMT: ", round(mmt_median, 1), "°C)"),
       col = "purple", 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.8)
