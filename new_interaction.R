
#####################################################################################
# Interaction effects of temperature-pollution on all-cause mortality
# Method 02
# unidirectional only 
######################################################################################


# Setting up Temperature Strata 
tmean_updated <- quantile(data$tmean, probs = c(0, 0.05, 0.25, 0.75, 0.90, 0.95, 0.99), na.rm = TRUE)

# setting the reference temperature at 75th percentile for plotting
ref_temp <- mmt
print(ref_temp)

# Defining a representative threshold for "Low" PM2.5
thrpm25low <- quantile(data$pm25_mean_ma, 0.50, na.rm = TRUE)
print(thrpm25low)

# Defining a representative threshold for "High" PM2.5
thrpm25high <- quantile(data$pm25_mean_ma, 0.975, na.rm = TRUE)
print(thrpm25high)

#___________________________________________________________________________
# Model 1: Low PM2.5
#___________________________________________________________________________

# Centering PM2.5 exactly at the Low threshold 
pm25low <- data$pm25_mean_ma - thrpm25low

# defining interaction term
interactionlow <- cbtemp * pm25low

# fitting model
model_low <- glm(all ~ cbtemp + interactionlow + pm25low + spl + dow, 
                 family = quasipoisson(), 
                 data = data)

predlow <- crosspred(cbtemp, model_low, at = percentltemp, cen=ref_temp)

rrtablow <- data.frame(
  RR     = predlow$allRRfit,
  ci.low = predlow$allRRlow,
  ci.hi  = predlow$allRRhigh
)

# extracting RR at different temperature range
summary(rrtablow)
print(rrtablow)

# finding mmt at low PM2.5 levels mapped for full temp range 
mmt_low  <- predlow$predvar[which.min(predlow$allRRfit)]
min_rr_low  <- min(predlow$allRRfit)
print(paste("MMT Low PM2.5:", round(mmt_low, 1), "°C"))

#___________________________________________________________________________
# MODEL 2: High PM2.5
#___________________________________________________________________________

# Centering PM2.5 exactly at the High threshold 
pm25high <- data$pm25_mean_ma - thrpm25high

# defining interaction term
interactionhigh <- cbtemp * pm25high

# fitting model
model_high <- glm(all ~ cbtemp + interactionhigh + pm25high + spl + dow, 
                  data = data, family = quasipoisson())

predhigh <- crosspred(cbtemp, model_high, at = percentltemp, cen=ref_temp)

rrtabhigh <- data.frame(
  RR     = predhigh$allRRfit,
  ci.low = predhigh$allRRlow,
  ci.hi  = predhigh$allRRhigh
)

# extracting RR at different temperature range
summary(rrtabhigh)
print(rrtabhigh)

# finding mmt at high PM2.5 levels mapped for full temp range 
mmt_high <- predhigh$predvar[which.min(predhigh$allRRfit)]
min_rr_high <- min(predhigh$allRRfit)
print(paste("MMT High PM2.5:", round(mmt_high, 1), "°C"))


# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(predlow, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & PM2.5 on All-Cause Mortality")

axis(1, at = seq(-3, 31, by = 3))
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low PM2.5 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("High PM2.5 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkred"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)


#######################################################################
#PM10
####################################################################
# Centered at the 50th and 97.5th percentiles to match the binary split strategy
thrpm10low   <- quantile(data$pm10_mean_ma, 0.50, na.rm = TRUE)
print(thrpm10low)

thrpm10high  <- quantile(data$pm10_mean_ma, 0.975, na.rm = TRUE)
print(thrpm10high)

#___________________________________________________________________________
# Model 1: Low PM10
#___________________________________________________________________________

# Centering PM10 exactly at the Low threshold (50th percentile)
pm10low <- data$pm10_mean_ma - thrpm10low

# defining interaction term
interactionlow <- cbtemp * pm10low

# CRITICAL FIX: Using 'pm10low' as the main effect
model_low <- glm(all ~ cbtemp + interactionlow + pm10low + spl + dow, 
                 family = quasipoisson(), 
                 data = data)

predlow <- crosspred(cbtemp, model_low, at = percentltemp, cen=ref_temp)

rrtablow <- data.frame(
  RR     = predlow$allRRfit,
  ci.low = predlow$allRRlow,
  ci.hi  = predlow$allRRhigh
)

# extracting RR at different temperature range
summary(rrtablow)
print(rrtablow)

# finding mmt at low PM10 levels mapped for full temp range 
mmt_low  <- predlow$predvar[which.min(predlow$allRRfit)]
min_rr_low  <- min(predlow$allRRfit)
print(paste("MMT Low PM10:", round(mmt_low, 1), "°C"))


#___________________________________________________________________________
# MODEL 2: High PM10
#___________________________________________________________________________

# Centering PM10 exactly at the High threshold (97.5th percentile)
pm10high <- data$pm10_mean_ma - thrpm10high

# defining interaction term
interactionhigh <- cbtemp * pm10high

# fitting model
model_high <- glm(all ~ cbtemp + interactionhigh + pm10high + spl + dow, 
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
print(rrtabhigh)

# finding mmt at high PM10 levels mapped for full temp range 
mmt_high <- predhigh$predvar[which.min(predhigh$allRRfit)]
min_rr_high <- min(predhigh$allRRfit)
print(paste("MMT High PM10:", round(mmt_high, 1), "°C"))


# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(predlow, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & PM10 on All-Cause Mortality")

axis(1, at = seq(-3, 31, by = 3))
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")
points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low PM10 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("High PM10 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkred"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)

#--------------------------------------------------------------------------
# NO2
# ---------------------------------------------------------------------------

thrno2low   <- quantile(data$no2_mean_ma, 0.50, na.rm = TRUE)
print(thrno2low)

thrno2high  <- quantile(data$no2_mean_ma, 0.975, na.rm = TRUE)
print(thrno2high)

#___________________________________________________________________________
# Model 1: Low NO2
#___________________________________________________________________________

# Centering NO2 exactly at the Low threshold (50th percentile)
no2low <- data$no2_mean_ma - thrno2low

# defining interaction term
interactionlow <- cbtemp * no2low

# model fitted
model_low <- glm(all ~ cbtemp + interactionlow + no2low + spl + dow, 
                 family = quasipoisson(), 
                 data = data)

predlow <- crosspred(cbtemp, model_low, at = percentltemp, cen=ref_temp)

rrtablow <- data.frame(
  RR     = predlow$allRRfit,
  ci.low = predlow$allRRlow,
  ci.hi  = predlow$allRRhigh
)

# extracting RR at different temperature range
summary(rrtablow)
print(rrtablow)

# finding mmt at low NO2 levels mapped for full temp range 
mmt_low  <- predlow$predvar[which.min(predlow$allRRfit)]
min_rr_low  <- min(predlow$allRRfit)
print(paste("MMT Low NO2:", round(mmt_low, 1), "°C"))


#___________________________________________________________________________
# MODEL 2: High NO2
#___________________________________________________________________________

# Centering NO2 exactly at the High threshold (97.5th percentile)
no2high <- data$no2_mean_ma - thrno2high

# defining interaction term
interactionhigh <- cbtemp * no2high

# fit model
model_high <- glm(all ~ cbtemp + interactionhigh + no2high + spl + dow, 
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
print(rrtabhigh)

# finding mmt at high NO2 levels mapped for full temp range 
mmt_high <- predhigh$predvar[which.min(predhigh$allRRfit)]
min_rr_high <- min(predhigh$allRRfit)
print(paste("MMT High NO2:", round(mmt_high, 1), "°C"))


# ---------------------------------------------------------------------------
# Plotting the Full Spectrum
# ---------------------------------------------------------------------------
plot(predlow, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "blue", xaxt = "n", 
     main = "Joint effects of Temp & NO2 on All-Cause Mortality")

axis(1, at = seq(-3, 31, by = 3))
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = c(paste0("Low NO2 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("High NO2 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkred"), 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.6)

#---------------------------------------------------------------------------
# SO2
# ---------------------------------------------------------------------------
thrso2_median <- quantile(data$so2_mean_ma, 0.50, na.rm = TRUE)
print(thrso2_median)

# Center O3 exactly at the 50th percentile
so2_centered <- data$so2_mean_ma - thrso2_median

# Define interaction term
interaction_med <- cbtemp * so2_centered

# model fit
model_median <- glm(all ~ cbtemp + interaction_med + so2_centered + spl + dow, 
                    family = quasipoisson(), 
                    data = data)

# Predict the risk across the temperature range
pred_median <- crosspred(cbtemp, model_median, at = percentltemp, cen = ref_temp)

rrtab_median <- data.frame(
  RR     = pred_median$allRRfit,
  ci.low = pred_median$allRRlow,
  ci.hi  = pred_median$allRRhigh
)

# Extract and review
summary(rrtab_median)
print(rrtab_median)

# Find the MMT (Minimum Mortality Temperature) for a typical O3 day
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
       legend = paste0("Median O3 (MMT: ", round(mmt_median, 1), "°C)"),
       col = "purple", 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.8)


# ---------------------------------------------------------------------------
#o3
# ---------------------------------------------------------------------------
thro3_median <- quantile(data$o3_mean_ma, 0.50, na.rm = TRUE)
print(thro3_median)

# 2. Center O3 exactly at the 50th percentile
o3_centered <- data$o3_mean_ma - thro3_median

# 3. Define interaction term
interaction_med <- cbtemp * o3_centered

# 4. CRITICAL FIX: Fit the model using the centered O3 as the main effect
model_median <- glm(all ~ cbtemp + interaction_med + o3_centered + spl + dow, 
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

# Find the MMT (Minimum Mortality Temperature) for a typical O3 day
mmt_median  <- pred_median$predvar[which.min(pred_median$allRRfit)]
min_rr_median  <- min(pred_median$allRRfit)
print(paste("MMT at Median O3:", round(mmt_median, 1), "°C"))


# ---------------------------------------------------------------------------
# Plotting the Single Spectrum
# ---------------------------------------------------------------------------
plot(pred_median, "overall", ci = "n", 
     ylim = c(0.85, 2.5), 
     xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", ref_temp, "°C)"),
     lwd = 2, col = "darkgreen", xaxt = "n", 
     main = "Effect of Temp on Mortality (At Median O3 Levels)")

axis(1, at = seq(-3, 31, by = 3))

# add point at the exact predicted MMT
points(mmt_median, min_rr_median, pch = 19, col = "darkgreen", cex = 1.5)

# plot reference line 
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

legend("top", 
       legend = paste0("Median O3 (MMT: ", round(mmt_median, 1), "°C)"),
       col = "darkgreen", 
       lwd = 2, pch = 19, bg = "white", box.col = "darkgray", cex = 0.8)

# ===========================================================================
# Panel layout
# ===========================================================================

# 2x3 grid layout
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))

# ===========================================================================
# PLOT 1: PM2.5
# ===========================================================================
plot(predlow, "overall", ci = "n", ylim = c(0.85, 2.5), xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", round(ref_temp, 4), "°C)"),
     lwd = 2, col = "blue", xaxt = "n", main = "Temp & PM2.5")
axis(1, at = seq(-3, 31, by = 3))
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

abline(h = 1.0, col = "black", lwd = 1)
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

legend("top", 
       legend = c(paste0("Low PM2.5 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("High PM2.5 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkred"), lty = 1, lwd = 2, pch = 19, bg = "white", cex = 0.8)


# ===========================================================================
# PLOT 2: PM10 
# ===========================================================================
plot(predlow, "overall", ci = "n", ylim = c(0.85, 2.5), xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", round(ref_temp, 4), "°C)"),
     lwd = 2, col = "blue", xaxt = "n", main = "Temp & PM10")
axis(1, at = seq(-3, 31, by = 3))
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

abline(h = 1.0, col = "black", lwd = 1)
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

legend("top", 
       legend = c(paste0("Low PM10 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("High PM10 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkred"), lty = 1, lwd = 2, pch = 19, bg = "white", cex = 0.8)


# ===========================================================================
# PLOT 3: NO2 
# ===========================================================================
plot(predlow, "overall", ci = "n", ylim = c(0.85, 2.5), xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", round(ref_temp, 4), "°C)"),
     lwd = 2, col = "blue", xaxt = "n", main = "Temp & NO2")
axis(1, at = seq(-3, 31, by = 3))
lines(predhigh, "overall", ci = "n", lwd = 2, col = "darkred")

abline(h = 1.0, col = "black", lwd = 1)
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

points(mmt_low, min_rr_low, pch = 19, col = "blue", cex = 1.5)
points(mmt_high, min_rr_high, pch = 19, col = "darkred", cex = 1.5)

legend("top", 
       legend = c(paste0("Low NO2 (MMT: ", round(mmt_low, 1), "°C)"),
                  paste0("High NO2 (MMT: ", round(mmt_high, 1), "°C)")),
       col = c("blue", "darkred"), lty = 1, lwd = 2, pch = 19, bg = "white", cex = 0.8)


# ===========================================================================
# PLOT 4: SO2 
# ===========================================================================
plot(pred_median, "overall", ci = "n", ylim = c(0.85, 2.5), xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", round(ref_temp, 4), "°C)"),
     lwd = 2, col = "purple", xaxt = "n", main = "Temp & SO2 (Median)")
axis(1, at = seq(-3, 31, by = 3))

abline(h = 1.0, col = "black", lwd = 1)
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

points(mmt_median, min_rr_median, pch = 19, col = "purple", cex = 1.5)

legend("top", 
       legend = paste0("Median SO2 (MMT: ", round(mmt_median, 1), "°C)"),
       col = "purple", lty = 1, lwd = 2, pch = 19, bg = "white", cex = 0.8)


# ===========================================================================
# PLOT 5: O3 (Run O3 median model code right before this)
# ===========================================================================
plot(pred_median, "overall", ci = "n", ylim = c(0.85, 2.5), xlim = c(-3, 31), 
     xlab = "Daily Mean Temperature (°C)", 
     ylab = paste0("Relative Risk (Ref = ", round(ref_temp, 4), "°C)"),
     lwd = 2, col = "darkgreen", xaxt = "n", main = "Temp & O3 (Median)")
axis(1, at = seq(-3, 31, by = 3))

abline(h = 1.0, col = "black", lwd = 1)
abline(v = ref_temp, lty = 3, col = "black")
text(x = ref_temp, y = 0.95, labels = "Reference", pos = 4, cex = 0.8, col = "black")

points(mmt_median, min_rr_median, pch = 19, col = "darkgreen", cex = 1.5)

legend("top", 
       legend = paste0("Median O3 (MMT: ", round(mmt_median, 1), "°C)"),
       col = "darkgreen", lty = 1, lwd = 2, pch = 19, bg = "white", cex = 0.8)



