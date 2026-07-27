
################################################################################
#  Temperature Mortality Non-linear Associations using Antonio's Distributed lag non-linear models
#  https://pmc.ncbi.nlm.nih.gov/articles/PMC2998707/#app1 and github profile
#Time series in epidemiological studies: Bhaskaran K, Gasparrini A and lecture notes T-S EE 2026 Classes
################################################################################


#______________________________________________
# PM2.5
#______________________________________________

# full dataset model fitting
model_temp<- glm(all ~ cbtemp + pm25_mean + spl + dow, data = data,
                 family = quasipoisson)

# prediction without mmt by defining the temp range
#based on Tobias, Armstrong, Gasparrini. Epidemiol, 2017 (Investigating Uncertainty in the Minimum Mortality Temperature)
# https://pubmed.ncbi.nlm.nih.gov/27748681/

trange <- quantile(data$tmean, c(0.01, 0.99), na.rm = TRUE)
pred <- crosspred(cbtemp, model = model_temp,
                  at = seq(trange[1], trange[2], by = 0.1))

mmt  <- pred$predvar[which.min(pred$allRRfit)]
print(mmt)  # 24.88

#re-running crosspred with newly identified mmt
predmmt <- crosspred(cbtemp, model_temp, cen=mmt, by=.1) 
rrtab <- data.frame(
  RR     = predmmt$allRRfit,
  ci.low = predmmt$allRRlow,
  ci.hi  = predmmt$allRRhigh
)

print(rrtab)
summary(rrtab)
head(rrtab)
tail(rrtab)

#______________________________________________
# Change in mortality: 75th to 99th percentile
#______________________________________________

# 1. Calculate the exact temperature values for the 75th and 99th percentiles
t_75 <- quantile(data$tmean, 0.75, na.rm = TRUE)
t_99 <- quantile(data$tmean, 0.99, na.rm = TRUE)

# 2. Re-run crosspred centered at the 75th percentile, evaluated at the 99th
pred_change <- crosspred(cbtemp, model_temp, 
                         cen = t_75, 
                         at = t_99)

# 3. Extract the Relative Risk (RR) and its 95% Confidence Intervals
change_RR  <- pred_change$allRRfit
change_low <- pred_change$allRRlow
change_hi  <- pred_change$allRRhigh

# 4. Print the results clearly
cat(sprintf("Temperature at 75th percentile: %.1f\n", t_75))
cat(sprintf("Temperature at 99th percentile: %.1f\n", t_99))
cat(sprintf("Relative Risk (99th vs 75th): %.3f (95%% CI: %.3f - %.3f)\n", 
            change_RR, change_low, change_hi))

# 5. Calculate percentage change for the point estimate and 95% CIs
pct_change     <- (change_RR - 1) * 100
pct_change_low <- (change_low - 1) * 100
pct_change_hi  <- (change_hi - 1) * 100

# 6. Print the results formatted as percentages
cat(sprintf("Percentage Change in Mortality (99th vs 75th): %.1f%% (95%% CI: %.1f%% to %.1f%%)\n", 
            pct_change, pct_change_low, pct_change_hi))

#---------------------------------------------------------------------------------
# Plotting graph
#---------------------------------------------------------------------------------
# Define the temperatures where you want tick marks
x_temps <- c(-5, 0, 5, 10, 15, 20, 25, 30)

plot(predmmt, "overall", ylim=c(0.9, 1.8), 
     xlab="Daily Mean Temperature (°C)", ylab="Relative Risk at 95% C.I.",
     lwd=2, col="darkred", xaxt="n", 
     main="Temperature-Mortality Association in Rome (2013-2021) Adjusted for PM2.5 and Controlled for Seasonality and Long-term Trends")
axis(1, at=x_temps, labels=paste0(x_temps, "°C"))
abline(v=mmt, lty=2, col="darkblue")
text(x = mmt, y = 1.35, labels = paste0("MMT (", round(mmt, 1), "°C)"), pos = 3, cex = 0.8)

# Lagged effects plot
new_temp <- quantile(data$tmean, 0.95, na.rm = TRUE)

# re-running cross spread for defined quantiles to be plot, centered on the MMT
predlag21 <- crosspred(cbtemp, model_temp, at = new_temp, cen = mmt)

#tabulation of lag exposure and associated RR
lagsplotdf <- data.frame(
  est = c(predlag21$allRRfit, as.numeric(predlag21$matRRfit)), est_cilow = c(predlag21$allRRlow, as.numeric(predlag21$matRRlow)),
  est_cihigh = c(predlag21$allRRhigh, as.numeric(predlag21$matRRhigh)),
  lag = c(-1, 0:lagtmean),
  type = c("cumul",rep("indiv", lagtmean + 1)))
print(lagsplotdf)

#plot 
plot(lagsplotdf$lag,
     lagsplotdf$est,
     pch = 19,
     ylim = c(min(lagsplotdf$est_cilow), max(lagsplotdf$est_cihigh)),
     xlab = "Lag",
     ylab = "RR",
     main="Adjusted Single Lagged Exposure Effects on All-cause Mortality at 95th Percentile Temperature in Rome between 2013-2021)")
arrows(x0 = lagsplotdf$lag, y0 = lagsplotdf$est_cilow, x1 = lagsplotdf$lag, y1 = lagsplotdf$est_cihigh,
       angle = 90, code = 3, length = 0.05)
abline(h = 1, lty = 2)


#______________________________________________
# PM10
#______________________________________________
#MODEL FIT
model_temp2 <- glm(all~cbtemp + pm10_mean + spl + dow, data=data, family=quasipoisson)


#re-running crosspred for pm10
predcen10 <- crosspred(cbtemp, model_temp2, cen=mmt, by=.1) 
rrtab10 <- data.frame(
  RR     = predcen10$allRRfit,
  ci.low = predcen10$allRRlow,
  ci.hi  = predcen10$allRRhigh
)
summary(rrtab10)
head(rrtab10)
tail(rrtab10)

# PLOTTING LABELS

plot(predcen10, "overall", ylim=c(0.9, 1.5), 
     xlab="Daily Mean Temperature (°C)", ylab="Relative Risk at 95% C.I.",
     lwd=2, col="darkred", xaxt="n", 
     main="Adjusted Temperature-Mortality Association in Rome (2013-2021)")
axis(1, at=x_temps, labels=paste0(x_temps, "°C"))
abline(v=mmt, lty=2, col="darkblue")
text(x = mmt, y = 1.35, labels = paste0("MMT (", round(mmt, 1), "°C)"), pos = 3, cex = 0.8)

#______________________________________________
# Change in mortality: 75th to 99th percentile
#______________________________________________

# 1. Calculate the exact temperature values for the 75th and 99th percentiles
t_75 <- quantile(data$tmean, 0.75, na.rm = TRUE)
t_99 <- quantile(data$tmean, 0.99, na.rm = TRUE)

# 2. Re-run crosspred centered at the 75th percentile, evaluated at the 99th
pred_change2 <- crosspred(cbtemp, model_temp2, 
                         cen = t_75, 
                         at = t_99)

# 3. Extract the Relative Risk (RR) and its 95% Confidence Intervals
change_RR  <- pred_change2$allRRfit
change_low <- pred_change2$allRRlow
change_hi  <- pred_change2$allRRhigh

# 4. Print the results clearly
cat(sprintf("Temperature at 75th percentile: %.1f\n", t_75))
cat(sprintf("Temperature at 99th percentile: %.1f\n", t_99))
cat(sprintf("Relative Risk (99th vs 75th): %.3f (95%% CI: %.3f - %.3f)\n", 
            change_RR, change_low, change_hi))

# 5. Calculate percentage change for the point estimate and 95% CIs
pct_change     <- (change_RR - 1) * 100
pct_change_low <- (change_low - 1) * 100
pct_change_hi  <- (change_hi - 1) * 100

# 6. Print the results formatted as percentages
cat(sprintf("Percentage Change in Mortality (99th vs 75th): %.1f%% (95%% CI: %.1f%% to %.1f%%)\n", 
            pct_change, pct_change_low, pct_change_hi))

#______________________________________________
# NO2
#______________________________________________
#MODEL FIT
model_temp3 <- glm(all~cbtemp + no2_mean + spl + dow, data=data, family=quasipoisson)
summary(model_temp3)

#re-running crosspred for NO2
predcenno2 <- crosspred(cbtemp, model_temp3, cen=mmt, by=.1) 
rrtabno2 <- data.frame(
  RR     = predcenno2$allRRfit,
  ci.low = predcenno2$allRRlow,
  ci.hi  = predcenno2$allRRhigh
)
summary(rrtabno2)
head(rrtabno2)
tail(rrtabno2)

# PLOTTING LABELS
plot(predcenno2, "overall", ylim=c(0.9, 1.5), 
     xlab="Daily Mean Temperature (°C)", ylab="Relative Risk at 95% C.I.",
     lwd=2, col="darkred", xaxt="n", 
     main="Adjusted Temperature-Mortality Association in Rome (2013-2021)")
axis(1, at=x_temps, labels=paste0(x_temps, "°C"))
abline(v=mmt, lty=2, col="darkblue")
text(x = mmt, y = 1.35, labels = paste0("MMT (", round(mmt, 1), "°C)"), pos = 3, cex = 0.8)

#______________________________________________
# Change in mortality: 75th to 99th percentile
#______________________________________________

# 1. Calculate the exact temperature values for the 75th and 99th percentiles
t_75 <- quantile(data$tmean, 0.75, na.rm = TRUE)
t_99 <- quantile(data$tmean, 0.99, na.rm = TRUE)

# 2. Re-run crosspred centered at the 75th percentile, evaluated at the 99th
pred_change3 <- crosspred(cbtemp, model_temp3, 
                          cen = t_75, 
                          at = t_99)

# 3. Extract the Relative Risk (RR) and its 95% Confidence Intervals
change_RR  <- pred_change3$allRRfit
change_low <- pred_change3$allRRlow
change_hi  <- pred_change3$allRRhigh

# 4. Print the results clearly
cat(sprintf("Temperature at 75th percentile: %.1f\n", t_75))
cat(sprintf("Temperature at 99th percentile: %.1f\n", t_99))
cat(sprintf("Relative Risk (99th vs 75th): %.3f (95%% CI: %.3f - %.3f)\n", 
            change_RR, change_low, change_hi))

# 5. Calculate percentage change for the point estimate and 95% CIs
pct_change     <- (change_RR - 1) * 100
pct_change_low <- (change_low - 1) * 100
pct_change_hi  <- (change_hi - 1) * 100

# 6. Print the results formatted as percentages
cat(sprintf("Percentage Change in Mortality (99th vs 75th): %.1f%% (95%% CI: %.1f%% to %.1f%%)\n", 
            pct_change, pct_change_low, pct_change_hi))


#______________________________________________
# SO2
#______________________________________________
#MODEL FIT
model_temp4 <- glm(all~cbtemp + so2_mean + spl + dow, data=data, family=quasipoisson)
summary(model_temp4)

#re-running crosspred for SO2
predcenso2 <- crosspred(cbtemp, model_temp4, cen=mmt, by=.1) 
rrtabso2 <- data.frame(
  RR     = predcenso2$allRRfit,
  ci.low = predcenso2$allRRlow,
  ci.hi  = predcenso2$allRRhigh
)
summary(rrtabso2)
head(rrtabso2)
tail(rrtabso2)

# PLOTTING LABELS
plot(predcenso2, "overall", ylim=c(0.9, 1.5), 
     xlab="Daily Mean Temperature (°C)", ylab="Relative Risk at 95% C.I.",
     lwd=2, col="darkred", xaxt="n", 
     main="Adjusted Temperature-Mortality Association in Rome (2013-2021)")
axis(1, at=x_temps, labels=paste0(x_temps, "°C"))
abline(v=mmt, lty=2, col="darkblue")
text(x = mmt, y = 1.35, labels = paste0("MMT (", round(mmt, 1), "°C)"), pos = 3, cex = 0.8)

#______________________________________________
# Change in mortality: 75th to 99th percentile
#______________________________________________

# 1. Calculate the exact temperature values for the 75th and 99th percentiles
t_75 <- quantile(data$tmean, 0.75, na.rm = TRUE)
t_99 <- quantile(data$tmean, 0.99, na.rm = TRUE)

# 2. Re-run crosspred centered at the 75th percentile, evaluated at the 99th
pred_change4 <- crosspred(cbtemp, model_temp4, 
                          cen = t_75, 
                          at = t_99)

# 3. Extract the Relative Risk (RR) and its 95% Confidence Intervals
change_RR  <- pred_change4$allRRfit
change_low <- pred_change4$allRRlow
change_hi  <- pred_change4$allRRhigh

# 4. Print the results clearly
cat(sprintf("Temperature at 75th percentile: %.1f\n", t_75))
cat(sprintf("Temperature at 99th percentile: %.1f\n", t_99))
cat(sprintf("Relative Risk (99th vs 75th): %.3f (95%% CI: %.3f - %.3f)\n", 
            change_RR, change_low, change_hi))

# 5. Calculate percentage change for the point estimate and 95% CIs
pct_change     <- (change_RR - 1) * 100
pct_change_low <- (change_low - 1) * 100
pct_change_hi  <- (change_hi - 1) * 100

# 6. Print the results formatted as percentages
cat(sprintf("Percentage Change in Mortality (99th vs 75th): %.1f%% (95%% CI: %.1f%% to %.1f%%)\n", 
            pct_change, pct_change_low, pct_change_hi))


#______________________________________________
# O3
#______________________________________________
#MODEL FIT
model_temp5 <- glm(all~cbtemp + o3_mean + spl + dow, data=data, family=quasipoisson)
summary(model_temp5)

#re-running crosspred for SO2
predceno3 <- crosspred(cbtemp, model_temp5, cen=mmt, by=.1) 
rrtabo3 <- data.frame(
  RR     = predceno3$allRRfit,
  ci.low = predceno3$allRRlow,
  ci.hi  = predceno3$allRRhigh
)
summary(rrtabo3)
head(rrtabo3)
tail(rrtabo3)

# PLOTTING LABELS
plot(predceno3, "overall", ylim=c(0.9, 1.5), 
     xlab="Daily Mean Temperature (°C)", ylab="Relative Risk at 95% C.I.",
     lwd=2, col="darkred", xaxt="n", 
     main="Adjusted Temperature-Mortality Association in Rome (2013-2021)")
axis(1, at=x_temps, labels=paste0(x_temps, "°C"))
abline(v=mmt, lty=2, col="darkblue")
text(x = mmt, y = 1.35, labels = paste0("MMT (", round(mmt, 1), "°C)"), pos = 3, cex = 0.8)



#______________________________________________
# Change in mortality: 75th to 99th percentile
#______________________________________________

# 1. Calculate the exact temperature values for the 75th and 99th percentiles
t_75 <- quantile(data$tmean, 0.75, na.rm = TRUE)
t_99 <- quantile(data$tmean, 0.99, na.rm = TRUE)

# 2. Re-run crosspred centered at the 75th percentile, evaluated at the 99th
pred_change5 <- crosspred(cbtemp, model_temp5, 
                          cen = t_75, 
                          at = t_99)

# 3. Extract the Relative Risk (RR) and its 95% Confidence Intervals
change_RR  <- pred_change5$allRRfit
change_low <- pred_change5$allRRlow
change_hi  <- pred_change5$allRRhigh

# 4. Print the results clearly
cat(sprintf("Temperature at 75th percentile: %.1f\n", t_75))
cat(sprintf("Temperature at 99th percentile: %.1f\n", t_99))
cat(sprintf("Relative Risk (99th vs 75th): %.3f (95%% CI: %.3f - %.3f)\n", 
            change_RR, change_low, change_hi))

# 5. Calculate percentage change for the point estimate and 95% CIs
pct_change     <- (change_RR - 1) * 100
pct_change_low <- (change_low - 1) * 100
pct_change_hi  <- (change_hi - 1) * 100

# 6. Print the results formatted as percentages
cat(sprintf("Percentage Change in Mortality (99th vs 75th): %.1f%% (95%% CI: %.1f%% to %.1f%%)\n", 
            pct_change, pct_change_low, pct_change_hi))


###########################################################################


# 1. Calculate the requested percentiles for temperature
t_percs <- quantile(data$tmean, c(0.25, 0.50, 0.75, 0.95), na.rm = TRUE)
p25 <- t_percs[1]
p50 <- t_percs[2]
p75 <- t_percs[3]
p95 <- t_percs[4]

# Define the temperatures for your x-axis tick marks
x_temps <- c(-5, 0, 5, 10, 15, 20, 25, 30)

# 2. Create a custom function to standardise the plots
plot_temp_panel <- function(pred_obj, pollutant_name) {
  
  # Base plot with slightly extended ylim to fit the labels at the bottom
  plot(pred_obj, "overall", ylim = c(0.85, 1.55), 
       xlab = "Daily Mean Temperature (°C)", ylab = "Relative Risk (95% CI)",
       lwd = 2, col = "darkred", xaxt = "n", 
       main = paste("Adjusted for", pollutant_name))
  
  # Add X-axis ticks
  axis(1, at = x_temps, labels = paste0(x_temps, "°C"))
  
  # Add MMT line and label at the top
  abline(v = mmt, lty = 1, col = "darkblue", lwd = 1.5)
  text(x = mmt, y = 1.50, labels = paste0("MMT (", round(mmt, 1), "°C)"), 
       pos = 3, col = "darkblue", cex = 0.85)
  
  # Add the percentile vertical lines (dotted)
  abline(v = c(p25, p50, p75, p95), lty = 3, col = "grey30")
  
  # Add text labels for the percentiles near the bottom of the graph
  # pos = 3 places the text just above the y-coordinate
  text(x = p25, y = 0.85, labels = "P25", cex = 0.8, col = "grey30", pos = 3)
  text(x = p50, y = 0.85, labels = "P50", cex = 0.8, col = "grey30", pos = 3)
  text(x = p75, y = 0.85, labels = "P75", cex = 0.8, col = "grey30", pos = 3)
  text(x = p95, y = 0.85, labels = "P95", cex = 0.8, col = "grey30", pos = 3)
}

# 3. Set up a 2x3 plotting grid (for 5 plots, leaving bottom right empty)
# Adjusting margins (mar) so titles and axes do not overlap
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))

# 4. Generate the 5 plots by calling the function
plot_temp_panel(predmmt, "PM2.5")
plot_temp_panel(predcen10, "PM10")
plot_temp_panel(predcenno2, "NO2")
plot_temp_panel(predcenso2, "SO2")
plot_temp_panel(predceno3, "O3")

# 5. Reset the plotting window back to default
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

