
################################################################################
#  Moving average method using Nenon D, Fuller G, Masselot P, Gasparrini, A.
#  Pollutants-Mortality for full data-set using simple moving average method
################################################################################


#________________________________
# PM2.5
#________________________________

# fully fitted model 
mmovavpm25 <- glm(all ~ pm25_mean_ma + tmean + spl + dow, data=data, family=quasipoisson)


# Extract RR and 95% CI for 10ug/m3 unit increase in PM2.5
est <- ci.exp(mmovavpm25, subset="pm25_mean_ma", ctr.mat=matrix(unitinc))
colnames(est) <- c("est", "lower", "upper")
print(est)


# estimates into % change
percchange <- (est - 1)*100
print(percchange)

# Checking model's QAIC score
print(QAIC(mmovavpm25))

#plot
plot(x = 1, y = est[1], type = "p", pch = 19, col = 1, ylim = c(0.95, 1.10), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - PM2.5 Mortality Association in Rome between (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 PM2.5 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = est[2], x1 = 1, y1 = est[3], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

# interpretation: in RR = 1.009 (1.003, 1.012)
p75 <- quantile(data$pm25_mean_ma, 0.75, na.rm = TRUE)
p99 <- quantile(data$pm25_mean_ma, 0.99, na.rm = TRUE)
contrast <- p99 - p75
est <- ci.exp(
  mmovavpm25,
  subset = "pm25_mean_ma",
  ctr.mat = matrix(contrast)
)

colnames(est) <- c("est", "lower", "upper")
est

percchange <- (est - 1) * 100
percchange
#___________________________________________________________
# PM10
#____________________________________________________________

# fully fitted model
mmovavpm10 <- glm(all ~ pm10_mean_ma + spl + tmean + dow, data=data, family=quasipoisson)

# Extract RR and 95% CI for 10ug/m3 unit increase in PM10
estpm10 <- ci.exp(mmovavpm10, subset="pm10_mean_ma", ctr.mat=matrix(unitinc))
colnames(estpm10) <- c("est", "lower", "upper")
print(estpm10)


# estimates into % change
percchange <- (estpm10 - 1)*100
print(percchange)

# Checking model's QAIC score
print(QAIC(mmovavpm10))

#plot
plot(x = 1, y = estpm10[1], type = "p", pch = 19, col = 1, ylim = c(0.95, 1.10), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - PM10 Mortality Association Rome (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 PM10 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = estpm10[2], x1 = 1, y1 = estpm10[3], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

# interpretation: in RR = 1.007 (1.002, 1.011)

#___________________________________________________________
# NO2
#____________________________________________________________
# fully fitted model
mmovavno2 <- glm(all ~ no2_mean_ma + spl + tmean + dow, data=data, family=quasipoisson)

# Extract RR and 95% CI for 10ug/m3 unit increase in PM10
estno2 <- ci.exp(mmovavno2, subset="no2_mean_ma", ctr.mat=matrix(unitinc))
colnames(estno2) <- c("est", "lower", "upper")
print(estno2)


# estimates into % change
percchange <- (estno2 - 1)*100
print(percchange)

# Checking model's QAIC score
print(QAIC(mmovavno2))

#plot
plot(x = 1, y = estno2[1], type = "p", pch = 19, col = 1, ylim = c(0.95, 1.10), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - NO2 Mortality Association Rome (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 NO2 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = estno2[2], x1 = 1, y1 = estno2[3], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

# interpretation: in RR = 1.007 (1.002, 1.012)

#___________________________________________________________
# SO2
#____________________________________________________________
# fully fitted model
mmovavso2 <- glm(all ~ so2_mean_ma + spl + tmean + dow, data=data, family=quasipoisson)

# Extract RR and 95% CI for 10ug/m3 unit increase in PM10
estso2 <- ci.exp(mmovavso2, subset="so2_mean_ma", ctr.mat=matrix(unitinc))
colnames(estso2) <- c("est", "lower", "upper")
print(estso2)


# estimates into % change
percchange <- (estso2 - 1)*100
print(percchange)

# Checking model's QAIC score
print(QAIC(mmovavso2))

#plot
plot(x = 1, y = estso2[1], type = "p", pch = 19, col = 1, ylim = c(0.90, 2.00), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - SO2 Mortality Association Rome (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 SO2 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = estso2[2], x1 = 1, y1 = estso2[3], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")


# interpretation: in RR = 1.179 (1.053, 1.320)

#___________________________________________________________
# O3
#____________________________________________________________
# fully fitted model
mmovavo3 <- glm(all ~ o3_mean_ma + spl + tmean + dow, data=data, family=quasipoisson)

# Extract RR and 95% CI for 10ug/m3 unit increase in PM10
esto3 <- ci.exp(mmovavo3, subset="o3_mean_ma", ctr.mat=matrix(unitinc))
colnames(esto3) <- c("est", "lower", "upper")
print(esto3)


# estimates into % change
percchange <- (esto3 - 1)*100
print(percchange)

# Checking model's QAIC score
print(QAIC(mmovavo3))

#plot
plot(x = 1, y = esto3[1], type = "p", pch = 19, col = 1, ylim = c(0.98, 1.03), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - O3 Mortality Association Rome (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 O3 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = esto3[2], x1 = 1, y1 = esto3[3], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")


# interpretation: in RR = 1.002 (0.996, 1.006)

################################################################################
# OPTION TWO:USING NON-LINEAR TEMPERATURES FUNCTION
# DOUTB: Currently, model uses original mean and not the moving averages of pollutants
# so should I use moving average or mean (remember to ask)
# My take: Observation shows that tmean crossbasis is seemed to dominate the results and produces very different
# results compared to tmean. Also, I also wondering whether pollution cross-basis for it with fun(lin)
# along with temp crossbasis rather than ns, will that generate more robust picture?
# a bit of a confusion here is that how do we understand what to use, is it a judgement call or is it based on the data/literature?
################################################################################

#---------------------------------------------------------------------------------
# PM2.5
#---------------------------------------------------------------------------------
# fully fitted model

mmovavpm25_n <- glm(all ~ pm25_mean_ma + spl + cbtemp + dow, data = data, family = quasipoisson)
summary(mmovavpm25_n)

# extracting estimates
est <- ci.exp(mmovavpm25_n, subset = "pm25_mean_ma", ctr.mat = matrix(unitinc))
colnames(est) <- c("est", "lower", "upper")
print(est)

# estimates into % change
percchange <- (est - 1)*100
print(percchange)

# interpretation: in RR = 0.999 (0.993, 1.006)
#plot
plot(x = 1, y = est[1], type = "p", pch = 19, col = 1, ylim = c(0.95, 1.10), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - PM2.5 Mortality Association in Rome between (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 PM2.5 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = est[2], x1 = 1, y1 = est[3], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

#---------------------------------------------------------------------------------
# PM10
#---------------------------------------------------------------------------------
# fully fitted model
mmovavpm10_n <- glm(all ~ pm10_mean_ma + spl + cbtemp + dow, data=data, family=quasipoisson)
summary(mmovavpm10_n)

estpm10 <- ci.exp(mmovavpm10_n, subset="pm10_mean_ma", ctr.mat=matrix(unitinc))
colnames(estpm10) <- c("est", "lower", "upper")
print(estpm10)

# estimates into % change
percchange <- (estpm10 - 1)*100
print(percchange)

# interpretation: in RR = 1.002 (0.997, 1.006)
# plot using explicit matrix indexing for safety
plot(x = 1, y = est[, "est"], type = "p", pch = 19, col = 1, 
     ylim = c(0.95, 1.10), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - PM2.5 Mortality Association in Rome (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 PM2.5 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = est[, "lower"], x1 = 1, y1 = est[, "upper"], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

#---------------------------------------------------------------------------------
# NO2
#---------------------------------------------------------------------------------
# fully fitted model
mmovavno2_n <- glm(all ~ no2_mean_ma + spl + cbtemp + dow, data=data, family=quasipoisson)
summary(mmovavno2_n)

estno2 <- ci.exp(mmovavno2_n, subset="no2_mean_ma", ctr.mat=matrix(unitinc))
colnames(estno2) <- c("estno2", "lower", "upper")
print(estno2)

# estimates into % change
percchange <- (estno2 - 1)*100
print(percchange)

# interpretation: in RR = 0.997 (0.993, 1.002)
#plot
plot(x = 1, y = estno2[, "estno2"], type = "p", pch = 19, col = "darkgreen", 
     ylim = c(0.95, 1.10), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - NO2 Mortality Association in Rome (2013-2021)", 
     ylab = "RR and 95%CI per 10ug/m3 NO2 increase", xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = estno2[, "lower"], x1 = 1, y1 = estno2[, "upper"], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

#---------------------------------------------------------------------------------
# SO2
#---------------------------------------------------------------------------------
# fully fitted model
mmovavso2_n <- glm(all ~ so2_mean_ma + spl + cbtemp + dow, data=data,family=quasipoisson)
summary(mmovavso2_n)

estso2 <- ci.exp(mmovavso2_n, subset="so2_mean_ma", ctr.mat=matrix(unitinc))
colnames(estso2) <- c("estso2", "lower", "upper")
print(estso2)

# estimates into % change
percchange <- (estso2 - 1)*100
print(percchange)

# interpretation: in RR = 1.05 (0.960, 1.156)
y_min <- min(0.95, estso2[, "lower"] - 0.05)
y_max <- max(1.10, estso2[, "upper"] + 0.05)

#plot
plot(x = 1, y = estso2[, "estso2"], type = "p", pch = 19, col = "darkorange", 
     ylim = c(y_min, y_max), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - SO2 Mortality Association in Rome (2013-2021)", 
     ylab = paste0("RR and 95%CI per ", unitinc, "ug/m3 SO2 increase"), xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = estso2[, "lower"], x1 = 1, y1 = estso2[, "upper"], 
       angle = 90, code = 3, length = 0.1, lwd = 1.5)
axis(1, at = 1, labels = "Lag 0-1 Average")

#---------------------------------------------------------------------------------
#O3
#---------------------------------------------------------------------------------

#using CB in Moving averga PM2.5 model
mmovavo3_n <- glm(all ~ o3_mean_ma + spl + cbtemp + dow, data=data, family=quasipoisson)
summary(mmovavo3_n)

esto3 <- ci.exp(mmovavo3_n, subset="o3_mean_ma", ctr.mat=matrix(unitinc))
colnames(esto3) <- c("esto3", "lower", "upper")
print(esto3)

# estimates into % change
percchange <- (esto3 - 1)*100
print(percchange)

# interpretation: in RR = 1.002 (0.998, 1.006)
plot(x = 1, y = esto3[, "esto3"], type = "p", pch = 19, col = "purple", 
     ylim = c(y_min, y_max), xlim = c(0.5, 1.5), 
     main = "Moving Average Model - O3 Mortality Association in Rome (2013-2021)", 
     ylab = paste0("RR and 95%CI per ", unitinc, "ug/m3 O3 increase"), xlab = "", xaxt = "n")
abline(h = 1, lty = 2, col = "grey50")
arrows(x0 = 1, y0 = esto3[, "lower"], x1 = 1, y1 = esto3[, "upper"], 
       angle = 90, code = 3, length = 0.1, lwd = 1.9)
axis(1, at = 1, labels = "Lag 0-1 Average")
#---------------------------------------------------------------------------------
#---------------------------------------------------------------------------------
# OVERALL INTERPRETATION
# Using moving average and tmean as confounder= With respect to pollutants: PM2.5, PM10, NO2, SO2 
# there was some evidence that mortality risk is associated with these pollutants
# Using direct mean pollutant values and non-linear temp cross-basis as confounder= showed none
# of the pollutant seemed to be associated with mortality when non-linear temps is controlled
# suggesting temperature drives mortality risk rather than pollutants, which seemed limiting
#---------------------------------------------------------------------------------
#---------------------------------------------------------------------------------

plot_er_curve_shaded <- function(model, var_name, title, color, dataset) {
  
  # Define a sequence of values from 0 to the maximum pollutant concentration
  max_val <- max(dataset[[var_name]], na.rm = TRUE)
  x_seq <- seq(0, max_val, length.out = 100)
  
  # Extract the model coefficient (beta) and standard error
  beta <- coef(model)[var_name]
  se <- summary(model)$coefficients[var_name, "Std. Error"]
  
  # Calculate continuous Relative Risk (RR) and 95% Confidence Intervals
  rr <- exp(beta * x_seq)
  rr_lower <- exp((beta - 1.96 * se) * x_seq)
  rr_upper <- exp((beta + 1.96 * se) * x_seq)
  
  # Set dynamic y-axis limits
  y_min <- min(0.98, rr_lower)
  y_max <- max(1.02, rr_upper)
  
  # Create an empty plot first to set up the axes and labels correctly
  plot(x_seq, rr, type = "n", 
       ylim = c(y_min, y_max),
       xlab = paste(title, "Concentration (ug/m3)"), 
       ylab = "Relative Risk (RR) at 95% C.I.",
       main = paste(title, "Exposure-Response"))
  
  # Add the shaded confidence interval using polygon()
  # adjustcolor() makes the fill semi-transparent (alpha.f = 0.2)
  polygon(c(x_seq, rev(x_seq)), c(rr_lower, rev(rr_upper)), 
          col = adjustcolor(color, alpha.f = 0.2), border = NA)
  
  # Add the main RR curve on top of the shaded area
  lines(x_seq, rr, col = color, lwd = 2)
  
  # Add a "No Effect" reference line at RR = 1
  abline(h = 1, lty = 2, col = "grey50")
}

# 3. Set up a 2x3 plotting grid (for 5 plots)
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))

# 4. Run the function for all five fitted models
plot_er_curve_shaded(mmovavpm25_n, "pm25_mean_ma", "PM2.5", "blue", data)
plot_er_curve_shaded(mmovavpm10_n, "pm10_mean_ma", "PM10", "red", data)
plot_er_curve_shaded(mmovavno2_n, "no2_mean_ma", "NO2", "darkgreen", data)
plot_er_curve_shaded(mmovavso2_n, "so2_mean_ma", "SO2", "darkorange", data)
plot_er_curve_shaded(mmovavo3_n, "o3_mean_ma", "O3", "purple", data)

# 5. Reset your plotting window back to a single plot layout
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)



