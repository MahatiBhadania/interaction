
###############################################################################
# Exploratory plots for overall data 
###############################################################################

summary(data)
sapply(data[, c("all", "tmean", "pm10_mean", "no2_mean", "so2_mean", "o3_mean", "pm25_mean")], 
       quantile, probs = 0:20/20, na.rm = TRUE)

sapply(data[, c("tmean", "pm10_mean_ma", "no2_mean_ma", "pm25_mean_ma", "so2_mean_ma", "o3_mean_ma")], 
       quantile, probs = 0:20/20, na.rm = TRUE)

# Adjust margins (bottom, left, top, right) to prevent text overlap
par(mfrow = c(4, 2), mar = c(4, 4, 3, 1))

#ALL-CAUSE MORTALITY PLOT: Clean plot,repeating wave confirms that seasonal confounding present
#mortality remains between 60–100 deaths per day across 2013–2021 period
#two very isolated points sitting at ~175 and ~200 deaths — during 2017 and COVID-19 duration 
plot(data$date,data$all,ylab="All-cause Mortality",xlab="Date",cex=0.6,col=4,
     main="Time series of daily all-cause mortality in Rome (2013-2021)", xaxt = "n")
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")


#TEMPERATURE: Clean seasonal pattern can be seen with some extreme outliner between Jan 2018 to jan 2019.
plot(data$date,data$tmean,ylab="Daily Mean Temperature",xlab="Date",cex=0.6,col=4,
     main="Time series of daily mean temperature in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(20, max(data$tmean, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

#POLLUTION
#PM2.5: Scatter plot showing pm2.5 levels between 10-20 with occassional outliners between 30 to over 50 units. 
#overall patterns shows reduction in highest emission levels in 2021 relative to 2013 
plot(data$date,data$pm25_mean_ma,ylab="Daily Mean PM2.5",xlab="Date",cex=0.6,col=4,
     main="Time series of Moving Average PM2.5 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(20, max(data$pm25_mean_ma, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

#PM10: Plot shows relatively similar patterns across 9 years period with concentration level mainly <50 with some outline values between 10 to 40 units
plot(data$date,data$pm10_mean_ma,ylab="Daily Mean PM10",xlab="Date",cex=0.6,col=4,
     main="Time series of Moving Average PM10 levels in Rome (2013-2021)", xaxt = "n", yaxt = "n")
axis(2, at = seq(20, max(data$pm10_mean_ma, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

#NO2: Plot shows relatively similar patterns across 9 years period with concentration level mainly between 20 to 70 units
plot(data$date,data$no2_mean_ma,ylab="Daily Mean NO2",xlab="Date",cex=0.6,col=4,
     main="Time series of Moving Average NO2 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(20, max(data$no2_mean_ma, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

#O3:Plot shows classic zig-zag pattern with high levels surging warm period and low values during winter period. 
plot(data$date,data$o3_mean_ma,ylab="Daily Mean O3",xlab="Date",cex=0.6,col=4,
     main="Time series of Moving Average O3 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(0, max(data$o3_mean_ma, na.rm = TRUE), by = 10))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

#SO2: Extreme levels during jan 2015-2016 mainly ranging below 2 units. Some values showed negative trends as well which cmay indicate measurement error
plot(data$date,data$so2_mean_ma,ylab="Daily Mean SO2",xlab="Date",cex=0.6,col=4,
     main="Time series of Moving Average SO2 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(0, max(data$so2_mean_ma, na.rm = TRUE), by = 10))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")


# Reset the plotting parameters back to a single plot per window
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

# Set the plotting area to a 4x2 grid (4 rows, 2 columns)
# Adjust margins (bottom, left, top, right) to prevent text overlap
par(mfrow = c(4, 2), mar = c(4, 4, 3, 1))

# 1. ALL-CAUSE MORTALITY PLOT: Clean plot, repeating wave confirms that seasonal confounding present
# mortality remains between 60–100 deaths per day across 2013–2021 period
# two very isolated points sitting at ~175 and ~200 deaths — during 2017 and COVID-19 duration 
plot(data$date, data$all, ylab="All-cause Mortality", xlab="Date", cex=0.6, col=4,
     main="Daily all-cause mortality in Rome (2013-2021)", xaxt = "n")
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# 2. TEMPERATURE: Clean seasonal pattern can be seen with some extreme outliner between Jan 2018 to jan 2019.
plot(data$date, data$tmean, ylab="Daily Mean Temp", xlab="Date", cex=0.6, col=4,
     main="Daily mean temperature in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(20, max(data$tmean, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# 3. POLLUTION (PM2.5): Scatter plot showing pm2.5 levels between 10-20 with occassional outliners between 30 to over 50 units. 
# overall patterns shows reduction in highest emission levels in 2021 relative to 2013 
plot(data$date, data$pm25_mean_ma, ylab="Daily Mean PM2.5", xlab="Date", cex=0.6, col=4,
     main="Moving Average PM2.5 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(20, max(data$pm25_mean_ma, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# 4. PM10: Plot shows relatively similar patterns across 9 years period with concentration level mainly <50 with some outline values between 10 to 40 units
plot(data$date, data$pm10_mean_ma, ylab="Daily Mean PM10", xlab="Date", cex=0.6, col=4,
     main="Moving Average PM10 levels in Rome (2013-2021)", xaxt = "n", yaxt = "n")
axis(2, at = seq(20, max(data$pm10_mean_ma, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# 5. NO2: Plot shows relatively similar patterns across 9 years period with concentration level mainly between 20 to 70 units
plot(data$date, data$no2_mean_ma, ylab="Daily Mean NO2", xlab="Date", cex=0.6, col=4,
     main="Moving Average NO2 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(20, max(data$no2_mean_ma, na.rm = TRUE), by = 20))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# 6. O3:Plot shows classic zig-zag pattern with high levels surging warm period and low values during winter period. 
plot(data$date, data$o3_mean_ma, ylab="Daily Mean O3", xlab="Date", cex=0.6, col=4,
     main="Moving Average O3 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(0, max(data$o3_mean_ma, na.rm = TRUE), by = 10))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# 7. SO2: Extreme levels during jan 2015-2016 mainly ranging below 2 units. Some values showed negative trends as well which cmay indicate measurement error
plot(data$date, data$so2_mean_ma, ylab="Daily Mean SO2", xlab="Date", cex=0.6, col=4,
     main="Moving Average SO2 levels in Rome (2013-2021)", xaxt = "n")
axis(2, at = seq(0, max(data$so2_mean_ma, na.rm = TRUE), by = 10))
axis.Date(1, at = seq(min(data$date), max(data$date), by = "year"),
          format = "%b %Y")

# Reset the plotting parameters back to a single plot per window
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

