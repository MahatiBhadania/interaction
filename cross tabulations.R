
# Temperature Stratum 

tmean_stratum <- quantile(data$tmean, probs = c(0, 0.05, 0.25, 0.75, 0.90, 0.95, 1), na.rm = TRUE)

# 2. Re-cut the temperature data with the new breakpoints and labels
data$tmean_stratum <- cut(data$tmean, 
                         breaks = t_breaks_updated, 
                         labels = c("<= 5th", ">5th to 25th", ">25th to 75th", 
                                    ">75th to 90th", "> 95th"),
                         include.lowest = TRUE)
# -------------------------------------------------------------------------
# PM2.5 (divided into low and high based on median and standard threshold)
# -------------------------------------------------------------------------

pm25_split <- quantile(data$pm25_mean_ma, probs = 0.95, na.rm = TRUE)

data$pm25_stratum <- cut(data$pm25_mean_ma, 
                         breaks = c(-Inf, pm25_split, Inf), 
                         labels = c("Low (<= 95th)", "High (> 95th)"),
                         right = TRUE)

# here <95P is in similar range as the P50 THAT IS LOW
print(table(Temperature = data$tmean_stratum, PM2.5 = data$pm25_stratum))

# -------------------------------------------------------------------------
# PM10 
# -------------------------------------------------------------------------
pm10_split <- quantile(data$pm10_mean_ma, probs = 0.95, na.rm = TRUE)

data$pm10_stratum <- cut(data$pm10_mean_ma, 
                         breaks = c(-Inf, pm10_split, Inf), 
                         labels = c("Low (<= 95th)", "High (> 95th)"),
                         right = TRUE)

print(table(Temperature = data$tmean_stratum, PM10 = data$pm10_stratum))


# -------------------------------------------------------------------------
# NO2
# -------------------------------------------------------------------------
no2_split <- quantile(data$no2_mean, probs = 0.95, na.rm = TRUE)

data$no2_stratum <- cut(data$no2_mean, 
                        breaks = c(-Inf, no2_split, Inf), 
                        labels = c("Low (<= 95th)", "High (> 95th)"),
                        right = TRUE)

print(table(Temperature = data$tmean_stratum, NO2 = data$no2_stratum))


# -------------------------------------------------------------------------
# SO2
# -------------------------------------------------------------------------
so2_split <- quantile(data$so2_mean, probs = 0.995, na.rm = TRUE)

data$so2_stratum <- cut(data$so2_mean, 
                        breaks = c(-Inf, so2_split, Inf), 
                        labels = c("Low (<= 99.5th)", "High (> 99.5th)"),
                        right = TRUE)

print(table(Temperature = data$tmean_stratum, SO2 = data$so2_stratum))


# -------------------------------------------------------------------------
# O3 
# -------------------------------------------------------------------------
o3_split <- quantile(data$o3_mean, probs = 0.995, na.rm = TRUE)

data$o3_stratum <- cut(data$o3_mean, 
                       breaks = c(-Inf, o3_split, Inf), 
                       labels = c("Low (<= 99.5th)", "High (> 99.5th)"),
                       right = TRUE)

print(table(Temperature = data$tmean_stratum, O3 = data$o3_stratum))

