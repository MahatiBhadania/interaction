
#####################################################################################
# Interaction or Synergistic effects of temperature-pollution on all-cause mortality
# Analysed on full temperature range and not on P75 to P99
# unidirectional only 
######################################################################################

#======================================================================================================================================================== 
# Identifying the threshold from EEA-WHO guidelines
# Pollutant	Low	Medium	High # Percentile in dataset
# PM2.5 =	0 – 15 μg/m³,	16 – 50 μg/m³,	> 50 μg/m³: Percentiles in dataset -> 65, 95, 100
# PM10	0 = 45 μg/m³,	46 – 120 μg/m³, 	> 120 μg/m³: Percentiles in dataset -> 75, 90, 100, but no high PM10 levels in dataset so using std. cutoffs
# NO2	= 0 – 25 μg/m³,	26 – 60 μg/m³,	> 60 μg/m³: Percentiles in dataset ->	25, 80, 99
# O3	= 0 – 100 μg/m³,	101 – 120 μg/m³,	> 120 μg/m³: Percentiles in dataset -> whole dataset is low o3 levels, so set std: 25, 75, 99
# SO2	= 0 – 40 μg/m³,	41 – 125 μg/m³,	> 125 μg/m³, 	Percentiles in dataset -> whole dataset is low SO2 levels, so set std: 25, 75, 99
#======================================================================================================================================================== 

# setting increasing percentile for temperature range
#percentltemp <- quantile(data$tmean,c(75,90:100)/100,na.rm=T)
percentltemp <- seq(-3, 31, by = 0.1)


# setting the reference temperature at 75th percentile for plotting
ref_temp <- mmt
print(ref_temp)


