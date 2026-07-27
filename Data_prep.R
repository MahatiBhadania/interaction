
################################################################################
################################################################################
# MSc Thesis — LSHTM 2025-2026
# Seasonal time-series analysis using DLNM framework
# 1. Time series in epidemiological studies: Bhaskaran K, Gasparrini A
# 2. Gasparrini's Github Profile

################################################################################
################################################################################



# =============================================================================
#STAGE 0: Data preparation
# =============================================================================

# Packages

library(readr)
library(mgcv)
library(tsModel)
library(dplyr)
library(lubridate)
library(splines)
library(dlnm)
library(tsModel)
library(Epi)

data <- read.csv("~/Desktop/LSHTM_2025-2026/Thesis project/Data_Analysis_Result/Full_dataset_Analysis/rome_mortality_env_2013_2021.csv")
View(data)
head(data)


# Data preparation for preliminary analysis

data$date <- as.Date(data$date)
data$year  <- as.numeric(format(data$date, "%Y"))
data$month <- as.numeric(format(data$date, "%m"))
data$dow <- as.numeric(format(data$date, "%u"))
data$date_label <- format(data$date, "%b %d %Y")

# Create moving averages for all pollutants
data$pm25_mean_ma <- runMean(data$pm25_mean, 0:1)
data$pm10_mean_ma <- runMean(data$pm10_mean, 0:1)
data$no2_mean_ma <- runMean(data$no2_mean, 0:1)
data$o3_mean_ma <- runMean(data$o3_mean, 0:1)
data$so2_mean_ma <- runMean(data$so2_mean, 0:1)

# summarizing the moving averages of pollutants
summary(data$pm25_mean_ma)
summary(data$pm10_mean_ma)
summary(data$no2_mean_ma)
summary(data$so2_mean_ma)
summary(data$o3_mean_ma)


#seems some values of SO2 are negative so inspecting SO2 is important
sum(data$so2_mean < 0, na.rm = TRUE)   #show 32 negative or less than 0 values so must be converted into NA
data[data$so2_mean < 0, c("date", "so2_mean")]  
data$so2_mean[data$so2_mean < 0] <- NA
sum(is.na(data$so2_mean))  # verification shows 33 because previously 1 NA value existed and now 32 additional became NA due to negative values

# SET OPTION na.action TO na.exclude for SO2 NA
options(na.action=na.exclude)
sum(data$so2_mean < 0, na.rm = TRUE) # shows 0

# again creating SO2 moving average
data$so2_mean_ma <- runMean(data$so2_mean, 0:1)
summary(data$so2_mean_ma) # new value for moving average is non-negative

# SET OPTION na.action TO na.exclude
options(na.action=na.exclude)

#================================================================================================
# PREPARING DATA FOR TS 
#================================================================================================

#Defining controlling seasonality and long term basis variables for TS, df=4 each year (9*4=36)
spl <- ns(data$date, df=63) # 7 per year so for 9 years it will be 7*9 = 63

# Define the unit increase for different pollutants to calculate effect estimates
unitinc <- 10

# Defining lagged exposure for full data-set temperature ranges
lagtmean <- 21 
arglagtmean <- list(fun="ns", df=4)

#defining knots for full data-set
ktemp <- quantile(data$tmean, c(50, 75, 95) / 100, na.rm = TRUE)
argvartmean <- list(fun="ns", knots=ktemp)

# Defining cross basis that can be used for Temp-Mortality Association
cbtemp <- crossbasis(data$tmean, lag = lagtmean, argvar = argvartmean, 
                          arglag = arglagtmean)

# QAIC function
QAIC <- function(model) {
  phi <- summary(model)$dispersion
  loglik <- sum(dpois(model$y, model$fitted.values, log=TRUE))
  k <- length(coef(model))
  return(-2*loglik + 2*summary(model)$df[3]*phi)
}

