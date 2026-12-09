read.csv(Data_Estimation.csv)
read.csv("Data_Estimation.csv")
data<-read.csv("Data_Estimation.csv")
data


library(ggplot2)

##Part 3: Diagnosis and Assessment
##Describe Before You Test

##How many observations= 203479
nrow(df)

##Observations with missing values: year=3037; stateid=0; precipitation(IV)= 3,037; GDD(IV)=3037; KDD(IV)=3037; grain yield(DV)=63936
colSums(is.na(data))

##histogram of the first independent variable (KDD)
hist
hist(x=data$kdd, xlab= "Killing Degree Days (KDD)", col= "skyblue", main = "Frequency of Values of KDD" )

##histogram of the second independent variable (GDD)
hist(x=data$gdd, xlab= "Growing Degree Days (GDD)", col= "skyblue", main = "Frequency of Values of GDD" )

##histogram of the third independent variable (Precipitation)
hist(x=data$prec, xlab= "Precipitation", col= "skyblue", main = "Frequency of Values of Precipitation" )

##histogram of the dependent variable (Corn Yield)
hist(x=data$vAllGrainYield, xlab= "Corn Yield", col= "pink", main = "Frequency of Values of Corn Yield")

##Scatterplot
##Organizing the data csv into the y value we are looking to explain (Grain Yield) and the three independent variables that explain it (precipitation, kdd, and gdd)
df<- data.frame(
  y = data$vAllGrainYield,
  x1 = data$prec,
  x2 = data$kdd,
  x3 = data$gdd
)
  
##reshaping the independent variables into "long format" which allows the x values to all be graphed in the scatter plot together.
df_long <- df %>%
  pivot_longer(
    cols = c(x1, x2, x3),
    names_to = "x_variable",
    values_to = "x_value"
  )

##creating the scatter plot
ggplot(df_long, aes(x=x_value, y=y, color = x_variable, shape = x_variable))+
  geom_point(size = 0.01)+
  labs(
    title = "KDD, GDD, and Precipitation (IVs) graphed alongside Grain Yield (DV)",
    x = "Independent Variables",
    y = "Grain Yield (DV)",
    color = "Variable",
    shape = "Variable"
  )

##Run the standard checks, then two diagnostics
##Fitting the model

model <- lm(data$vAllGrainYield ~ data$prec + data$kdd + data$gdd, data.frame(data))
print(model)

##The Four Plots

par(mfrow = c(2,2)); plot(model)

##Plotting residuals against key IV-decided to do it with each individual IV

##first fitting the model with just precipitation

model <- lm(data$vAllGrainYield ~ data$prec, data.frame(data), na.action = na.exclude)
print(model)

plot(data$prec, resid(model),
     xlab = "Precipitation",
     ylab = "Residuals",
     main = "Plotting residuals against precipitation")


##plotting residuals against kdd
model <- lm(data$vAllGrainYield ~ data$kdd, data.frame(data), na.action = na.exclude)
print(model)
plot(data$kdd, resid(model),
     xlab = "KDD",
     ylab = "Residuals",
     main = "Plotting residuals against KDD")

##plotting residuals against gdd
model <- lm(data$vAllGrainYield ~ data$gdd, data.frame(data), na.action = na.exclude)
print(model)
plot(data$gdd, resid(model),
     xlab = "GDD",
     ylab = "Residuals",
     main = "Plotting residuals against KDD")

##Two diagnostics

##fixing Q-Q, transforming the Y by using a sqrt transformation 
##first, re-fitting the model
model <- lm(data$vAllGrainYield ~ data$prec + data$kdd + data$gdd, data.frame(data))
print(model)

model_sqrt <- lm(sqrt(data$vAllGrainYield) ~ data$prec + data$kdd + data$gdd, data.frame(data))
plot(model_sqrt, which = 2)

##fixing Scale-Location, robust SEs
library(sandwich)
library(lmtest)

##robust SE
robust<- coeftest(model, vcov = vcovHC(model, type = "HC3"))
print(robust)


##classic SE
classic<- coeftest(model)
print(classic)

##Ratios between Classic and Robust
#intercept
robust[5]/classic[5]

#precipitation
robust[6]/classic[6]

#kdd
robust[7]/classic[7]

#gdd
robust[8]/classic[8]
















