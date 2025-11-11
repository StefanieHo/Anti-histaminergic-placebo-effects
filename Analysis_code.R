#Packages
library("tidyverse")
library("DescTools")
library('nlme')
library('tidyr')

#Import data
filename.long <- #your_path_and_file_name_goes_here#
data <- read.csv(filename.long)
data$Group <- as.factor(data$Group) #in case group is not imported as a factor

filename.wide <- #your_path_and_file_name_goes_here#
data.wide <- read.csv(filename.wide)
data.wide$Group <- as.factor(data.wide$Group) #in case group is not imported as a factor

#############################################################################################################
##Functions##################################################################################################

#Function to extract only those measurements needed for the individual analyses
get.data <- function(dataset,timepoints){ # dataset = final data, timepoints = timepoints to extract
  if(length(timepoints)==2){
    data.out <- dataset[dataset$Timepoint==timepoints[1] | dataset$Timepoint==timepoints[2],]
    data.out[data.out$Timepoint==timepoints[1],]$Timepoint <- 0
    data.out[data.out$Timepoint==timepoints[2],]$Timepoint <- 1    }
  else{
    data.out <- dataset[dataset$Timepoint==timepoints[1] | dataset$Timepoint==timepoints[2]|dataset$Timepoint==timepoints[3],]
    data.out[data.out$Timepoint==timepoints[1],]$Timepoint <- 0
    data.out[data.out$Timepoint==timepoints[2],]$Timepoint <- 1
    data.out[data.out$Timepoint==timepoints[3],]$Timepoint <- 2}
  data.out$Timepoint <- as.factor(data.out$Timepoint)
  
  #check if subject is complete, otherwise delete, or the analysis function will produce an error
  for(pat in unique(data.out$Pseudonym)){
    if(nrow(data.out[data.out$Pseudonym == pat,])!=length(timepoints)){
      data.out <- subset(data.out[data.out$Pseudonym != pat,])
    }
  }
  return(data.out)
}


#Function to create qqplots to check assumptions
qqplots <- function(lm.model){
  layout(matrix(1:2, ncol = 2))
  qint <- ranef(lm.model)[,1] #this gives us the individual intercepts (i.e. our random intercepts)
  qres <- residuals(lm.model)
  plt <- qqnorm(qint,main='Random Intercepts') #this gives us the qqplot 
  plt <- qqline(qint) #this adds a line indicating normality
  plt <- qqnorm(qres,main='Residuals')
  plt <- qqline(qres)
  return(plt)
}


##############################################
#Sample description########################

#N
length(unique(data[data$Group == 1,'Pseudonym'])) #CS group
length(unique(data[data$Group == 2,'Pseudonym'])) #Water group
length(unique(data[data$Group == 3,'Pseudonym'])) #OLP group
length(unique(data$Pseudonym)) #Full sample

#Age
tapply(data$Age,list(data$Group),mean) #Age mean by group
tapply(data$Age,list(data$Group),sd)
mean(data$Age) #Age for whole sample
sd(data$Age)
anova.age <- aov(Age ~ Group, data = data[data$Visit==1,]) #Do the groups differ significantly?
summary(anova.age)

#Gender
table(data[data$Visit==1,]$Gender,data[data$Visit==1,]$Group)
table(data[data$Visit==1,]$Gender)
chisq.test(data[data$Visit==1,]$Gender,data[data$Visit==1,]$Group)

#Students
table(data[data$Visit==1,]$Student,data[data$Visit==1,]$Group)
table(data[data$Visit==1,]$Student)
chisq.test(data[data$Visit==1,]$Student,data[data$Visit==1,]$Group)

#Allergy
table(data[data$Visit==1,]$Allergy,data[data$Visit==1,]$Group)
table(data[data$Visit==1,]$Allergy)
chisq.test(data[data$Visit==1,]$Allergy,data[data$Visit==1,]$Group)

#Diepgen Score
tapply(data$DiepgenScore,list(data$Group),mean)
tapply(data$DiepgenScore,list(data$Group),sd)
mean(data$DiepgenScore)
sd(data$DiepgenScore)
anova.diepgen <- aov(DiepgenScore ~ Group, data = data[data$Visit==1,])
summary(anova.diepgen)

#Bsl Itch
tapply(data[data$Visit==1,]$Itch_AUC,list(data[data$Visit==1,]$Group),mean)
tapply(data[data$Visit==1,]$Itch_AUC,list(data[data$Visit==1,]$Group),sd)
mean(data[data$Visit==1,]$Itch_AUC)
sd(data[data$Visit==1,]$Itch_AUC)
anova.itch <- aov(Itch_AUC ~ Group, data = data[data$Visit==1,])
summary(anova.itch)

#Bsl Wheal
tapply(data[data$Visit==1,]$Wheal_mean,list(data[data$Visit==1,]$Group),mean)
tapply(data[data$Visit==1,]$Wheal_mean,list(data[data$Visit==1,]$Group),sd)
mean(data[data$Visit==1,]$Wheal_mean)
sd(data[data$Visit==1,]$Wheal_mean)
anova.wheal <- aov(Wheal_mean ~ Group, data = data[data$Visit==1,])
summary(anova.wheal)

#Expectation ratings
tapply(data.wide$Expectation, list(data.wide$Group),mean,na.rm=TRUE)
tapply(data.wide$Expectation, list(data.wide$Group),sd,na.rm=TRUE)


##############################################
#Analyses#############################

##############################################
#Analysis A - Week one group comparison ######
##############################################

#Linear mixed model - Random intercepts model

#Part A1: DV = Itch
##############################################

#1) getting our data
data.a1 <- get.data(data[data$Filter_no_itch==0,],c(1,2))

#what's our n?
length(unique(data.a1$Pseudonym))


#2) Formulate contrasts
# IV1: Timepoint, has only two levels - i.e. no contrast-setting needed; IV2: Group, Group 1 serves as baseline
g1v2 <- c(0,1,0)
g1v3 <- c(0,0,1)
contrasts(data.a1$Group)<-cbind(g1v2,g1v3) #set the contrasts for the groupvar
contrasts(data.a1$Group) #display contrast to check


#3) Fit the model
a1.model <- lme(Itch_AUC ~ Group*Timepoint, data=data.a1, random = ~1|Pseudonym,
                correlation = corAR1()) #default method = REML
summary(a1.model)
intervals(a1.model)

#Effect size - likelihood ratio
nullmodel <- lme(Itch_AUC ~ 1, data=data.a1, random = ~1|Pseudonym,
                 correlation = corAR1())
var1model <- lme(Itch_AUC ~ Timepoint, data=data.a1, random = ~1|Pseudonym,
                 correlation = corAR1())
var2model <- lme(Itch_AUC ~ Group+Timepoint, data=data.a1, random = ~1|Pseudonym,
                 correlation = corAR1())
fullmodel <- lme(Itch_AUC ~ Group*Timepoint, data=data.a1, random = ~1|Pseudonym,
                 correlation = corAR1())
anova(nullmodel,var1model,var2model,fullmodel)

#4) Get descriptives
tapply(data.a1$Itch_AUC,list(data.a1$Group,data.a1$Timepoint),mean)
tapply(data.a1$Itch_AUC,list(data.a1$Group,data.a1$Timepoint),sd)

#5) Testing assumptions
#plot the residuals
plot(a1.model, which=1) 

#Q-Q Plots of the random components and residuals to check normality
qqplots(a1.model)



##############################################
#Part A2: DV = Wheal
##############################################

#1) getting our data
data.a2 <- get.data(data[data$Filter_no_wheal==0,],c(1,2))

#what's our n?
length(unique(data.a2$Pseudonym))


#2) Formulate contrasts
# IV1: Timepoint, has only two levels - i.e. no contrast-setting needed; IV2: Group, Group 1 serves as baseline
g1v2 <- c(0,1,0)
g1v3 <- c(0,0,1)
contrasts(data.a2$Group)<-cbind(g1v2,g1v3) #set the contrasts for the groupvar
contrasts(data.a2$Group) #display contrast to check

#3) Fit the model
a2.model <- lme(Wheal_mean ~ Group*Timepoint, data=data.a2, random = ~1|Pseudonym,
                correlation = corAR1(), na.action=na.omit) #default method = REML
summary(a2.model)
intervals(a2.model)#Konfidenzintervalle

#Effect size - likelihood ratio
nullmodel <- lme(Wheal_mean ~ 1, data=data.a2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
var1model <- lme(Wheal_mean ~ Timepoint, data=data.a2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
var2model <- lme(Wheal_mean ~ Group+Timepoint, data=data.a2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
fullmodel <- lme(Wheal_mean ~ Group*Timepoint, data=data.a2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
anova(nullmodel,var1model,var2model,fullmodel)

#4) Get descriptives
tapply(data.a2$Wheal_mean,list(data.a2$Group,data.a2$Timepoint),mean)
tapply(data.a2$Wheal_mean,list(data.a2$Group,data.a2$Timepoint),sd)

#5) Testing assumptions
#plot the residuals
plot(a2.model, which=1) 

#Q-Q Plots of the random components and residuals to check normality
qqplots(a2.model)



################################
#Part A3: Post-hoc t-tests group 3
################################

#DV = itch
t.test(Itch_AUC ~ Visit, data.a1[data.a1$Group==3,],paired = TRUE, conf.level = 0.95)
length(unique(data.a1[data.a1$Group==3,]$Pseudonym))

#DV = wheal
t.test(Wheal_mean ~ Visit, data.a2[data.a2$Group==3,],paired = TRUE, conf.level = 0.95)
length(unique(data.a2[data.a2$Group==3,]$Pseudonym))


########################################
#Analysis B - Test Wash-Out#####
################################
#Linear mixed model - Random intercepts model

#Part B1: DV = Itch
###############################

#1) getting our data
data.b1 <- get.data(data[data$Filter_no_itch==0,],c(1,3))

#what's our n?
length(unique(data.b1$Pseudonym))


#2) Formulate contrasts
# IV1: Timepoint, has only two levels - i.e. no contrast-setting needed; IV2: Group, Group 1 serves as baseline
g1v2 <- c(0,1,0)
g1v3 <- c(0,0,1)
contrasts(data.b1$Group)<-cbind(g1v2,g1v3) #set the contrasts for the groupvar
contrasts(data.b1$Group) #display contrast to check


#3) Fit the model
b1.model <- lme(Itch_AUC ~ Group*Timepoint, data=data.b1, random = ~1|Pseudonym,
                correlation = corAR1()) #default method = REML
summary(b1.model)
intervals(b1.model)#Confidence intervals
anova(b1.model)

#Effect size - likelihood ratio
nullmodel <- lme(Itch_AUC ~ 1, data=data.b1, random = ~1|Pseudonym,
                 correlation = corAR1())
var1model <- lme(Itch_AUC ~ Timepoint, data=data.b1, random = ~1|Pseudonym,
                 correlation = corAR1())
var2model <- lme(Itch_AUC ~ Group+Timepoint, data=data.b1, random = ~1|Pseudonym,
                 correlation = corAR1())
fullmodel <- lme(Itch_AUC ~ Group*Timepoint, data=data.b1, random = ~1|Pseudonym,
                 correlation = corAR1())
anova(nullmodel,var1model,var2model,fullmodel)


#4) Get descriptives
tapply(data.b1$Itch_AUC,list(data.b1$Group,data.b1$Timepoint),mean)
tapply(data.b1$Itch_AUC,list(data.b1$Group,data.b1$Timepoint),sd)


#5) Test assumptions
#The assumptions, for a linear mixed effects model,
#https://www.r-bloggers.com/2017/12/linear-mixed-effect-models-in-r/
# . The explanatory variables are related linearly to the response.
# . The errors have constant variance.
# . The errors are independent.
# . The errors and random effects are normally distributed.

#plot the residuals; they should have equal variance 
plot(b1.model, which=1) 

#Q-Q Plots of the random components and residuals to check normality
#qqplots allow us to compare two distributions - here, our data distribution and a normal distribution
qqplots(b1.model)


################################
#Part B2: DV = Wheal
################################

#1) getting our data
data.b2 <- get.data(data[data$Filter_no_wheal==0,],c(1,3))

#what's our n?
length(unique(data.b2$Pseudonym))


#2) Formulate contrasts
# IV1: Timepoint, has only two levels - i.e. no contrast-setting needed; IV2: Group, Group 1 serves as baseline
g1v2 <- c(0,1,0)
g1v3 <- c(0,0,1)
contrasts(data.b2$Group)<-cbind(g1v2,g1v3) #set the contrasts for the groupvar
contrasts(data.b2$Group) #display contrast to check


#3) Fit the model
b2.model <- lme(Wheal_mean ~ Group*Timepoint, data=data.b2, random = ~1|Pseudonym,
                correlation = corAR1()) #default method = REML
summary(b2.model)
intervals(b2.model)#Confidence intervals

#Effect size - likelihood ratio
nullmodel <- lme(Wheal_mean ~ 1, data=data.b2, random = ~1|Pseudonym,
                 correlation = corAR1())
var1model <- lme(Wheal_mean ~ Timepoint, data=data.b2, random = ~1|Pseudonym,
                 correlation = corAR1())
var2model <- lme(Wheal_mean ~ Group+Timepoint, data=data.b2, random = ~1|Pseudonym,
                 correlation = corAR1())
fullmodel <- lme(Wheal_mean ~ Group*Timepoint, data=data.b2, random = ~1|Pseudonym,
                 correlation = corAR1())
anova(nullmodel,var1model,var2model,fullmodel)


#4) Get descriptives
tapply(data.b2$Wheal_mean,list(data.b2$Group,data.b2$Timepoint),mean)
tapply(data.b2$Wheal_mean,list(data.b2$Group,data.b2$Timepoint),sd)


#5) Test assumptions
#plot the residuals
plot(b2.model, which=1) 

#Q-Q Plots of the random components and residuals to check normality
qqplots(b2.model)




##############################################
#Analysis C - Week two group comparison ######
##############################################

#Linear mixed model - Random intercepts model

#Part C1: DV = Itch
#############################################

#1) getting our data
data.c1 <- get.data(data[data$Filter_no_itch==0,],c(3,4,5))

#what's our n?
length(unique(data.c1$Pseudonym))


#2) Formulate contrasts
# IV1: Timepoint, visit 6 serves as baseline; IV2: Group, Group 1 serves as baseline
t1v2 <- c(0,1,0)
t1v3 <- c(0,0,1)
contrasts(data.c1$Timepoint)<-cbind(t1v2,t1v3) #set the contrasts for the groupvar
contrasts(data.c1$Timepoint)

g1v2 <- c(0,1,0)
g1v3 <- c(0,0,1)
contrasts(data.c1$Group)<-cbind(g1v2,g1v3) #set the contrasts for the groupvar
contrasts(data.c1$Group) #display contrast to check


#3) Fit the model
c1.model <- lme(Itch_AUC ~ Group*Timepoint, data=data.c1, random = ~1|Pseudonym,
                correlation = corAR1()) #default method = REML
summary(c1.model)
intervals(c1.model)#confidence intervals

#Effect size - likelihood ratio
nullmodel <- lme(Itch_AUC ~ 1, data=data.c1, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
var1model <- lme(Itch_AUC ~ Timepoint, data=data.c1, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
var2model <- lme(Itch_AUC ~ Group+Timepoint, data=data.c1, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
fullmodel <- lme(Itch_AUC ~ Group*Timepoint, data=data.c1, random = ~1|Pseudonym,
                 corAR1(), na.action=na.omit)
anova(nullmodel,var1model,var2model,fullmodel)


#4) Get descriptives
tapply(data.c1$Itch_AUC,list(data.c1$Group,data.c1$Timepoint),mean)
tapply(data.c1$Itch_AUC,list(data.c1$Group,data.c1$Timepoint),sd)

#5) Testing assumptions
#plot the residuals
plot(c1.model, which=1) 

#Q-Q Plots of the random components and residuals to check normality
qqplots(c1.model)


#6)Add Regressors
c1.model.allergy <- lme(Itch_AUC ~ as.factor(Group)*Timepoint*Allergy, data=data.c1, 
                        random = ~1|Pseudonym,correlation = corAR1()) #default method = REML
summary(c1.model.allergy)

c1.model.gender <- lme(Itch_AUC ~ as.factor(Group)*Timepoint*Gender, data=data.c1, 
                       random = ~1|Pseudonym,correlation = corAR1()) #default method = REML
summary(c1.model.gender)

c1.model.age <- lme(Itch_AUC ~ as.factor(Group)*Timepoint*Age, data=data.c1, 
                    random = ~1|Pseudonym,correlation = corAR1()) #default method = REML
summary(c1.model.age)

c1.model.diepgen <- lme(Itch_AUC ~ as.factor(Group)*Timepoint*DiepgenScore, data=data.c1, 
                        random = ~1|Pseudonym,correlation = corAR1()) #default method = REML
summary(c1.model.diepgen)



##############################################
#Part C2: DV = Wheal
##############################################

#1) getting our data
data.c2 <- get.data(data[data$Filter_no_wheal==0,],c(3,4,5))

#what's our n?
length(unique(data.c2$Pseudonym))


#2) Formulate contrasts
# IV1: Timepoint, visit 6 serves as baseline; IV2: Group, Group 1 serves as baseline
t1v2 <- c(0,1,0)
t1v3 <- c(0,0,1)
contrasts(data.c2$Timepoint)<-cbind(t1v2,t1v3) #set the contrasts for the groupvar
contrasts(data.c2$Timepoint)

g1v2 <- c(0,1,0)
g1v3 <- c(0,0,1)
contrasts(data.c2$Group)<-cbind(g1v2,g1v3) #set the contrasts for the groupvar
contrasts(data.c2$Group) #display contrast to check

#3) Fit the model
c2.model <- lme(Wheal_mean ~ Group*Timepoint, data=data.c2, random = ~1|Pseudonym,
                correlation = corAR1(), na.action=na.omit) #default method = REML
intervals(c2.model)#Konfidenzintervalle

#Effect size - likelihood ratio
nullmodel <- lme(Wheal_mean ~ 1, data=data.c2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
var1model <- lme(Wheal_mean ~ Timepoint, data=data.c2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
var2model <- lme(Wheal_mean ~ Group+Timepoint, data=data.c2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
fullmodel <- lme(Wheal_mean ~ Group*Timepoint, data=data.c2, random = ~1|Pseudonym,
                 correlation = corAR1(), na.action=na.omit)
anova(nullmodel,var1model,var2model,fullmodel)


#4) Get descriptives
tapply(data.c2$Wheal_mean,list(data.c2$Group,data.c2$Timepoint),mean)
tapply(data.c2$Wheal_mean,list(data.c2$Group,data.c2$Timepoint),sd)

#5) Testing assumptions
#plot the residuals; they should have equal variance 
plot(c2.model, which=1) 

#Q-Q Plots of the random components and residuals to check normality
#qqplots allow us to compare two distributions - here, our data distribution and a normal distribution
qqplots(c2.model)

#6)Add Regressors
c2.model.allergy <- lme(Wheal_mean ~ Group*Timepoint*Allergy, data=data.c2, 
                        random = ~1|Pseudonym,correlation = corAR1(), na.action=na.omit) #default method = REML
summary(c2.model.allergy)

c2.model.gender <- lme(Wheal_mean ~ Group*Timepoint*Gender, data=data.c2, 
                       random = ~1|Pseudonym,correlation = corAR1(), na.action=na.omit) #default method = REML
summary(c2.model.gender)

c2.model.age <- lme(Wheal_mean ~ Group*Timepoint*Age, data=data.c2, 
                    random = ~1|Pseudonym,correlation = corAR1(), na.action=na.omit) #default method = REML
summary(c2.model.age)

c2.model.diepgen <- lme(Wheal_mean ~ Group*Timepoint*DiepgenScore, data=data.c2, 
                        random = ~1|Pseudonym,correlation = corAR1(), na.action=na.omit) #default method = REML
summary(c2.model.diepgen)


######################################################################################
#Analysis D - Expectation#############################################################
######################################################################################

#Linear Regression: Expectation and outcomes:

#Itch

#1) Build model
itch <- lm(Itch_Improvement_10 ~ Expectation, data.wide[data.wide$Filter_no_itch==0,])
summary(itch)

#2) Check assumptions
#Plot the residuals
plot(itch)


#Wheal

#1) Build model
wheal <- lm(Wheal_Improvement_10 ~ Expectation + Group, data.wide[data.wide$Filter_no_wheal==0,])
summary(wheal)

#2) Check assumptions
#Plot the residuals
plot(wheal)

#3) Sensitivity analyses
cook <- cooks.distance(wheal) #determine cook's distance to identify outliers
thresh.cook <- cook >0.15 
cook[thresh.cook] #which subjects are above the threshold? --> it's 52 and 62

subdata1 <- subset(data.wide, !(X %in% c(52)))
wheal.wo_outlier1 <- lm(Wheal_Improvement_10 ~ Expectation + Group, 
                        subdata1[subdata1$Filter_no_wheal==0,])
summary(wheal.wo_outlier1)

subdata2 <- subset(data.wide, !(X %in% c(52,62)))
wheal.wo_outlier2 <- lm(Wheal_Improvement_10 ~ Expectation + Group, 
                        subdata2[subdata2$Filter_no_wheal==0,])
summary(wheal.wo_outlier2)



#Hierarchical regression: Factors influencing expectations

#get a dataframe with only complete data for all regressors, to ensure that the different models align
data.hreg <- data.wide[complete.cases(data.wide[c('Itch_AUC_5','Itch_Improvement_5','Wheal_Improvement_5','Wheal_mean_5')]),]

#Base model including only group
model1 <- lm(Expectation ~ Group,data.hreg)
summary(model1)
#check  assumptions:
plot(model1)

#Model with prior experience regarding itch
model2 <- lm(Expectation ~ Group+Itch_Improvement_5+Itch_AUC_5,data.hreg)
summary(model2)
plot(model2)

anova(model1,model2)
# --> Significant improvement, we keep model 2

#model with prior experience regarding wheal
model3 <- lm(Expectation ~ Group+Itch_Improvement_5+Itch_AUC_5+Wheal_Improvement_5+Wheal_mean_5,data.hreg)
summary(model3)
plot(model3)

anova(model2,model3)
# --> no significant improvement

#Model including demographic info
model4 <- lm(Expectation ~ Group+Itch_Improvement_5+Itch_AUC_5+Gender+Age+DiepgenScore,data.hreg)
summary(model4)
plot(model4)

anova(model2,model4)
# --> no significant improvement

