#Antomicalanalysis-mixedeffectsmodel:(thisisatemplate,don'tmodify)
#
#loadrequiredpackages,ifnotinstalled,theninstallthem.
if(!require('lme4'))
  install.packages("lme4")
if(!require('lsmeans'))
  install.packages("lsmeans")
if(!require('afex'))
  install.packages("afex")
#
#library(multcompView)
#library(multcomp)
#
#Loaddata:(selectmanually)
fileName='dataForLME_real.csv'
stat="real";
#SETTHECORRECTPATHTODATAFILESCREATEDINMATLAB(MANUALLY):
#Definethecorrectpath:
parentfolder='/HDD/ripple-representation-learning/ripple/real/';
data_file<-paste(parentfolder,fileName,sep="")
D<-read.table(data_file,header=TRUE,sep=",")
#
#Outfiles:
path<-paste(parentfolder,sep="")
file1<-paste("mixed_effects_model_",stat,".csv",sep="")
file2<-paste("tvalues_",stat,".csv",sep="")
file3<-paste("lsmeans_trial_",stat,".csv",sep="")
file4<-paste("contrast_trial_",stat,".csv",sep="")
dir.create(path)
file1=file.path(path,file1)
file2=file.path(path,file2)
file3=file.path(path,file3)
file4=file.path(path,file4)
setwd(path)
#
model<-mixed(interval~trial*ACC+(1|subject/channel),data=D,test_intercept=FALSE)
write.csv(model$anova_table,file1)
summary(model$full.model)
anova(model)
#
coef(summary(model))
write.csv(coef(summary(model)),file2)
#
output3<-lsmeans(model,pairwise~trial,adjust="None",mode="kenward-roger")
write.csv(summary(output3$lsmeans),file3)
write.csv(summary(output3$contrast),file4)
#==================================
library(interactions)
library(effects)
# mixed model
model <- lmer(interval~trial*ACC+(1|subject/channel) , D)
write.csv(coef(summary(model)), paste0('mixed_model_lmer_', 'real', '.csv'))
print(paste("Model coefficients for", "real", ":"))
print(coef(summary(model)))
# interaction
sim_slopes_results <- sim_slopes(model, pred = "trial", modx = "ACC", johnson_neyman = FALSE, cond.int = TRUE)
write.csv(sim_slopes_results$ints, paste0('interaction_trial_ACC_int.csv'))
write.csv(sim_slopes_results$slopes, paste0('interaction_trial_ACC_slope.csv'))
t1 <- sim_slopes_results$ints
t2 <- sim_slopes_results$slopes
t1$type <- "intercept"
t2$type <- "slop"
combined_table <- rbind(t1, t2)
write.csv(combined_table, paste0('interaction_trial_by_ACC_real_simple_slop.csv'))
print(paste("Simulated slopes for", "real", ":"))
print(sim_slopes_results$slopes)
# effect
min_value <- min(D$trial)
max_value <- max(D$trial)
npoint <- 20
generated_values <- seq(min_value, max_value, length.out = npoint)
inter.sd <- effect(c('trial*ACC'), mod = model, xlevels = list(ACC = c(1, 0), trial = generated_values ))
inter.sd <- as.data.frame(inter.sd)
write.csv(inter.sd, paste0('interaction_trial_by_ACC_real_fit.csv'))
