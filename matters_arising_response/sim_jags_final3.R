library('MASS')
library('lme4')

#A few notes:
#This runs the estimation with fully Bayesian in JAGS for the simulated data
#For this example here (where S is set to 200 and T is set to 200 and replications (RN) is set to 100)
#Also, in this example, I used empirical estimates for random and fixed effects from Whitehead (exp1)
#You can change the subject numbers and trial numbers as you see fit

#Set Number of subjects
S<-200

#Set number of total trials per subject
#Note, this is total trials across both congruent and incongruent trials
T<-200
N<-S*T

#Set number of replications for the simulation
RN<-100


#Set between person variances for each effect
var_int_flanker<-0.036705669
var_cong_flanker<-0.000735241
var_int_stroop<-0.030703125
var_cong_stroop<-0.002452914


#set correlations
cor_IntFlank_CongFlank<--0.050384993
cor_IntFlank_IntStroop<-0.615929467
cor_IntFlank_CongStroop<--0.129413933

cor_CongFlank_IntStroop<--0.00349799
cor_CongFlank_CongStroop<-0.2

cor_IntStroop_CongStroop<-0.256611836

#Set level 1 residual variances
lv1_error_var_flank<-0.08913188
lv1_error_var_stroop<-0.147537632


#Data generation (nothing needs to be changed here)
RT_jags_list<-list()
for (r in 1:RN){
  set.seed(r)
  mu1<-6.473970857
  mu2<-0.067561533
  mu3<-6.580737833
  mu4<-0.095409236
  sigma1<-matrix(NA,4,4)
  
  
  
  
  sigma1[1,1]<-1
  sigma1[2,2]<-1
  sigma1[3,3]<-1
  sigma1[4,4]<-1
  
  
  
  
  sigma1[1,2]<-cor_IntFlank_CongFlank
  sigma1[2,1]<-sigma1[1,2]
  
  sigma1[1,3]<-cor_IntFlank_IntStroop
  sigma1[3,1]<-sigma1[1,3]
  
  sigma1[1,4]<-cor_IntFlank_CongStroop
  sigma1[4,1]<-sigma1[1,4]
  
  sigma1[2,3]<-cor_CongFlank_IntStroop
  sigma1[3,2]<-sigma1[2,3]
  
  sigma1[2,4]<-cor_CongFlank_CongStroop
  sigma1[4,2]<-sigma1[2,4]
  
  sigma1[3,4]<-cor_IntStroop_CongStroop
  sigma1[4,3]<-sigma1[3,4]
  
  
  
  
  Subj<-rep(seq(1:S),each=T)
  CE<-rep(c(-.5,.5),N*.5)
  TrialNum<-rep(seq(1:T),S)
  
  
  
  
  tau<-matrix(0,4,4) 
  tau[1,1]<-var_int_flanker**.5
  tau[2,2]<-var_cong_flanker**.5
  tau[3,3]<-var_int_stroop**.5
  tau[4,4]<-var_cong_stroop**.5
  
  sigma2<-tau%*%sigma1%*%tau
  
  y<-mvrnorm(n=S,mu=c(mu1,mu2,mu3,mu4),Sigma=sigma2,tol=1e-6,empirical=FALSE)
  
  
  
  int_flank<-y[,1]
  cong_flank<-y[,2]
  int_stroop<-y[,3]
  cong_stroop<-y[,4]
  
  int_flank_long<-rep(int_flank,each=T)
  cong_flank_long<-rep(cong_flank,each=T)
  int_stroop_long<-rep(int_stroop,each=T)
  cong_stroop_long<-rep(cong_stroop,each=T)
  
  RT_flanker<-rep(NA,N)
  RT_stroop<-rep(NA,N)
  
  for (i in 1:N){
    RT_flanker[i]<-int_flank_long[i]+cong_flank_long[i]*CE[i]+rnorm(1,0,lv1_error_var_flank**.5)
    RT_stroop[i]<-int_stroop_long[i]+cong_stroop_long[i]*CE[i]+rnorm(1,0,lv1_error_var_stroop**.5)
  }
  
  dat_sim<-cbind.data.frame(RT_flanker,RT_stroop,Subj,TrialNum)
  SubjInfo<-cbind.data.frame(unique(Subj),int_flank,cong_flank,int_stroop,cong_stroop)
  
  RT_flanker_mean<-mean(dat_sim$RT_flanker)
  RT_stroop_mean<-mean(dat_sim$RT_stroop)
  
  dat_sim_all<-cbind.data.frame(dat_sim,CE)





#Estimation (nothing needs to be changed here)

f1 <- lmer(RT_flanker ~ CE + (1 + CE | Subj),
           data = dat_sim_all, REML = TRUE)


t1 <- lmer(RT_stroop ~ CE + (1 + CE | Subj),
           data = dat_sim_all, REML = TRUE)



beta1mu<-fixef(f1)[1]
var_beta1mu<-summary(f1)$coefficients[, "Std. Error"][1]**2

beta2mu<-fixef(f1)[2]
var_beta2mu<-summary(f1)$coefficients[, "Std. Error"][2]**2


beta3mu<-fixef(t1)[1]
var_beta3mu<-summary(t1)$coefficients[, "Std. Error"][1]**2

beta4mu<-fixef(t1)[2]
var_beta4mu<-summary(t1)$coefficients[, "Std. Error"][2]**2


vcf <- VarCorr(f1)
ref1<-attr(vcf$Subj, "stddev")^2

vct <- VarCorr(t1)
ret1<-attr(vct$Subj, "stddev")^2




R <- matrix(0, 4, 4)
R[1,1] <- ref1[1]
R[2,2] <- ref1[2]
R[3,3] <- ret1[1]
R[4,4] <- ret1[2]




b_cov_mat <- R

#using the old covariance matrix to develop hyperparameters for the Wishart:
v=4+1+1
p<-4
scale<-(v-p-1)
R=scale*b_cov_mat





RT_jags_list[[r]]<-list(RT_flanker=dat_sim_all$RT_flanker,RT_stroop=dat_sim_all$RT_stroop,Subj=dat_sim_all$Subj,CE=dat_sim_all$CE,Nf=length(dat_sim_all$RT_flanker),Nt=length(dat_sim_all$RT_stroop),R=R,v=v,S=max(dat_sim_all$Subj))
}





MLM_corr <- "
model{
  for (i in 1:Nf){
    RT_flanker[i]~dnorm(muf[i],1/varf)
    muf[i]<-beta[Subj[i],1]+beta[Subj[i],2]*CE[i]
  }
  
  for (i in 1:Nt){
    RT_stroop[i]~dnorm(mus[i],1/vart)
    mus[i]<-beta[Subj[i],3]+beta[Subj[i],4]*CE[i]
  }
  
  
  for (s in 1:S){
    beta[s,1:4]~dmnorm(mu_b[1:4],beta_prec[1:4,1:4])
  }
  
  beta_prec[1:4,1:4]~dwish(R[1:4,1:4],v)
  beta_cov<-inverse(beta_prec)
  for (i in 1:4){
    beta_sd[i] <- sqrt(beta_cov[i,i])
  }
  
  for (i in 1:4){
    for (j in 1:4){
      beta_cor[i,j] <- beta_cov[i,j] / (beta_sd[i] * beta_sd[j])
    }
  }
  
  mu_b[1]~dnorm(6.5,1)
  mu_b[2]~dnorm(0,2)
  mu_b[3]~dnorm(6.5,1)
  mu_b[4]~dnorm(0,2)
  
  varf~dgamma(1,7.5)
  vart~dgamma(1,7.5)
}
"



cor_sim_result_jags<-matrix(NA,RN,2)
summary_save<-list()

for (r in 1:RN){
library(runjags)
runjags.options(force.summary = TRUE)
Wishart_Results_Sim <- run.jags(MLM_corr,
                                data = RT_jags_list[[r]],
                                monitor = c('beta_cor','beta_cov','mu_b','varf','vart'),
                                n.chains = 2,
                                method = "parallel",
                                burnin = 5000,
                                sample = 1000)

summary_save[[r]]<-Wishart_Results_Sim$summaries
cor_sim_result_jags[r,1]<-Wishart_Results_Sim$summaries[8,4]
cor_sim_result_jags[r,2]<-Wishart_Results_Sim$summaries[8,2]
}

#Saves the replication results to a .csv file to the working directory
write.csv(cor_sim_result_jags,'cor_sim_result_jags_200S_200T_p2.csv')
save(summary_save,file='summary_save_200S_200T_p2.RData')

#If interested, this calculates the 95% confidence interval for the correlation across all replications
c(
  Mean = mean(cor_sim_result_jags[,1], na.rm = TRUE),
  Lower = quantile(cor_sim_result_jags[,1], .025, na.rm = TRUE),
  Upper = quantile(cor_sim_result_jags[,1], .975, na.rm = TRUE)
)

#histogram of correlations across all replications
hist(cor_sim_result_jags[,1])


