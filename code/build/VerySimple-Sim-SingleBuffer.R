library(EpiBuffer)
set.seed(2899)

n_ind<-100
x<-matrix(1,
          nrow = n_ind,
          ncol = 2)
x[,2]<-rnorm(n = n_ind)

radius_seq<-seq(0.00, 
                1.00,
                0.01)

exposure<-matrix(rpois(n = (n_ind*length(radius_seq)),
                       lambda = abs(rnorm(n = (n_ind*length(radius_seq))))),
                 nrow = n_ind,
                 ncol = length(radius_seq))
for(j in 1:nrow(exposure)){
  exposure[j,]<-cumsum(exposure[j,])/100.00
}

beta_true<-c(-1.00,
             -0.50)
theta_true<-15.00
radius_true<-radius_seq[17]
radius_true

logit_p<-x%*%beta_true +
  theta_true*exposure[,c(1:length(radius_seq))[radius_true == radius_seq]]
p<-1.00/(1.00 + exp(-logit_p))
hist(p)
trials<-sample(c(1:10),
               size = n_ind,
               replace = TRUE)

y<-rbinom(n = n_ind,
          size = trials,
          prob = p)

aic<-rep(NA,
         times = length(radius_seq))
for(j in 1:length(radius_seq)){
  aic[j]<-AIC(glm(cbind(y, trials - y) ~ x + exposure[,j], binomial))
}
plot(aic)

fit<-SingleBuffer(mcmc_samples = 11000,
                  y = y,
                  x = x,
                  radius_seq = radius_seq,
                  exposure = exposure,
                  metrop_var_rho_theta = 2.00,
                  likelihood_indicator = 0,
                  trials = trials)

par(mfrow = c(2,1))
plot(fit$theta_keep[1, 1001:11000],
     type = "l")
abline(h = theta_true,
       col = "red")
plot(fit$radius[1, 1001:11000],
     type = "l")
abline(h = radius_true,
       col = "red")











