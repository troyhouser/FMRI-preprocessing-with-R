# run in terminal: 
# mkdir -p ~/Downloads/localizer_practice_nifti
# dcm2niix -b y -ba y -f '%s_%p' -o ~/Downloads/localizer_practice_nifti ~/Downloads/localizer_practice

require(RNifti)
setwd("~/Downloads/localizer_practice_nifti/")

img = readNifti("12_SFLocalizer.nii")
t1 = readNifti("T1w.nii.gz")
dim(img) # 96 x 96 x 81 voxels and 240 TRs

# example voxel timeseries
ts = img[10,20,30,]
plot(ts,type = "l", xlab = "TR", ylab = "BOLD signal")

# discard the first 5 TRs to simulate discarding volumes before magnetic field stabilization
img = img[,,,6:dim(img)[4]]

# mean functional image
mean_func = apply(img, c(1:3), mean)
writeNifti(mean_func,"mean_func.nii.gz")

# crude brain mask (meant to resemble brain extraction tool)
threshold = 0.2 * max(mean_func)
mask = mean_func > threshold
n_tr = dim(img)[4]
yy = matrix(img, nrow = prod(dim(img)[1:3]), ncol = n_tr)
brain_y = yy[as.vector(mask), ]

# demean each voxel
brain_y_dm = brain_y - rowMeans(brain_y)

# convert voxels to percent signal change
voxel_mean = rowMeans(brain_y)
psc = 100 * sweep(brain_y,1,voxel_mean,"/") - 100

# in terminal:
# cd ~/Downloads/localizer_practice_nifti
# mcflirt -in 12_SFLocalizer.nii -out 12_SFLocalizer_mc -plots

# practice nuisance regression
motion = read.table("12_SFLocalizer_mc.par", header = F)
motion = cbind(intercept = 1, as.matrix(motion[6:240,]))
yt = t(brain_y)
betas = solve(t(motion) %*% motion, t(motion) %*% yt)
predicted = motion %*% betas
residuals = yt - predicted

# TR - by - voxel activity carpet plot
zbrain = t(scale(t(brain_y)))
image(1:ncol(zbrain),1:nrow(zbrain),t(zbrain),xlab = "TR",ylab = "Voxel",useRaster = T)

# plot before and after nuisance (motion) regression
v = 1000
plot(yt[,v],type = "l",xlab = "TR",ylab = "Signal",ylim=c(-1000,9000))
lines(residuals[,v],col = "red")

SST = colSums(sweep(yt, 2, colMeans(yt), "-")^2)
# residual sum of squares
SSE = colSums(residuals^2)
# Variance explained by motion
R2 = 1 - (SSE / SST)
summary(R2)
R2_img = array(0,dim = dim(mask))
R2_img[mask] = R2
writeNifti(R2_img,"motion_R2.nii.gz") # use fsleyes to see how much variance motion explains in each voxel

z = round(dim(R2_img)[3] / 2)
image(R2_img[,,z],main = paste("Variance explained by motion — slice", z),
  xlab = "",ylab = "",axes = F)
plot_img = R2_img
plot_img[plot_img < 0.05] = NA
image(plot_img[,,z],main = "Motion R2",axes = F)

hist(R2,breaks = 100,main = "Variance explained by motion",xlab = expression(R^2),ylab = "Number of voxels")
abline(v = median(R2),lty = 2)
median(R2)
mean(R2)
quantile(R2,c(.5, .75, .9, .95, .99))
mean(R2 > .05) * 100 # percent of voxels where motion explains more than 5% of variance
mean(R2 > .10) * 100 # percent of voxels where motion explains more than 10% of variance
mean(R2 > .50) * 100 # percent of voxels where motion explains more than 50% of variance

# autocorrelation
v = 1000
acf(residuals[,v],lag.max = 30,main = "Residual autocorrelation")
lag1 = apply(residuals,2,function(x) cor(x[-length(x)], x[-1]))
summary(lag1)
hist(lag1,breaks = 100,main = "Lag-1 residual autocorrelation",xlab = "r")
lag1_img = array(0, dim = dim(mask))
lag1_img[mask] = lag1
writeNifti(lag1_img,"lag1_autocorrelation.nii.gz")
rho_raw = apply(yt,2,function(x)cor(x[-length(x)], x[-1])) # before cleaning
rho_clean = apply(residuals,2,function(x)cor(x[-length(x)], x[-1])) # after cleaning
hist(rho_clean - rho_raw,breaks = 100,main = "Change in autocorrelation",xlab = "Clean - raw lag-1 r")

# high pass filtration
plot(yt[,1000],type = "l",main = "Raw voxel time series",xlab = "TR",ylab = "Signal")
n = nrow(yt)
trend1 = scale(1:n)
trend2 = trend1^2

X_drift = cbind(intercept = 1,trend1,trend2)
X = cbind(intercept = 1,motion,trend1,trend2)
mot_deriv = rbind(rep(0, 6),apply(motion[,-1], 2, diff))
X = cbind(intercept = 1,motion,mot_deriv)
X24 = cbind(intercept = 1,motion,mot_deriv,motion^2,mot_deriv^2)
matplot((X24),type="l")

# example outlier TRs
bad_tr = c(54, 103, 171)
spikes = matrix(0,nrow = nrow(yt),ncol = length(bad_tr))
for(i in seq_along(bad_tr)) spikes[bad_tr[i], i] = 1
X = cbind(intercept = 1,motion,spikes)

# DVARS demonstration
dY = apply(brain_y, 1, diff)
DVARS = sqrt(colMeans(dY^2))
plot(DVARS,type = "h",xlab = "TR",ylab = "DVARS",main = "DVARS")

# temporal signal to noise ratio
tsnr_raw =colMeans(yt) /apply(yt, 2, sd)
sd_raw = apply(yt, 2, sd)
sd_clean = apply(residuals, 2, sd)
variance_reduction = 1 - (sd_clean^2 / sd_raw^2)


# prewhitening example # fIX
rho = cor(residuals[-nrow(residuals),1000],residuals[-1,1000])
y_white = yt[-1,1000] - rho * yt[-nrow(yt),1000]
X_white =X[-1,] -rho * X[-nrow(X),]
beta_white = MASS::ginv(t(X_white) %*% X_white,t(X_white) %*% y_white)
beta_white
