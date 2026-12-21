# Aggregation, normalization, weighting and indicator uncertainty sensitivity.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages(c("openxlsx", "readxl"))
baseline <- load_baseline()
O <- baseline$O
U <- baseline$U
QA <- baseline$QA
seed<-67029L
draws<-2000L
weight_draws<-5000L
noise_sd<-c(.05,.10,.20) # assumed SD in standardized indicator units, NOT empirical measurement error
set.seed(seed)
D<-match_rows(O, load_cri_inputs()$A)
W<-read66('Weights')
W<-W[W$Scenario=='Original',]
heat<-c('LST_z','Air_Temp_z')
coast<-c('Storm Surge (m)_z','Coastal Erosion (m2)_z','SSH (m)_z')
drought<-'Dought_z'
ap<-grep('^HAP[1-4]_',names(D),value=TRUE)
weights<-function(component) {w<-W[W$Component==component,]
  setNames(w$Final_Weight,w$Indicator)}
we<-weights('Exposure')
ws<-weights('Sensitivity')
wa<-weights('Adaptive Capacity')
wh<-weights('Multi-Hazard')
weighted<-function(d,w) drop(as.matrix(d[,names(w),drop=FALSE])%*%w)
stopifnot(length(ap)==4L,all(abs(c(sum(we),sum(ws),sum(wa),sum(wh))-1)<1e-8))
# Used ONLY for recalibration/perturbation variants, never to regenerate baseline.
variant_components<-function(d) {f<-cbind(Heat=rowMeans(d[heat]),Coastal=rowMeans(d[coast]),Drought=d[[drought]],`Air Pollution`=rowMeans(d[ap]))
  h<-drop(apply(f[,names(wh),drop=FALSE],2,mm)%*%wh)
  e<-mm(weighted(d,we))
  s<-mm(weighted(d,ws))
  a<-mm(weighted(d,wa))
  data.frame(H=h,E=e,S=s,AC=a,V=(s+1-a)/2)}
H<-O[[Hcol]]
E<-O[[Ecol]]
V<-O[[Vcol]]
b<-O[[Rcol]]
n<-length(b)
paired66<-match_rows(O,read66('Paired_CRI'))
baseline_rank<-paired66$Original_Rank
stopifnot(all(QA[['PD original']]>=0),all(QA[['HD original']]>=0))
logE<-mm(drop(cbind(z(log1p(QA[['PD original']])),z(log1p(QA[['HD original']])) )%*%unname(we[c('Population Density (per km2)_z','Housing Units/km2_z')])))
# Positive floor: lift all factors by epsilon on same 0-1 scale, without changing their ordering.
raws<-list(Additive=(H+E+V)/3,Geometric=O[[Rawcol]]^(1/3),Log_density=H*logE*V,Floor_001=(.01+.99*H)*(.01+.99*E)*(.01+.99*V),Floor_005=(.05+.95*H)*(.05+.95*E)*(.05+.95*V))
# Exclude the top district from every min-max calibration AND from evaluation; compare same 157 districts.
top<-order(-b,key(O))[1]
keep<-setdiff(seq_len(n),top)
ctop<-variant_components(D[keep,])
t_raw<-with(ctop,H*E*V)
# Empirical quartiles; ties preserved, so counts may differ. No artificial tie-breaks.
qcut<-quantile(b,c(.25,.5,.75),names=FALSE,type=7)
qclass<-c('Low','Moderate','High','Very High')[1L+rowSums(outer(b,qcut,'>'))]
compare<-function(ref,x,label,refclass=cls(ref),xclass=cls(x)) {k<-ceiling(length(ref)*.1)
  data.frame(Variant=label,N=length(ref),Pearson=cor(ref,x),Spearman=cor(ref,x,method='spearman'),MAE=mean(abs(ref-x)),RMSE=sqrt(mean((ref-x)^2)),Mean_abs_rank_difference=mean(abs(rank(-ref)-rank(-x))),Top_decile_n=k,Top_decile_overlap=length(intersect(order(-ref)[seq_len(k)],order(-x)[seq_len(k)])),Class_agreement_pct=100*mean(refclass==xclass))}
sc<-cbind(O[ids],Baseline_Raw=O[[Rawcol]],Baseline_Norm=b,Baseline_Class=O$Risk_Interpretation_Hybrid,Log_Exposure=logE,Quantile_Class=qclass)
comps<-list()
for(nm in names(raws)){x<-mm(raws[[nm]])
  sc[[paste0(nm,'_Raw')]]<-raws[[nm]]
  sc[[paste0(nm,'_Norm')]]<-x
  sc[[paste0(nm,'_Class')]]<-cls(x)
  comps[[nm]]<-compare(b,x,nm)}
sc$Top_final_scaling_Norm<-NA_real_
sc$Top_final_scaling_Norm[keep]<-mm(O[[Rawcol]][keep])
sc$Top_removed_Raw<-sc$Top_removed_Norm<-NA_real_
sc$Top_removed_Raw[keep]<-t_raw
sc$Top_removed_Norm[keep]<-mm(t_raw)
# Compare against baseline scores on the same subset, retaining baseline calibration.
comps[['Top_final_scaling']]<-compare(b[keep],sc$Top_final_scaling_Norm[keep],'Top removed from final CRI min-max only (matched 157)')
comps[['Top_removed']]<-compare(b[keep],mm(t_raw),'Top_removed (matched 157)')
comps[['Quantile']]<-compare(b,b,'Quantile classes (same scores)',cls(b),qclass)
corrows<-function(d,s) data.frame(Scenario=s,Component=c('Multi-Hazard','Exposure','Vulnerability'),Spearman=sapply(c(Hcol,Ecol,Vcol),function(nm) cor(d[[Rcol]],d[[nm]],method='spearman')),row.names=NULL)
# Conditional perturbation: independent standardized errors except shared city-level drought error.
# Fixed baseline weights; perturb all 22 inputs and rerun scaling ONLY for perturbed alternatives.
unc<-list()
stability<-list()
u_summary<-list()
mat<-as.matrix(D[,setdiff(names(D),ids)])
stopifnot(ncol(mat)==22L,all(is.finite(mat)),max(abs(apply(mat,2,sd)-1))<.02)
ci<-match(D$City,unique(D$City))
jdry<-match(drought,colnames(mat))
for(sig in noise_sd){ranks<-scores<-matrix(NA_real_,n,draws)
  same<-matrix(FALSE,n,draws)
  rho<-numeric(draws)
 for(i in seq_len(draws)){err<-matrix(rnorm(length(mat),sd=sig),nrow=n)
    err[,jdry]<-rnorm(length(unique(ci)),sd=sig)[ci]
    pert<-as.data.frame(mat+err,check.names=FALSE)
    cc<-variant_components(pert)
    x<-mm(with(cc,H*E*V))
    scores[,i]<-x
    ranks[,i]<-rank(-x,ties.method='average')
    same[,i]<-cls(x)==cls(b)
    rho[i]<-cor(b,x,method='spearman')}
 qq<-function(m,p) apply(m,1,quantile,probs=p,names=FALSE)
  unc[[as.character(sig)]]<-cbind(O[ids],Noise_SD=sig,Baseline_Rank=baseline_rank,Rank_Lower=qq(ranks,.025),Rank_Median=qq(ranks,.5),Rank_Upper=qq(ranks,.975),CRI_Lower=qq(scores,.025),CRI_Upper=qq(scores,.975),Baseline_Class=cls(b),Class_Stability=rowMeans(same))
  u_summary[[as.character(sig)]]<-data.frame(Noise_SD=sig,Draws=draws,Median_Spearman=median(rho),Spearman_Lower=quantile(rho,.025,names=FALSE),Spearman_Upper=quantile(rho,.975,names=FALSE),Mean_Class_Stability=mean(same))}
# Weight-only Monte Carlo with fixed baseline PCA weights.
set.seed(seed+1L)
pertw<-function(w){v<-w*runif(length(w),.8,1.2)
  v/sum(v)}
HF<-as.matrix(O[c('Heat_Hazard_Norm_R','Coastal_Hazard_Norm_R','Drought_Hazard_Norm_R','AP_Hazard_Norm_R')])
colnames(HF)<-c('Heat','Coastal','Drought','Air Pollution')
wr<-wscores<-matrix(NA_real_,n,weight_draws)
wclass<-matrix(FALSE,n,weight_draws)
wrho<-numeric(weight_draws)
for(i in seq_len(weight_draws)){hh<-drop(HF[,names(wh),drop=FALSE]%*%pertw(wh))
  ee<-mm(weighted(D,pertw(we)))
  ss<-mm(weighted(D,pertw(ws)))
  aa<-mm(weighted(D,pertw(wa)))
  m<-runif(1,.4,.6)
  xx<-mm(hh*ee*(m*ss+(1-m)*(1-aa)))
  wscores[,i]<-xx
  wr[,i]<-rank(-xx)
  wclass[,i]<-cls(xx)==cls(b)
  wrho[i]<-cor(b,xx,method='spearman')}
weight_intervals<-cbind(O[ids],Baseline_Rank=baseline_rank,Rank_Lower=qq(wr,.025),Rank_Median=qq(wr,.5),Rank_Upper=qq(wr,.975),CRI_Lower=qq(wscores,.025),CRI_Upper=qq(wscores,.975),Baseline_Class=cls(b),Class_Stability=rowMeans(wclass))
weight_summary<-data.frame(Draws=weight_draws,Median_Spearman=median(wrho),Spearman_Lower=quantile(wrho,.025,names=FALSE),Spearman_Upper=quantile(wrho,.975,names=FALSE),Mean_Class_Stability=mean(wclass))
# Coverage sensitivity using the original administrative and built-up coverage values.
a <- QA[["Full LST coverage %"]]
u <- QA[["Built-up LST coverage %"]]
stopifnot(all(is.finite(a)), all(is.finite(u)))
coverage <- do.call(rbind, lapply(c(0, 50, 90), function(t) {
  k <- a >= t & u >= t
  data.frame(Minimum_both_coverage_pct = t, N = sum(k),
             Spearman = if (sum(k) > 2) cor(O[[Rcol]][k], U[[Rcol]][k], method = "spearman") else NA_real_)
}))
coverage$Spearman[coverage$Minimum_both_coverage_pct == 0] <- read66("Comparison")$Spearman[1]
sp<-cbind(O[ids],Original_Rank=1+n-baseline_rank,Original_High_Rank=baseline_rank,Top1=seq_len(n)==top,Top5pct=seq_len(n)%in%order(-b,key(O))[seq_len(ceiling(.05*n))])
export(list(Component_Correlations = rbind(corrows(O, "Original"), corrows(U, "Built-up")),
            Robustness = do.call(rbind, comps), Variant_Scores = sc,
            Quantile_Cutoffs = data.frame(Quantile = c(.25, .5, .75), Cutoff = qcut),
            Rank_Uncertainty = do.call(rbind, unc), Uncertainty_Summary = do.call(rbind, u_summary),
            Spatial_Flags = sp, Weight_MC_Intervals = weight_intervals,
            Weight_MC_Summary = weight_summary, Coverage_Sensitivity = coverage), 67)
