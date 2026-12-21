# Construct the 22-indicator CRI under administrative and urban-footprint specifications.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages("openxlsx")
inputs <- load_cri_inputs()
A <- inputs$A
B <- inputs$B
support_map <- c(
  "Original area km2" = "Administrative_Area_km2",
  "Population 2023" = "Population_2023_count",
  "Housing units 2023" = "Housing_Units_2023Q4_count",
  "PD original" = "Population_Density_2023_per_km2",
  "HD original" = "Housing_Unit_Density_2023Q4_per_km2",
  "LST original median C" = "LST_JJA_2022_2024_C",
  "Built-up area km2" = "BuiltUp_Area_km2",
  "Built-up median C" = "LST_BuiltUp_JJA_2022_2024_C",
  "PD built-up" = "Population_Density_BuiltUp_2023_per_km2",
  "HD built-up" = "Housing_Unit_Density_BuiltUp_2023Q4_per_km2",
  "LST built-up z" = "LST_BuiltUp_JJA_2022_2024_C_z",
  "PD built-up z" = "Population_Density_BuiltUp_2023_per_km2_z",
  "HD built-up z" = "Housing_Unit_Density_BuiltUp_2023Q4_per_km2_z",
  "Full LST coverage %" = "LST_Administrative_Coverage_pct",
  "Built-up LST coverage %" = "LST_BuiltUp_Coverage_pct"
)
numcheck(B, unname(support_map))
B <- B[unname(support_map)]
names(B) <- names(support_map)
heat <- c("LST_z", "Air_Temp_z")
coast <- c("Storm Surge (m)_z", "Coastal Erosion (m2)_z", "SSH (m)_z")
drought <- "Dought_z"
ap <- c("HAP1_PM25_AnnualMean_ugm3", "HAP2_PM25_Exceedance_Pct", "HAP3_O3_JJA_MDA8Mean_ppb", "HAP4_O3_JJA_Exceedance_Pct")
exposure <- c("Population Density (per km2)_z", "Housing Units/km2_z")
sensitivity <- c("Proportion of population over age 65_z", "Proportion of population Under 5_z", "Proportion of population that is Women_z", "Proportion of population living below poverty line_z", "Proportion of population over age 65 living alone_z", "Proportion of population disabilities_z", "Proportion of heart disease population_z", "Proportion of diabetes population_z")
ac <- c("LHS_Invert_z", "Health Care Facilities Density per 10,000 population_z")
indicators <- c(heat, coast, drought, ap, exposure, sensitivity, ac)
stopifnot(length(indicators)==22L, !anyDuplicated(indicators))

stopifnot(all(B[["Original area km2"]] > 0), all(B[["Built-up area km2"]] > 0))
stopifnot(all(B[["Full LST coverage %"]] >= 0 & B[["Full LST coverage %"]] <= 100 + 1e-8),
          all(B[["Built-up LST coverage %"]] >= 0 & B[["Built-up LST coverage %"]] <= 100 + 1e-8))
O <- A
U <- A
pd <- B[["Population 2023"]] / B[["Built-up area km2"]]
hd <- B[["Housing units 2023"]] / B[["Built-up area km2"]]
U[[heat[1]]] <- z(B[["Built-up median C"]])
U[[exposure[1]]] <- z(pd)
U[[exposure[2]]] <- z(hd)
check_close(B[["Population 2023"]] / B[["Original area km2"]], B[["PD original"]], "Administrative population density")
check_close(B[["Housing units 2023"]] / B[["Original area km2"]], B[["HD original"]], "Administrative housing density")
check_close(O[[heat[1]]], z(B[["LST original median C"]]), "Administrative LST")
check_close(O[[exposure[1]]], z(B[["PD original"]]), "Administrative population z-score")
check_close(O[[exposure[2]]], z(B[["HD original"]]), "Administrative housing z-score")
check_close(pd, B[["PD built-up"]], "Built-up population density")
check_close(hd, B[["HD built-up"]], "Built-up housing density")
check_close(U[[heat[1]]], B[["LST built-up z"]], "Built-up LST z-score")
check_close(U[[exposure[1]]], B[["PD built-up z"]], "Built-up population z-score")
check_close(U[[exposure[2]]], B[["HD built-up z"]], "Built-up housing z-score")
unchanged <- setdiff(indicators, c(heat[1], exposure))
stopifnot(identical(O[unchanged], U[unchanged]))
qa <- cbind(O[ids], B[c("Population 2023", "PD original", "HD original", "Full LST coverage %", "Built-up LST coverage %")],
            Low_coverage = B[["Built-up LST coverage %"]] < 90)

# KMO from correlation and partial-correlation matrices (same statistic as psych::KMO).
# PCA is unrotated, Squared retained loadings define weights.
analyse <- function(C, scenario, component, already01=FALSE) {
  C <- as.matrix(C)
  n <- nrow(C)
  p <- ncol(C)
  nm <- colnames(C)
  if(any(!is.finite(C)) || any(apply(C,2,sd)<=0)) stop("Invalid component: ",component)
  R <- cor(C)
  ei <- eigen(R,symmetric=TRUE)
  ev <- ei$values
  L <- sweep(ei$vectors,2,sqrt(pmax(ev,0)),"*")
  # Deterministic sign convention; squared-loading weights are sign invariant.
  for(k in seq_len(p)) if(L[which.max(abs(L[,k])),k]<0) L[,k] <- -L[,k]
  ret <- ev>1
  inv <- tryCatch(solve(R),error=function(e) NULL)
  kmo <- NA_real_
  msa <- rep(NA_real_,p)
  chi <- pv <- NA_real_
  df <- p*(p-1)/2
  if(!is.null(inv) && all(diag(inv)>0)) {
    P <- -cov2cor(inv)
    diag(P)<-0
    R0<-R
    diag(R0)<-0
    den<-sum(R0^2)+sum(P^2)
    if(den>0) kmo<-sum(R0^2)/den
    md<-colSums(R0^2)+colSums(P^2)
    msa<-ifelse(md>0,colSums(R0^2)/md,NA_real_)
  }
  detR<-determinant(R,logarithm=TRUE)
  if(detR$sign>0 && all(ev>0)) {chi<-max(0,-(n-1-(2*p+5)/6)*as.numeric(detR$modulus))
    pv<-pchisq(chi,df,lower.tail=FALSE)}
  equal<-rep(1/p,p)
  w<-rep(NA_real_,p)
  if(any(ret)) {w<-rowSums(L[,ret,drop=FALSE]^2)
    w<-w/sum(w)}
  use<-is.finite(kmo)&&kmo>=.60&&is.finite(pv)&&pv<.05&&any(ret)
  method<-if(use) "PCA-Kaiser" else "Equal weighting"
  final<-if(use) w else equal
  score<-function(wt) {if(anyNA(wt)) return(rep(NA_real_,n))
    x<-drop(C%*%wt)
    if(already01) x else mm(x)}
  list(selected=score(final),equal=score(equal),pca=score(w),
    diag=data.frame(Scenario=scenario,Component=component,N=n,Indicators=p,KMO=kmo,Bartlett_Chi_Square=chi,Bartlett_df=df,Bartlett_p=pv,Retained_PCs=sum(ret),Retained_Variance_Pct=sum(ev[ret])/p*100,Method=method),
    weights=data.frame(Scenario=scenario,Component=component,Indicator=nm,Item_MSA=msa,PCA_Candidate_Weight=w,Equal_Weight=equal,Final_Weight=final),
    eigen=data.frame(Scenario=scenario,Component=component,PC=seq_len(p),Eigenvalue=ev,Explained_Pct=100*ev/p,Cumulative_Pct=100*cumsum(ev)/p,Retained=ret),
    loadings=data.frame(Scenario=scenario,Component=component,Indicator=rep(nm,p),PC=rep(seq_len(p),each=p),Loading=as.vector(L),Retained=rep(ret,each=p),Abs_ge_030=abs(as.vector(L))>=.30))
}
riskclass<-function(x) as.character(cut(x,c(-Inf,.25,.5,.75,Inf),labels=c("Low","Moderate","High","Very High"),right=FALSE))
score_names<-c("Multi_Hazard_Hybrid","Exposure_Hybrid_Norm","Sensitivity_Hybrid_Norm","Adaptive_Capacity_Hybrid_Norm","AC_Lack_Hybrid","Vulnerability_Hybrid","CRI_Hybrid_Raw","CRI_Hybrid_Norm")
run <- function(D,scenario) {
  raw<-cbind(Heat=rowMeans(D[heat]),Coastal=rowMeans(D[coast]),Drought=D[[drought]],`Air Pollution`=rowMeans(D[ap]))
  H<-apply(raw,2,mm)
  C<-list("Multi-Hazard"=H,Exposure=D[exposure],Sensitivity=D[sensitivity],"Adaptive Capacity"=D[ac])
  ans<-lapply(seq_along(C),function(i) analyse(C[[i]],scenario,names(C)[i],i==1))
  risk<-function(type) {v<-lapply(ans,`[[`,type)
    lack<-1-v[[4]]
    V<-(v[[3]]+lack)/2
    raw<-v[[1]]*v[[2]]*V
    norm<-if(anyNA(raw)) rep(NA_real_,length(raw)) else mm(raw)
    setNames(as.data.frame(cbind(v[[1]],v[[2]],v[[3]],v[[4]],lack,V,raw,norm)),score_names)}
  hybrid<-risk("selected")
  eq<-risk("equal")
  pc<-risk("pca")
  raw<-as.data.frame(raw)
  names(raw)<-c("Heat_Hazard_Raw_R","Coastal_Hazard_Raw_R","Drought_Hazard_Raw_R","Air_Pollution_Hazard_Raw_R")
  H<-as.data.frame(H)
  names(H)<-c("Heat_Hazard_Norm_R","Coastal_Hazard_Norm_R","Drought_Hazard_Norm_R","AP_Hazard_Norm_R")
  scores<-cbind(D[ids],raw,H,hybrid,Risk_Interpretation_Hybrid=riskclass(hybrid[[8]]),CRI_AllEqual_Norm=eq[[8]],CRI_AllPCA_Norm=pc[[8]])
  list(scores=scores,components=ans)
}
res<-list(Original=run(O,"Original"),BuiltUp=run(U,"Built-up"))
all_components<-c(res$Original$components,res$BuiltUp$components)
collect<-function(nm) do.call(rbind,lapply(all_components,`[[`,nm))
Dg<-collect("diag")
W<-collect("weights")
Ev<-collect("eigen")
L<-collect("loadings")
so<-res$Original$scores
su<-res$BuiltUp$scores
stopifnot(isTRUE(all.equal(so$Sensitivity_Hybrid_Norm,su$Sensitivity_Hybrid_Norm)),isTRUE(all.equal(so$Adaptive_Capacity_Hybrid_Norm,su$Adaptive_Capacity_Hybrid_Norm)))
compare<-function(a,b,label) {
  if(anyNA(a)||anyNA(b)) return(data.frame(Comparison=label,Pearson=NA_real_,Spearman=NA_real_,MAE=NA_real_,RMSE=NA_real_,Mean_abs_rank_difference=NA_real_,Top_decile_overlap=NA_integer_,Top_decile_n=ceiling(length(a)*.1),Class_agreement_pct=NA_real_))
  k<-ceiling(length(a)*.1)
  data.frame(Comparison=label,Pearson=cor(a,b),Spearman=cor(a,b,method="spearman"),MAE=mean(abs(a-b)),RMSE=sqrt(mean((a-b)^2)),Mean_abs_rank_difference=mean(abs(rank(-a)-rank(-b))),Top_decile_overlap=length(intersect(order(a,decreasing=TRUE)[seq_len(k)],order(b,decreasing=TRUE)[seq_len(k)])),Top_decile_n=k,Class_agreement_pct=100*mean(riskclass(a)==riskclass(b)))
}
comparison<-rbind(compare(so$CRI_Hybrid_Norm,su$CRI_Hybrid_Norm,"Original vs Built-up"),compare(so$CRI_Hybrid_Norm,so$CRI_AllEqual_Norm,"Original hybrid vs all-equal"),compare(so$CRI_Hybrid_Norm,so$CRI_AllPCA_Norm,"Original hybrid vs all-PCA (diagnostic only)"),compare(su$CRI_Hybrid_Norm,su$CRI_AllEqual_Norm,"Built-up hybrid vs all-equal"),compare(su$CRI_Hybrid_Norm,su$CRI_AllPCA_Norm,"Built-up hybrid vs all-PCA (diagnostic only)"))
paired<-cbind(O[ids],Original_CRI=so$CRI_Hybrid_Norm,BuiltUp_CRI=su$CRI_Hybrid_Norm,Original_Rank=rank(-so$CRI_Hybrid_Norm),BuiltUp_Rank=rank(-su$CRI_Hybrid_Norm),Delta_CRI=su$CRI_Hybrid_Norm-so$CRI_Hybrid_Norm,Original_Class=so$Risk_Interpretation_Hybrid,BuiltUp_Class=su$Risk_Interpretation_Hybrid,Low_coverage=qa$Low_coverage)
export(list(CRI_Original = so, CRI_BuiltUp = su, Paired_CRI = paired,
            Spatial_QA = qa, Method_Decision = Dg, Weights = W,
            Eigenvalues = Ev, PCA_Loadings = L, Comparison = comparison), 66)
