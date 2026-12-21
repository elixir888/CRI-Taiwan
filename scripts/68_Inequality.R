# Gini, Dagum decomposition, Theil T and resampling analyses.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages(c("openxlsx", "readxl"))
baseline <- load_baseline()
O <- baseline$O
U <- baseline$U
QA <- baseline$QA
X <- match_rows(O, read_result(67, "Variant_Scores"))
seed<-68029L
B<-2000L
P<-4999L
set.seed(seed)
# Pairwise absolute differences, frequency/population weights normalized to 1.
# Dagum net between term uses the absolute difference of group means; transvariation is residual cross-group absolute dispersion.
dagum<-function(x,g,w=rep(1,length(x))) {
 stopifnot(length(x)==length(g),length(x)==length(w),all(is.finite(x)),all(x>=0),all(w>0))
  w<-w/sum(w)
  mu<-sum(w*x)
  if(mu<=0) return(setNames(c(0,0,0,0,NA,NA,NA),c('Gini','Within','Net_Between','Transvariation','Within_Pct','Net_Between_Pct','Transvariation_Pct')))
  groups<-split(seq_along(x),g)
  within<-between<-trans<-0
 for(i in seq_along(groups)){a<-groups[[i]]
    wa<-w[a]
    xa<-x[a]
    within<-within+sum(outer(wa,wa)*abs(outer(xa,xa,'-')))/(2*mu)
  if(i<length(groups))for(j in (i+1):length(groups)){b<-groups[[j]]
      wb<-w[b]
      xb<-x[b]
      cross<-sum(outer(wa,wb)*abs(outer(xa,xb,'-')))/mu
      net<-sum(wa)*sum(wb)*abs(sum(wa*xa)/sum(wa)-sum(wb*xb)/sum(wb))/mu
      between<-between+net
      trans<-trans+cross-net}}
 G<-within+between+trans
  direct<-sum(outer(w,w)*abs(outer(x,x,'-')))/(2*mu)
  stopifnot(abs(G-direct)<1e-10)
 c(Gini=G,Within=within,Net_Between=between,Transvariation=trans,Within_Pct=if(G>0)100*within/G else NA_real_,Net_Between_Pct=if(G>0)100*between/G else NA_real_,Transvariation_Pct=if(G>0)100*trans/G else NA_real_)
}
metrics<-c(H=Hcol,E=Ecol,S=Scol,LoAC=Lcol,V=Vcol,CRI=Rawcol,AC=Acol)
city<-O$City
pop<-QA[['Population 2023']]
stopifnot(all(pop>0))
table3<-list()
origin<-list()
boot<-list()
perm<-list()
cityg<-list()
weighted<-list()
indices<-split(seq_len(nrow(O)),city)
# Stratified district resampling keeps municipality sizes fixed. These are descriptive resampling intervals, not sampling-design inference.
bootids<-replicate(B,unlist(lapply(indices,function(i) sample(i,length(i),replace=TRUE)),use.names=FALSE))
permlabels<-replicate(P,sample(city))
for(nm in names(metrics)){x<-O[[metrics[[nm]]]]
  a<-dagum(x,city)
  table3[[nm]]<-data.frame(Component=nm,as.list(a))
  weighted[[nm]]<-data.frame(Component=nm,as.list(dagum(x,city,pop)))
 for(kind in c('As used','Minimum zero','Positive floor 0.01')){xx<-switch(kind,'As used'=x,'Minimum zero'=mm(x),'Positive floor 0.01'=.01+.99*mm(x))
    aa<-if(kind=='As used'||(kind=='Minimum zero'&&min(x)==0))a else dagum(xx,city)
    origin[[paste(nm,kind)]]<-data.frame(Component=nm,Scaling=kind,as.list(aa))}
 # All components, one shared set of bootstrap and permutation draws.
 bb<-vapply(seq_len(B),function(j){i<-bootids[,j]
    dagum(x[i],city[i])},a)
  qs<-t(apply(bb,1,quantile,c(.025,.975),na.rm=TRUE))
  boot[[nm]]<-data.frame(Component=nm,Statistic=names(a),Estimate=as.numeric(a),Lower=qs[,1],Upper=qs[,2],row.names=NULL)
 distmat<-abs(outer(x,x,'-'))
  denom<-sum(distmat)
  pp<-vapply(seq_len(P),function(j)100*sum(distmat[outer(permlabels[,j],permlabels[,j],'==')])/denom,numeric(1))
  obs<-a['Within_Pct']
  perm[[nm]]<-data.frame(Component=nm,Observed=unname(obs),Null_Mean=mean(pp),Null_Lower=quantile(pp,.025,names=FALSE),Null_Upper=quantile(pp,.975,names=FALSE),P_Lower=(1+sum(pp<=obs))/(P+1),P_Upper=(1+sum(pp>=obs))/(P+1))
 for(g in names(indices)){ii<-indices[[g]]
    gg<-dagum(x[ii],rep(g,length(ii)))['Gini']
    ggboot<-vapply(seq_len(B),function(j){i<-bootids[,j]
      i<-i[city[i]==g]
      if(mean(x[i])<=0) return(NA_real_)
      dagum(x[i],rep(g,length(i)))['Gini']},numeric(1))
    cityg[[paste(nm,g)]]<-data.frame(Component=nm,City=g,N=length(ii),Gini=unname(gg),Lower=quantile(ggboot,.025,na.rm=TRUE,names=FALSE),Upper=quantile(ggboot,.975,na.rm=TRUE,names=FALSE))}}
# Theil T decomposes exactly with group shares of total index; raw CRI, zeros contribute 0.
theil<-function(x,g,w=rep(1,length(x))){w<-w/sum(w)
  mu<-sum(w*x)
  r<-x/mu
  pos<-r>0
  T<-sum(w[pos]*r[pos]*log(r[pos]))
  within<-between<-0
  for(i in split(seq_along(x),g)){p<-sum(w[i])
    m<-sum(w[i]*x[i])/p
    if(m>0){q<-p*m/mu
      rr<-x[i]/m
      j<-rr>0
      within<-within+q*sum(w[i][j]/p*rr[j]*log(rr[j]))
      between<-between+q*log(m/mu)}}
  stopifnot(abs(T-within-between)<1e-9)
  c(Theil_T=T,Within=within,Between=between)}
tt<-rbind(data.frame(Weighting='District',as.list(theil(O[[Rawcol]],city))),data.frame(Weighting='Population',as.list(theil(O[[Rawcol]],city,pop))))
vars<-c(list(Baseline=O[[Rawcol]],BuiltUp=U[[Rawcol]]),setNames(lapply(c('Additive','Geometric','Log_density','Floor_001','Floor_005','Top_removed'),function(nm) X[[paste0(nm,'_Raw')]]),c('Additive','Geometric','Log_density','Floor_001','Floor_005','Top_removed')))
vg<-do.call(rbind,lapply(names(vars),function(nm){x<-vars[[nm]]
  i<-is.finite(x)
  aa<-if(nm=='Baseline')as.list(table3[['CRI']][,-1,drop=FALSE]) else as.list(dagum(x[i],city[i]))
  data.frame(Variant=nm,N=sum(i),aa,Theil_T=if(nm=='Baseline')tt$Theil_T[1] else unname(theil(x[i],city[i])['Theil_T']))}))
# Matched baseline for top-removal comparison.
i<-is.finite(X$Top_removed_Raw)
vg<-rbind(vg,data.frame(Variant='Baseline_matched_157',N=sum(i),as.list(dagum(O[[Rawcol]][i],city[i])),Theil_T=unname(theil(O[[Rawcol]][i],city[i])['Theil_T'])))
lorenz<-do.call(rbind,lapply(names(metrics),function(nm){x<-sort(O[[metrics[[nm]]]])
  data.frame(Component=nm,District_Share=0:length(x)/length(x),Index_Share=c(0,cumsum(x)/sum(x)))}))
citylor<-do.call(rbind,lapply(names(indices),function(g){x<-sort(O[[Rawcol]][indices[[g]]])
  data.frame(City=g,District_Share=0:length(x)/length(x),Index_Share=if(sum(x)>0)c(0,cumsum(x)/sum(x)) else rep(NA_real_,length(x)+1))}))
export(list(Table3_Dagum = do.call(rbind, table3), Population_Weighted = do.call(rbind, weighted),
            Scaling_Sensitivity = do.call(rbind, origin), Bootstrap_Intervals = do.call(rbind, boot),
            City_Label_Null = do.call(rbind, perm), City_Gini = do.call(rbind, cityg),
            Theil_T = tt, Aggregation_Inequality = vg, Lorenz_Data = lorenz,
            Lorenz_By_City = citylor), 68)
