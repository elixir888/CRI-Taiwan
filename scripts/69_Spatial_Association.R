# Global and local spatial association, quadrant agreement and boundary sensitivity.
source(file.path(Sys.getenv("CRI_ROOT", unset = "."), "scripts", "common.R"))
require_packages(c("openxlsx", "readxl"))
baseline <- load_baseline()
O <- baseline$O
U <- baseline$U
QA <- baseline$QA
require_packages(c("sf", "spdep"))
flags <- match_rows(O, read_result(67, "Spatial_Flags"))
seed <- 20260831L
B <- 9999L
set.seed(seed)
zipnames <- c("New_Taipei_District_Boundaries.zip", "Taipei_District_Boundaries.zip",
              "Taoyuan_District_Boundaries.zip", "Taichung_District_Boundaries.zip",
              "Tainan_District_Boundaries.zip", "Kaohsiung_District_Boundaries.zip")
zipcities <- c("New Taipei City", "Taipei", "Taoyuan", "Taichung", "Tainan", "Kaohsiung")
# Read the supplied outer archive or its six extracted ZIP files.
shape_dir <- file.path(data_dir, "District_Boundaries")
if (!all(file.exists(file.path(shape_dir, zipnames)))) {
  archive <- file.path(data_dir, "District_Boundaries_6_Municipalities.zip")
  if (!file.exists(archive)) stop("Missing district boundary archive.")
  shape_dir <- tempfile("boundaries_")
  dir.create(shape_dir)
  utils::unzip(archive, exdir = shape_dir)
}
paths <- file.path(shape_dir, zipnames)
stopifnot(all(file.exists(paths)))
readshape <- function(i) {
  td <- tempfile("shape_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE))
  utils::unzip(paths[i], exdir = td)
  sh <- list.files(td, pattern = "[.]shp$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(sh) != 1L) stop("Expected one shapefile in ", zipnames[i])
  g <- sf::st_read(sh, quiet = TRUE, options = "ENCODING=UTF-8")
  stopifnot("TOWNCODE" %in% names(g), !is.na(sf::st_crs(g)))
  g <- sf::st_make_valid(sf::st_transform(g, 3826))
  g <- g["TOWNCODE"]
  g$TOWNCODE <- trimws(as.character(g$TOWNCODE))
  g$ShapeCity <- zipcities[i]
  stopifnot(nrow(g) == expected[zipcities[i]], !anyDuplicated(g$TOWNCODE), !any(sf::st_is_empty(g)))
  g
}
geo <- do.call(rbind, lapply(seq_along(paths), readshape))
target <- as.character(QA$TOWNCODE)
stopifnot(!anyDuplicated(target), !anyDuplicated(geo$TOWNCODE), setequal(target, geo$TOWNCODE))
geo <- geo[match(target, geo$TOWNCODE), ]
stopifnot(all(geo$ShapeCity == O$City))
n <- nrow(O)
system<-ifelse(O$City%in%c('Taipei','New Taipei City','Taoyuan'),'Northern system',ifelse(O$City=='Taichung','Central system','Southern system'))
# Queen graph, projected TWD97 / TM2, snap 1 metre.
nb<-spdep::poly2nb(geo,queen=TRUE,snap=1,row.names=target)
adj<-matrix(0,n,n)
for(i in seq_len(n)){j<-nb[[i]]
  j<-j[j>0L]
  adj[i,j]<-1}
stopifnot(isTRUE(all.equal(adj,t(adj))),all(diag(adj)==0),!any(adj[outer(system,system,'!=')]>0))
if(any(rowSums(adj)==0))warning('Isolated districts retained, no local inference for them.')
geo158 <- sf::st_sf(O[ids], geometry = sf::st_geometry(geo))
# Perimeter proxy includes coastlines; it does not identify omitted county neighbours.
perimeter <- rep(FALSE, n)
for (ss in unique(system)) {
  ii <- which(system == ss)
  u <- sf::st_union(sf::st_geometry(geo158[ii, ]))
  bd <- sf::st_boundary(u)
  perimeter[ii] <- lengths(sf::st_is_within_distance(sf::st_geometry(geo158[ii, ]), bd, dist = 1)) > 0
}
edgeflag <- perimeter
edge_type <- "Outer-perimeter proxy (includes coastlines)"
qaout <- cbind(O[ids], System = system, Neighbours = rowSums(adj), Boundary = edgeflag)
graph_diag<-as.data.frame(do.call(rbind,lapply(unique(system),function(ss){ii<-which(system==ss)
  a<-adj[ii,ii,drop=FALSE]
  data.frame(System=ss,N=length(ii),Links=sum(a)/2,Isolates=sum(rowSums(a)==0),Min_degree=min(rowSums(a)),Max_degree=max(rowSums(a)),Mean_degree=mean(rowSums(a)),Perimeter_N=sum(edgeflag[ii]),Interior_N=sum(!edgeflag[ii]))})))
# Standardized within each system; row-standardized weights, zero row for isolates.
std<-function(x){s<-sqrt(mean((x-mean(x))^2))
  if(s==0)stop('Constant spatial variable')
  (x-mean(x))/s}
perm_p<-function(obs,null,center){(1+sum(abs(null-center)>=abs(obs-center)-1e-12))/(length(null)+1)}
# Cache sampled neighbour index sets by n and degree. Each column is a draw without replacement from n-1.
cache<-new.env(parent=emptyenv())
draw_index<-function(n,k){id<-paste(n,k,sep='_')
  if(!exists(id,cache,inherits=FALSE))assign(id,replicate(B,sample.int(n-1,k)),cache)
  matrix(get(id,cache,inherits=FALSE),nrow=k,ncol=B)}
perms<-new.env(parent=emptyenv())
perm_index<-function(n){id<-as.character(n)
  if(!exists(id,perms,inherits=FALSE))assign(id,replicate(B,sample.int(n)),perms)
  get(id,perms,inherits=FALSE)}
local_global<-function(x,y,ii,label,univ=FALSE){g<-system[ii]
  ans<-list()
  gl<-list()
  for(s in unique(g)){jj<-ii[g==s]
    m<-length(jj)
    if(m<3||sd(x[jj])==0||sd(y[jj])==0)next
    A<-adj[jj,jj,drop=FALSE]
    degree<-rowSums(A)
    w<-A/pmax(degree,1)
    zx<-std(x[jj])
    zy<-std(y[jj])
    lag<-drop(w%*%zy)
    active<-degree>0
    I<-zx*lag
    I[!active]<-NA_real_
    pv<-rep(NA_real_,m)
    cl<-rep('No neighbours',m)
 if(any(active)){pi<-perm_index(m)
      Y<-matrix(zy[pi],nrow=m)
      if(univ){X<-Y
        null<-colSums(X*(w%*%Y))/sum(zx^2)*m/sum(w)}else{null<-drop(crossprod(zx,w%*%Y))/sum(zx^2)*m/sum(w)}
      obs<-sum(zx*lag)/sum(zx^2)*m/sum(w)
      global_p<-perm_p(obs,null,mean(null))
 # For a nonzero focal z, conditional two-sided p depends only on the observed and permuted lag.
 # Test in lag units to avoid focal-magnitude-dependent tolerances. Zero focal is undefined.
 if(!univ)for(k in which(active)){
   if(abs(zx[k])<=1e-12 || abs(lag[k])<=1e-12) cl[k]<-'Undefined' else cl[k]<-if(zx[k]>0&&lag[k]>0)'HH' else if(zx[k]<0&&lag[k]<0)'LL' else if(zx[k]>0&&lag[k]<0)'HL' else 'LH'
   if(abs(zx[k])<=1e-12) next
   other<-zy[-k]
        ind<-draw_index(m,degree[k])
        nul<-colMeans(matrix(other[ind],nrow=degree[k]))
   pv[k]<-min(1,2*min((1+sum(nul>=lag[k]-1e-12))/(B+1),(1+sum(nul<=lag[k]+1e-12))/(B+1)))
 }}else{obs<-global_p<-NA_real_}
 gl[[s]]<-data.frame(Variant=label,System=s,N=m,Isolates=sum(!active),Moran_I=obs,P_Value=global_p,Permutations=B)
 ans[[s]]<-cbind(O[jj,ids],Variant=label,System=s,Neighbours=degree,Focal_Z=zx,Lag_Z=ifelse(active,lag,NA_real_),Local_I=I,P_Value=pv,Quadrant=cl)}
 if(!length(ans))return(NULL)
  loc<-do.call(rbind,ans)
 loc$P_FDR<-NA_real_
  for(ss in unique(loc$System)){jj<-which(loc$System==ss & loc$Neighbours>0)
    if(length(jj))loc$P_FDR[jj]<-p.adjust(loc$P_Value[jj],method='BH',n=length(jj))}
 label_class<-function(p) ifelse(loc$Neighbours==0,'No neighbours',ifelse(loc$Quadrant=='Undefined'|is.na(p),'Undefined',ifelse(p<.05,loc$Quadrant,'NS')))
 loc$Cluster_p05<-label_class(loc$P_Value)
  loc$Cluster_FDR<-label_class(loc$P_FDR)
  list(local=loc,global=do.call(rbind,gl))}
allidx<-seq_len(n)
x<-O[[Rcol]]
y<-O[[Lcol]]
focal<-O[[Hcol]]*O[[Ecol]]*O[[Scol]]
results<-list()
results$Original<-local_global(x,y,allidx,'Original')
results$BuiltUp<-local_global(U[[Rcol]],U[[Lcol]],allidx,'BuiltUp')
results$NoLoAC<-local_global(focal,y,allidx,'NoLoAC_HES')
results$Rank<-local_global(flags$Original_Rank,y,allidx,'Rank_CRI')
results$DropTop1<-local_global(x,y,which(!flags$Top1),'DropTop1')
results$DropTop5<-local_global(x,y,which(!flags$Top5pct),'DropTop5pct')
results$UnivCRI<-local_global(x,x,allidx,'Univariate_CRI',TRUE)
results$UnivLoAC<-local_global(y,y,allidx,'Univariate_LoAC',TRUE)
interior<-which(!edgeflag)
if(length(interior)>=3L)results$Interior<-local_global(x,y,interior,'Interior_only_induced_graph')
results<-Filter(Negate(is.null),results)
local<-do.call(rbind,lapply(results[setdiff(names(results),c('UnivCRI','UnivLoAC'))],`[[`,'local'))
global<-do.call(rbind,lapply(results,`[[`,'global'))
baseline<-results$Original$local
# Compare quadrant signs, not conditional p/FDR labels, across specifications.
# Domain exclusions alter the graph and standardization; report separately from fixed-domain variants.
quadrants<-c('HH','HL','LH','LL')
compare<-function(a,b){ii<-match(key(b),key(a))
  stopifnot(!anyNA(ii))
  a<-a[ii,]
  ok<-a$Quadrant%in%quadrants & b$Quadrant%in%quadrants
  same<-sum(a$Quadrant[ok]==b$Quadrant[ok])
  data.frame(Variant=b$Variant[1],Domain=if(nrow(b)==nrow(baseline))'Fixed domain' else 'Reduced domain / induced graph',N=nrow(b),N_valid_quadrants=sum(ok),N_excluded_undefined_or_isolate=sum(!ok),N_same=same,N_changed=sum(ok)-same,Quadrant_agreement_pct=if(sum(ok))100*same/sum(ok) else NA_real_)}
comps<-do.call(rbind,lapply(results[setdiff(names(results),c('Original','UnivCRI','UnivLoAC'))],function(z)compare(baseline,z$local)))
# Diagnostic only: fixed domain, same LoAC and same W. Conditional p and q equality is mathematical, not robustness evidence.
fixed<-c('BuiltUp','NoLoAC','Rank')
invariance<-do.call(rbind,lapply(fixed,function(nm){b<-match_rows(baseline,results[[nm]]$local)
  stopifnot(isTRUE(all.equal(b$Lag_Z,baseline$Lag_Z,tolerance=1e-12)))
  ok<-is.finite(b$P_Value)&is.finite(baseline$P_Value)
  data.frame(Variant=b$Variant[1],N_matched=nrow(b),N_testable_baseline=sum(is.finite(baseline$P_Value)),N_testable_variant=sum(is.finite(b$P_Value)),Same_testable_set=identical(is.finite(baseline$P_Value),is.finite(b$P_Value)),N_testable_both=sum(ok),Max_abs_p_difference=if(any(ok))max(abs(b$P_Value[ok]-baseline$P_Value[ok]))else NA_real_,Max_abs_q_difference=if(any(ok))max(abs(b$P_FDR[ok]-baseline$P_FDR[ok]))else NA_real_,Interpretation='Conditional p invariant for nonzero focal; q invariant if testable set/family unchanged; not robustness evidence')}))
counts<-as.data.frame(table(Variant=local$Variant,System=local$System,Cluster=local$Cluster_p05))
fdr_counts<-as.data.frame(table(Variant=local$Variant,System=local$System,Cluster=local$Cluster_FDR))
b<-baseline
b$Boundary<-qaout$Boundary[match(key(b),key(qaout))]
edge<-aggregate(cbind(N=rep(1,nrow(b)),Significant=as.integer(b$Cluster_p05%in%c('HH','LL','HL','LH')),FDR=as.integer(b$Cluster_FDR%in%c('HH','LL','HL','LH'))),list(System=b$System,Boundary=b$Boundary),sum)
edge$Definition<-edge_type
edge$Significant_pct<-100*edge$Significant/edge$N
edge$FDR_pct<-100*edge$FDR/edge$N
city_counts<-as.data.frame(table(Variant=local$Variant,City=local$City,Cluster=local$Cluster_p05))
city_fdr<-as.data.frame(table(Variant=local$Variant,City=local$City,Cluster=local$Cluster_FDR))
export(list(Graph_Diagnostics = graph_diag, Spatial_QA = qaout,
            Global_Moran = global, Local_LISA = local, Cluster_Counts = counts,
            Cluster_Counts_FDR = fdr_counts, Cluster_ByCity = city_counts,
            FDR_ByCity = city_fdr, Comparison = comps,
            Conditional_Invariance = invariance, Edge_Sensitivity = edge), 69)
