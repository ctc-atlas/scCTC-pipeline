# P8 pass 2: INDEPENDENT (non-axis) markers + CD1C+CD14+ DC3 census.
# Addresses advisor: pass-1 markers were axis-defining (circular). Genes here are
# in NEITHER Identity_DC_cDC2 nor Identity_Classical_Mono axis.
suppressMessages({library(Seurat)})
OUT <- Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
plat <- c("WBC-20250821-1"="droplet","WBC-20250821-2"="droplet","WBC-20251124-1"="droplet",
  "WBC-20251203-1"="droplet","WBC-20251203-2"="droplet","WBC-20251204-1"="droplet","WBC-20251204-2"="droplet",
  "RM260414-3"="droplet","RM260414-4"="microwell","RM260417-3"="droplet","RM260417-4"="microwell",
  "RM260420-2"="microwell","RM260421-2"="microwell","RM260423-2"="xingeyuan_v3")
dc_ind <- c("FLT3","ZBTB46","FCGR2B"); mono_ind <- c("MNDA","CSF1R","SERPINA1")
pp <- function(x) if (all(is.na(x))) NA else round(100*mean(x>0,na.rm=TRUE),1)
md_ <- function(x) if (all(is.na(x))) NA else round(median(x,na.rm=TRUE),3)
ind_rows <- list(); dp_rows <- list()
for (sid in names(plat)) {
  f <- file.path(OUT,sid,"processed",paste0(sid,"_normalized.rds")); if(!file.exists(f)) next
  s <- readRDS(f); md <- s@meta.data
  cDC1<-md$Identity_DC_cDC1; cDC2<-md$Identity_DC_cDC2; pDC<-md$Identity_DC_pDC
  axDC <- pmax(cDC1,cDC2,pDC,na.rm=TRUE)
  M <- cbind(md$Identity_T_cell,md$Identity_B_cell,md$Identity_NK_cell,md$Identity_Plasma_Cell,
             md$Identity_Classical_Mono,md$Identity_NonClassical_Mono,axDC,md$Identity_Eosinophil,md$Identity_Basophil)
  colnames(M) <- c("T","B","NK","Plasma","CMono","NCMono","DC","Eos","Baso")
  amax <- colnames(M)[max.col(replace(M,is.na(M),-Inf),ties.method="first")]
  obs <- md$PanLeuko_Class=="Observation"; refmono <- md$PanLeuko_Class=="Ref_Monocyte"
  is_dcapc <- obs & amax=="DC"; dcsub <- ifelse(cDC2>=cDC1 & cDC2>=pDC,"cDC2",ifelse(cDC1>=pDC,"cDC1","pDC"))
  cDC2_called <- is_dcapc & dcsub=="cDC2"
  ex <- tryCatch(t(as.matrix(FetchData(s,vars=c(dc_ind,mono_ind,"CD1C","CD14"),layer="data"))),error=function(e)NULL)
  g <- function(gene,mask) if(is.null(ex)||!gene%in%rownames(ex)) NA else ex[gene,mask]
  ind_rows[[paste0(sid,"_dc")]] <- data.frame(sid=sid,platform=plat[sid],group="cDC2_called",n=sum(cDC2_called),
    FLT3_pos=pp(g("FLT3",cDC2_called)),ZBTB46_pos=pp(g("ZBTB46",cDC2_called)),FCGR2B_pos=pp(g("FCGR2B",cDC2_called)),
    MNDA_pos=pp(g("MNDA",cDC2_called)),CSF1R_pos=pp(g("CSF1R",cDC2_called)),SERPINA1_pos=pp(g("SERPINA1",cDC2_called)),
    FLT3_med=md_(g("FLT3",cDC2_called)),MNDA_med=md_(g("MNDA",cDC2_called)),stringsAsFactors=FALSE)
  ind_rows[[paste0(sid,"_rm")]] <- data.frame(sid=sid,platform=plat[sid],group="Ref_Monocyte",n=sum(refmono),
    FLT3_pos=pp(g("FLT3",refmono)),ZBTB46_pos=pp(g("ZBTB46",refmono)),FCGR2B_pos=pp(g("FCGR2B",refmono)),
    MNDA_pos=pp(g("MNDA",refmono)),CSF1R_pos=pp(g("CSF1R",refmono)),SERPINA1_pos=pp(g("SERPINA1",refmono)),
    FLT3_med=md_(g("FLT3",refmono)),MNDA_med=md_(g("MNDA",refmono)),stringsAsFactors=FALSE)
  # DC3 census: CD1C+ AND CD14+ double positive, where do they land
  if (!is.null(ex) && all(c("CD1C","CD14")%in%rownames(ex))) {
    cd1c<-ex["CD1C",]; cd14<-ex["CD14",]
    dp <- cd1c>0 & cd14>0
    dp_rows[[sid]] <- data.frame(sid=sid,platform=plat[sid],n_cells=nrow(md),
      n_CD1Cp_CD14p=sum(dp),
      pure_cDC2_CD1Cp_CD14neg=sum(cd1c>0 & cd14==0),
      pure_mono_CD14p_CD1Cneg=sum(cd14>0 & cd1c==0),
      dp_obs_argmaxDC=sum(dp & obs & amax=="DC"),
      dp_obs_argmaxCMono=sum(dp & obs & amax=="CMono"),
      dp_refmono=sum(dp & refmono),
      dp_into_cDC2called=sum(dp & cDC2_called),
      cDC2called_total=sum(cDC2_called),
      cDC2called_that_are_dp=sum(cDC2_called & dp),
      stringsAsFactors=FALSE)
  }
  cat(sprintf("[done] %s\n",sid))
}
indres <- do.call(rbind,ind_rows); dpres <- do.call(rbind,dp_rows)
write.csv(indres,"/tmp/p8_independent_markers.csv",row.names=FALSE)
write.csv(dpres,"/tmp/p8_dc3_census.csv",row.names=FALSE)
cat("\n==== INDEPENDENT (non-axis) MARKERS: cDC2_called vs Ref_Monocyte ====\n"); print(indres,row.names=FALSE)
cat("\n==== CD1C+CD14+ DOUBLE-POSITIVE (DC3 overlap) CENSUS ====\n"); print(dpres,row.names=FALSE)
cat("\nP8_PASS2_DONE\n")
