# P8 feasibility: cDC2 <-> monocyte overlap (GO/NO-GO evidence)
# Per lessons §0.1 (>=3 samples x 2 platforms), §0.2 (Ref_Monocyte control floor),
# §0.5 (ROI counts). Advisor: Ref_Monocyte = contamination FLOOR (NO-GO-only);
# decisive layer = canonical marker co-expression; separability = mode vs mono tail.
suppressMessages({library(Seurat)})
OUT <- Sys.getenv("SCRNA_ANA_OUT_DIR", "/path/to/scRNA-results")
plat <- c(
  "WBC-20250821-1"="droplet","WBC-20250821-2"="droplet","WBC-20251124-1"="droplet",
  "WBC-20251203-1"="droplet","WBC-20251203-2"="droplet","WBC-20251204-1"="droplet","WBC-20251204-2"="droplet",
  "RM260414-3"="droplet","RM260414-4"="microwell","RM260417-3"="droplet","RM260417-4"="microwell",
  "RM260420-2"="microwell","RM260421-2"="microwell","RM260423-2"="xingeyuan_v3")
cdc2_mk <- c("CD1C","FCER1A","CLEC10A"); mono_mk <- c("CD14","S100A8","S100A9","LYZ","VCAN","FCN1")
ax9 <- c(T="Identity_T_cell",B="Identity_B_cell",NK="Identity_NK_cell",Plasma="Identity_Plasma_Cell",
         CMono="Identity_Classical_Mono",NCMono="Identity_NonClassical_Mono",DC="__DC__",
         Eos="Identity_Eosinophil",Baso="Identity_Basophil")
pctpos <- function(x) round(100*mean(x>0, na.rm=TRUE),1)
med    <- function(x) round(median(x, na.rm=TRUE),3)
q      <- function(x,p) round(as.numeric(quantile(x,p,na.rm=TRUE)),3)
rows <- list(); mk_rows <- list()
for (sid in names(plat)) {
  f <- file.path(OUT,sid,"processed",paste0(sid,"_normalized.rds"))
  if (!file.exists(f)) { cat(sprintf("[skip] %s no rds\n",sid)); next }
  s <- readRDS(f); md <- s@meta.data
  need <- c("Identity_DC_cDC1","Identity_DC_cDC2","Identity_DC_pDC","PanLeuko_Class",unname(ax9[ax9!="__DC__"]))
  if (!all(need %in% colnames(md))) { cat(sprintf("[skip] %s missing cols\n",sid)); next }
  cDC1<-md$Identity_DC_cDC1; cDC2<-md$Identity_DC_cDC2; pDC<-md$Identity_DC_pDC
  axDC <- pmax(cDC1,cDC2,pDC,na.rm=TRUE)
  M <- cbind(md$Identity_T_cell,md$Identity_B_cell,md$Identity_NK_cell,md$Identity_Plasma_Cell,
             md$Identity_Classical_Mono,md$Identity_NonClassical_Mono,axDC,md$Identity_Eosinophil,md$Identity_Basophil)
  colnames(M) <- names(ax9)
  amax <- colnames(M)[max.col(replace(M,is.na(M),-Inf), ties.method="first")]
  obs <- md$PanLeuko_Class=="Observation"
  refmono <- md$PanLeuko_Class=="Ref_Monocyte"
  is_dcapc <- obs & amax=="DC"
  dcsub <- ifelse(cDC2>=cDC1 & cDC2>=pDC,"cDC2", ifelse(cDC1>=pDC,"cDC1","pDC"))
  cDC2_called <- is_dcapc & dcsub=="cDC2"
  cDC1_called <- is_dcapc & dcsub=="cDC1"; pDC_called <- is_dcapc & dcsub=="pDC"
  # expression
  expr <- tryCatch(t(as.matrix(FetchData(s, vars=c(cdc2_mk,mono_mk), layer="data"))), error=function(e) NULL)
  getg <- function(g, mask) if (is.null(expr)||!g %in% rownames(expr)) NA else expr[g, mask]
  margin_dcapc <- (cDC2 - md$Identity_Classical_Mono)[is_dcapc]
  rows[[sid]] <- data.frame(
    sid=sid, platform=plat[sid], n_cells=nrow(md), n_obs=sum(obs), n_refmono=sum(refmono),
    n_DCAPC=sum(is_dcapc), n_cDC2=sum(cDC2_called), n_cDC1=sum(cDC1_called), n_pDC=sum(pDC_called),
    cDC2_pct_of_obs=round(100*sum(cDC2_called)/max(sum(obs),1),2),
    # separability: cDC2-ClassicalMono margin in DC_APC pool
    margin_q10=q(margin_dcapc,.10), margin_q50=q(margin_dcapc,.50), margin_q90=q(margin_dcapc,.90),
    # floor: cDC2 axis in Ref_Monocyte vs in cDC2-called
    refmono_cDC2_q50=med(cDC2[refmono]), refmono_cDC2_q90=q(cDC2[refmono],.90),
    cDC2called_cDC2_q50=med(cDC2[cDC2_called]),
    # floor ratio (supporting only): refmono where cDC2 axis > ClassicalMono
    refmono_cDC2gtMono_pct=round(100*mean((cDC2>md$Identity_Classical_Mono)[refmono],na.rm=TRUE),1),
    stringsAsFactors=FALSE)
  # marker co-expression: cDC2-called vs Ref_Monocyte (decisive layer)
  mkr <- function(grp,mask){
    data.frame(sid=sid,group=grp,n=sum(mask),
      CD1C_pos=pctpos(getg("CD1C",mask)), FCER1A_pos=pctpos(getg("FCER1A",mask)), CLEC10A_pos=pctpos(getg("CLEC10A",mask)),
      CD14_pos=pctpos(getg("CD14",mask)), S100A8_pos=pctpos(getg("S100A8",mask)), LYZ_pos=pctpos(getg("LYZ",mask)),
      CD1C_med=med(getg("CD1C",mask)), CD14_med=med(getg("CD14",mask)), S100A8_med=med(getg("S100A8",mask)),
      stringsAsFactors=FALSE)}
  mk_rows[[paste0(sid,"_dc")]] <- mkr("cDC2_called", cDC2_called)
  mk_rows[[paste0(sid,"_rm")]] <- mkr("Ref_Monocyte", refmono)
  cat(sprintf("[done] %s\n", sid))
}
res <- do.call(rbind, rows); mkres <- do.call(rbind, mk_rows)
write.csv(res, "/tmp/p8_counts.csv", row.names=FALSE)
write.csv(mkres, "/tmp/p8_markers.csv", row.names=FALSE)
cat("\n==== PER-SAMPLE COUNTS + SEPARABILITY ====\n"); print(res, row.names=FALSE)
cat("\n==== MARKER CO-EXPRESSION (cDC2_called vs Ref_Monocyte) ====\n"); print(mkres, row.names=FALSE)
cat("\nP8_ANALYSIS_DONE\n")
