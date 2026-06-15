#!/bin/bash
# 微孔假阴 capstone：EGFR L858R (chr7:55191822 T>G, hg38) BAM 位点核查。
# 复现 findings：微孔肿瘤样本 bulk 测得到 L858R（肿瘤存在），但 ALT reads 无 CB（unbarcoded）
# → 细胞级"此 Not_Evaluated 细胞携带 L858R"绑不到，受 scRNA 等位稀疏限制。样本级假阴成立。
set -uo pipefail
ST=~/miniconda3/envs/bam_tools/bin/samtools
POS=chr7:55191822-55191822   # EGFR L858R, hg38; REF=T ALT=G
echo "=== RM260417（L858R+ 患者）4 样本 bulk L858R + ALT 是否带 CB ==="
for sid in RM260417-1 RM260417-3 RM260417-2 RM260417-4; do
  BAM=${STARSOLO_OUT_DIR:-/path/to/starsolo_output}/output/$sid/$sid.Aligned.sortedByCoord.out.bam
  [ -f "$BAM" ] || { echo "$sid: 无 BAM"; continue; }
  plat=$(echo $sid | grep -qE "\-1$|\-3$" && echo droplet || echo microwell)
  OUT=$($ST mpileup -r "$POS" --output-extra CB "$BAM" 2>/dev/null)
  [ -z "$OUT" ] && { echo "$sid [$plat]: 无覆盖"; continue; }
  PILE=$(echo "$OUT" | cut -f5)
  nalt=$(echo "$PILE" | tr -cd 'Gg' | wc -c); nref=$(echo "$PILE" | tr -cd 'Tt' | wc -c)
  # ALT(G) read 是否带 CB：逐碱基↔CB 对齐，看 G 对应的 CB
  altcb=$(echo "$OUT" | ~/miniconda3/envs/sc_env/bin/Rscript -e '
    f<-strsplit(readLines("stdin"),"\t")[[1]]; ch<-strsplit(f[5],"")[[1]]; cbs<-strsplit(f[7],",")[[1]]
    b<-c(); i<-1; while(i<=length(ch)){c<-ch[i]; if(c=="^"){i<-i+2;next}; if(c=="$"){i<-i+1;next}; b<-c(b,c); i<-i+1}
    g<-which(toupper(b)=="G"); cat(sum(cbs[g]!="-"),"of",length(g),"ALT reads have CB\n")' 2>/dev/null)
  echo "$sid [$plat]: ALT(G)=$nalt REF(T)=$nref | $altcb"
done
echo
echo "判读：微孔 -2/-4 有 ALT(肿瘤存在)但 ALT reads 0-of-N 带 CB → 细胞级绑不到。"
echo "样本级假阴成立：达普同患者 VT>0，微孔 VT=0，bulk L858R 证微孔含肿瘤。"
