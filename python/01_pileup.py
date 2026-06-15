"""
V12 §pre: cellsnp-lite pileup + Eagle2 phasing，为 Numbat CNV 分析提供等位基因计数矩阵。

流程：
  1. 发现 BAM 文件（sample_info['bam_path'] → 默认路径 /path/to/scRNA-samples/{sid}/bam/）
  2. 运行 cellsnp-lite，将 SNP 覆盖写入 {sample_dir}/pileup/
  3. 通过 R + Numbat + Eagle2 进行单倍型定相（chr1-22 逐条）
  4. 输出 Numbat 格式的 {sample_dir}/pileup/phased/df_allele.tsv.gz

本模块为幂等操作：
  - 若 cellSNP.base.vcf.gz / .vcf 已存在 → 跳过 cellsnp-lite
  - 若 phased/df_allele.tsv.gz 已存在  → 跳过 phasing

外部依赖：
  - cellsnp-lite（须在 PATH 中）
  - Eagle2（路径来自 config['phasing']['eagle_bin']）
  - Rscript（${HOME}/miniconda3/envs/sc_env/bin/Rscript）
  - R 包：numbat, vcfR, data.table, dplyr, stringr

返回值：
  - 成功：df_allele.tsv.gz 的绝对路径（str）
  - 跳过 / 失败：None
"""
import glob
import gzip
import json
import os
import shutil
import subprocess
import textwrap


def run_pileup(sid, sample_info, config, v10_log, sample_dir):
    """
    cellsnp-lite pileup + Eagle2 phasing 主函数。

    sid        : 样本 ID
    sample_info: 样本元数据 dict（含 matrix_dir；可含 bam_path）
    config     : 全局配置 dict（读取 pileup.* / phasing.*）
    v10_log    : logger（logger_utils.get_v10_logger 产物）
    sample_dir : 样本输出根目录（config_utils.prepare_sample_dir 产物）

    返回 df_allele.tsv.gz 路径（str）或 None（BAM 缺失 / 工具失败 / 输出验证失败）。
    """
    v10_log.info(f"[pileup] Starting pileup+phasing step for {sid}")

    bam_path = _find_bam(sid, sample_info, v10_log)
    if bam_path is None:
        return None

    barcode_file = _find_barcodes(sample_dir, v10_log)
    if barcode_file is None:
        return None

    pileup_dir = os.path.join(sample_dir, "pileup")
    phased_dir = os.path.join(pileup_dir, "phased")
    df_allele_path = os.path.join(phased_dir, "df_allele.tsv.gz")
    vcf_gz = os.path.join(pileup_dir, "cellSNP.base.vcf.gz")
    vcf_plain = os.path.join(pileup_dir, "cellSNP.base.vcf")

    os.makedirs(pileup_dir, exist_ok=True)
    os.makedirs(phased_dir, exist_ok=True)

    has_cached_pileup = any(os.path.exists(path) for path in (df_allele_path, vcf_gz, vcf_plain))
    if has_cached_pileup and not _pileup_hash_matches(sample_dir, pileup_dir):
        v10_log.warning(
            "[pileup] Existing pileup cache is stale or lacks bridge hash; "
            "deleting pileup directory and rebuilding from current bridge barcodes."
        )
        shutil.rmtree(pileup_dir)
        os.makedirs(pileup_dir, exist_ok=True)
        os.makedirs(phased_dir, exist_ok=True)

    if os.path.exists(df_allele_path) and _pileup_hash_matches(sample_dir, pileup_dir):
        v10_log.info(f"[pileup] Phasing cached and bridge hash matches, skipping: {df_allele_path}")
        return df_allele_path

    if os.path.exists(vcf_gz) or os.path.exists(vcf_plain):
        v10_log.info("[pileup] Pileup VCF cached, skipping cellsnp-lite")
    else:
        if not _run_cellsnp(sid, bam_path, barcode_file, pileup_dir, config, v10_log):
            return None

    if not (os.path.exists(vcf_gz) or os.path.exists(vcf_plain)):
        v10_log.error("[pileup] cellSNP.base.vcf(.gz) not found after cellsnp-lite run")
        return None

    variant_count = _count_vcf_records(vcf_gz if os.path.exists(vcf_gz) else vcf_plain)
    if variant_count == 0:
        v10_log.error(
            "[pileup] cellsnp-lite produced an empty pileup VCF (0 variant records). "
            "This usually means the SNP reference VCF does not match the BAM contig / "
            "assembly convention (for example b37-vs-hg38 or chr-prefix mismatch). "
            "Skipping phasing until a compatible SNP VCF is provided."
        )
        return None

    if not _run_phasing_via_r(sid, pileup_dir, phased_dir, df_allele_path, config, v10_log):
        return None

    if not os.path.exists(df_allele_path):
        v10_log.error(f"[pileup] R phasing succeeded but df_allele.tsv.gz absent: {df_allele_path}")
        return None

    _copy_bridge_hash(sample_dir, pileup_dir, v10_log)
    v10_log.info(f"[pileup] Pileup+phasing complete → {df_allele_path}")
    return df_allele_path


def _bridge_hash_path(sample_dir):
    return os.path.join(sample_dir, "bridge", ".bridge_hash")


def _pileup_hash_path(pileup_dir):
    return os.path.join(pileup_dir, ".bridge_hash")


def _pileup_hash_matches(sample_dir, pileup_dir):
    bridge_hash = _bridge_hash_path(sample_dir)
    pileup_hash = _pileup_hash_path(pileup_dir)
    if not os.path.exists(bridge_hash) or not os.path.exists(pileup_hash):
        return False
    with open(bridge_hash, "r", encoding="utf-8") as bf, open(pileup_hash, "r", encoding="utf-8") as pf:
        return bf.read().strip() == pf.read().strip()


def _copy_bridge_hash(sample_dir, pileup_dir, v10_log):
    bridge_hash = _bridge_hash_path(sample_dir)
    if not os.path.exists(bridge_hash):
        v10_log.warning("[pileup] Bridge hash is absent; pileup cache cannot be validated on future runs.")
        return
    for name in (".bridge_hash", ".barcode_hash"):
        shutil.copyfile(bridge_hash, os.path.join(pileup_dir, name))


def _find_bam(sid, sample_info, v10_log):
    bam_path = sample_info.get('bam_path', '')
    if bam_path and os.path.isfile(bam_path):
        v10_log.info(f"[pileup] BAM from sample_info: {bam_path}")
        return bam_path
    if bam_path:
        v10_log.warning(f"[pileup] bam_path in sample_info not accessible: {bam_path}")

    default_bam_dir = os.environ.get("SCRNA_SAMPLES_ROOT", "/path/to/scRNA-samples") + f"/{sid}/bam/"
    if os.path.isdir(default_bam_dir):
        bam_files = sorted(glob.glob(os.path.join(default_bam_dir, "*.bam")))
        if bam_files:
            found = bam_files[0]
            v10_log.info(f"[pileup] BAM discovered at default location: {found}")
            return found

    starsolo_candidates = sorted(glob.glob(
        os.environ.get("STARSOLO_OUT_DIR", "/path/to/starsolo_output") + f"/output/{sid}/*Aligned.sortedByCoord.out.bam"
    ))
    if starsolo_candidates:
        found = starsolo_candidates[0]
        v10_log.info(f"[pileup] BAM discovered in STARsolo batch output: {found}")
        return found

    v10_log.warning(
        f"[pileup] No BAM file found for {sid} "
        f"(checked sample_info, {default_bam_dir}, and /path/to/starsolo_output/output/{sid}); "
        "skipping pileup step"
    )
    return None


def _find_barcodes(sample_dir, v10_log):
    bridge_dir = os.path.join(sample_dir, "bridge")
    for fname in ("barcodes.tsv.gz", "barcodes.tsv"):
        fpath = os.path.join(bridge_dir, fname)
        if os.path.exists(fpath):
            v10_log.info(f"[pileup] Barcode file (delayed-QC bridge): {fpath}")
            return fpath

    v10_log.error(
        f"[pileup] No delayed-QC barcode file found in bridge ({bridge_dir}). "
        "Pileup must use post-QC bridge barcodes derived from raw-matrix Phase 0; "
        "platform filtered barcodes are forbidden."
    )
    return None


def _run_cellsnp(sid, bam_path, barcode_file, pileup_dir, config, v10_log):
    pu_cfg = config.get('pileup', {})
    snp_vcf = pu_cfg.get(
        'snp_vcf',
        '/path/to/references/numbat/snp_vcf/'
        'genome1K.phase3.SNP_AF5e2.chr1toX.hg38.chr_prefix.vcf.gz',
    )
    ncores = int(pu_cfg.get('ncores', 8))
    min_count = int(pu_cfg.get('min_count', 0))
    min_maf = float(pu_cfg.get('min_maf', 0))

    cmd = [
        'cellsnp-lite',
        '-s', bam_path,
        '-b', barcode_file,
        '-O', pileup_dir,
        '-R', snp_vcf,
        '-p', str(ncores),
        '--minMAF', str(min_maf),
        '--minCOUNT', str(min_count),
        '--gzip',
    ]

    v10_log.info(f"[pileup] cellsnp-lite command: {' '.join(cmd)}")

    try:
        result = subprocess.run(cmd, check=False, capture_output=True, text=True)
    except FileNotFoundError:
        v10_log.error(
            "[pileup] cellsnp-lite not found in PATH; "
            "install cellsnp-lite (conda install -c bioconda cellsnp-lite) and retry"
        )
        return False

    if result.stdout:
        for line in result.stdout.strip().splitlines()[-20:]:
            v10_log.info(f"[cellsnp] {line}")
    if result.stderr:
        for line in result.stderr.strip().splitlines()[-20:]:
            v10_log.info(f"[cellsnp stderr] {line}")

    if result.returncode != 0:
        v10_log.error(
            f"[pileup] cellsnp-lite failed (rc={result.returncode}); "
            f"last stderr: {result.stderr[-1000:]}"
        )
        return False

    v10_log.info(f"[pileup] cellsnp-lite pileup complete → {pileup_dir}")
    return True


def _count_vcf_records(vcf_path):
    opener = gzip.open if vcf_path.endswith(".gz") else open
    with opener(vcf_path, "rt") as handle:
        for line in handle:
            if not line.startswith("#"):
                return 1
    return 0


def _run_phasing_via_r(sid, pileup_dir, phased_dir, df_allele_path, config, v10_log):
    """
    通过 R（Numbat + Eagle2）对 pileup VCF 进行单倍型定相。

    流程（匹配 PoC run_numbat_poc.R Step 1-3）：
      1. vcfR::read.vcfR → numbat:::genotype() 产生逐染色体 VCF
      2. Eagle2 逐 chr（1-22）定相
      3. numbat:::preprocess_allele() → df_allele → 写出 df_allele.tsv.gz

    返回 True（成功）/ False（失败）。
    """
    ph_cfg = config.get('phasing', {})
    panel_dir = ph_cfg.get(
        'panel_dir', '/path/to/references/numbat/1000G_hg38/1000G_hg38'
    )
    eagle_bin = ph_cfg.get(
        'eagle_bin',
        '/path/to/references/numbat/eagle2/Eagle_v2.4.1/eagle',
    )
    gmap_file = ph_cfg.get(
        'gmap_file',
        '/path/to/references/numbat/eagle2/Eagle_v2.4.1/tables/'
        'genetic_map_hg38_withX.txt.gz',
    )
    ncores = int(ph_cfg.get('ncores', config.get('pileup', {}).get('ncores', 8)))

    rscript = '${HOME}/miniconda3/envs/sc_env/bin/Rscript'
    if not os.path.isfile(rscript):
        v10_log.error(
            f"[pileup] Rscript not found at {rscript}; "
            "cannot run Eagle2 phasing"
        )
        return False

    conda_bin = os.path.dirname(rscript)

    r_header = (
        "Sys.setenv(PATH = paste0(" + json.dumps(conda_bin) +
        ", ':', Sys.getenv('PATH')))\n"
        "sid            <- " + json.dumps(sid) + "\n"
        "pu_dir         <- " + json.dumps(pileup_dir) + "\n"
        "phase_dir      <- " + json.dumps(phased_dir) + "\n"
        "df_allele_path <- " + json.dumps(df_allele_path) + "\n"
        "panel_dir      <- " + json.dumps(panel_dir) + "\n"
        "eagle_bin      <- " + json.dumps(eagle_bin) + "\n"
        "gmap_file      <- " + json.dumps(gmap_file) + "\n"
        "ncores         <- " + str(ncores) + "\n"
        "label          <- sid\n"
    )

    r_body = textwrap.dedent(r"""
        suppressPackageStartupMessages({
          library(numbat)
          library(data.table)
          library(dplyr)
          library(Matrix)
          library(vcfR)
          library(stringr)
        })
        data("gtf_hg38", package = "numbat", envir = environment())

        # ── Step 1: 读 pileup VCF & 产生逐染色体 VCF（供 Eagle2 使用）─────────

        vcf_gz    <- file.path(pu_dir, "cellSNP.base.vcf.gz")
        vcf_plain <- file.path(pu_dir, "cellSNP.base.vcf")
        vcf_file  <- if (file.exists(vcf_gz)) vcf_gz else vcf_plain

        if (!file.exists(vcf_file)) {
          stop(paste("[pileup.R] Pileup VCF not found:", vcf_file))
        }

        cat(sprintf("[pileup.R] Reading pileup VCF: %s\n", vcf_file))
        vcf <- vcfR::read.vcfR(vcf_file, verbose = FALSE)
        cat(sprintf("[pileup.R] Variants in pileup VCF: %d\n", nrow(vcf@fix)))

        # Strip chr prefix if present (Eagle2 reference BCFs use chr-prefixed names)
        vcf@fix[, 1] <- gsub("^chr", "", vcf@fix[, 1])

        numbat:::genotype(
          label      = label,
          samples    = label,
          vcfs       = list(vcf),
          outdir     = phase_dir,
          chr_prefix = TRUE
        )
        cat("[pileup.R] Per-chromosome VCFs created\n")

        # ── Step 2: Eagle2 phasing (chr1-22) ──────────────────────────────────

        phasing_log_path <- file.path(phase_dir, "eagle2_phasing.log")
        ph_log_con       <- file(phasing_log_path, "w")

        for (chr in 1:22) {
          vcf_target <- file.path(phase_dir, sprintf("%s_chr%d.vcf.gz", label, chr))
          vcf_ref    <- file.path(panel_dir, sprintf("chr%d.genotypes.bcf", chr))
          out_prefix <- file.path(phase_dir, sprintf("%s_chr%d.phased", label, chr))

          if (!file.exists(vcf_target)) {
            cat(sprintf("[pileup.R] chr%d: per-chr VCF absent, skipping Eagle2\n", chr))
            next
          }

          cmd <- paste(
            eagle_bin,
            sprintf("--numThreads %d", ncores),
            sprintf("--vcfTarget %s", vcf_target),
            sprintf("--vcfRef %s", vcf_ref),
            sprintf("--geneticMapFile=%s", gmap_file),
            sprintf("--outPrefix %s", out_prefix),
            "2>&1"
          )

          cat(sprintf("[pileup.R] Eagle2 phasing chr%d...\n", chr))
          t0  <- proc.time()["elapsed"]
          ret <- system(cmd, intern = TRUE)
          dt  <- round(proc.time()["elapsed"] - t0, 1)

          writeLines(c(sprintf("=== chr%d ===", chr), ret, ""), ph_log_con)

          phased_out <- paste0(out_prefix, ".vcf.gz")
          if (file.exists(phased_out)) {
            cat(sprintf("[pileup.R] chr%d phased OK (%.1fs)\n", chr, dt))
          } else {
            warning(sprintf("[pileup.R] Eagle2 output missing for chr%d", chr))
          }
        }

        close(ph_log_con)
        cat("[pileup.R] Eagle2 phasing step complete\n")

        # ── Step 3: preprocess_allele → df_allele ─────────────────────────────

        vcf_phased_list <- lapply(1:22, function(chr) {
          f <- file.path(phase_dir, sprintf("%s_chr%d.phased.vcf.gz", label, chr))
          if (file.exists(f)) {
            fread(f, skip = "#CHROM") %>%
              rename(CHROM = `#CHROM`) %>%
              mutate(CHROM = str_remove(CHROM, "^chr"))
          } else {
            NULL
          }
        })
        vcf_phased_list <- Filter(Negate(is.null), vcf_phased_list)

        if (length(vcf_phased_list) == 0) {
          stop("[pileup.R] No phased VCFs produced; cannot build df_allele")
        }

        vcf_phased <- do.call(rbind, vcf_phased_list)
        vcf_phased <- vcf_phased %>%
          mutate(CHROM = factor(CHROM, unique(CHROM)))
        cat(sprintf("[pileup.R] Phased SNPs total: %d\n", nrow(vcf_phased)))

        # Read base pileup VCF (prefer .gz)
        vcf_pu_file <- if (file.exists(file.path(pu_dir, "cellSNP.base.vcf.gz"))) {
          file.path(pu_dir, "cellSNP.base.vcf.gz")
        } else {
          file.path(pu_dir, "cellSNP.base.vcf")
        }
        vcf_pu <- fread(vcf_pu_file, skip = "#CHROM") %>%
          rename(CHROM = `#CHROM`) %>%
          mutate(CHROM = str_remove(CHROM, "^chr"))

        AD <- readMM(file.path(pu_dir, "cellSNP.tag.AD.mtx"))
        DP <- readMM(file.path(pu_dir, "cellSNP.tag.DP.mtx"))

        # cellsnp-lite may produce cellSNP.samples.tsv or cellSNP.cells.tsv
        bc_candidates <- c(
          file.path(pu_dir, "cellSNP.samples.tsv"),
          file.path(pu_dir, "cellSNP.cells.tsv")
        )
        bc_file <- bc_candidates[file.exists(bc_candidates)][1]
        if (is.na(bc_file)) {
          stop("[pileup.R] Barcode file (cellSNP.samples.tsv / cellSNP.cells.tsv) not found")
        }
        barcodes <- fread(bc_file, header = FALSE)$V1
        cat(sprintf("[pileup.R] Pileup: %d SNPs x %d cells\n", nrow(vcf_pu), length(barcodes)))

        # Genetic map (columns: CHROM POS rate cM)
        genetic_map <- fread(gmap_file) %>%
          setNames(c("CHROM", "POS", "rate", "cM")) %>%
          dplyr::group_by(CHROM) %>%
          dplyr::mutate(
            start = POS,
            end   = c(POS[2:dplyr::n()], POS[dplyr::n()])
          ) %>%
          dplyr::ungroup()

        df_allele <- numbat:::preprocess_allele(
          sample     = label,
          vcf_pu     = vcf_pu,
          vcf_phased = vcf_phased,
          AD         = AD,
          DP         = DP,
          barcodes   = barcodes,
          gtf        = gtf_hg38,
          gmap       = genetic_map
        ) %>%
          filter(GT %in% c("1|0", "0|1"))

        cat(sprintf(
          "[pileup.R] df_allele: %d entries, %d cells, %d unique SNPs\n",
          nrow(df_allele),
          length(unique(df_allele$cell)),
          length(unique(df_allele$snp_id))
        ))

        fwrite(df_allele, df_allele_path, sep = "\t")
        cat(sprintf("[pileup.R] df_allele saved: %s\n", df_allele_path))
    """)

    r_script = r_header + r_body

    r_script_path = os.path.join(phased_dir, "_run_phasing.R")
    with open(r_script_path, 'w', encoding='utf-8') as fh:
        fh.write(r_script)

    v10_log.info(f"[pileup] R phasing script written: {r_script_path}")
    v10_log.info(f"[pileup] Invoking Rscript: {rscript} --vanilla {r_script_path}")

    try:
        result = subprocess.run(
            [rscript, '--vanilla', r_script_path],
            check=False,
            capture_output=True,
            text=True,
        )
    except FileNotFoundError:
        v10_log.error(f"[pileup] Rscript binary inaccessible: {rscript}")
        return False

    for line in result.stdout.strip().splitlines():
        v10_log.info(f"[R] {line}")
    for line in result.stderr.strip().splitlines()[-50:]:
        v10_log.warning(f"[R stderr] {line}")

    if result.returncode != 0:
        v10_log.error(
            f"[pileup] R phasing script failed (rc={result.returncode}); "
            f"inspect {r_script_path} and the log above for details"
        )
        return False

    v10_log.info("[pileup] R phasing script completed successfully")
    return True
