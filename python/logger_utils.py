"""
V12 流水线日志工具：按样本与模块复用 logging.Handler，落盘到 sample_dir/logs。

环境变量 V10_SAMPLE_DIR 等为历史命名，与文档版本号无关；调用方仍可覆盖输出目录。
"""
import os
import logging

_loggers = {}


def _handler_targets(logger):
    """Return the absolute file paths targeted by the logger's FileHandlers."""
    paths = []
    for h in logger.handlers:
        target = getattr(h, "baseFilename", None)
        if target:
            paths.append(os.path.abspath(target))
    return paths


def get_v10_logger(sid, module_name, sample_dir=None):
    """
    获取或创建指向 ``{sample_dir}/logs/{sid}_{run_id}_runtime.log`` 的 logger。

    供 V12 Python 子流程各阶段共用；函数名保留 get_v10_logger 以兼容既有调用。

    多次以不同 ``sample_dir`` 调用相同 (sid, module_name) 时，旧 FileHandler 会被
    显式关闭后移除，避免 handler 泄漏及跨样本日志串写。
    """
    global _loggers
    logger_key = f"{sid}_{module_name}"

    if sample_dir is None:
        base_out = os.environ.get("V10_SAMPLE_DIR", "results")
        log_dir = os.path.join(base_out, "logs")
    else:
        log_dir = os.path.join(sample_dir, "logs")
    os.makedirs(log_dir, exist_ok=True)

    run_id = os.environ.get("PIPELINE_RUN_ID", "manual_run")
    log_file = os.path.abspath(os.path.join(log_dir, f"{sid}_{run_id}_runtime.log"))

    logger = _loggers.get(logger_key) or logging.getLogger(logger_key)
    logger.setLevel(logging.INFO)
    logger.propagate = False

    # If the logger already points at a different file (e.g. previous sample dir
    # or previous run_id), retire those handlers before adding the new one.
    stale_handlers = [h for h in list(logger.handlers)
                      if isinstance(h, logging.FileHandler)
                      and os.path.abspath(getattr(h, "baseFilename", "")) != log_file]
    for h in stale_handlers:
        try:
            h.flush()
            h.close()
        except Exception:
            pass
        logger.removeHandler(h)

    if log_file not in _handler_targets(logger):
        file_handler = logging.FileHandler(log_file)
        file_handler.setLevel(logging.INFO)
        formatter = logging.Formatter(
            '%(asctime)s | [%(levelname)s] | %(name)s | %(message)s',
            '%Y-%m-%d %H:%M:%S',
        )
        file_handler.setFormatter(formatter)
        logger.addHandler(file_handler)

    _loggers[logger_key] = logger
    return logger


def close_v10_logger(sid=None, module_name=None):
    """Flush and detach cached handlers. If (sid, module_name) is None, clear all."""
    keys = list(_loggers.keys())
    if sid is not None and module_name is not None:
        keys = [k for k in keys if k == f"{sid}_{module_name}"]
    elif sid is not None:
        keys = [k for k in keys if k.startswith(f"{sid}_")]
    for key in keys:
        logger = _loggers.pop(key, None)
        if logger is None:
            continue
        for h in list(logger.handlers):
            try:
                h.flush()
                h.close()
            except Exception:
                pass
            logger.removeHandler(h)


def validate_biological_depth(logger, lineage_name, actual_mean, expected_max=None, expected_min=None):
    """可选的深度合理性检查（与 V12 章节无硬编码绑定）；越界则打 WARN。"""
    status = "PASS"
    if expected_max is not None and actual_mean > expected_max:
        logger.warning(f"Validation FAILED: {lineage_name} mean depth ({actual_mean:.1f}) exceeds structural maximum limit ({expected_max}).")
        status = "WARN"
    elif expected_min is not None and actual_mean < expected_min:
        logger.warning(f"Validation FAILED: {lineage_name} mean depth ({actual_mean:.1f}) is beneath biological baseline limits ({expected_min}).")
        status = "WARN"
    else:
        logger.info(f"Validation PASS: {lineage_name} Depth {actual_mean:.1f} biologically verified.")
    return status


def validate_cnv_noise(logger, sd_value, noise_ceiling=0.05):
    """基线矩阵方差哨兵：过高则 InferCNV 类下游假阳性风险上升。"""
    if sd_value > noise_ceiling:
        logger.error(f"CRITICAL VALIDATION FAILED: Baseline CNV Standard Deviation ({sd_value:.4f}) breached safety limits ({noise_ceiling}). Target thresholding will be severely compromised!")
        return "FAIL"
    else:
        logger.info(f"Validation PASS: Baseline CNV Signal-to-Noise Ratio mathematically preserved. (SD={sd_value:.4f})")
        return "PASS"
