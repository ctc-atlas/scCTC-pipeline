# scripts/logger_utils.R
# V12 R Logging module — 与 python/logger_utils.py 1:1 映射

get_v10_logger <- function(sid, module_name, sample_dir = NULL) {
  if (!is.null(sample_dir)) {
    log_dir <- file.path(sample_dir, "logs")
  } else {
    log_dir <- "results/logs"
  }
  if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  
  run_id <- Sys.getenv("PIPELINE_RUN_ID")
  if (run_id == "") run_id <- "manual_run"
  
  log_file <- file.path(log_dir, sprintf("%s_%s_%s_runtime.log", sid, module_name, run_id))
  
  # Ensure the file starts properly
  if (!file.exists(log_file)) {
      file.create(log_file)
  }
  
  .write_log <- function(level, msg) {
    timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
    # Matches Python format strictly: %(asctime)s | [%(levelname)s] | %(name)s | %(message)s
    formatted_msg <- sprintf("%s | [%s] | %s_%s | %s\n", timestamp, level, sid, module_name, msg)
    
    cat(formatted_msg, file = log_file, append = TRUE)
    # Output to stdout to keep it alive
    cat(sprintf("[%s] %s\n", level, msg))
  }
  
  return(list(
    info = function(msg) .write_log("INFO", msg),
    warning = function(msg) .write_log("WARNING", msg),
    warn = function(msg) .write_log("WARNING", msg),
    error = function(msg) .write_log("ERROR", msg)
  ))
}
