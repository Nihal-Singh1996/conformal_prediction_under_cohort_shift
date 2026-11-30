# Downloading the curatedMetagenomicData tables for CRC from Bioconductor's ExperimentHub.

OUT_DIR = file.path(getwd(), "crc_raw")
DATA_TYPES = c("relative_abundance", "pathway_abundance")

STUDIES = NULL     
COMPRESS = FALSE    

# Install ExperimentHub which is only available in R.
lib = Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))
options(install.packages.compile.from.source = "never",
        repos = c(CRAN = "https://cloud.r-project.org"),
        timeout = 1200)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = lib)
if (!requireNamespace("ExperimentHub", quietly = TRUE)) {
  BiocManager::install("ExperimentHub", lib = lib, ask = FALSE, update = FALSE)
}
# if (!requireNamespace("ExperimentHub", quietly = TRUE)) {
#   stop("ExperimentHub did not install. Scroll up to the FIRST red 'ERROR' line and send it for help.",
#        call. = FALSE)
# }

suppressPackageStartupMessages(library(ExperimentHub))
setExperimentHubOption("ASK", FALSE)

bioc = as.character(BiocManager::version())

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

branch = paste0("RELEASE_", sub(".", "_", bioc, fixed = TRUE))
meta_url <- sprintf(
  "https://raw.githubusercontent.com/waldronlab/curatedMetagenomicData/%s/data/sampleMetadata.rda", branch)
meta_file <- file.path(tempdir(), "sampleMetadata.rda")
download.file(meta_url, meta_file, mode = "wb", quiet = TRUE)
e = new.env()
load(meta_file, envir = e)
sampleMetadata = e[["sampleMetadata"]]
write.csv(sampleMetadata, file.path(OUT_DIR, "sampleMetadata_all.csv"), row.names = FALSE)

# message("sampleMetadata: ", nrow(sampleMetadata), " samples x ", ncol(sampleMetadata),
#         " columns, from ", length(unique(sampleMetadata$study_name)), " studies")

if (is.null(STUDIES)) {
  is_crc <- sampleMetadata$body_site == "stool" & sampleMetadata$study_condition %in% "CRC"
  STUDIES <- sort(unique(sampleMetadata$study_name[is_crc]))
}
message("Studies: ", paste(STUDIES, collapse = ", "))

# Finding the latest files on ExperimentHub for each cohort/study
eh = ExperimentHub()
cmd = query(eh, "curatedMetagenomicData")
res = data.frame(id = names(cmd), title = cmd$title, stringsAsFactors = FALSE)
parts = strsplit(res$title, ".", fixed = TRUE)
res$date = vapply(parts, `[`, "", 1)
res$study = vapply(parts, `[`, "", 2)
res$data_type = vapply(parts, function(p) paste(p[-(1:2)], collapse = "."), "")
res= res[res$study %in% STUDIES & res$data_type %in% DATA_TYPES, ]
res= res[order(res$study, res$data_type, res$date, decreasing = c(FALSE, FALSE, TRUE), method = "radix"), ]
res=res[!duplicated(res[c("study", "data_type")]), ]  

not_found <- setdiff(outer(STUDIES, DATA_TYPES, paste, sep = " / "), paste(res$study, res$data_type, sep = " / "))
if (length(not_found)) warning("Not on ExperimentHub: ", paste(not_found, collapse = ", "))
write.csv(res, file.path(OUT_DIR, "resources.csv"), row.names = FALSE)


res$features = NA_integer_
res$samples = NA_integer_
for (i in seq_len(nrow(res))) {
  #message(sprintf("[%d/%d] %s", i, nrow(res), res$title[i]))
  path = cache(cmd[res$id[i]])          
  e = new.env()
  load(path, envir = e)
  mat = e[[ls(e)[1]]]                 
  
  study_dir = file.path(OUT_DIR, res$study[i])
  dir.create(study_dir, showWarnings = FALSE)
  out = file.path(study_dir, paste0(res$data_type[i], if (COMPRESS) ".csv.gz" else ".csv"))
  con = if (COMPRESS) gzfile(out, "w") else file(out, "w")
  write.csv(data.frame(feature = rownames(mat), mat, check.names = FALSE), con, row.names = FALSE)
  close(con)
  
  res$features[i] = nrow(mat)
  res$samples[i] = ncol(mat)
  rm(mat, e); invisible(gc())
}
write.csv(res, file.path(OUT_DIR, "resources.csv"), row.names = FALSE)

writeLines(c(R.version.string,
             paste("Bioconductor", bioc),
             paste("sampleMetadata from", meta_url),
             paste("Exported", format(Sys.time(), "%Y-%m-%d %H:%M %Z"))),
           file.path(OUT_DIR, "export_info.txt"))
# 
# total_mb = sum(file.size(list.files(OUT_DIR, recursive = TRUE, full.names = TRUE))) / 1e6
# message(sprintf("Done. %.0f MB written to: %s", total_mb, normalizePath(OUT_DIR)))