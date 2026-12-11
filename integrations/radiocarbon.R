# Separate upstream process. No automatic conversion to fossil age.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1) stop("Usage: Rscript integrations/radiocarbon.R output.csv")
if(!requireNamespace("c14bazAAR",quietly=TRUE)) stop("Install pinned c14bazAAR first.")
options(timeout=300)
d <- as.data.frame(c14bazAAR::get_c14data("p3k14c"))
required <- c("country","c14age","c14std")
if(!all(required %in% names(d))) stop("Upstream schema changed; no inference from missing fields.")
keep <- !is.na(d$country) & tolower(trimws(as.character(d$country))) %in% c("nigeria","nga","ng")
n <- d[keep,,drop=FALSE]
# Explicit allowlist: no exact locations. Keep raw conventional ages and standard errors.
cols <- intersect(c("country","labnr","c14age","c14std","material","method","period","shortref","sourcedb","sourcedb_version","sourcedb_version_number"),names(n))
n <- n[,cols,drop=FALSE]
write.csv(n,args[1],row.names=FALSE,na="")
writeLines(c(paste("retrieved_utc",format(Sys.time(),tz="UTC",usetz=TRUE)),paste("input_rows",nrow(d)),paste("nigeria_rows",nrow(n)),paste("c14bazAAR_version",packageVersion("c14bazAAR")),"source https://www.p3k14c.org/download/","Uncalibrated radiocarbon measurements; not direct human fossil dates; zero matches are not proof of absence."),paste0(args[1],".provenance.txt"))
