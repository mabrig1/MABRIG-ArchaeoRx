# Independent fixed-landmark reference GPA; compare pairwise Procrustes distances.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop("Usage: Rscript integrations/morphometry.R landmarks.csv output.csv")
if(!requireNamespace("geomorph",quietly=TRUE)) stop("Install pinned geomorph first.")
d <- read.csv(args[1],stringsAsFactors=FALSE)
required <- c("specimen_id","group","role","landmark_id","x","y","z","source_url","protocol_id","data_kind")
if(!all(required %in% names(d)) || anyNA(d[,required])) stop("Invalid schema or missing values")
if(length(unique(d$protocol_id))!=1 || length(unique(d$data_kind))!=1 || !all(d$data_kind %in% c("empirical","synthetic"))) stop("Mixed protocols or data kinds")
if(!all(d$role %in% c("reference","target"))) stop("Invalid role")
if(anyDuplicated(d[,c("specimen_id","landmark_id")])) stop("Duplicate landmark")
roles <- split(d$role,d$specimen_id)
if(any(vapply(roles,function(x) length(unique(x))!=1,logical(1)))) stop("Mixed specimen roles")
ref <- d[d$role=="reference",]
ids <- sort(unique(ref$specimen_id)); lm <- sort(unique(ref$landmark_id))
if(length(ids)<4 || length(lm)<4) stop("Need four reference specimens and matching landmarks")
A <- array(0,c(length(lm),3,length(ids)),dimnames=list(lm,c("x","y","z"),ids))
for(i in seq_along(ids)){
  x <- ref[ref$specimen_id==ids[i],]
  if(!identical(sort(x$landmark_id),lm)) stop("Landmark mismatch")
  m <- as.matrix(x[match(lm,x$landmark_id),c("x","y","z")])
  storage.mode(m) <- "double"
  if(any(!is.finite(m)) || qr(scale(m,scale=FALSE))$rank<2) stop("Invalid geometry")
  A[,,i] <- m
}
g <- geomorph::gpagen(A, print.progress=FALSE, Proj=FALSE)
coords <- geomorph::two.d.array(g$coords)
D <- as.matrix(dist(coords))
pairs <- which(upper.tri(D),arr.ind=TRUE)
out <- data.frame(reference_a=ids[pairs[,1]],reference_b=ids[pairs[,2]],procrustes_distance=D[pairs],data_kind=unique(ref$data_kind))
write.csv(out,args[2],row.names=FALSE)
writeLines(c(paste("geomorph_version",packageVersion("geomorph")),"Reference-only fixed-landmark comparison. No target classification or ancestry inference."),paste0(args[2],".provenance.txt"))
