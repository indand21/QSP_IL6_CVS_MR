# Allele-level source audit and independent IVW recalculation from public extracts.
# For an exact OpenGWAS refresh, set OPENGWAS_JWT locally and pass --refresh-lipids.
inputs <- read.csv("output/il6r_instruments.csv",stringsAsFactors=FALSE)
instruments <- inputs[,c("SNP","effect_allele","other_allele","beta")]
reported <- subset(read.csv("output/mr_results.csv"),method=="Inverse variance weighted")
if ("--refresh-lipids" %in% commandArgs(TRUE)) {
  ids <- c(LDL="ieu-b-110",HDL="ieu-b-109",Triglycerides="ieu-b-111")
  dat <- ieugwasr::associations(instruments$SNP,unname(ids),proxies=0)
  stopifnot(nrow(dat)==9L,all(c("rsid","ea","nea","beta","se","id") %in% names(dat)))
  for (k in names(ids)) {
    d <- dat[dat$id==ids[k],c("rsid","ea","nea","beta","se")]
    stopifnot(setequal(d$rsid,instruments$SNP),!anyDuplicated(d$rsid))
    write.table(d,paste0("data/processed/",ids[k],"_audit_instruments.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  }
}

read_source <- function(path,columns) {
  d <- read.delim(file.path("data/processed",path),check.names=FALSE,stringsAsFactors=FALSE)
  out <- d[columns]
  names(out) <- c("SNP","source_ea","source_oa","source_beta","source_se")
  stopifnot(setequal(out$SNP,instruments$SNP),!anyDuplicated(out$SNP))
  out
}
spec <- list(CAD=c("GCST003116","markername","effect_allele","noneffect_allele","beta","se_dgc"),
             HF=c("GCST009541","SNP","A1","A2","b","se"),
             Stroke=c("GCST005838","MarkerName","Allele1","Allele2","Effect","StdErr"),
             Stroke_ischemic=c("GCST006908","MarkerName","Allele1","Allele2","Effect","StdErr"),
             Infection=c("GCST90038709","variant_id","effect_allele","other_allele","beta","standard_error"),
             LDL=c("ieu-b-110","rsid","ea","nea","beta","se"),
             HDL=c("ieu-b-109","rsid","ea","nea","beta","se"),
             Triglycerides=c("ieu-b-111","rsid","ea","nea","beta","se"))
align_source <- function(d) {
  d <- merge(instruments,d,by="SNP",sort=TRUE)
  ea <- toupper(d$source_ea)
  oa <- toupper(d$source_oa)
  same <- d$effect_allele==ea & d$other_allele==oa
  flip <- d$effect_allele==oa & d$other_allele==ea
  stopifnot(nrow(d)==3L,all(same | flip), all(d$source_se>0))
  d$sign <- ifelse(same,1,-1)
  d$aligned_beta <- d$sign*d$source_beta
  d
}
ivw <- function(d) {
  w <- 1/d$source_se^2
  denom <- sum(w*d$beta^2)
  beta <- sum(w*d$beta*d$aligned_beta)/denom
  Q <- sum(w*(d$aligned_beta-beta*d$beta)^2)
  se <- sqrt(max(1,Q/(nrow(d)-1))/denom)
  data.frame(n_snp=nrow(d),b=beta,se=se,lower=beta-qnorm(.975)*se,upper=beta+qnorm(.975)*se,
             p=2*pnorm(-abs(beta/se)),Q=Q)
}
all_rows <- list()
ests <- list()
record <- function(k,source,role,d) {
  d <- align_source(d)
  d$outcome <- k
  d$source <- source
  d$role <- role
  all_rows[[length(all_rows)+1L]] <<- d
  ests[[length(ests)+1L]] <<- data.frame(outcome=k,source=source,role=role,ivw(d))
  d
}
for (k in names(spec)) {
  cached <- readRDS(paste0("data/processed/harmonized_",k,".rds"))$harmonised_object
  cached <- subset(cached,mr_keep)[,c("SNP","effect_allele.outcome","other_allele.outcome","beta.outcome","se.outcome")]
  names(cached) <- c("SNP","source_ea","source_oa","source_beta","source_se")
  old <- record(k,"saved harmonized rows","cache",cached)
  ref <- reported[reported$outcome_name==k,]
  stopifnot(nrow(ref)==1,abs(ivw(old)$b-ref$b)<1e-10,abs(ivw(old)$se-ref$se)<1e-10)
  cols <- spec[[k]]
  fname <- paste0(cols[1],if(k=="Stroke_ischemic") "_IL6R_instruments.tsv" else "_audit_instruments.tsv")
  if (!file.exists(file.path("data/processed",fname))) stop("Missing required source ",fname)
  src <- record(k,cols[1],"original outcome source",read_source(fname,cols[-1]))
  stopifnot(identical(src$SNP,old$SNP),max(abs(src$aligned_beta-old$aligned_beta))<1e-8,
            max(abs(src$source_se-old$source_se))<1e-8)
}
invisible(record("Stroke","GCST006906","European ancestry sensitivity",
  read_source("GCST006906_audit_instruments.tsv",spec$Stroke[-1])))
for (k in c("LDL","HDL","Triglycerides")) {
  trait <- if(k=="Triglycerides") "TG" else k
  fname <- paste0("GLGC2021_EUR_",trait,"_instruments.tsv")
  invisible(record(k,"GLGC 2021 EUR","separate GWAS, includes UK Biobank",
                   read_source(fname,c("rsID","ALT","REF","EFFECT_SIZE","SE"))))
}
rows <- do.call(rbind,all_rows)
out <- do.call(rbind,ests)
write.csv(rows,"output/mr_source_alleles.csv",row.names=FALSE)
write.csv(out,"output/mr_source_audit.csv",row.names=FALSE)
print(out[out$role!="cache",c("outcome","source","b","se","p")],row.names=FALSE)
