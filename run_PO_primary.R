#!/usr/bin/env Rscript
# Likelihood-ratio PO tests on the archived design, with grouped dummy columns.
suppressPackageStartupMessages(library(ordinal))
a <- commandArgs(TRUE)
if (length(a)!=2) stop("Usage: Rscript run_PO_primary.R INPUT_DIR OUTPUT_DIR")
input <- normalizePath(a[1], mustWork=TRUE)
out <- a[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
if (!file.exists(file.path(input,"READY"))) stop("Validated export READY marker not found")
ref <- read.csv(file.path(input,"model_reference.csv"))
stopifnot(nrow(ref)==3, setequal(ref$timepoint,c("m3","m6","m12")))
read <- function(name) read.csv(file.path(input,name), check.names=FALSE, stringsAsFactors=FALSE)
save <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE,na="")
fmla <- function(cols, response=NULL) {
  rhs <- if(length(cols)) paste(cols, collapse=" + ") else "1"
  as.formula(paste(if(is.null(response)) "" else response, "~",rhs))
}
fit <- function(d, loc, nom=character()) {
  warnings <- character()
  obj <- tryCatch(withCallingHandlers({
    if (length(nom)) clm(fmla(loc,"mrs"), nominal=fmla(nom),data=d,link="logit",Hess=TRUE,
                         na.action=na.fail,control=clm.control(maxIter=500))
    else clm(fmla(loc,"mrs"),data=d,link="logit",Hess=TRUE,na.action=na.fail,
             control=clm.control(maxIter=500))
  }, warning=function(w){warnings <<- c(warnings,conditionMessage(w)); invokeRestart("muffleWarning")}),
  error=function(e)e)
  if (inherits(obj,"error")) return(list(ok=FALSE,reason=conditionMessage(obj)))
  code <- obj$convergence
  if (is.list(code)) code <- code$code
  fail <- length(code)!=1 || is.na(code) || code!=0 ||
    any(!is.finite(coef(obj))) || !is.finite(as.numeric(logLik(obj))) ||
    any(!is.finite(obj$fitted.values)) || any(obj$fitted.values<=0) ||
    !is.finite(obj$maxGradient) || obj$maxGradient>1e-4 ||
    !is.finite(obj$cond.H) || obj$cond.H>1e12
  # In particular, a non-increasing-threshold warning invalidates a nominal fit.
  if (length(warnings) && any(grepl("non.increasing|not increasing|not unique|singular|failed|not identifiable|converg",warnings,ignore.case=TRUE))) fail <- TRUE
  list(ok=!fail,obj=obj,reason=if(fail) paste("Invalid convergence/threshold/Hessian",paste(warnings,collapse="; ")) else paste(warnings,collapse="; "))
}
lrt <- function(base, alt, expected) {
  if (!base$ok || !alt$ok) return(list(LR=NA_real_,df=NA_real_,p=NA_real_,status=paste("unavailable",alt$reason)))
  l0 <- logLik(base$obj); l1 <- logLik(alt$obj)
  df <- attr(l1,"df")-attr(l0,"df")
  lr <- 2*(as.numeric(l1)-as.numeric(l0))
  if (!is.finite(lr) || lr < -1e-5 || df!=expected || df<=0)
    return(list(LR=NA_real_,df=df,p=NA_real_,status="invalid nesting, likelihood or df"))
  lr <- max(0,lr)
  list(LR=lr,df=df,p=pchisq(lr,df,lower.tail=FALSE),status="ok")
}
resultrow <- function(time,term,z,n) data.frame(timepoint=time,term=term,n=n,LR=z$LR,df=z$df,p=z$p,status=z$status)
rows <- list(); globals <- list(); checks <- list(); ppos <- list(); pcoef <- list()
for (t in c("m3","m6","m12")) {
  r <- ref[ref$timepoint==t,]
  d <- read(paste0(t,"_design.csv"))
  map <- read(paste0(t,"_terms.csv"))
  columns <- map$column
  terms <- unique(map$term)
  stopifnot(nrow(d)==r$n, r$n_design==length(columns), !anyDuplicated(columns),
            length(terms)==13, "pc1" %in% columns, all(complete.cases(d)),
            identical(names(d),c("mrs",columns)), all(d$mrs %in% 0:6))
  d$mrs <- ordered(d$mrs,levels=sort(unique(d$mrs)))
  K <- nlevels(d$mrs)
  stopifnot(K==r$n_mrs_levels)
  cat("\n",t,": N=",nrow(d)," -- PO reproduction\n")
  po <- fit(d,columns)
  if (!po$ok) stop(t," PO fit unavailable: ",po$reason)
  beta <- unname(po$obj$beta["pc1"])
  ll <- as.numeric(logLik(po$obj))
  # The archived Python optimizer and R optimizer may differ slightly; fail rather than report on a different model.
  ok <- abs(beta-r$expected_beta_per_model_sd)<=0.001 &&
        abs(ll-r$expected_ll)<=0.02 &&
        attr(logLik(po$obj),"df")==r$n_design+K-1
  checks[[t]] <- data.frame(timepoint=t,n=nrow(d),beta_updated_python=r$expected_beta_per_input_unit,
                             beta_reproduced=beta/r$score_sd,OR_updated_python=r$expected_or,
                             OR_reproduced=exp(beta/r$score_sd),ll_updated_python=r$expected_ll,ll_reproduced=ll,
                             status=if(ok) "MATCH" else "MISMATCH")
  save(do.call(rbind,checks),"PO_model_reproduction.csv")
  if (!ok) stop(t," updated Python regression not reproduced. See PO_model_reproduction.csv")
  for (term in terms) {
    nom <- map$column[map$term==term]
    cat("  nominal LRT:",term,"\n")
    alt <- fit(d,setdiff(columns,nom),nom)
    z <- lrt(po,alt,(K-2)*length(nom))
    rows[[paste(t,term)]] <- resultrow(t,term,z,nrow(d))
  }
  sub <- do.call(rbind,rows)[do.call(rbind,rows)$timepoint==t,]
  sub$p_holm_all13 <- p.adjust(sub$p,"holm",n=13)
  # Separate the key exposure from adjustment terms; retain all adjustment terms.
  covsub <- sub[sub$term!="pc1",]
  covsub$p_holm_cov12 <- p.adjust(covsub$p,"holm",n=12)
  bad <- covsub$term[!is.na(covsub$p_holm_cov12) & covsub$p_holm_cov12<.05]
  nomcov <- map$column[map$term %in% bad]
  covfit <- if(length(nomcov)) fit(d,setdiff(columns,nomcov),nomcov) else po
  covstatus <- lrt(po,covfit,(K-2)*length(nomcov))
  if(!length(nomcov)) covstatus <- list(LR=0,df=0,p=NA_real_,status="no detected covariate violation")
  # Re-test PC1 after relaxing the detected nonparallel adjustment effects.
  condfit <- fit(d,setdiff(columns,c(nomcov,"pc1")),c(nomcov,"pc1"))
  conditional <- lrt(covfit,condfit,K-2)
  if(covfit$ok) {
    b <- unname(covfit$obj$beta["pc1"])/r$score_sd
    se <- tryCatch(sqrt(vcov(covfit$obj)["pc1","pc1"])/r$score_sd,error=function(e)NA_real_)
  } else { b <- NA_real_; se <- NA_real_ }
  ppos[[t]] <- data.frame(timepoint=t,n=nrow(d),nonparallel_covariates=paste(bad,collapse=";"),
    unavailable_covariate_tests=sum(is.na(covsub$p)),PPO_status=covstatus$status,
    PPO_LR=covstatus$LR,PPO_p=covstatus$p,common_pc1_OR=exp(b),lo=exp(b-1.96*se),hi=exp(b+1.96*se),
    common_pc1_wald_p=2*pnorm(-abs(b/se)),conditional_pc1_PO_LR=conditional$LR,
    conditional_pc1_PO_df=conditional$df,conditional_pc1_PO_p=conditional$p,conditional_status=conditional$status)
  if(condfit$ok) {
    # Nominal effects enter the cumulative threshold with the opposite sign of higher-mRS location effects.
    cf <- as.data.frame(coef(summary(condfit$obj)))
    cf$parameter <- rownames(cf)
    cf$timepoint <- t
    pcoef[[t]] <- cf
  }
  cat("  global LRT (may be non-estimable)...\n")
  global <- fit(d,character(),columns)
  globals[[t]] <- resultrow(t,"GLOBAL",lrt(po,global,(K-2)*length(columns)),nrow(d))
  tab <- do.call(rbind,rows)
  tab$p_holm_within_time <- ave(tab$p,tab$timepoint,FUN=function(x)p.adjust(x,"holm",n=13))
  save(tab,"PO_predictor_tests.csv")
  pc <- tab[tab$term=="pc1",]
  pc$p_holm_3_visits <- p.adjust(pc$p,"holm",n=3)
  save(pc,"PO_PC1_primary.csv")
  g <- do.call(rbind,globals)
  g$p_holm_3_visits <- p.adjust(g$p,"holm",n=3)
  save(g,"PO_global.csv")
  ppo <- do.call(rbind,ppos)
  ppo$conditional_pc1_PO_p_holm3 <- p.adjust(ppo$conditional_pc1_PO_p,"holm",n=3)
  save(ppo,"PPO_sensitivity.csv")
  if(length(pcoef)) save(do.call(rbind,pcoef),"PPO_PC1_nonparallel_coefficients.csv")
}
cat("\nFinished. Only status=ok and reproduced models can be interpreted.\n")
print(pc)
print(g)
print(ppo)
