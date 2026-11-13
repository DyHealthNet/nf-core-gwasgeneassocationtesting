#!/usr/bin/env Rscript
# mBAT-combo on the pipeline's .annot SNP sets. GCTA --mBAT-combo only takes gene
# windows, so it cannot use distal eQTL / Hi-C SNPs
#   P_fastBAT   from GCTA --fastBAT-set-list
#   P_mBAT      mbat_SVD() with LD = cor() of the panel genotypes of the set
#   P_mBATcombo ACATO() of both
# ACATO, mbat_SVD and allele_flip_gwas_beta are verbatim from Share-AL-work/mBAT.combo
# (Ang Li); upstream has no explicit licence, see docs. Only the driver is new
# Details and speedups: docs/pascalx_mbat_combo_internals.md

suppressMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(BEDMatrix)
})

# ----------------------------------------------------------------------------
# VERBATIM FROM mBAT.combo :: R/ACATO.R
# ----------------------------------------------------------------------------
ACATO <- function(p) {
  if (all(is.na(p))) {
    return(NA)
  }
  p <- p[!is.na(p)]
  p[p == 1] <- 1 - 1e-16
  is.small <- (p < 1e-16)
  if (sum(is.small) == 0) {
    cct.stat <- sum(tan((0.5 - p) * pi)) / length(p)
  } else {
    cct.stat <- sum((1 / p[is.small]) / pi)
    cct.stat <- cct.stat + sum(tan((0.5 - p[!is.small]) * pi))
    cct.stat <- cct.stat / length(p)
  }
  if (cct.stat > 1e+15) {
    pval <- (1 / cct.stat) / pi
  } else {
    pval <- 1 - pcauchy(cct.stat)
  }
  pval
}

# ----------------------------------------------------------------------------
# VERBATIM FROM mBAT.combo :: R/mbat_SVD.R
# ----------------------------------------------------------------------------
mbat_SVD <- function(gwas_noqc_final, eig, prop, fastBAT_call, z, chr_name, ID, gene_annotate){
  posval <- eig$values[eig$values>1e-10]
  if (prop == 1) {
    k_prop <- length(posval)
  } else {
    k_prop <- which(cumsum(posval/sum(posval)) > as.numeric(prop))[1]
  }
  selected_prop <- 1:k_prop
  lambda_prop <- eig$values[selected_prop]
  U_prop <- eig$vectors[,selected_prop]
  UPz_prop <- crossprod(U_prop, z)
  chisq_prop <- crossprod(UPz_prop, 1/lambda_prop * UPz_prop)
  P_mbat_svd_prop <- pchisq(chisq_prop, df=k_prop, lower.tail=FALSE)
  res_mBAT <- data.frame(Gene = ID,
                        Chr = chr_name,
                        Start = as.numeric(gene_annotate%>%dplyr::filter(gene==ID,chr==chr_name)%>%dplyr::select(start)),
                        End = as.numeric(gene_annotate%>%dplyr::filter(gene==ID,chr==chr_name)%>%dplyr::select(end)),
                        No.SNPs = nrow(gwas_noqc_final),
                        SNP_start = gwas_noqc_final$snp[1],
                        SNP_end = gwas_noqc_final$snp[nrow(gwas_noqc_final)],
                        TopSNP = as.character(gwas_noqc_final%>%dplyr::filter(P==min(gwas_noqc_final$P))%>%dplyr::select(snp)),
                        TopSNP_Pvalue = min(gwas_noqc_final$P),
                        No.Eigenvalues = k_prop,
                        Chisq_mBAT = chisq_prop,
                        P_mBAT = P_mbat_svd_prop)
  P_fastbat <- fastBAT_call$Pvalue
  Chisq_fastBAT <- fastBAT_call$`Chisq(Obs)`
  P_combo <- ACATO(c(P_fastbat, P_mbat_svd_prop))
  res_mBAT$Chisq_fastBAT <- as.numeric(Chisq_fastBAT)
  res_mBAT$P_fastBAT <- as.numeric(P_fastbat)
  res_mBAT$P_mBATcombo <- as.numeric(P_combo)
  res_mBAT <- res_mBAT[, c("Gene", "Chr", "Start", "End", "No.SNPs", "SNP_start", "SNP_end", "TopSNP", "TopSNP_Pvalue", "No.Eigenvalues", "Chisq_mBAT", "P_mBATcombo", "P_mBAT", "Chisq_fastBAT", "P_fastBAT")]
  return(res_mBAT)
}

# ----------------------------------------------------------------------------
# VERBATIM FROM mBAT.combo :: R/allele_flip_gwas_beta.R
# ----------------------------------------------------------------------------
allele_flip_gwas_beta <-function(gwas,info_LD,no_AF) {
  allele <- c("A1", "A2")
  gwas <- gwas %>% dplyr::mutate_at(allele, as.character)
  gwas$AF1 <- as.numeric(gwas$AF1)
  info_LD <- info_LD %>% dplyr::mutate_at(allele, as.character)
  info_LD$A1Freq <- as.numeric(info_LD$A1Freq)
  matched_id <- which(gwas$A1 == info_LD$A1 & gwas$A2 == info_LD$A2)

  gwas_tmp1 <- gwas[matched_id,]
  mismatched_id <- which(gwas$A1 == info_LD$A2 & gwas$A2 == info_LD$A1)
  gwas$beta[mismatched_id] <- -1 * gwas$beta[mismatched_id]
  gwas$AF1[mismatched_id] <- 1 - gwas$AF1[mismatched_id]
  gwas_tmp2 <- gwas[mismatched_id,]
  gwas_final <- rbind(gwas_tmp1,gwas_tmp2)
  if(no_AF){
    gwas_final <- dplyr::inner_join(gwas_final,info_LD%>%dplyr::select(ID,PhysPos,A1Freq)%>%dplyr::rename(snp=ID),by="snp")%>%dplyr::arrange(PhysPos)
  } else {
    gwas_final <- dplyr::inner_join(gwas_final,info_LD%>%dplyr::select(ID,PhysPos,A1Freq)%>%dplyr::rename(snp=ID),by="snp")%>%dplyr::arrange(PhysPos)
    gwas_final$dif_AF <- abs(gwas_final$AF1 - gwas_final$A1Freq)
    gwas_final <- gwas_final%>%filter(dif_AF<0.2)
  }
  return(gwas_final)
}

# =============================================================================
# DRIVER (new)
# =============================================================================

parse_annot <- function(path) {
  # gene <tab> chr:start:end <tab> snp1 <tab> snp2 ...
  sets <- list()
  con <- file(path, "r")
  on.exit(close(con))
  while (length(line <- readLines(con, n = 1)) > 0) {
    if (startsWith(line, "#")) next
    f <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(f) < 3) next
    snps <- f[3:length(f)]
    snps <- snps[snps != ""]
    if (length(snps) > 0) sets[[f[1]]] <- snps
  }
  sets
}

main <- function() {
  opt <- parse_args(OptionParser(option_list = list(
    make_option("--ma",         type = "character"),
    make_option("--annot",      type = "character"),
    make_option("--bfile",      type = "character", help = "Reference PLINK prefix (.bed/.bim/.fam)."),
    make_option("--fastbat",    type = "character", help = "GCTA set-based fastBAT output."),
    make_option("--annotation", type = "character", help = "Gene annotation TSV (gene chr start end strand symbol)."),
    make_option("--prop",       type = "double",    default = 0.9),
    make_option("--out",        type = "character"),
    make_option("--bed-allele", type = "character", default = "A1",
                help = "Which bim allele BEDMatrix counts (A1=col5 or A2=col6).")
  )))

  bim <- data.table::fread(paste0(opt$bfile, ".bim"),
                           col.names = c("chr", "snp", "cm", "pos", "A1", "A2"))
  bim_idx <- setNames(seq_len(nrow(bim)), bim$snp)

  gwas <- data.table::fread(opt$ma)
  names(gwas) <- c("snp", "A1", "A2", "AF1", "beta", "se", "P", "N")

  fb <- data.table::fread(opt$fastbat)
  # set-based fastBAT has a "Set" column (= gene id)
  if (!"Set" %in% names(fb) && "Gene" %in% names(fb)) data.table::setnames(fb, "Gene", "Set")

  ga <- data.table::fread(opt$annotation,
                          col.names = c("gene", "chr", "start", "end", "strand", "symbol"))
  ga$chr <- as.numeric(ga$chr)

  BM <- BEDMatrix(paste0(opt$bfile, ".bed"), simple_names = FALSE)
  counts_a1 <- identical(opt[["bed-allele"]], "A1")

  sets <- parse_annot(opt$annot)
  all_res <- list()

  for (ID in names(sets)) {
    snps <- intersect(intersect(sets[[ID]], gwas$snp), bim$snp)
    if (length(snps) < 1) next
    idx <- bim_idx[snps]

    geno <- as.matrix(BM[, idx, drop = FALSE])
    colnames(geno) <- snps
    af_counted <- colMeans(geno, na.rm = TRUE) / 2
    # A1Freq = frequency of bim A1; geno counts A1 or A2
    a1freq <- if (counts_a1) af_counted else 1 - af_counted

    info_LD <- data.frame(ID = snps, A1 = bim$A1[idx], A2 = bim$A2[idx],
                          A1Freq = a1freq, PhysPos = bim$pos[idx],
                          stringsAsFactors = FALSE)
    g <- gwas[match(snps, gwas$snp), ]

    gwas_final <- tryCatch(allele_flip_gwas_beta(g, info_LD, no_AF = FALSE),
                           error = function(e) NULL)
    if (is.null(gwas_final) || nrow(gwas_final) < 1) next

    fb_call <- fb[fb$Set == ID, ]
    if (nrow(fb_call) == 0) next

    gf <- geno[, gwas_final$snp, drop = FALSE]
    R <- cor(gf)
    eig <- eigen(R, symmetric = TRUE)
    z <- as.matrix(gwas_final$beta / gwas_final$se)
    chr_name <- as.numeric(bim$chr[idx][1])

    res <- tryCatch(
      mbat_SVD(gwas_final, eig, opt$prop, fb_call, z, chr_name, ID, ga),
      error = function(e) { message("Gene ", ID, ": ", conditionMessage(e)); NULL }
    )
    if (!is.null(res)) all_res[[ID]] <- res
  }

  out <- if (length(all_res)) data.table::rbindlist(all_res) else
    data.table(Gene = character(), Chr = numeric(), Start = numeric(), End = numeric(),
               No.SNPs = integer(), P_mBATcombo = numeric())
  data.table::fwrite(out, opt$out, sep = "\t")
  message("Wrote ", nrow(out), " gene results to ", opt$out)
}

main()
