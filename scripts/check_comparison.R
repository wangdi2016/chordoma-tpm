# Run from project root with
# TMPDIR="$PWD/env/public_tpm_compare_check/tmp" Rscript --vanilla scripts/check_comparison.R
options(digits=16, scipen=50, width=225, stringsAsFactors=FALSE)
dest <- "env/public_tpm_compare_check"
stopifnot(startsWith(normalizePath(tempdir()), paste0(normalizePath(dest), "/")))
read_result <- function(path) {
    z <- read.delim(path, check.names = FALSE, row.names = 1L, quote = "", comment.char = "")
    stopifnot(!anyDuplicated(rownames(z)), !anyDuplicated(colnames(z)), !anyNA(z))
    z
}
inputs <- c(tpm37="results/public_tpm_GRCh37/chordoma32_GRCh37_estimated_tpm.tsv",
            tpm38="results/public_tpm_GRCh38/chordoma32_GRCh38_estimated_tpm.tsv",
            bp37="results/public_tpm_GRCh37/gene_lengths.tsv",
            bp38="results/public_tpm_GRCh38/gene_lengths.tsv")
A <- as.matrix(read_result(inputs[["tpm37"]]))
B <- as.matrix(read_result(inputs[["tpm38"]]))
la <- read_result(inputs[["bp37"]])
lb <- read_result(inputs[["bp38"]])
stopifnot(setequal(colnames(A),colnames(B)), ncol(B)==32, all(is.finite(A)), all(is.finite(B)),
          all(A>=0), all(B>=0), max(abs(colSums(A)-1e6)) < 1e-6, max(abs(colSums(B)-1e6)) < 1e-6,
          setequal(rownames(A),rownames(la)), setequal(rownames(B),rownames(lb)))
shared <- intersect(rownames(A),rownames(B))
lost <- setdiff(rownames(A), shared)
stopifnot(setequal(rownames(B),shared))
a <- A[shared,,drop=FALSE]
b <- B[shared,colnames(A),drop=FALSE]
bp37 <- la[shared,"exon_union_bp"]
bp38 <- lb[shared,"exon_union_bp"]
stopifnot(all(bp37>0), all(bp38>0), identical(dimnames(a),dimnames(b)), all((a==0)==(b==0)))
same_length <- bp37==bp38
positive <- rowSums(a)>0
a_adj <- sweep(a, 2, colSums(a)/1e6, "/")
stopifnot(max(abs(colSums(a_adj)-1e6))<1e-6)
basic <- c(genes_37=nrow(A), genes_38=nrow(B), n_tumors=ncol(B), shared=length(shared),
           missing=length(lost), missing_ever_positive=sum(rowSums(A[lost,])>0),
           same_length=sum(same_length), changed_length=sum(!same_length),
           longer_in_38=sum(bp38>bp37), shorter_in_38=sum(bp38<bp37),
           shared_stable_zero=sum(!positive), shared_ever_positive=sum(positive),
           same_length_positive=sum(same_length & positive), changed_length_positive=sum(!same_length & positive),
           gene_tumor_pairs=length(a), zero_pairs=sum(a==0 & b==0), paired_positive=sum(a>0 & b>0),
           all_missing_mean_pct=100 * mean(colSums(A[lost,]))/1e6)
tumor_metrics <- function(x, y, i) {
    u <- x[,i]
    v <- y[,i]
    nz <- u>0 & v>0
    keep <- nz & same_length
    unaffected <- v[keep]/u[keep]
    k <- median(unaffected)
    # Identity across every positive pair: TPM38/TPM37 = (length37/length38) * per-tumor ratio.
    fitted <- k * u * (bp37/bp38)
    err <- max(abs(fitted[nz]/v[nz]-1))
    stopifnot(err<1e-11, diff(range(unaffected)) < 1e-11)
    c(pearson_tpm=cor(u,v), pearson_log2p1=cor(log2(1+u), log2(1+v)),
      spearman=cor(u,v,method="spearman"), spearman_positive=cor(u[nz],v[nz],method="spearman"),
      pearson_tpm_positive=cor(u[nz],v[nz]), pearson_log2p1_positive=cor(log2(1+u[nz]),log2(1+v[nz])),
      missing_37_tpm=sum(A[lost,i]), missing_37_pct=sum(A[lost,i])/1e4,
      paired_positive=sum(nz), same_length_ratio=k, same_length_pct_change=(k-1)*100,
      residual_relative_error=err, shared_rescaling_multiplier=1e6/sum(a[,i]),
      median_absolute_log2p1_delta=median(abs(log2(1+v)-log2(1+u))))
}
gene_metrics <- function(x,y) {
    r <- rowMeans(y)/rowMeans(x)
    summarize <- function(ok) {
        v <- r[ok]
        c(n=length(v), ge2=sum(v>=2), le_half=sum(v<=.5), either=sum(v>=2 | v<=.5),
          within_10pct=sum(v>=.9 & v<=1.1), pct_either=100*mean(v>=2 | v<=.5),
          pct_within_10pct=100*mean(v>=.9 & v<=1.1), median_ratio=median(v))
    }
    rbind(ever_positive=summarize(rowMeans(y)>0 & rowMeans(x)>0),
          both_mean_ge1=summarize(rowMeans(y)>=1 & rowMeans(x)>=1),
          same_length_ever_positive=summarize(positive & same_length),
          changed_length_ever_positive=summarize(positive & !same_length))
}
modes <- list(as_saved=a, shared_mass_1e6=a_adj)
metrics <- do.call(rbind, lapply(names(modes), function(mode) {
    x <- modes[[mode]]
    z <- t(sapply(seq_len(ncol(a)), function(i) tumor_metrics(x,b,i)))
    data.frame(mode=mode, tumor=colnames(a), z, check.names=FALSE)
}))
summary_table <- do.call(rbind, lapply(names(modes), function(mode) {
    z <- metrics[metrics$mode==mode,-c(1,2)]
    data.frame(mode=mode, metric=names(z), min=sapply(z,min), median=sapply(z,median),
               max=sapply(z,max), mean=sapply(z,mean), row.names=NULL)
}))
ratios <- do.call(rbind, lapply(names(modes), function(mode) {
    z <- gene_metrics(modes[[mode]], b)
    data.frame(mode=mode, condition=rownames(z), z, row.names=NULL)
}))
export <- function(x, file) write.table(x,file=file.path(dest,file),sep="\t",row.names=FALSE,quote=FALSE)
export(data.frame(metric=names(basic),value=unname(basic)), "dimensions.tsv")
export(metrics,"tumors.tsv")
export(summary_table,"metrics.tsv")
export(ratios,"ratios.tsv")
export(data.frame(path=unname(inputs), md5=unname(tools::md5sum(inputs))), "inputs.tsv")
cat(R.version.string,"\n")
print(basic)
print(summary_table, digits=10, row.names=FALSE)
print(ratios,digits=10,row.names=FALSE)
