# 03b_filter_by_phenotype.R
#
# Does the long-terminal-branch filter of script 03 remove branches unevenly between
# sisters? Compares, per taxon, presence in the pre-filter alignments (dduchene/alignments_all)
# with presence in dnds_branches.Rdata, by flight category, and bounds the effect on the
# migration contrast by giving every excluded branch an extreme rate. aln_taxa.tsv lists
# gene and taxon for every sequence, from:
#   grep -H '>' alignments_all/*.fasta | sed 's#alignments_all/##; s#\.fasta:>#\t#'

setwd("/faststorage/project/DeiC-KU-L04/dduchene/avian_flight_genomics")
e <- new.env(); load("data/dnds_branches.Rdata", e)
kept <- !is.na(e$olres) | !is.na(e$dsres) | !is.na(e$dnres)
a <- read.delim("../tools/scratch/aln_taxa.tsv", header = FALSE, col.names = c("gene", "tax"))
a <- a[a$gene %in% rownames(kept) & a$tax %in% colnames(kept), ]
pre <- matrix(FALSE, nrow(kept), ncol(kept), dimnames = dimnames(kept))
pre[cbind(match(a$gene, rownames(pre)), match(a$tax, colnames(pre)))] <- TRUE
cat("cells in alignments:", sum(pre), " kept:", sum(kept & pre), " kept but not in alignment:", sum(kept & !pre), "\n")
ex <- colSums(pre & !kept) / colSums(pre)
cat(sprintf("exclusion per taxon: median %.4f, range %.4f to %.4f\n", median(ex), min(ex), max(ex)))
tr <- read.csv("output/traits_per_taxon.csv", stringsAsFactors = FALSE)
g <- tr[tr$sister == "greater", ]; l <- tr[tr$sister == "lesser", ]
l <- l[match(g$pair_id, l$pair_id), ]
d <- data.frame(pair = g$pair_id, habit = g$habit, mig = g$migratory != l$migratory,
                loss = g$flight_loss != l$flight_loss,
                eg = ex[g$code], el = ex[l$code])
d$diff <- d$eg - d$el
d <- d[!is.na(d$diff), ]
cat("pairs:", nrow(d), "\n")
show <- function(s, lab) {
  w <- wilcox.test(s$eg, s$el, paired = TRUE, exact = FALSE)
  cat(sprintf("%-28s n=%2d  greater %.4f lesser %.4f  median diff %+.4f  greater higher in %d  Wilcoxon P=%.2f\n",
      lab, nrow(s), mean(s$eg), mean(s$el), median(s$diff), sum(s$diff > 0), w$p.value))
}
show(d, "all pairs")
show(d[d$mig, ], "differ in migratory status")
show(d[!d$mig, ], "same migratory status")
show(d[d$loss, ], "differ in flight loss")
w <- wilcox.test(d$diff[d$mig], d$diff[!d$mig], exact = FALSE)
cat(sprintf("difference (greater-lesser) migration vs not: Wilcoxon P=%.2f\n", w$p.value))
# per-gene: genes used for contrasts require both sisters
both <- sapply(seq_len(nrow(d)), function(i) {
  gk <- g$code[g$pair_id == d$pair[i]]; lk <- l$code[l$pair_id == d$pair[i]]
  c(pre = sum(pre[, gk] & pre[, lk]), used = sum(kept[, gk] & kept[, lk] & pre[, gk] & pre[, lk])) })
cat(sprintf("genes with both sisters lost to the filter, median per pair: %.2f%%\n",
    100 * median(1 - both["used", ] / both["pre", ])))

# Worst case: every excluded branch had an extreme rate. Genes in which only the greater
# sister was excluded enter at +Inf, only the lesser at -Inf, and the pair medians and
# the migration difference in mean pair median are recomputed.
for (rt in c("dsres", "dnres")) {
  M <- e[[rt]]
  res <- t(sapply(seq_len(nrow(d)), function(i) {
    gk <- g$code[g$pair_id == d$pair[i]]; lk <- l$code[l$pair_id == d$pair[i]]
    lr <- log(M[, gk] / M[, lk]); lr <- lr[is.finite(lr)]
    up <- sum(pre[, gk] & pre[, lk] & !kept[, gk] & kept[, lk])
    dn <- sum(pre[, gk] & pre[, lk] & kept[, gk] & !kept[, lk])
    c(obs = median(lr), worst = median(c(lr, rep(Inf, up), rep(-Inf, dn))))
  }))
  dm <- function(x) mean(x[d$mig]) - mean(x[!d$mig])
  cat(sprintf("%s: migration difference in mean pair median, observed %.3f, worst case %.3f\n",
              rt, dm(res[, "obs"]), dm(res[, "worst"])))
}
