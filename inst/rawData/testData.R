#run from package root with: source('inst/rawData/testData.R')
packages <- c("CIMseq", "tidyverse", "future", "future.apply")
purrr::walk(packages, library, character.only = TRUE)
rm(packages)

Meta <- read_tsv('inst/rawData/testMeta.tsv', show_col_types = FALSE)
Counts <- read_tsv('inst/rawData/testCounts.tsv', show_col_types = FALSE) |>
  as.data.frame(stringsAsFactors = FALSE) |>
  column_to_rownames("rownames") |>
  as.matrix()

s <- grepl("^s", colnames(testCounts))
ercc <- grepl("^ERCC\\-[0-9]*$", rownames(testCounts))
singlets <- testCounts[!ercc, s]
singletsERCC <- testCounts[ercc, s]

#feature selection and dim red.
select <- selectTopMax(singlets, 2000)
pdist <- CIMseq::pearsonsDist(singlets, select)
tsne <- runTsne(pdist)
cObjSng <- CIMseqSinglets(
  singlets, singletsERCC, tsne, 
  testMeta$cellTypes[match(colnames(singlets), testMeta$sample)]
)
cObjMul <- CIMseqMultiplets(testCounts[!ercc, !s], testCounts[ercc, !s], select)

##spSwarm
future::plan(multisession)
sObj <- CIMseqSwarm(
  cObjSng, cObjMul, maxiter = 10, swarmsize = 150, local.prop = 0.5,
  sd.local = 0.05, sd.global = 0.5, nSyntheticMultiplets = 400,
  report = TRUE, reportRate = 1
)

#rename
CIMseqSinglets_test <- cObjSng
CIMseqMultiplets_test <- cObjMul
CIMseqSwarm_test <- sObj
testCounts <- Counts
testMeta <- Meta
save(testCounts, file = "data/testCounts.rda", compress = "bzip2")
save(testMeta, file = "data/testMeta.rda", compress = "bzip2")
save(
  CIMseqSinglets_test, CIMseqMultiplets_test, CIMseqSwarm_test,
  file = "data/testData.rda", compress = "bzip2"
)
