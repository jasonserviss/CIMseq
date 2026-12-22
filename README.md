CIM-seq
================

Release build:
<a href="https://travis-ci.com/jasonserviss/CIMseq"><img src="https://travis-ci.com/jasonserviss/CIMseq.svg?branch=master"></a>

Devel build:
<a href="https://travis-ci.com/jasonserviss/CIMseq"><img src="https://travis-ci.com/jasonserviss/CIMseq.svg?branch=devel"></a>

<!-- badges: start -->

[![R-CMD-check](https://github.com/jasonserviss/CIMseq/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jasonserviss/CIMseq/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Test coverage: [![Coverage
status](https://codecov.io/gh/jasonserviss/CIMseq/branch/master/graph/badge.svg)](https://codecov.io/github/jasonserviss/CIMseq?branch=master)

Advances in single-cell biology has enabled us to investigate isolated
single cells at an unprecedented scale and resolution. However, cells in
multicellular organisms are largely defined by their spatial
organization within organ structures, which means that general methods
for studying direct cell interaction on a large scale are needed. We
propose a novel method, Cell Interaction by Multiplet Sequencing
(CIM-Seq) that uses computational deconvolution of RNA-seq data from
partially dissociated tissue to create cell interaction maps. We applied
CIM-seq to human fetal pancreas, demonstrating that it recapitulates
known cell interactions such as acinar-ductal cell contacts.
Furthermore, we discover a strong link between a mesenchymal cell
subtype and endocrine progenitor cells, and identify the set of genes
that distinguishes this mesenchymal subtype. Thus, CIM-Seq is a general
method for cell interaction studies that can be used on cell types
defined to an arbitrary resolution allowing identification of
interacting sub-cell types or cell states.
