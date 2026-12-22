// -*- mode: C++; c-indent-level: 4; c-basic-offset: 4; indent-tabs-mode: nil; -*-

#include "../inst/include/CIMseq.h"
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

//' calculateCostBatch
//'
//' Vectorized wrapper for the deconvolution cost function using the Armadillo
//' C++ library. Evaluates all candidate swarm particles simultaneously via
//' BLAS matrix multiplication.
//'
//' @param oneMultiplet Numeric; a vector of counts per million for one
//' multiplet.
//' @param singletSubset Matrix; numeric matrix with the preallocated singlets
//' (nClasses x (nGenes * n)).
//' @param fractionsSEXP Matrix; numeric matrix of candidate cell-type fractions
//' with cell types/classes as rows and swarm particles as columns
//' (nClasses x nParticles).
//' @param n Integer; length 1 integer indicating the number of synthetic
//' multiplets per gene.
//' @param roundLambda Logical; length 1 logical indicating whether expected
//' synthetic multiplet counts should be rounded before evaluating the Poisson
//' log-likelihood. Defaults to FALSE.
//' @return A numeric vector of negative log10 likelihood costs with length equal
//' to ncol(fractionsMat).
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::vec calculateCostBatch(
    const arma::vec& oneMultiplet,
    const arma::mat& singletSubset,
    SEXP fractionsSEXP,
    int n,
    bool roundLambda = false
) {
  // oneMultiplet: Passes the observed counts (length nGenes) of the multiplet
  //  under evaluation
  // singletSubset: Pre-sampled singlet matrix (nrow=nclasses, ncol=ngenes *
  //  nSyntheticMultiplets). Passed by constant reference
  // fractionsSEXP: Accepts raw R SEXP so the function can handle both a 2D
  //  nClasses × matrix (during vectorized swarm iterations) and a 1D vector of
  //  length nClasses (during pso.2.0() initial fn1(par) evaluation).
  // n: Number of synthetic multiplets (nSyntheticMultiplets).
  // roundLambda: bool roundLambda = false : Optional toggle for rounding
    // expected counts ( false by default for a smooth optimization surface;
    // true for exact legacy parity).
  
  //Checks R's internal matrix attribute. If it is a matrix, converts it to
  //  an arma::mat. If a 1D vector was passed, wraps its underlying memory
  //  pointer without copying.
  arma::mat fractionsMat;
  if (Rf_isMatrix(fractionsSEXP)) {
    fractionsMat = Rcpp::as<arma::mat>(fractionsSEXP);
  } else {
    arma::vec v = Rcpp::as<arma::vec>(fractionsSEXP);
    fractionsMat = arma::mat(v.memptr(), v.n_elem, 1, false, true);
  }
  
  // Extracts the dimensions: nClasses (cell types), nParticles (columns in the
  //  swarm), and nGenes (total columns in singletSubset divided by n synthetic
  //  multiplets per gene).
  const int nClasses = static_cast<int>(fractionsMat.n_rows);
  const int nParticles = static_cast<int>(fractionsMat.n_cols);
  const int nGenes = static_cast<int>(singletSubset.n_cols / n);

  // 1. Normalize each particle column onto the probability simplex
  // Allocates a zero-initialized nClasses × nParticles matrix for normalized
  //  fractions and an integer flag vector ( 0 = invalid all-zero particle,
  //  1 = valid).
  arma::mat normFractions(nClasses, nParticles, arma::fill::zeros);
  arma::uvec validParticle(nParticles, arma::fill::zeros);
  
  //Loops over each particle column p. Sums particle p 's candidate weights.
  //  Normalizes column p onto the probability simplex (∑𝑐𝑠𝑐,𝑝 = 1) and marks
  //  validParticle(p) = 1 . Invalid all-zero particles remain 0 and are skipped
  //  later with penalty 999999999.0.
  
  for (int p = 0; p < nParticles; ++p) {
    double colSum = arma::accu(fractionsMat.col(p));
    if (colSum > 0.0) {
      normFractions.col(p) = fractionsMat.col(p) / colSum;
      validParticle(p) = 1;
    }
  }
  
  arma::vec costs(nParticles, arma::fill::zeros);
  const double inv_ln10 = 1.0 / std::log(10.0);
  const double ln_n = std::log(static_cast<double>(n));

  // Precompute log(x!) once per gene across the entire swarm
  std::vector<double> log_fact(nGenes, 0.0);
  for (int i = 0; i < nGenes; ++i) {
    if (oneMultiplet(i) > 0.0) {
      log_fact[i] = std::lgamma(oneMultiplet(i) + 1.0);
    }
  }

  // Tile 16 genes per BLAS dgemm call to reduce dispatch overhead while staying in cache
  const int block_genes = 16;
  arma::mat lam_block(block_genes * n, nParticles);
  arma::vec lp_vec(n);

  for (int g0 = 0; g0 < nGenes; g0 += block_genes) {
    const int g_end = std::min(g0 + block_genes, nGenes);
    const int g_count = g_end - g0;
    const int c_start = g0 * n;
    const int c_end = g_end * n - 1;

    // Contiguous column-major layout: (g_count * n) x nParticles
    lam_block.rows(0, g_count * n - 1) =
      singletSubset.cols(c_start, c_end).t() * normFractions;

    for (int p = 0; p < nParticles; ++p) {
      if (validParticle(p) == 0) continue;

      const double* col_ptr = lam_block.colptr(p);

      for (int b = 0; b < g_count; ++b) {
        const int i = g0 + b;
        const double x = oneMultiplet(i);
        const double lf = log_fact[i];

        // Zero-copy view of the n contiguous synthetic multiplets for (gene b, particle p)
        arma::vec lam_vec(const_cast<double*>(col_ptr + b * n), n, false, true);

        if (roundLambda) {
          lam_vec = arma::round(lam_vec);
        }

        if (x == 0.0) {
          // When x == 0, log P(0 | lam) = -lam (no log() needed at all!)
          lp_vec = -lam_vec;
        } else {
          // Vectorized SIMD vvlog across all n = 2000 elements at once
          lp_vec = x * arma::log(arma::clamp(lam_vec, 1e-300, arma::datum::inf)) - lam_vec - lf;
          // Handle any lam <= 0 entries cleanly
          lp_vec.elem(arma::find(lam_vec <= 0.0)).fill(-std::numeric_limits<double>::infinity());
        }

        const double max_lp = lp_vec.max();
        if (!std::isfinite(max_lp)) {
          costs(p) += -323.0052;
        } else {
          // Vectorized SIMD vvexp across all n = 2000 elements at once
          const double sum_exp = arma::accu(arma::exp(lp_vec - max_lp));
          costs(p) += (max_lp + std::log(sum_exp) - ln_n) * inv_ln10;
        }
      }
    }
  }

  for (int p = 0; p < nParticles; ++p) {
    costs(p) = (validParticle(p) == 0) ? 999999999.0 : -costs(p);
  }

  return costs;
}
