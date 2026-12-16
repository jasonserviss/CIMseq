// -*- mode: C++; c-indent-level: 4; c-basic-offset: 4; indent-tabs-mode: nil; -*-

#include "../inst/include/CIMseq.h"
#include <RcppArmadillo.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

////////////////////////////////////////////////////////////////////////////////
//          ARMADILLO FUNCTIONS TO GENERATE SYNTHETIC MULTIPLETS              //
////////////////////////////////////////////////////////////////////////////////

//' sampleSinglets
//'
//' This function takes a character vector of classes/cell with the same order
//' as the cells in the counts matrix. It returns one random index per unique
//' class and returns them as a integer vector.
//'
//' @param classes Character; a character vector of classes with length equal to
//' the number of cells for which counts exist.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::uvec sampleSinglets(
    CharacterVector classes
){
  CharacterVector uClasses = unique(classes).sort();
  arma::uvec idxToSubset(uClasses.size());
  
  //get indices for each cell type
  for (int y = 0; y < uClasses.size(); y++) {
    IntegerVector idxs;
    for (int j = 0; j < classes.size(); j++) {
      if(classes[j] == uClasses[y]) {idxs.push_back(j);}
    }
    //sample with length 1
    idxToSubset(y) = sample(idxs, 1)[0];
  }
  return idxToSubset;
}

//' subsetSinglets
//'
//' This function takes a counts matrix and subsets the columns according to the
//' indices provided by the idxToSubset argument.
//'
//' @param singlets Matrix; a counts matrix with cells/samples as columns and
//' genes as rows.
//' @param idxToSubset Integer; the indexes of cells/samples to be subset.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::mat subsetSinglets(
    const arma::mat& singlets,
    const arma::uvec& idxToSubset
){
  return singlets.cols(idxToSubset);
}


/**
 * Fast log-density of the Poisson distribution using a precomputed log-factorial.
 *
 * Evaluates log(P(X = x | lambda)) = x * log(lambda) - lambda - log(x!),
 * handling boundary cases for lambda <= 0 and x == 0 without extra log/lgamma calls.
 *
 * @param x Observed non-negative integer count (as double).
 * @param lambda Expected rate parameter (mean of the Poisson distribution).
 * @param log_fact_x Precomputed natural logarithm of x factorial, lgamma(x + 1).
 * @return Natural log-probability (log-PMF) as a double.
 */

inline double fast_log_dpois(double x, double lambda, double log_fact_x) {
  if (lambda <= 0.0) {
    return (x == 0.0) ? 0.0 : -std::numeric_limits<double>::infinity();
  }
  if (x == 0.0) {
    return -lambda;
  }
  return x * std::log(lambda) - lambda - log_fact_x;
}

/**
 * Computes the base-10 logarithm of the mean probability from natural log-probabilities.
 *
 * Uses the log-sum-exp trick to avoid floating-point underflow when averaging
 * very small probabilities across n replicates or synthetic draws.
 *
 * @param log_p Vector containing natural log-probabilities (ln(p_k)).
 * @param n Number of elements in log_p to include in the mean.
 * @return Base-10 logarithm of the arithmetic mean probability, floored at -323.0052
 *         if all inputs are -infinity.
 */

inline double log10_mean_from_logs(const std::vector<double>& log_p, int n) {
  double max_lp = -std::numeric_limits<double>::infinity();
  for (int k = 0; k < n; ++k) {
    if (log_p[k] > max_lp) {
      max_lp = log_p[k];
    }
  }
  if (!std::isfinite(max_lp)) {
    return -323.0052;
  }
  double sum_exp = 0.0;
  for (int k = 0; k < n; ++k) {
    sum_exp += std::exp(log_p[k] - max_lp);
  }
  double ln_mean = max_lp + std::log(sum_exp) - std::log(static_cast<double>(n));
  return ln_mean / std::log(10.0);
}

//' calculateCost
//'
//' Wrapper for deconvolution cost function using the Armadillo C++ library.
//'
//' @param oneMultiplet Integer; a integer vector of rounded counts per million
//' for one multiplet.
//' @param singletSubset Matrix; Numeric matrix with the preallocated singlets.
//' Each of the n synthetic multiplets should be stacked, i.e. rbind.
//' @param fractions Numeric; a numeric vector with length equal to
//' ncol(singlets) indicating the fractions that each column should be
//' multiplied with.
//' @param n Integer; length 1 integer indicating the number of synthetic
//' multiplets to generate.
//' @param roundLambda Logical; Facilitates backwards compatability with previous versions.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

double calculateCost(
    const arma::vec& oneMultiplet,
    const arma::mat& singletSubset,
    const arma::vec& fractions,
    int n,
    bool roundLambda = false
) {
  double fracSum = arma::accu(fractions);
  if (fracSum <= 0.0) {
    return 999999999.0;
  }

  // Normalize fractions onto the simplex and collect non-zero classes
  arma::vec normFractions = fractions / fracSum;
  std::vector<int> active_idx;
  std::vector<double> active_w;
  active_idx.reserve(normFractions.n_elem);
  active_w.reserve(normFractions.n_elem);

  for (arma::uword j = 0; j < normFractions.n_elem; ++j) {
    if (normFractions(j) > 0.0) {
      active_idx.push_back(static_cast<int>(j));
      active_w.push_back(normFractions(j));
    }
  }

  const int nGenes = static_cast<int>(singletSubset.n_cols / n);
  const int nActive = static_cast<int>(active_idx.size());

  double cost = 0.0;
  int ci = 0;
  std::vector<double> log_p(n);

  // Loop over genes
  for (int i = 0; i < nGenes; ++i) {
    const double x = oneMultiplet(i);
    const double log_fact_x = (x > 0.0) ? std::lgamma(x + 1.0) : 0.0;

    // Loop over synthetic multiplets
    for (int k = 0; k < n; ++k) {
      double lambda = 0.0;
      for (int a = 0; a < nActive; ++a) {
        lambda += active_w[a] * singletSubset(active_idx[a], ci);
      }
      if (roundLambda) {
        lambda = std::round(lambda);
      }
      log_p[k] = fast_log_dpois(x, lambda, log_fact_x);
      ++ci;
    }

    cost += log10_mean_from_logs(log_p, n);
  }

  return -cost;
}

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


//' calculateCostOld
//'
//' Wrapper for deconvolution cost function using the Armadillo C++ library.
//'
//' @param oneMultiplet Integer; a integer vector of rounded counts per million
//' for one multiplet.
//' @param singletSubset Matrix; Numeric matrix with the preallocated singlets.
//' Each of the n synthetic multiplets should be stacked, i.e. rbind.
//' @param fractions Numeric; a numeric vector with length equal to
//' ncol(singlets) indicating the fractions that each column should be
//' multiplied with.
//' @param n Integer; length 1 integer indicating the number of synthetic
//' multiplets to generate.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

double calculateCostOld(
  const arma::vec& oneMultiplet,
  const arma::mat& singletSubset,
  const arma::vec& fractions,
  int n
){
  //check all 0 fractions
  if(accu(fractions) == 0) {
    return 999999999;
  }
  
  //normalize fractions
  arma::vec normFractions = fractions / accu(fractions);
  
  //optimize column-major
  //arma::mat tSinglets = singletSubset.t();
  
  //loop over genes
  double cost = 0;
  int ci = 0;
  // Loop over genes
  for (int i = 0; i != (singletSubset.n_cols / n); i++){
    // Loop over synthetic multiplets
    double pSums = 0;
    for(int k = 0; k != n; k++) {
      double adjustedSums = 0;
      //Loop over fractions
      for (int j = 0; j != normFractions.n_elem; j++) {
        adjustedSums += normFractions(j) * singletSubset(j, ci);
      }
      pSums += R::dpois(oneMultiplet(i), std::round(adjustedSums), false);
      ++ci;
    }
    pSums /= double(n);
    double lpSums = std::log10(pSums);
    if(lpSums == -std::numeric_limits<double>::infinity()) {
      lpSums = -323.0052;
    }
    cost += lpSums;
  }
  return -cost;
}

////////////////////////////////////////////////////////////////////////////////
//                        FUNCTIONS FOR TESTING ETC.                          //
////////////////////////////////////////////////////////////////////////////////

//' normalizeFractions
//'
//' Takes a numeric vector and scales to [0, 1] by dividing with its sum.
//'
//' @param fractions Numeric; a numeric vector.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::vec normalizeFractions(
    const arma::vec& fractions
){
  return fractions / accu(fractions);
}

//' adjustAccordingToFractions
//'
//' This function takes a counts matrix and subsets the columns according to the
//' indices provided by the idxToSubset argument.
//'
//' @param fractions Numeric; a numeric vector with length equal to
//' ncol(singlets) indicating the fractions that each column should be
//' multiplied with.
//' @param singlets Matrix; a counts matrix with cells/samples as columns and
//' genes as rows.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::mat adjustAccordingToFractions(
    const arma::vec& fractions,
    const arma::mat& singlets
){
  return singlets * arma::diagmat(fractions);
}

//' multipletSums
//'
//' This function takes a counts matrix and calculates the row sums. Output is
//' subsequently rounded for integration downstream.
//'
//' @param adjusted Matrix; a counts matrix with cells/samples as columns and
//' genes as rows.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::mat multipletSums(
    const arma::mat& adjusted
){
  return arma::round(arma::sum(adjusted, 1));
}

//' vecToMat
//'
//' This function takes a vector and reformats it to a matrix in a column-wise
//' fashion. Since Armadillo "builds" the matrix column-wise, some code tricks
//' are employed to automagically deliever the expected result.
//'
//' @param vec Numeric; the vector to reformat.
//' @param nr integer; length 1 integer indicating the number of matrix rows.
//' @param nc integer; length 1 integer indicating the number of matrix columns.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

arma::mat vecToMat(arma::vec vec, int nr, int nc){
  arma::mat X(vec.memptr(), nc, nr, false, false);
  return X.t();
}

//' calculateCostDensity
//'
//' This function takes a vector of gene counts per million for one multiplet
//' that is being deconvoluted and a matrix of synthetic multiplets. It then
//' calculates the poisson density for each gene count and each corresponding
//' value in the matrix row.
//'
//' @param oneMultiplet Numeric; a numeric vector of counts per million for one
//' multiplet.
//' @param syntheticMultiplets Matrix; a numeric matrix of synthetic multiplets
//' with samples as columns and genes as rows.
//' @author Jason T. Serviss
// [[Rcpp::export]]

arma::mat calculateCostDensity(
    arma::vec oneMultiplet,
    arma::mat syntheticMultiplets
){
  int nr = syntheticMultiplets.n_rows;
  int nc = syntheticMultiplets.n_cols;
  arma::mat densities(nr, nc);
  //oneMultiplet = round(oneMultiplet); should be done upstream
  
  for(int i = 0; i < nr; i++) {
    for(int j = 0; j < nc; j++) {
      densities(i, j) = R::dpois(oneMultiplet(i), syntheticMultiplets(i, j), false);
    }
  }
  
  return densities;
}

//' calculateLogRowMeans
//'
//' This function takes a matrix of poisson densities and calculates the row
//' means and subsequently their log10 values.
//'
//' @param densities Numeric; a numeric vector of densities.
//' @author Jason T. Serviss
// [[Rcpp::export]]

arma::vec calculateLogRowMeans(
    const arma::mat& densities
){
  arma::vec means = mean(densities, 1);
  return log10(means);
}

//' fixNegInf
//'
//' This function takes a numeric vector and replaces -Inf values with
//' -323.0052. Note: since log10(10^-324) gives -Inf but log10(10^-323)
//' gives -323.0052
//'
//' @param means Numeric; a numeric vector of log10 row means.
//' @author Jason T. Serviss
// [[Rcpp::export]]

arma::vec fixNegInf(
    arma::vec& means
){
  arma::vec noInfMeans(means.n_elem);
  means.elem(find_nonfinite(means)).fill(-323.0052);
  return means;
}

//' costNegSum
//'
//' This function takes a numeric vector and calculates the negative sum.
//'
//' @param means Numeric; a numeric vector of log10 row means.
//' @author Jason T. Serviss
// [[Rcpp::export]]

double costNegSum(
    arma::vec means
){
  double cost = accu(means) *  -1;
  return cost;
}

//' costCalc
//'
//' This function takes a vector of gene counts per million for one multiplet
//' that is being deconvoluted and a matrix of synthetic multiplets and
//' calculates the cost which is returned to the optimization algorithm during
//' deconvolution.
//'
//' @param oneMultiplet Numeric; a numeric vector of counts per million for one
//' multiplet.
//' @param syntheticMultiplets Matrix; a numeric matrix of synthetic multiplets
//' with samples as columns and genes as rows.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

double costCalc(
    const arma::vec oneMultiplet,
    const arma::mat& syntheticMultiplets
){
  
  //calculate densities
  arma::mat ds = calculateCostDensity(oneMultiplet, syntheticMultiplets);
  
  //calculate log10 row means
  arma::vec means = calculateLogRowMeans(ds);
  
  //Replace -Inf with -323.0052
  arma::vec noInfMeans = fixNegInf(means);
  
  //calculate negative sum and return
  return costNegSum(noInfMeans);
}

//' cost
//'
//' Wrapper for deconvolution cost function using the Armadillo C++ library.
//'
//' @param oneMultiplet Integer; a integer vector of rounded counts per million
//' for one multiplet.
//' @param singletSubset Matrix; a counts matrix or pre-subsetted singlets.
//' Typically from the .subsetSinglets function.
//' @param fractions Numeric; a numeric vector with length equal to
//' ncol(singlets) indicating the fractions that each column should be
//' multiplied with.
//' @param n Integer; length 1 integer indicating the number of synthetic
//' multiplets to generate.
//' @author Jason T. Serviss
//' @export
// [[Rcpp::export]]

double cost(
    const arma::vec& oneMultiplet,
    const arma::mat& singletSubset,
    const arma::vec& fractions,
    const int n
){
  
  //check all 0 fractions
  if(accu(fractions) == 0) {
    return 999999999;
  }
  
  //normalize fractions
  arma::vec f = normalizeFractions(fractions); //note: returns a matrix(?)
  
  //adjust according to fractions
  arma::mat adjusted = adjustAccordingToFractions(f, singletSubset);
  
  //rowSums
  arma::mat rs = multipletSums(adjusted);
  
  //reformat to wide
  arma::mat sm = vecToMat(rs, oneMultiplet.n_elem, n);
  
  //calculate cost
  double cost = costCalc(oneMultiplet, sm);
  
  return cost;
}

