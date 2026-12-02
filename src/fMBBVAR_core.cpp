#include "fMBBVAR_core.h"
#include <algorithm>
#include <cmath>

// Tile a blockSize-row centering matrix down to final_size rows
static arma::mat make_centering_full(const arma::mat& centering,
                                     int nBlock, int actualBlockSize, int final_size) {
  arma::mat cf(final_size, centering.n_cols, arma::fill::none);
  for (int i = 0; i < nBlock; ++i) {
    int start_row = i * actualBlockSize;
    int end_row   = std::min(start_row + actualBlockSize - 1, final_size - 1);
    cf.rows(start_row, end_row) = centering.rows(0, end_row - start_row);
  }
  return cf;
}

MBBSamplerState fmbb_precompute_cpp(const arma::mat& eps, int lags, int BlockSize,
                                    const arma::mat* M) {
  const int Tp = eps.n_rows;
  const int N  = eps.n_cols;
  const int T  = Tp + lags;
  const bool has_M = (M != nullptr);
  const int k  = has_M ? static_cast<int>(M->n_cols) : 0;

  int actualBlockSize = BlockSize;
  if (actualBlockSize <= 0)
    actualBlockSize = static_cast<int>(std::round(5.03 * std::pow(Tp, 0.25)));

  const int nBlock        = static_cast<int>(std::ceil(static_cast<double>(T - lags) / actualBlockSize));
  const int nBlocks_avail = T - lags - actualBlockSize + 1;
  const int final_size    = T - lags;
  const int center_end    = T - lags - actualBlockSize;

  MBBSamplerState s;
  s.Blocks.set_size(actualBlockSize, N, nBlocks_avail);
  for (int j = 0; j < nBlocks_avail; ++j)
    s.Blocks.slice(j) = eps.rows(j, j + actualBlockSize - 1);

  arma::mat centering(actualBlockSize, N, arma::fill::none);
  for (int j = 0; j < actualBlockSize; ++j)
    centering.row(j) = arma::mean(eps.rows(j, j + center_end), 0);
  s.centering_full = make_centering_full(centering, nBlock, actualBlockSize, final_size);

  if (has_M) {
    s.MBlocks.set_size(actualBlockSize, k, nBlocks_avail);
    for (int j = 0; j < nBlocks_avail; ++j)
      s.MBlocks.slice(j) = M->rows(j, j + actualBlockSize - 1);

    // Instruments are centred on their non-zero values only, keeping the
    // sample mean of the non-zero values (Kaenzig 2021, runProxyVAR.m)
    arma::rowvec Mmean(k, arma::fill::zeros);
    for (int col = 0; col < k; ++col) {
      arma::vec col_vec = M->col(col);
      arma::uvec nz = arma::find(col_vec != 0.0);
      if (nz.n_elem > 0) Mmean(col) = arma::mean(col_vec.elem(nz));
    }
    arma::mat Mcentering(actualBlockSize, k, arma::fill::zeros);
    for (int j = 0; j < actualBlockSize; ++j) {
      arma::mat subM = M->rows(j, j + center_end);
      for (int col = 0; col < k; ++col) {
        arma::vec col_vec = subM.col(col);
        arma::uvec nz = arma::find(col_vec != 0.0);
        if (nz.n_elem > 0)
          Mcentering(j, col) = arma::mean(col_vec.elem(nz)) - Mmean(col);
      }
    }
    s.Mcentering_full = make_centering_full(Mcentering, nBlock, actualBlockSize, final_size);
  }

  s.nBlock          = nBlock;
  s.nBlocks_avail   = nBlocks_avail;
  s.final_size      = final_size;
  s.actualBlockSize = actualBlockSize;
  s.N               = N;
  s.k               = k;
  s.has_M           = has_M;
  return s;
}

arma::imat fmbb_draw_cpp(const MBBSamplerState& s, int nboot) {
  arma::imat index(s.nBlock, nboot, arma::fill::none);
  for (int b = 0; b < nboot; ++b)
    index.col(b) = tm_randi_ivec(s.nBlock, 0, s.nBlocks_avail - 1);
  return index;
}

MBBVARResult fmbb_sample_cpp(const MBBSamplerState& s, const arma::ivec& index) {
  arma::mat U_boot(s.final_size, s.N, arma::fill::none);
  arma::mat M_boot;
  if (s.has_M) M_boot.set_size(s.final_size, s.k);

  for (int j = 0; j < s.nBlock; ++j) {
    int start_row    = j * s.actualBlockSize;
    int end_row      = std::min(start_row + s.actualBlockSize - 1, s.final_size - 1);
    int rows_to_copy = end_row - start_row + 1;
    U_boot.rows(start_row, end_row) =
        s.Blocks.slice(index(j)).rows(0, rows_to_copy - 1);
    if (s.has_M)
      M_boot.rows(start_row, end_row) =
          s.MBlocks.slice(index(j)).rows(0, rows_to_copy - 1);
  }

  MBBVARResult result;
  result.eps_boot = U_boot - s.centering_full;

  if (s.has_M) {
    for (int col = 0; col < s.k; ++col)
      for (int i = 0; i < s.final_size; ++i)
        if (M_boot(i, col) != 0.0)
          M_boot(i, col) -= s.Mcentering_full(i, col);
  }
  result.M_boot = M_boot;
  return result;
}
