#ifndef FSPECTRALFEVD_CORE_H
#define FSPECTRALFEVD_CORE_H

#include "tm_platform.h"

arma::vec fSpectralFEVD_cpp(const arma::cube& D, const arma::mat& irf_s,
                              const arma::vec& band, int J, bool fourier);

#endif // FSPECTRALFEVD_CORE_H
