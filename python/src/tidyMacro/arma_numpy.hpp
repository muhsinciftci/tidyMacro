// numpy <-> Armadillo conversion for the nanobind bindings.
//
// Inputs:  float64 arrays in Fortran (column-major) order are viewed by
//          Armadillo without a copy. nanobind converts other layouts/dtypes
//          implicitly (one copy) before the call.
// Outputs: the Armadillo object is moved to the heap and handed to numpy;
//          a capsule frees it when the array is garbage collected. No copy.
#pragma once

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include "tm_platform.h"
#include <utility>

namespace nb = nanobind;

namespace tmpy {

using MatIn  = nb::ndarray<const double, nb::ndim<2>, nb::f_contig, nb::device::cpu>;
using CubeIn = nb::ndarray<const double, nb::ndim<3>, nb::f_contig, nb::device::cpu>;

template <typename T>
using ArrOut = nb::ndarray<nb::numpy, T, nb::f_contig>;

// Read-only views (copy_aux_mem = false, strict = true). The core takes
// const references, so the numpy buffer is never written.
inline arma::mat as_mat(const MatIn& a) {
  return arma::mat(const_cast<double*>(a.data()), a.shape(0), a.shape(1),
                   false, true);
}
inline arma::cube as_cube(const CubeIn& a) {
  return arma::cube(const_cast<double*>(a.data()), a.shape(0), a.shape(1),
                    a.shape(2), false, true);
}

template <typename eT>
ArrOut<eT> to_numpy(arma::Mat<eT>&& m) {
  auto* p = new arma::Mat<eT>(std::move(m));
  nb::capsule owner(p, [](void* q) noexcept { delete static_cast<arma::Mat<eT>*>(q); });
  const size_t shape[2] = {p->n_rows, p->n_cols};
  return ArrOut<eT>(p->memptr(), 2, shape, owner);
}

template <typename eT>
ArrOut<eT> to_numpy(arma::Cube<eT>&& c) {
  auto* p = new arma::Cube<eT>(std::move(c));
  nb::capsule owner(p, [](void* q) noexcept { delete static_cast<arma::Cube<eT>*>(q); });
  const size_t shape[3] = {p->n_rows, p->n_cols, p->n_slices};
  return ArrOut<eT>(p->memptr(), 3, shape, owner);
}

// 1-D numpy array from an Armadillo vector (R returns these as N x 1).
template <typename eT>
ArrOut<eT> to_numpy_vec(arma::Col<eT>&& v) {
  auto* p = new arma::Col<eT>(std::move(v));
  nb::capsule owner(p, [](void* q) noexcept { delete static_cast<arma::Col<eT>*>(q); });
  const size_t shape[1] = {p->n_elem};
  return ArrOut<eT>(p->memptr(), 1, shape, owner);
}

}  // namespace tmpy
