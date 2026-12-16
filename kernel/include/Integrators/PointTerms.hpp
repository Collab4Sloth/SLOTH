/**
 * @file PointTerms.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Weak form of the terms of an integrator at an integration point
 * @version 0.1
 * @date 2026-12-08
 *
 * @copyright CEA (C) 2026
 *
 * This file is part of SLOTH.
 *
 * SLOTH is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * SLOTH is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#pragma once

#include <cstddef>
#include <vector>

#include "Coefficients/CoefficientAtPoints.hpp"

//////////////////////////////////////////////////////////////////////////////
// Small vectors and matrices (components beyond the space dimension are zero and not used)
//////////////////////////////////////////////////////////////////////////////

/// Vector of dimension at most 3
struct Vector3 {
  double c[3] = {0., 0., 0.};

  MFEM_HOST_DEVICE double& operator[](const int i) { return c[i]; }
  MFEM_HOST_DEVICE double operator[](const int i) const { return c[i]; }
  MFEM_HOST_DEVICE Vector3& operator+=(const Vector3& b) {
    for (int i = 0; i < 3; ++i) c[i] += b.c[i];
    return *this;
  }
  MFEM_HOST_DEVICE Vector3& operator-=(const Vector3& b) {
    for (int i = 0; i < 3; ++i) c[i] -= b.c[i];
    return *this;
  }
};

MFEM_HOST_DEVICE inline Vector3 operator+(Vector3 a, const Vector3& b) { return a += b; }
MFEM_HOST_DEVICE inline Vector3 operator-(Vector3 a, const Vector3& b) { return a -= b; }
MFEM_HOST_DEVICE inline Vector3 operator-(const Vector3& a) {
  Vector3 r;
  for (int i = 0; i < 3; ++i) r.c[i] = -a.c[i];
  return r;
}
MFEM_HOST_DEVICE inline Vector3 operator*(const double s, const Vector3& a) {
  Vector3 r;
  for (int i = 0; i < 3; ++i) r.c[i] = s * a.c[i];
  return r;
}
MFEM_HOST_DEVICE inline Vector3 operator*(const Vector3& a, const double s) { return s * a; }
MFEM_HOST_DEVICE inline double dot(const Vector3& a, const Vector3& b) {
  return a.c[0] * b.c[0] + a.c[1] * b.c[1] + a.c[2] * b.c[2];
}

/// Matrix of dimension at most 3 x 3
struct Matrix3 {
  double c[3][3] = {};

  MFEM_HOST_DEVICE double& operator()(const int i, const int j) { return c[i][j]; }
  MFEM_HOST_DEVICE double operator()(const int i, const int j) const { return c[i][j]; }
  MFEM_HOST_DEVICE Matrix3& operator+=(const Matrix3& b) {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) c[i][j] += b.c[i][j];
    }
    return *this;
  }
};

MFEM_HOST_DEVICE inline Matrix3 operator+(Matrix3 a, const Matrix3& b) { return a += b; }
MFEM_HOST_DEVICE inline Matrix3 operator*(const double s, const Matrix3& a) {
  Matrix3 r;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) r.c[i][j] = s * a.c[i][j];
  }
  return r;
}
MFEM_HOST_DEVICE inline Matrix3 operator*(const Matrix3& a, const double s) { return s * a; }

/// Identity matrix
MFEM_HOST_DEVICE constexpr Matrix3 identity() {
  return Matrix3{{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
}

/// Matrix with 1 at (i, j), 0 elsewhere
MFEM_HOST_DEVICE inline Matrix3 unit_matrix(const int i, const int j) {
  Matrix3 m;
  m.c[i][j] = 1.;
  return m;
}

//////////////////////////////////////////////////////////////////////////////
// Integration point and weak form
//////////////////////////////////////////////////////////////////////////////

/// Integration point given to a term: values and physical gradients of the interpolated fields
struct QuadraturePoint {
  int q;                    ///< index of the point in the integration rule
  int dim;                  ///< space dimension
  const double* values;     ///< values of the fields: values[k] for field k
  const double* gradients;  ///< physical gradients of the fields: gradients[k dim + d]

  /// Value of the field k
  double value(const int k) const { return values[k]; }
  /// Gradient of the field k
  Vector3 grad(const int k) const {
    Vector3 g;
    for (int d = 0; d < dim; ++d) g.c[d] = gradients[k * dim + d];
    return g;
  }
};

/**
 * @brief Weak form of a residual at an integration point:
 *   R(psi) = integral of ( psi * [psi] + grad(psi) . [grad_psi] ),
 * psi being the test function.
 */
struct WeakForm {
  double psi = 0.;   ///< factor of the test function psi
  Vector3 grad_psi;  ///< factor of the gradient of the test function
};

/**
 * @brief Derivative of a weak form at an integration point with respect to the unknown u of a
 * column block, in the direction du:
 *   dR(psi; du) = integral of ( psi * ([psi.du] du + [psi.grad_du] . grad(du))
 *                 + grad(psi) . ([grad_psi.du] du + [grad_psi.grad_du] grad(du)) ).
 */
struct WeakFormDerivative {
  /// Derivative of the factor of psi
  struct TestFunction {
    double du = 0.;   ///< with respect to du
    Vector3 grad_du;  ///< with respect to grad(du)
  };
  /// Derivative of the factor of grad(psi)
  struct TestGradient {
    Vector3 du;       ///< with respect to du
    Matrix3 grad_du;  ///< with respect to grad(du)
  };
  TestFunction psi;
  TestGradient grad_psi;
};

//////////////////////////////////////////////////////////////////////////////
// Coefficients and values at the integration points
//////////////////////////////////////////////////////////////////////////////

/// Coefficient F(u) at the integration points of an element, derived with respect to the block
/// blk (see CoefficientAtPoints)
struct PointCoefficient {
  const CoefficientAtPoints& c;  ///< values and derivatives at the points
  int blk = 0;                   ///< block of the derivatives du, prime, second

  /// F at the point
  double operator()(const QuadraturePoint& p) const { return c.value(p.q); }
  /// dF/du_blk at the point (zero for an explicit coefficient)
  double du(const QuadraturePoint& p) const { return c.derivative(p.q, blk); }
  /// dF/du_j at the point (zero for an explicit coefficient)
  double du(const QuadraturePoint& p, const int j) const { return c.derivative(p.q, j); }
  /// F'(u) = dF/du_blk at the values selected by the scheme, also for an explicit coefficient
  /// (derivative of an energy)
  double prime(const QuadraturePoint& p) const { return c.energy_derivative(p.q, blk); }
  /// d2F/du_blk^2 at the point
  double second(const QuadraturePoint& p) const { return c.second_derivative(p.q, blk, blk); }
  /// d2F/du_blk du_j at the point
  double second(const QuadraturePoint& p, const int j) const {
    return c.second_derivative(p.q, blk, j);
  }
};

/// Coefficient of each block b at the integration points of an element, derived with respect to
/// the block b
struct PointCoefficients {
  const std::vector<CoefficientAtPoints>& c;

  PointCoefficient operator[](const int b) const {
    return PointCoefficient{c[static_cast<std::size_t>(b)], b};
  }
};

/// Values given at the integration points of an element
struct PointValues {
  const std::vector<double>& v;

  double operator()(const QuadraturePoint& p) const { return v[static_cast<std::size_t>(p.q)]; }
};
