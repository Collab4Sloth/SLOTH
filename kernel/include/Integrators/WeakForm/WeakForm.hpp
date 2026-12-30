/**
 * @file WeakForm.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Types used by the integrands at an integration point: small vectors and matrices, weak
 * form and its derivative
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

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

//////////////////////////////////////////////////////////////////////////////
// Small vectors and matrices (components beyond the space dimension are zero and not used)
//////////////////////////////////////////////////////////////////////////////

/// Vector of dimension at most 3
struct Vector3 {
  double c[3] = {0., 0., 0.};

  MFEM_HOST_DEVICE double& operator[](const int i) { return this->c[i]; }
  MFEM_HOST_DEVICE double operator[](const int i) const { return this->c[i]; }
  MFEM_HOST_DEVICE Vector3& operator+=(const Vector3& b) {
    for (int i = 0; i < 3; ++i) this->c[i] += b.c[i];
    return *this;
  }
  MFEM_HOST_DEVICE Vector3& operator-=(const Vector3& b) {
    for (int i = 0; i < 3; ++i) this->c[i] -= b.c[i];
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

  MFEM_HOST_DEVICE double& operator()(const int i, const int j) { return this->c[i][j]; }
  MFEM_HOST_DEVICE double operator()(const int i, const int j) const { return this->c[i][j]; }
  MFEM_HOST_DEVICE Matrix3& operator+=(const Matrix3& b) {
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) this->c[i][j] += b.c[i][j];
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
// Weak form at an integration point
//////////////////////////////////////////////////////////////////////////////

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
