/**
 * @file ResidualKernel.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Residual of an integrand on all the elements of the mesh, on the host or on the device
 * @version 0.1
 * @date 2026-12-28
 *
 * Copyright CEA (C) 2026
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

#include "Integrators/PointGeometry.hpp"
#include "Integrators/WeakForm/Point.hpp"
#include "Integrators/WeakForm/PointContributions.hpp"
#include "Integrators/WeakForm/WeakForm.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

namespace weak_form {

/// Largest number of interpolated fields: size of the local arrays of residual_on_element
inline constexpr int kMaxKernelFields = 64;

/**
 * @brief Data read by residual_on_mesh, and residual computed. Pointers on arrays owned by the
 * caller, obtained with Read() and ReadWrite(): valid where mfem::forall runs, host or device.
 *
 * All the elements have the same type, all the fields and all the rows have the same finite
 * element. The points of the mesh are numbered element by element: e nq + q.
 *
 * Reference element: the same tables are read for all the elements, the gradients of the shape
 * functions are never transformed (see residual_on_element).
 */
struct ResidualKernelData {
  int ne = 0;       ///< number of elements
  int nq = 0;       ///< number of points of an element
  int nd = 0;       ///< number of dofs of an element, for one field
  int nd_mesh = 0;  ///< number of nodes of an element of the mesh

  const double* weights = nullptr;      ///< weights of the integration rule: [q]
  const double* shape = nullptr;        ///< shape functions: [i + nd q]
  const double* dshape = nullptr;       ///< their reference derivatives: [i + nd (d + DIM q)]
  const double* mesh_dshape = nullptr;  ///< the same for the mesh: [a + nd_mesh (d + DIM q)]
  const double* nodes = nullptr;        ///< nodes of the elements: [s + DIM (a + nd_mesh e)]

  int nb_fields = 0;               ///< number of interpolated fields (slots)
  const double* fields = nullptr;  ///< dofs of the fields: [i + nd (e + ne slot)]

  int nb_replicas = 0;              ///< number of replicas of the equations
  int nb_members = 0;               ///< members of all the fields of a replica
  const int* row_blocks = nullptr;  ///< row block of each replica: [r]

  /**
   * Data of the points of the replica 0. residual_on_element fills values and gradients and, for
   * the replica r, moves field_slots and field_blocks by r nb_members, coefficients by
   * r nb_coefficients. The coefficients are given at the points of the mesh. Not handled: energy,
   * velocity, normals and auxiliary variables.
   */
  PointData point;

  double* residual = nullptr;  ///< residual, incremented: [i + nd (e + ne block)]
};

/**
 * @brief Value and reference gradient of a field at a point: u = sum_i u_i psi_i and
 * grad_ref(d) = sum_i u_i dpsi_i/dxi_d.
 *
 * @tparam DIM Dimension of the gradient, 0 for a physics without gradients
 * @param nd Number of dofs
 * @param shape Shape functions at the point: [i]
 * @param dshape Their derivatives on the reference element: [i + nd d] (not read if DIM = 0)
 * @param u Dofs of the field on the element
 * @param grad_ref Reference gradient: [d]
 * @return Value of the field
 */
template <int DIM>
MFEM_HOST_DEVICE inline double interpolate_on_reference(const int nd, const double* shape,
                                                        const double* dshape, const double* u,
                                                        double* grad_ref) {
  double value = 0.;
  for (int d = 0; d < DIM; ++d) grad_ref[d] = 0.;
  for (int i = 0; i < nd; ++i) {
    value += shape[i] * u[i];
    for (int d = 0; d < DIM; ++d) grad_ref[d] += dshape[i + nd * d] * u[i];
  }
  return value;
}

/**
 * @brief Physical gradient of a field: grad(u) = J^-T grad_ref(u).
 *
 * @tparam DIM Dimension of the space and of the element
 * @param inverse Inverse of the Jacobian J of the element: [d + DIM s]
 * @param grad_ref Reference gradient: [d]
 * @param grad Physical gradient: [s]
 */
template <int DIM>
MFEM_HOST_DEVICE inline void to_physical_gradient(const double* inverse, const double* grad_ref,
                                                  double* grad) {
  for (int s = 0; s < DIM; ++s) {
    grad[s] = 0.;
    for (int d = 0; d < DIM; ++d) grad[s] += inverse[d + DIM * s] * grad_ref[d];
  }
}

/**
 * @brief Weak form on the reference element: R.psi is unchanged and R.grad_psi becomes
 * J^-1 R.grad_psi, so that R.grad_psi . grad(psi) = (J^-1 R.grad_psi) . grad_ref(psi).
 *
 * @tparam DIM Dimension of the space and of the element, 0 for a physics without gradients
 * @param inverse Inverse of the Jacobian J of the element: [d + DIM s]
 * @param R Weak form given by the integrand
 * @return Weak form to use with the shape functions of the reference element
 */
template <int DIM>
MFEM_HOST_DEVICE inline WeakForm to_reference(const double* inverse, const WeakForm& R) {
  WeakForm R_ref;
  R_ref.psi = R.psi;
  for (int s = 0; s < DIM; ++s) {
    for (int d = 0; d < DIM; ++d) R_ref.grad_psi[d] += inverse[d + DIM * s] * R.grad_psi[s];
  }
  return R_ref;
}

/**
 * @brief Residual of the integrand on the element e, for all the replicas of its equations.
 *
 * At each point:
 *   1. geometry: J^-1 and w |J|;
 *   2. each field: value and reference gradient, then physical gradient J^-T grad_ref(u);
 *   3. each replica: Integrand::residual, in the physical space as in PointIntegrator, then
 *      J^-1 R.grad_psi and product by the shape functions of the reference element.
 *
 * @remark PointIntegrator transforms the gradients of the nd shape functions, once for all the
 * blocks. Here one gradient is transformed for each field and one flux for each replica: less work
 * when there are fewer fields and replicas than shape functions.
 *
 * @tparam Integrand Integrand of the equations
 * @tparam DIM Dimension of the space and of the elements
 * @tparam GRADIENT_DIM DIM, or 0 if the integrand does not use gradients
 * @param data Data of the mesh
 * @param e Element
 */
template <class Integrand, int DIM, int GRADIENT_DIM>
MFEM_HOST_DEVICE inline void residual_on_element(const ResidualKernelData& data, const int e) {
  const int nd = data.nd;
  double values[kMaxKernelFields];
  double gradients[kMaxKernelFields * (GRADIENT_DIM > 0 ? GRADIENT_DIM : 1)];
  PointData point = data.point;
  point.dim = DIM;
  point.values = values;
  point.gradients = GRADIENT_DIM > 0 ? gradients : nullptr;

  for (int q = 0; q < data.nq; ++q) {
    double inverse[DIM * DIM];
    const double w = data.weights[q] *
                     point_geometry<DIM, DIM>(data.nd_mesh, data.nodes + DIM * data.nd_mesh * e,
                                              data.mesh_dshape + data.nd_mesh * DIM * q, inverse);

    const double* shape = data.shape + nd * q;
    const double* dshape = data.dshape + nd * GRADIENT_DIM * q;
    for (int slot = 0; slot < data.nb_fields; ++slot) {
      double grad_ref[GRADIENT_DIM > 0 ? GRADIENT_DIM : 1];
      values[slot] = interpolate_on_reference<GRADIENT_DIM>(
          nd, shape, dshape, data.fields + nd * (e + data.ne * slot), grad_ref);
      to_physical_gradient<GRADIENT_DIM>(inverse, grad_ref, gradients + GRADIENT_DIM * slot);
    }

    for (int r = 0; r < data.nb_replicas; ++r) {
      point.replica = r;
      point.field_slots = data.point.field_slots + r * data.nb_members;
      point.field_blocks = data.point.field_blocks + r * data.nb_members;
      point.coefficients = data.point.coefficients + r * data.point.nb_coefficients;
      // The values and the gradients are those of this point, the coefficients those of the mesh
      const Point<Integrand> p(point, e * data.nq + q);
      WeakForm R;
      Integrand::residual(p, R);
      add_point_residual<GRADIENT_DIM>(to_reference<GRADIENT_DIM>(inverse, R), w, nd, shape, dshape,
                                       data.residual + nd * (e + data.ne * data.row_blocks[r]));
    }
  }
}

/**
 * @brief Adds the residual of the integrand on all the elements, element by element (not summed
 * between the elements): same values as PointIntegrator::AssembleElementVector.
 *
 * The same code runs on the host, as a loop over the elements, and on the device.
 *
 * @remark mfem::forall and the inverse of J (mfem::kernels) come from MFEM. The integrators of MFEM
 * with a device kernel (AssemblePA, AddMultPA) are not used: each one is written for one equation,
 * here the kernel is written once for all the integrands.
 * @remark Free function: nvcc refuses a device lambda in a private method or in a generic lambda.
 *
 * @tparam Integrand Integrand of the equations
 * @tparam DIM Dimension of the space and of the elements
 * @tparam GRADIENT_DIM DIM, or 0 if the integrand does not use gradients
 * @param data Data of the mesh
 */
template <class Integrand, int DIM, int GRADIENT_DIM>
void residual_on_mesh(const ResidualKernelData& data) {
  static_assert(GRADIENT_DIM == DIM || GRADIENT_DIM == 0,
                "residual_on_mesh: physical gradients of dimension DIM, or no gradient");
  MFEM_VERIFY(data.nb_fields <= kMaxKernelFields,
              "Error in residual_on_mesh: too many fields, increase kMaxKernelFields.");
  const ResidualKernelData d = data;  // copied in the device lambda
  mfem::forall(d.ne, [=] MFEM_HOST_DEVICE(int e) {
    residual_on_element<Integrand, DIM, GRADIENT_DIM>(d, e);
  });
}

}  // namespace weak_form
