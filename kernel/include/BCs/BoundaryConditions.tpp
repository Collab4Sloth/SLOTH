/**
 * @file BoundaryConditions.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief BoundaryConditions class used to build and manage boundary conditions
 * @version 0.1
 * @date 2025-09-05
 *
 * @anchor bcs
 *
 * @copyright CEA (C) 2025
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

#include <algorithm>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

#include "BCs/Boundary.hpp"
#include "Coefficients/Coefficient.hpp"
#include "Coefficients/Coefficients.hpp"
#include "Coefficients/MfemFileCoefficient.hpp"
#include "Spatial/Spatial.hpp"
#include "Utils/Utils.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new Boundary Conditions:: Boundary Conditions object
 *
 * @tparam Args
 * @param fespace
 * @param mesh_max_bdr_attributes
 * @param boundaries
 */
template <class T, int DIM>
template <class... Args>
BoundaryConditions<T, DIM>::BoundaryConditions(SpatialDiscretization<T, DIM>* spatial,
                                               const Args&... boundaries) {
  bool must_be_periodic = spatial->is_periodic();

  this->fespace_ = spatial->get_finite_element_space();

  auto bdrs = std::vector<Boundary>{boundaries...};

  // Indices covered by each boundary, from its index or from the boundary attribute sets
  const mfem::AttributeSets& bdr_sets = spatial->get_bdr_attribute_sets();
  std::size_t nb_bdr_indices = 0;
  for (auto& bdr : bdrs) {
    bdr.resolve_indices(bdr_sets);
    nb_bdr_indices += bdr.get_boundary_indices().size();
    auto& ids = this->bdr_indices_by_name_[bdr.get_boundary_name()];
    ids.insert(ids.end(), bdr.get_boundary_indices().begin(), bdr.get_boundary_indices().end());
  }

  auto mesh_max_bdr_attributes = nb_bdr_indices;
  // If periodic, the number of boundary indices is used
  // Consistency is checked later
  if (!must_be_periodic) {
    mesh_max_bdr_attributes = spatial->get_max_bdr_attributes();
  }

  // Marker arrays: one entry per boundary attribute of the mesh. A periodic mesh keeps the boundary
  // elements of the identified faces (mfem::Mesh::MakePeriodic), whose attributes index the markers
  // in GetEssentialTrueDofs: the markers cover them all (zero entries), otherwise these reads are
  // out of bounds and the essential dofs are arbitrary.
  const mfem::Array<int>& mesh_bdr_attributes = this->fespace_->GetMesh()->bdr_attributes;
  const std::size_t marker_size =
      std::max(mesh_max_bdr_attributes,
               mesh_bdr_attributes.Size() > 0
                   ? static_cast<std::size_t>(std::max(mesh_bdr_attributes.Max(), 0))
                   : std::size_t{0});
  this->Neumann_bdr_.SetSize(static_cast<int>(marker_size));
  this->Robin_bdr_.SetSize(static_cast<int>(marker_size));
  this->Dirichlet_bdr_.SetSize(static_cast<int>(marker_size));
  this->Dirichlet_value_.SetSize(static_cast<int>(marker_size));
  this->Neumann_bdr_ = 0;
  this->Robin_bdr_ = 0;
  this->Dirichlet_bdr_ = 0;
  this->Dirichlet_value_ = 0.;
  bool exist_periodic_bdr = false;
  for (const auto& bdr : bdrs) {
    if (bdr.is_periodic_boundary()) {
      exist_periodic_bdr = true;
      break;
    }
  }

  if (!must_be_periodic && exist_periodic_bdr) {
    mfem::mfem_error(
        "BoundaryConditions::BoundaryConditions(): mesh is not defined as periodic but at least "
        "one boundary is flagged periodic. Please check your data");
  }

  if (must_be_periodic && !exist_periodic_bdr) {
    mfem::mfem_error(
        "BoundaryConditions::BoundaryConditions(): mesh is defined as periodic but no boundary is "
        "flagged periodic. Please check your data");
  }

  bool test_standard_bdr = mesh_max_bdr_attributes == nb_bdr_indices;

  if (exist_periodic_bdr || test_standard_bdr) {
    std::unordered_set<int> id_seen;

    for (const auto& bdr : bdrs) {
      const auto& boundary_type_ = bdr.get_boundary_type();
      for (const int id : bdr.get_boundary_indices()) {
        // Check index value
        if (id < 0 || id >= static_cast<int>(mesh_max_bdr_attributes)) {
          std::string msg = "BoundaryConditions::BoundaryConditions(): bad index " +
                            std::to_string(id) + " for boundary '" + bdr.get_boundary_name() +
                            "'. Index should be in [0, " + std::to_string(mesh_max_bdr_attributes) +
                            ")";
          mfem::mfem_error(msg.c_str());
        }

        // Check unicity
        if (!id_seen.insert(id).second) {
          std::string msg = "BoundaryConditions::BoundaryConditions(): duplicated index " +
                            std::to_string(id) + " (boundary '" + bdr.get_boundary_name() +
                            "'). Each boundary attribute should belong to a single boundary";
          mfem::mfem_error(msg.c_str());
        }

        // Create marker arrays
        if (boundary_type_ == BoundaryConditionType::Dirichlet) {
          this->Dirichlet_bdr_[id] = 1;
          this->Dirichlet_value_[id] = bdr.get_boundary_value();
        } else if (boundary_type_ == BoundaryConditionType::Neumann) {
          this->Neumann_bdr_[id] = 1;
        } else if (boundary_type_ == BoundaryConditionType::Robin) {
          this->Robin_bdr_[id] = 1;
        }
      }
    }
    this->fespace_->GetEssentialTrueDofs(this->Dirichlet_bdr_, this->ess_tdof_list_);
  } else {
    std::string msg =
        "BoundaryConditions::BoundaryConditions(): user-defined boundaries cover " +
        std::to_string(nb_bdr_indices) +
        " boundary attributes, inconsistent with the total number of boundary attributes of the "
        "mesh " +
        std::to_string(mesh_max_bdr_attributes);
    mfem::mfem_error(msg.c_str());
  }
}

/**
 * @brief return the list of essential dofs
 *
 * @return mfem::Array<int> array of essential dofs
 */
template <class T, int DIM>
mfem::Array<int> BoundaryConditions<T, DIM>::GetEssentialDofs() {
  return this->ess_tdof_list_;
}

/**
 * @brief Recompute the list of essential true dofs on the current state of
 *        the finite element space.
 *
 * @details The list is first computed by the constructor. It must be
 *          recomputed after any mesh modification (refinement,
 *          derefinement, rebalancing), which changes the true dof
 *          numbering: the Dirichlet markers are boundary attributes and
 *          remain valid, only the dof list changes.
 */
template <class T, int DIM>
void BoundaryConditions<T, DIM>::UpdateEssentialDofs() {
  this->ess_tdof_list_.DeleteAll();
  this->fespace_->GetEssentialTrueDofs(this->Dirichlet_bdr_, this->ess_tdof_list_);
}

/**
 * @brief return the marker array for the boundary condition
 *
 * @return mfem::Array<int> marker array for the boundary condition
 */
template <class T, int DIM>
mfem::Array<int> BoundaryConditions<T, DIM>::get_marker_array(const std::string& boundary_type) {
  if (boundary_type == "Neumann") {
    return this->Neumann_bdr_;
  }
  if (boundary_type == "Robin") {
    return this->Robin_bdr_;
  }

  mfem::Array<int> null_bdr(this->Neumann_bdr_.Size());
  null_bdr = 0;
  return null_bdr;
}

/**
 * @brief Return the indices (attribute - 1) of the boundary with the given name
 *
 * @tparam T Finite element collection type.
 * @tparam DIM Spatial dimension.
 * @param boundary_name Name of a Boundary given to the constructor.
 * @return const std::vector<int>& Indices of the boundary.
 */
template <class T, int DIM>
const std::vector<int>& BoundaryConditions<T, DIM>::get_boundary_indices(
    const std::string& boundary_name) const {
  const auto it = this->bdr_indices_by_name_.find(boundary_name);
  if (it == this->bdr_indices_by_name_.end()) {
    std::string names;
    for (const auto& [name, ids] : this->bdr_indices_by_name_) names += " '" + name + "'";
    const std::string msg = "BoundaryConditions::get_boundary_indices(): unknown boundary '" +
                            boundary_name + "'. Available boundaries:" + names;
    mfem::mfem_error(msg.c_str());
  }
  return it->second;
}

/**
 * @brief Add to the boundary indices of each coefficient the indices of the boundaries it names
 * (set_bdr_names_coef()). Coefficients without boundary names are left unchanged.
 *
 * @tparam T Finite element collection type.
 * @tparam DIM Spatial dimension.
 * @param coefficients Coefficients of the variable associated with these boundary conditions.
 */
template <class T, int DIM>
void BoundaryConditions<T, DIM>::resolve_coefficient_boundaries(Coefficients& coefficients) const {
  for (std::size_t l = 0; l < coefficients.size(); l++) {
    auto& coef = coefficients[l];
    const auto& names = coef.get_bdr_names_coef();
    if (names.empty()) continue;

    const auto given_ids = coef.get_bdr_index_coef();
    std::set<int> ids(given_ids.begin(), given_ids.end());
    for (const auto& name : names) {
      const auto& named_ids = this->get_boundary_indices(name);
      ids.insert(named_ids.begin(), named_ids.end());
    }
    coef.set_bdr_index_coef(std::vector<int>(ids.begin(), ids.end()));
  }
}

/**
 * @brief Set dirichlet boundary conditions
 *
 * @param u unknown vector
 * @param coefficients coefficients list for the variable
 * @param auxvars_unk unknown vectors of the auxiliary variables
 *
 */
template <class T, int DIM>
void BoundaryConditions<T, DIM>::SetDirichletBoundaryConditions(
    mfem::Vector& u, Coefficients& coefficients, std::vector<mfem::Vector> auxvars_unk) {
  const int nb_bdr = this->Dirichlet_bdr_.Size();
  mfem::Array<int> tmp_array_bdr(this->Dirichlet_bdr_.Size());
  const int coef_size = coefficients.size();
  Coefficient dirichlet_coef = Coefficient(Glossary::Default, 0.0);

  std::vector<double> u_values;
  std::vector<double> vaux_values;

  // Coordinates of the true dofs, computed only if a Dirichlet coefficient depends on the
  // spatial coordinates ("coordinates" in the JSON file). Recomputed at each call (AMR-safe).
  std::vector<mfem::Vector> coords_tdofs;
  auto compute_coordinates_at_tdofs = [&]() {
    if (!coords_tdofs.empty()) return;
    const int sdim = this->fespace_->GetParMesh()->SpaceDimension();
    for (int d = 0; d < sdim; d++) {
      mfem::FunctionCoefficient xd([d](const mfem::Vector& x) { return x(d); });
      mfem::ParGridFunction gf(this->fespace_);
      gf.ProjectCoefficient(xd);
      mfem::Vector tv;
      gf.GetTrueDofs(tv);
      coords_tdofs.emplace_back(std::move(tv));
    }
  };
  std::vector<double> x_dof;

  // Inline function to compute Dirichlet coefficient
  auto compute_dirichlet_coefficient = [&](Coefficient& coef, const std::span<const double>& values,
                                           const std::span<const double>& aux_values) -> double {
    if (coef.is_scalar()) {
      return coef.compute();
    } else {
      return coef.compute(values, aux_values);
    }
  };

  // Loop over boundaries
  for (int i = 0; i < nb_bdr; i++) {
    // If the boundary is dirichlet
    if (this->Dirichlet_bdr_[i] > 0) {
      // Check if there is a coefficient given and store it
      bool has_dirichlet_coef = false;
      for (int l = 0; l < coef_size; l++) {
        const auto& coef = coefficients[l];
        if (coef.get_type() == GlossaryType::Dirichlet) {
          auto bdr_ids = coef.get_bdr_index_coef();
          if (std::find(bdr_ids.begin(), bdr_ids.end(), i) != bdr_ids.end()) {
            dirichlet_coef = coef;
            has_dirichlet_coef = true;
            break;
          }
        }
      }

      // Get the list of essential true dofs
      tmp_array_bdr = 0;
      tmp_array_bdr[i] = 1;
      mfem::Array<int> dof_list;
      this->fespace_->GetEssentialTrueDofs(tmp_array_bdr, dof_list);

      if (has_dirichlet_coef) {
        mfem::Vector dirichlet_at_dofs(dof_list.Size());

        if (dirichlet_coef.is_file()) {
          // Coefficient from file: project once on boundary i (as in PostProcessing),
          // then read the values at the essential true dofs
          MfemFileCoefficient mfem_file_coef(dirichlet_coef);

          mfem::ParGridFunction g_bdr(this->fespace_);
          g_bdr = 0.0;
          g_bdr.ProjectBdrCoefficient(mfem_file_coef, tmp_array_bdr);

          mfem::Vector g_tdofs;
          g_bdr.GetTrueDofs(g_tdofs);
          const mfem::real_t* h_g = g_tdofs.HostRead();
          mfem::real_t* h_dirichlet = dirichlet_at_dofs.HostWrite();
          for (int j = 0; j < dof_list.Size(); j++) {
            h_dirichlet[j] = h_g[dof_list[j]];
          }
        } else {
          // Loop over essential dofs and compute the coefficient at the dofs
          const bool uses_coordinates = dirichlet_coef.uses_coordinates();
          // Values read on the host (u read after the values set on the previous boundaries)
          std::vector<const mfem::real_t*> h_coords;
          if (uses_coordinates) {
            compute_coordinates_at_tdofs();
            x_dof.resize(coords_tdofs.size());
            for (const auto& c : coords_tdofs) h_coords.push_back(c.HostRead());
          }
          const mfem::real_t* h_u = u.HostRead();
          std::vector<const mfem::real_t*> h_aux;
          h_aux.reserve(auxvars_unk.size());
          for (const auto& aux : auxvars_unk) h_aux.push_back(aux.HostRead());
          mfem::real_t* h_dirichlet = dirichlet_at_dofs.HostWrite();

          for (int j = 0; j < dof_list.Size(); j++) {
            u_values.clear();
            vaux_values.clear();

            const int dof = dof_list[j];
            if (uses_coordinates) {
              for (std::size_t d = 0; d < h_coords.size(); d++) x_dof[d] = h_coords[d][dof];
              dirichlet_coef.set_coordinates(std::span<const double>(x_dof));
            }
            u_values.push_back(h_u[dof]);
            for (const auto* a : h_aux) vaux_values.emplace_back(a[dof]);

            h_dirichlet[j] =
                compute_dirichlet_coefficient(dirichlet_coef, std::span<const double>(u_values),
                                              std::span<const double>(vaux_values));
          }
        }
        // SetSubVector with the calculated dirichlet values
        u.SetSubVector(dof_list, dirichlet_at_dofs);
      } else {
        // If no dirichlet coefficient is given, use the constant dirichlet value
        u.SetSubVector(dof_list, this->Dirichlet_value_[i]);
      }
    }
  }
}  // end of SetDirichletBoundaryConditions

/**
 * @brief Destroy the Boundary Conditions:: Boundary Conditions object
 *
 */
template <class T, int DIM>
BoundaryConditions<T, DIM>::~BoundaryConditions() {}
