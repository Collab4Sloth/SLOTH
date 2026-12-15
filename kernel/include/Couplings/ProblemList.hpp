/**
 * @file ProblemList.hpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Problems of a DynamicCoupling (number and types not fixed at compile time)
 * @version 0.1
 * @date 2026-12-05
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
#include <cstddef>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

// Defined in Problems/ProblemBase.hpp (not included here: it would be read before the headers it
// relies on, see Sloth/sloth.hpp). ProblemList only needs the complete type when a
// DynamicCoupling is instantiated, i.e. after Sloth/sloth.hpp.
template <class VAR, class PST>
class ProblemBase;

/**
 * @brief Problems of a DynamicCoupling: copies of problems of any type deriving from
 *        ProblemBase<VAR, PST>, in the order in which they were added (see Coupling::add).
 *
 * @details As Coupling<Args...> keeps copies of its problems, ProblemList keeps a copy of each
 *          problem added. It is copyable (TimeDiscretization copies its couplings): each problem is
 *          copied with its own type, recorded when it was added.
 *
 * @tparam VAR Variables type shared by the problems.
 * @tparam PST Post-processing type shared by the problems.
 */
template <class VAR, class PST>
class ProblemList {
 public:
  using Base = ProblemBase<VAR, PST>;

  ProblemList() = default;
  ProblemList(const ProblemList& other) { this->copy_from(other); }
  ProblemList& operator=(const ProblemList& other) {
    if (this != &other) {
      this->entries_.clear();
      this->copy_from(other);
    }
    return *this;
  }
  ProblemList(ProblemList&&) noexcept = default;
  ProblemList& operator=(ProblemList&&) noexcept = default;
  ~ProblemList() = default;

  /// Appends a copy of the problem
  template <class PB>
  void add(const PB& problem) {
    static_assert(std::is_base_of_v<Base, PB>,
                  "A problem of a DynamicCoupling must derive from ProblemBase<VAR, PST>");
    this->entries_.push_back(Entry{std::make_unique<PB>(problem), &ProblemList::clone<PB>});
  }

  std::size_t size() const { return this->entries_.size(); }

  /// Calls f(problem) for each problem, in the order in which they were added
  template <class F>
  void for_each(F&& f) {
    for (auto& entry : this->entries_) f(*entry.problem);
  }

  template <class F>
  void for_each(F&& f) const {
    for (const auto& entry : this->entries_) f(std::as_const(*entry.problem));
  }

  /// First problem
  Base& front() {
    if (this->entries_.empty()) {
      mfem::mfem_error("DynamicCoupling without problem (see Coupling::add)");
    }
    return *this->entries_.front().problem;
  }

 private:
  struct Entry {
    std::unique_ptr<Base> problem;
    /// Copies a problem with its own type PB (the type of the problem when it was added)
    std::unique_ptr<Base> (*clone)(const Base&);
  };

  template <class PB>
  static std::unique_ptr<Base> clone(const Base& problem) {
    return std::make_unique<PB>(static_cast<const PB&>(problem));
  }

  void copy_from(const ProblemList& other) {
    this->entries_.reserve(other.entries_.size());
    for (const auto& entry : other.entries_) {
      this->entries_.push_back(Entry{entry.clone(*entry.problem), entry.clone});
    }
  }

  std::vector<Entry> entries_;
};
