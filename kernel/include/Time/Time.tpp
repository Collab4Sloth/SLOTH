/**
 * @file Time.tpp
 * @author Clément Introïni (clement.introini@cea.fr)
 * @brief Main time loop
 * @version 0.1
 * @date 2025-09-05
 *
 * @anchor time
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
#include <cmath>
#include <limits>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "MAToolsProfiling/MATimersAPI.hxx"
#include "Problems/Problem.hpp"
#include "Time/TimeStepFailure.hpp"
#include "Utils/Utils.hpp"
#include "Utils/UtilsForData.hpp"
#include "mfem.hpp"  // NOLINT [no include the directory when naming mfem include file]

/**
 * @brief Construct a new TimeDiscretization< Args...>::TimeDiscretization object
 *
 * @tparam Args
 * @param params
 * @param couplings
 */
template <class... Args>
TimeDiscretization<Args...>::TimeDiscretization(const Parameters& params, Args... couplings)
    : params_(params), couplings_(std::make_tuple(std::forward<Args>(couplings)...)) {
  this->get_parameters();

  MFEM_VERIFY(this->time_step_ > 0., "Error: time_step Parameter must be defined.");

  this->time_step_function_ =
      std::function<double(double)>([this](double) { return this->time_step_; });

  this->get_adaptive_parameters();

  this->check_duplicate_coupling_name();
  this->check_duplicate_post_processing_directory();
}

/**
 * @brief Construct a new TimeDiscretization< Args...>::TimeDiscretization object
 *
 * @tparam Args
 * @param given_time_step
 * @param params
 * @param couplings
 */
template <class... Args>
TimeDiscretization<Args...>::TimeDiscretization(
    const std::function<double(double)>& given_time_step, const Parameters& params,
    Args... couplings)
    : params_(params), couplings_(std::make_tuple(std::forward<Args>(couplings)...)) {
  this->get_parameters();
  this->time_step_function_ = given_time_step;

  MFEM_VERIFY(!this->adaptive_,
              "Error: adaptive_time_step cannot be used with a user-defined time-step function.");

  this->check_duplicate_coupling_name();
  this->check_duplicate_post_processing_directory();
}

/**
 * @brief Set all the global parameters
 *
 * @tparam Args
 * @param params
 */
template <class... Args>
void TimeDiscretization<Args...>::get_parameters() {
  this->vtk_unified_ =
      this->params_.template get_param_value_or_default<bool>("vtk_unified", false);
  this->initial_time_ =
      this->params_.template get_param_value_or_default<double>("initial_time", 0.);
  this->initial_iter_ =
      this->params_.template get_param_value_or_default<int>("initial_iteration", 0);
  this->final_time_ = this->params_.template get_param_value<double>("final_time");
  this->time_step_ = this->params_.template get_param_value_or_default<double>("time_step", -1.0);
  this->current_time_step_ = this->time_step_;
  this->adaptive_ =
      this->params_.template get_param_value_or_default<bool>("adaptive_time_step", false);
}

/**
 * @brief Set the parameters of the adaptive time-stepping (if "adaptive_time_step" is true)
 *
 * @details Optional parameters:
 *          - time_step_min (default 1.e-6 * time_step): smallest time-step;
 *          - time_step_max (default final_time - initial_time): largest time-step;
 *          - time_step_cutback_factor (default 0.5): factor applied after a rejected time-step;
 *          - time_step_growth_factor (default 1.25): factor applied (resp. divided) when the
 *            Newton solvers converge in few (resp. many) iterations;
 *          - newton_iterations_low (default 3), newton_iterations_high (default 8): numbers of
 *            Newton iterations for increasing (resp. decreasing) the time-step;
 *          - max_time_step_rejections (default 10): maximum number of successive reductions of
 *            the time-step (rejections, Newton criterion);
 *          - time_step_max_ratio: largest ratio between two successive time-steps (default 2
 *            with BDF2, which requires a ratio lower than 1 + sqrt(2); no limit otherwise);
 *          The initial time-step is time_step.
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::get_adaptive_parameters() {
  if (!this->adaptive_) return;

  const auto& p = this->params_;
  this->time_step_min_ =
      p.template get_param_value_or_default<double>("time_step_min", 1.e-6 * this->time_step_);
  this->time_step_max_ = p.template get_param_value_or_default<double>(
      "time_step_max", this->final_time_ - this->initial_time_);
  this->cutback_factor_ =
      p.template get_param_value_or_default<double>("time_step_cutback_factor", 0.5);
  this->growth_factor_ =
      p.template get_param_value_or_default<double>("time_step_growth_factor", 1.25);
  this->newton_iterations_low_ =
      p.template get_param_value_or_default<int>("newton_iterations_low", 3);
  this->newton_iterations_high_ =
      p.template get_param_value_or_default<int>("newton_iterations_high", 8);
  this->max_rejections_ =
      p.template get_param_value_or_default<int>("max_time_step_rejections", 10);

  MFEM_VERIFY(this->time_step_min_ > 0. && this->time_step_min_ <= this->time_step_max_,
              "Error: adaptive time-stepping requires 0 < time_step_min <= time_step_max.");
  MFEM_VERIFY(this->time_step_ >= this->time_step_min_ && this->time_step_ <= this->time_step_max_,
              "Error: adaptive time-stepping requires time_step_min <= time_step <= "
              "time_step_max.");
  MFEM_VERIFY(this->cutback_factor_ > 0. && this->cutback_factor_ < 1.,
              "Error: time_step_cutback_factor must be in ]0, 1[.");
  MFEM_VERIFY(this->growth_factor_ >= 1., "Error: time_step_growth_factor must be >= 1.");
  MFEM_VERIFY(this->newton_iterations_low_ < this->newton_iterations_high_,
              "Error: newton_iterations_low must be lower than newton_iterations_high.");
  MFEM_VERIFY(this->max_rejections_ >= 0, "Error: max_time_step_rejections must be >= 0.");
  MFEM_VERIFY(this->newton_iterations_low_ >= 1,
              "Error: newton_iterations_low must be >= 1 (0 Newton iterations means a converged "
              "initial residual: the time-step would never increase).");

  // Largest ratio between two successive time-steps: limited by the time schemes (BDF2:
  // zero-stability requires a ratio lower than 1 + sqrt(2), 2 by default)
  const double scheme_ratio = this->get_max_time_step_ratio();
  const double default_ratio = std::isfinite(scheme_ratio)
                                   ? std::min(2., scheme_ratio)
                                   : std::numeric_limits<double>::infinity();
  this->max_time_step_ratio_ =
      p.template get_param_value_or_default<double>("time_step_max_ratio", default_ratio);
  MFEM_VERIFY(this->max_time_step_ratio_ > 1.,
              "Error: time_step_max_ratio must be greater than 1.");
  MFEM_VERIFY(!std::isfinite(scheme_ratio) || this->max_time_step_ratio_ < scheme_ratio,
              "Error: time_step_max_ratio must be lower than "
                  << scheme_ratio << " (time scheme of a problem, e.g. BDF2: 1 + sqrt(2)).");
}

/**
 * @brief Initialization stage
 *
 */
template <class... Args>
void TimeDiscretization<Args...>::initialize() {
  Catch_Time_Section("TimeDiscretization::initialize");

  int rank = mfem::Mpi::WorldRank();
  if (rank == 0) {
    SlothInfo::verbose(R"(
[?25l[0m[7m[38;2;13;20;26m [0m[38;2;0;0;0;48;2;13;20;26m   [38;2;13;21;24m▃ [38;2;13;20;26;48;2;12;19;25m▇[38;2;13;20;25m▇▉▗[38;2;13;21;24m▃[48;2;12;19;24m▃[38;2;13;20;24;48;2;12;20;25m▖[38;2;13;20;26;48;2;13;20;25m▇[38;2;13;22;27;48;2;12;20;25m┌[38;2;11;21;26;48;2;13;20;26m▖[38;2;11;21;25;48;2;13;21;27m╵[38;2;201;206;204;48;2;22;29;34m▁[38;2;221;225;224;48;2;18;27;31m▃[38;2;226;228;228;48;2;18;28;32m▅[38;2;248;248;247;48;2;60;67;71m▆[38;2;248;250;249;48;2;69;75;79m▆[38;2;233;235;234;48;2;22;30;35m▅[38;2;234;236;235;48;2;23;33;37m▃[38;2;225;229;229;48;2;26;33;38m▁[38;2;13;20;26;48;2;15;22;28m╴[48;2;12;19;25m▇[48;2;13;20;26m [48;2;13;20;25m▇[48;2;12;20;25m╴[38;2;13;20;25;48;2;12;19;24m▇[38;2;13;20;26;48;2;13;20;25m▇[38;2;11;21;26;48;2;13;20;26m▗[38;2;10;20;25;48;2;12;19;25m▖[38;2;13;20;25;48;2;12;20;25m┊[38;2;13;21;24m╵[38;2;12;19;25;48;2;13;21;24m▃[38;2;12;20;24;48;2;13;20;25m▏[38;2;13;20;26;48;2;12;19;25m▇[48;2;13;20;24m▃[48;2;12;20;24m▃[38;2;13;20;25;48;2;12;19;25m▇[0m
[7m[38;2;13;20;26m [0m[38;2;0;0;0;48;2;13;20;26m  [38;2;12;19;25m▁[38;2;12;20;24;48;2;13;20;25m▃[38;2;13;20;25;48;2;12;19;25m╴[38;2;13;20;26;48;2;13;20;25m▉[48;2;13;20;24m▄[48;2;13;20;26m [48;2;12;20;26m╎[38;2;11;22;26;48;2;13;20;25m▄[38;2;12;22;26;48;2;12;21;26m╴[38;2;86;94;95;48;2;13;21;27m▁[38;2;216;219;219;48;2;20;28;33m▂[38;2;227;228;230;48;2;21;28;33m▄[38;2;248;249;249;48;2;58;67;70m▅[38;2;247;248;248;48;2;105;112;114m▇[38;2;251;252;252;48;2;247;251;250m▇[48;2;252;252;252m [38;2;128;131;134;48;2;250;250;250m▁[38;2;28;35;38;48;2;239;239;239m▂[38;2;50;56;57;48;2;250;250;250m▃[38;2;80;84;87;48;2;246;246;247m▁[48;2;252;252;252m [38;2;253;253;253m╴[38;2;250;250;250;48;2;138;143;145m▇[38;2;239;240;240;48;2;34;40;45m▆[38;2;240;241;241;48;2;29;37;44m▄[38;2;241;241;242;48;2;29;38;43m▂[38;2;145;147;148;48;2;14;23;28m▁[38;2;13;20;26;48;2;12;20;26m╴[38;2;11;22;26;48;2;13;20;26m▖[38;2;11;21;26;48;2;12;20;25m▗[38;2;11;21;25;48;2;11;19;25m▖[48;2;12;19;25m   [38;2;12;20;25;48;2;13;21;24m▎[38;2;13;21;24;48;2;13;20;25m▄[48;2;13;20;26m▄  [0m
[38;2;12;19;25;48;2;13;20;26m▄[48;2;12;19;25m  [38;2;13;20;26m▘[38;2;13;21;24;48;2;12;20;25m▝[48;2;13;20;26m [38;2;12;22;26;48;2;12;21;26m▁[38;2;13;20;26;48;2;14;23;27m╴[38;2;223;227;225;48;2;24;33;37m▁[38;2;231;234;233;48;2;24;31;36m▃[38;2;231;233;234;48;2;22;29;34m▅[38;2;248;249;250;48;2;70;80;81m▆[38;2;252;252;252;48;2;247;247;248m╴[48;2;252;252;253m▁[38;2;253;253;253;48;2;249;250;250m╴[38;2;85;92;93;48;2;250;250;250m▂[38;2;27;33;37;48;2;235;236;236m▃[38;2;28;33;38;48;2;237;237;237m▅[38;2;14;20;26;48;2;165;167;168m▆[38;2;13;20;26;48;2;15;21;27m╵[38;2;14;21;27;48;2;13;20;26m╴ [38;2;13;20;26;48;2;14;20;25m╴[38;2;19;26;29;48;2;181;184;184m▇[38;2;18;23;27;48;2;212;213;213m▅[38;2;41;46;50;48;2;246;248;247m▄[38;2;48;54;57;48;2;246;246;246m▂[38;2;253;253;253;48;2;242;243;243m╵[38;2;253;252;252;48;2;252;252;252m┓[38;2;252;252;252;48;2;250;250;250m╵[38;2;243;244;244;48;2;57;65;70m▇[38;2;245;246;246;48;2;40;47;52m▅[38;2;220;222;221;48;2;14;23;28m▄[38;2;212;215;214;48;2;18;27;32m▂[38;2;76;83;87;48;2;13;20;26m▁ [38;2;13;20;26;48;2;12;19;25m▎[38;2;12;20;23;48;2;12;19;24m╵[38;2;12;19;25;48;2;13;21;24m▄▄[48;2;12;19;25m [48;2;13;20;26m [0m
[38;2;12;19;25;48;2;12;19;25m     [38;2;14;19;25;48;2;18;23;29m╴[38;2;39;46;50;48;2;207;208;210m▘[38;2;250;251;251;48;2;139;145;143m▇[38;2;252;252;253;48;2;251;251;252m▇[48;2;252;252;252m [38;2;137;140;140;48;2;250;250;250m▁[38;2;30;35;40;48;2;236;236;236m▂[38;2;27;34;37;48;2;238;238;238m▄[38;2;27;35;39;48;2;236;237;237m▆[38;2;15;22;27;48;2;121;126;129m▇[38;2;13;20;26;48;2;14;20;26m▇[48;2;13;20;26m [38;2;12;19;25;48;2;13;20;25m▂[38;2;13;21;24;48;2;12;20;25m╵[38;2;13;20;25;48;2;12;19;25m▎[38;2;12;19;25;48;2;13;20;26m▆▆▆[48;2;13;20;24m▖[48;2;12;19;25m [48;2;13;20;26m [38;2;13;20;25;48;2;14;20;25m▉[38;2;12;18;24;48;2;19;25;29m┊[38;2;17;24;27;48;2;199;202;201m▆[38;2;37;42;45;48;2;245;245;246m▅[38;2;37;42;46;48;2;245;245;245m▃[38;2;64;68;71;48;2;242;242;243m▁[38;2;253;253;253;48;2;251;251;251m╴[38;2;253;252;252;48;2;252;252;252m▃[38;2;252;252;252;48;2;246;246;246m╴[38;2;25;31;37;48;2;202;203;204m▝[38;2;13;21;27;48;2;13;20;26m╴[38;2;13;20;25;48;2;12;19;25m▇[38;2;13;20;26m▁  [38;2;12;19;25;48;2;13;20;26m▘[0m
[7m[38;2;12;19;25m [0m[38;2;13;20;26;48;2;12;19;25m╺▅▋[38;2;14;19;25m▁[38;2;15;22;26;48;2;184;186;187m▘[38;2;251;251;251;48;2;252;252;253m▏[38;2;252;252;252;48;2;248;249;248m╴[38;2;50;55;58;48;2;239;238;239m▅[38;2;27;32;37;48;2;224;226;225m▇[38;2;12;19;25;48;2;15;21;27m╴[48;2;14;20;26m▆[48;2;12;19;25m  [38;2;13;19;24m▁[38;2;13;22;24m▁[38;2;147;153;152;48;2;13;19;25m▁[38;2;191;193;191;48;2;12;19;25m▂[38;2;239;240;236;48;2;14;22;27m▂[38;2;249;249;245;48;2;19;26;31m▂[38;2;244;244;240;48;2;16;24;29m▂[38;2;213;215;210;48;2;12;19;25m▂[38;2;215;219;217;48;2;15;22;28m▁[38;2;12;19;25;48;2;17;23;29m╴[38;2;15;20;26;48;2;12;19;25m▁[38;2;13;19;25m▂ [38;2;12;19;25;48;2;12;18;24m╴[48;2;13;20;25m▆[48;2;13;20;26m▅[38;2;13;20;25;48;2;12;19;25m╵[38;2;12;19;25;48;2;15;22;25m▅[38;2;16;22;28;48;2;153;156;157m▇[38;2;73;77;81;48;2;241;241;241m▆[38;2;252;252;252;48;2;251;251;251m╵[38;2;251;252;251;48;2;249;251;251m▉[38;2;246;246;246;48;2;68;72;78m▖[38;2;13;21;23;48;2;13;20;25m╸[48;2;13;20;26m [38;2;13;20;26;48;2;12;19;25m▇▅[38;2;12;19;25;48;2;13;20;26m▁[0m
[38;2;12;19;25;48;2;12;19;25m [48;2;13;20;26m▋[48;2;12;19;25m [38;2;13;20;26;48;2;13;19;25m╺[38;2;227;229;231;48;2;43;48;53m▗[38;2;251;252;253;48;2;250;250;252m┊[38;2;252;252;252;48;2;251;250;249m▉[38;2;200;201;201;48;2;53;58;63m▌[38;2;13;19;25;48;2;12;19;25m╵   [38;2;12;19;25;48;2;21;28;33m╴[38;2;212;214;211;48;2;26;33;37m▃[38;2;243;242;239;48;2;49;55;61m▅[38;2;245;245;241;48;2;92;99;100m▇[38;2;248;250;245;48;2;249;249;244m╵[48;2;250;249;244m [38;2;250;249;244;48;2;252;251;245m▇[48;2;251;250;244m▇[48;2;250;249;244m  [38;2;249;249;244;48;2;251;249;241m▆[38;2;250;249;244;48;2;244;244;238m╴[38;2;236;236;231;48;2;24;32;38m▇[38;2;244;243;238;48;2;38;43;49m▅[38;2;216;216;214;48;2;16;22;29m▄[38;2;182;182;182;48;2;16;22;27m▂[38;2;12;19;25;48;2;15;21;27m╵[38;2;15;20;26;48;2;12;19;25m▁[38;2;12;19;24m▝[38;2;12;20;23;48;2;12;19;24m╺╸[38;2;12;19;25;48;2;15;20;25m▊[38;2;18;22;27;48;2;192;192;194m▖[38;2;253;253;253;48;2;252;252;252m┊[38;2;251;252;251;48;2;245;245;246m╴[38;2;201;203;206;48;2;27;32;38m▖[48;2;13;20;26m   [38;2;13;20;26;48;2;12;19;25m▆[0m
[38;2;13;20;26;48;2;12;19;25m▄  [38;2;146;147;151;48;2;15;21;26m▗[38;2;250;251;253;48;2;235;236;238m┊[38;2;253;253;253;48;2;252;252;252m▋[38;2;41;46;51;48;2;225;226;226m▗[38;2;13;19;25;48;2;15;21;27m┊[48;2;12;19;25m [38;2;13;20;26m╵[48;2;15;21;27m╴[38;2;187;189;188;48;2;32;38;43m▄[38;2;242;240;237;48;2;141;143;143m▇[48;2;250;249;244m            [38;2;250;249;244;48;2;247;246;241m╴[38;2;170;174;175;48;2;249;248;244m▁[38;2;249;249;246;48;2;250;249;244m▁[38;2;245;244;240;48;2;115;118;122m▇[38;2;230;230;227;48;2;35;41;47m▅[38;2;216;216;214;48;2;30;37;42m▂[38;2;12;19;25;48;2;15;22;27m╵[38;2;13;19;25;48;2;12;19;25m▖ [38;2;12;19;25;48;2;19;25;31m╴[38;2;64;68;72;48;2;240;240;241m▖[38;2;253;253;253;48;2;252;252;252m╴[38;2;239;240;240;48;2;154;158;160m▉[38;2;112;118;122;48;2;26;32;38m▏[38;2;13;20;26;48;2;13;20;25m╴[48;2;13;20;26m [38;2;13;20;24;48;2;13;20;25m━[0m
[7m[38;2;13;20;26m [0m[38;2;13;20;26;48;2;12;19;25m╴[38;2;13;19;25;48;2;25;30;36m╵[38;2;92;95;99;48;2;246;247;249m▘[38;2;253;253;253;48;2;252;252;252m╴[38;2;128;130;132;48;2;250;250;249m▗[38;2;94;98;100;48;2;21;27;32m▏[48;2;12;19;25m [38;2;12;19;25;48;2;13;19;25m▉[38;2;13;19;25;48;2;22;27;32m╵[38;2;41;45;50;48;2;223;223;222m▘[38;2;250;249;244;48;2;249;248;248m▅[48;2;250;249;244m            [48;2;235;235;231m╴[38;2;39;45;48;48;2;247;246;241m▂[38;2;131;132;132;48;2;220;220;217m▁[38;2;66;72;76;48;2;198;200;197m╺[38;2;105;110;114;48;2;248;247;244m▖[48;2;250;249;244m [38;2;249;249;244;48;2;251;249;243m▇[38;2;239;238;234;48;2;109;113;115m▇[38;2;224;223;220;48;2;37;42;47m▄[38;2;131;132;140;48;2;20;27;33m▁[38;2;13;20;26;48;2;13;19;25m╴[38;2;26;31;36;48;2;112;113;117m▉[38;2;149;150;153;48;2;239;239;239m▏[38;2;252;253;252;48;2;251;252;251m╴[38;2;66;70;73;48;2;238;239;239m▝[38;2;13;20;26;48;2;19;25;31m╵[48;2;13;20;26m  [0m
[38;2;12;19;25;48;2;12;19;25m [38;2;13;19;25;48;2;14;19;25m╴[38;2;29;35;39;48;2;214;216;218m▘[38;2;253;252;253;48;2;252;252;253m╴[38;2;252;252;252;48;2;244;244;245m╵[38;2;184;185;187;48;2;23;28;34m▘[38;2;12;19;25;48;2;13;20;26m▄[48;2;12;19;25m [48;2;14;20;27m▉[38;2;24;31;34;48;2;202;203;202m▘[38;2;203;202;198;48;2;251;249;246m▁[38;2;207;210;207;48;2;250;248;244m▁[38;2;249;249;246;48;2;249;249;244m▁[48;2;250;249;244m   [38;2;250;249;244;48;2;249;248;243m╴[38;2;64;69;71;48;2;237;237;232m▂[38;2;28;37;41;48;2;247;247;240m▄[38;2;34;41;45;48;2;248;247;242m▄[38;2;81;86;87;48;2;244;243;239m▂[38;2;250;249;244;48;2;249;248;243m╴[48;2;250;249;244m  [48;2;250;249;240m▉[38;2;214;214;210;48;2;113;117;118m▇[38;2;100;102;106;48;2;32;36;40m▏[38;2;47;53;55;48;2;235;235;230m▖[38;2;208;209;207;48;2;72;77;83m▌[38;2;155;155;156;48;2;247;246;242m▏[48;2;250;249;244m   [38;2;250;249;244;48;2;242;241;235m╴[38;2;221;219;216;48;2;42;49;56m▅[38;2;113;116;120;48;2;16;21;29m▖[38;2;203;204;206;48;2;28;32;38m▝[38;2;252;252;252;48;2;247;246;247m╵[38;2;251;252;252;48;2;250;251;250m▇[38;2;16;23;28;48;2;187;189;191m▝[48;2;13;20;26m  [0m
[7m[38;2;12;19;25m [0m[38;2;244;245;247;48;2;70;74;78m▗[38;2;249;249;252;48;2;252;252;253m▏[48;2;251;251;252m [38;2;243;245;244;48;2;67;71;75m▘[48;2;12;19;25m   [38;2;14;21;26;48;2;46;50;52m▉[38;2;15;23;30;48;2;187;188;188m╺[38;2;234;238;235;48;2;24;31;36m▁[38;2;236;238;233;48;2;35;42;45m▂[38;2;119;123;123;48;2;237;235;232m▚[38;2;43;48;50;48;2;250;249;244m▄[38;2;16;21;24;48;2;235;234;230m▃[38;2;113;115;117;48;2;244;244;239m▂[38;2;250;249;245;48;2;236;235;230m╴[38;2;247;247;242;48;2;37;45;51m▅[38;2;237;237;232;48;2;12;21;26m▅[38;2;245;245;241;48;2;25;34;38m▅[38;2;246;245;241;48;2;68;76;80m▆[38;2;249;249;245;48;2;248;247;242m╴[48;2;250;249;244m  [38;2;250;249;244;48;2;250;248;244m╴[48;2;249;248;243m╴[38;2;190;192;188;48;2;38;45;49m▋[38;2;32;41;44;48;2;222;222;220m▘[38;2;234;235;231;48;2;16;23;29m▋[38;2;59;63;65;48;2;248;247;243m▎[48;2;250;249;244m    [38;2;250;249;243;48;2;249;250;242m▇[48;2;241;239;233m╴[38;2;194;195;194;48;2;47;52;57m▄[38;2;248;247;248;48;2;69;73;77m▝[38;2;253;253;253;48;2;252;252;252m┊[38;2;251;251;250;48;2;250;251;251m┊[38;2;232;232;234;48;2;48;53;57m▖[38;2;12;19;25;48;2;13;20;26m▁[0m
[38;2;195;195;200;48;2;22;29;33m▗[38;2;251;252;253;48;2;244;244;246m┊[38;2;253;253;253;48;2;252;252;252m▋[38;2;27;32;38;48;2;213;214;214m▗[38;2;13;20;25;48;2;13;19;25m╴[38;2;12;19;25;48;2;12;19;24m╴[38;2;12;20;23;48;2;12;19;25m▄[38;2;12;19;25;48;2;13;19;25m▉[38;2;15;20;26;48;2;13;20;26m╵[38;2;32;37;41;48;2;207;207;207m▖[38;2;250;249;244;48;2;250;249;246m▗[48;2;248;247;243m╴[38;2;37;41;46;48;2;213;214;211m▝[38;2;203;204;203;48;2;26;31;37m▁[38;2;177;179;177;48;2;18;25;30m▁[38;2;226;226;223;48;2;80;84;88m▃[38;2;250;249;246;48;2;250;249;244m▍[38;2;250;249;244;48;2;248;248;242m╵[38;2;105;109;111;48;2;239;238;234m▂[38;2;250;249;244;48;2;249;248;243m┊[48;2;250;249;244m      [38;2;249;249;244;48;2;246;245;240m╵[38;2;250;249;244;48;2;236;236;231m╵[38;2;149;152;150;48;2;19;23;28m▘[38;2;154;153;153;48;2;249;247;244m▏[48;2;250;249;244m      [38;2;250;249;242;48;2;249;249;243m┚[38;2;19;24;31;48;2;190;191;191m▝[38;2;21;25;30;48;2;209;209;210m▖[38;2;253;253;252;48;2;252;252;252m╴[38;2;252;252;252;48;2;238;239;239m╴[38;2;166;169;171;48;2;18;24;30m▖[0m
[38;2;167;169;171;48;2;17;23;28m▝[38;2;253;253;253;48;2;239;239;239m╵[48;2;252;252;252m [38;2;39;45;51;48;2;224;225;226m▝[38;2;13;20;26;48;2;15;21;27m╵[38;2;13;19;25;48;2;12;19;25m▁[38;2;12;19;25;48;2;11;19;24m╴[38;2;12;20;23m╴[38;2;12;19;25;48;2;13;19;25m▉[38;2;13;19;25;48;2;16;21;27m╴[38;2;30;34;40;48;2;190;190;190m▄[38;2;130;133;134;48;2;238;238;236m▁[38;2;239;238;236;48;2;96;99;100m▆[38;2;56;60;62;48;2;189;190;188m━[38;2;241;241;236;48;2;91;94;96m▃[38;2;238;237;235;48;2;51;57;60m▄[38;2;249;248;244;48;2;86;92;92m▄[38;2;246;246;241;48;2;74;83;83m▅[38;2;241;240;236;48;2;101;111;116m▇[48;2;250;249;244m      [38;2;250;249;244;48;2;249;248;243m╴[38;2;95;99;101;48;2;237;237;232m▗[38;2;182;184;179;48;2;19;24;29m▘[38;2;13;19;24;48;2;150;152;153m▉[38;2;250;248;249;48;2;249;249;245m▎[48;2;250;249;244m      [38;2;251;249;242;48;2;248;247;242m┊[38;2;226;226;222;48;2;43;49;54m▘[38;2;24;29;30;48;2;210;211;213m▘[38;2;253;253;253;48;2;252;252;252m┊[38;2;252;252;252;48;2;237;238;238m╴[38;2;159;161;163;48;2;17;23;29m▘[0m
[38;2;12;19;25;48;2;14;20;26m▄[38;2;232;229;232;48;2;43;47;52m▝[38;2;253;253;253;48;2;250;250;250m┊[38;2;251;251;251m▉[38;2;249;248;250;48;2;89;92;96m▖[38;2;13;20;26;48;2;12;19;25m▎ [38;2;12;19;24m▁[38;2;12;19;25;48;2;11;18;24m╴[48;2;12;19;25m [38;2;13;19;25;48;2;14;20;25m▉[38;2;13;19;24;48;2;22;28;33m┊[38;2;23;29;33;48;2;198;199;199m▄[38;2;29;36;36;48;2;236;236;233m▂[38;2;17;26;27;48;2;245;245;241m▁[38;2;115;117;116;48;2;249;249;244m▁[38;2;117;119;116;48;2;249;249;243m▁[38;2;45;51;48m▁[38;2;14;20;21;48;2;249;248;244m▁[38;2;10;18;20;48;2;247;246;242m▁[38;2;10;19;22;48;2;248;247;243m▁[38;2;12;21;24;48;2;246;246;242m▁[38;2;76;81;84;48;2;249;249;243m▂[38;2;53;58;60;48;2;248;247;242m▃[38;2;29;34;39;48;2;236;235;230m▄[38;2;23;30;34;48;2;197;198;197m▆[38;2;16;21;27;48;2;14;20;26m╵[38;2;13;19;25;48;2;12;19;25m▝[38;2;12;19;25;48;2;16;21;26m╴[38;2;131;131;133;48;2;246;245;242m▏[48;2;250;249;244m     [38;2;250;249;244;48;2;249;248;243m╴[38;2;14;22;27;48;2;180;181;178m▗[38;2;242;241;244;48;2;60;65;69m▗[38;2;248;249;251;48;2;251;252;253m▏[38;2;252;252;252;48;2;251;251;251m╵[38;2;232;232;230;48;2;48;52;59m▘[48;2;13;20;26m [0m
[38;2;12;19;25;48;2;12;19;25m [38;2;14;20;27;48;2;13;20;26m╱[38;2;250;251;250;48;2;87;90;94m▝[38;2;253;253;252;48;2;252;252;252m╴[38;2;252;252;252;48;2;249;249;249m╴[38;2;222;223;224;48;2;39;44;49m▖[38;2;13;20;26;48;2;12;19;25m▏[38;2;12;19;25;48;2;12;19;23m▅[48;2;11;18;24m  [38;2;13;20;28;48;2;12;19;25m▁[38;2;167;170;168;48;2;23;30;35m▗[38;2;229;229;225;48;2;20;27;32m▅[38;2;249;249;244;48;2;51;59;62m▅[48;2;35;44;48m▅[48;2;15;25;28m▅[48;2;48;56;59m▅[38;2;239;239;235;48;2;10;21;26m▆[38;2;242;242;238;48;2;10;20;26m▆[38;2;234;235;230;48;2;11;19;26m▆[38;2;247;246;241;48;2;20;30;34m▅[38;2;227;227;224;48;2;13;20;26m▅[38;2;226;227;223m▄[38;2;241;241;237;48;2;28;35;39m▂[38;2;153;159;160;48;2;17;24;30m▁[38;2;15;21;23;48;2;12;19;25m▁  [38;2;14;20;24m▝[38;2;33;37;41;48;2;208;208;207m▍[38;2;250;249;245;48;2;250;249;244m▏   [38;2;250;248;244m▁[38;2;60;67;69;48;2;233;233;229m▗[38;2;177;180;181;48;2;24;30;33m▗[38;2;251;251;253;48;2;243;244;245m┊[38;2;252;252;253;48;2;252;252;252m╴[38;2;18;24;30;48;2;190;192;193m▗[38;2;14;21;28;48;2;14;20;26m▏[38;2;13;21;24;48;2;13;20;26m▁[0m
[7m[38;2;12;19;25m [0m[38;2;0;0;0;48;2;13;20;26m [38;2;12;21;26;48;2;15;21;27m╵[38;2;25;32;36;48;2;210;210;211m▖[38;2;252;253;252;48;2;252;252;252m╴[38;2;252;252;252;48;2;237;238;238m╴[38;2;153;155;158;48;2;16;22;27m▖[38;2;13;20;26;48;2;12;19;25m╴[38;2;13;20;25m▆[38;2;13;19;27m╺[38;2;227;227;226;48;2;36;42;46m▗[38;2;249;247;248;48;2;245;244;241m╵[38;2;250;249;245;48;2;250;249;244m▏          [38;2;250;249;244;48;2;250;249;243m╴[38;2;250;249;245;48;2;249;248;243m╵[38;2;246;245;240;48;2;91;98;101m▆[38;2;225;226;222;48;2;32;39;44m▄[38;2;120;125;126;48;2;15;22;27m▂[38;2;15;22;28;48;2;14;20;26m╴[38;2;15;20;26;48;2;26;31;36m╴[38;2;98;100;102;48;2;246;245;241m▖[38;2;250;249;244;48;2;250;249;243m╴[48;2;250;249;244m  [38;2;239;237;232;48;2;153;154;154m▉[38;2;112;116;116;48;2;41;47;48m▏[38;2;125;129;131;48;2;250;249;251m▘[38;2;251;253;253;48;2;252;252;252m▏[38;2;56;60;64;48;2;235;236;236m▗[38;2;13;19;25;48;2;16;23;29m┊[38;2;12;19;25;48;2;13;20;26m▌[38;2;13;20;26;48;2;12;20;24m▅[0m
[38;2;12;19;23;48;2;12;19;25m▂[38;2;12;20;23m▂[38;2;13;20;26m╴[38;2;14;20;26;48;2;20;26;31m╴[38;2;60;63;68;48;2;238;238;239m▖[38;2;252;252;252;48;2;253;252;252m▝[38;2;113;116;121;48;2;249;250;250m▝[38;2;88;93;97;48;2;21;27;32m▏[48;2;13;20;26m [38;2;13;20;26;48;2;13;20;25m╴[38;2;244;242;243;48;2;41;45;49m▝[38;2;251;250;246;48;2;239;239;235m╴[48;2;250;249;244m              [38;2;250;249;244;48;2;250;249;243m╴[48;2;246;246;240m╴[38;2;234;233;228;48;2;64;69;75m▅[38;2;160;162;163;48;2;25;30;36m▖[38;2;29;33;39;48;2;105;107;110m▉[38;2;96;99;102;48;2;247;246;243m▖[38;2;250;249;246;48;2;250;249;244m╸[38;2;250;248;245;48;2;246;245;240m╵[38;2;208;209;205;48;2;29;36;40m▘[38;2;36;40;42;48;2;219;221;223m▘[38;2;252;253;253;48;2;252;252;252m╴[38;2;234;234;234;48;2;141;144;148m▉[38;2;106;108;115;48;2;25;30;36m▏[38;2;12;19;25;48;2;12;19;24m╴[48;2;12;19;25m [48;2;13;20;26m▇[0m
[38;2;12;19;25;48;2;12;19;23m▆[48;2;12;20;23m▆[38;2;13;20;26;48;2;12;19;25m╵╴[38;2;23;28;34;48;2;97;100;104m▉[38;2;120;121;124;48;2;250;250;250m▖[38;2;253;253;253;48;2;252;252;252m╴[38;2;48;54;61;48;2;238;239;238m▝[38;2;239;240;240;48;2;28;35;40m▂[38;2;155;160;163;48;2;16;23;29m▁[38;2;14;19;29;48;2;12;20;25m▁[38;2;23;30;35;48;2;133;136;136m▇[38;2;47;53;56;48;2;231;231;227m▄[38;2;111;115;116;48;2;241;242;237m▁[38;2;250;250;246;48;2;250;249;244m▁        [38;2;250;249;245;48;2;250;249;243m▖[38;2;250;249;244m╴[38;2;209;209;207;48;2;250;248;243m▁[38;2;192;194;191;48;2;249;249;243m▁[38;2;228;229;225;48;2;250;249;244m▁[38;2;251;250;242m▂[38;2;250;249;245;48;2;249;247;242m┊[38;2;215;214;211;48;2;65;70;77m▅[38;2;30;37;42;48;2;86;90;92m▇[38;2;26;37;40;48;2;224;223;220m▄[38;2;12;24;32;48;2;164;169;168m━[38;2;13;21;26;48;2;194;197;197m▘[48;2;252;252;253m [38;2;252;252;252;48;2;239;240;240m╵[38;2;179;182;183;48;2;19;25;30m▘[38;2;13;20;25;48;2;13;20;24m╵[48;2;13;21;24m [48;2;12;19;25m  [0m
[7m[38;2;12;19;25m [0m[38;2;12;20;23;48;2;12;19;24m╺[38;2;12;19;24;48;2;12;19;25m▏[38;2;12;19;25;48;2;12;20;25m▘[38;2;13;20;26;48;2;13;20;25m╴[38;2;147;149;152;48;2;15;22;27m▝[38;2;64;67;73;48;2;247;247;246m▂[38;2;252;252;252;48;2;243;243;243m┊[48;2;252;252;252m [48;2;251;251;251m╴[38;2;244;244;245;48;2;65;71;76m▇[38;2;246;247;247;48;2;45;51;57m▅[38;2;221;222;223;48;2;16;23;28m▄[38;2;218;221;221;48;2;24;30;34m▂[38;2;35;42;46;48;2;208;209;207m▆[38;2;22;28;32;48;2;234;232;229m▄[38;2;38;44;47;48;2;247;247;241m▃[38;2;22;27;30;48;2;247;247;242m▂[38;2;43;48;51;48;2;249;248;243m▂[38;2;15;20;25;48;2;240;240;235m▂[38;2;19;24;29;48;2;240;239;235m▃[38;2;15;21;27;48;2;227;227;222m▄[38;2;31;36;41;48;2;245;245;239m▆[38;2;23;29;35;48;2;233;233;231m▇[38;2;14;19;26;48;2;103;104;103m▇[38;2;13;20;26;48;2;14;21;23m▇[38;2;14;20;25;48;2;13;20;26m╵[38;2;12;20;24;48;2;15;22;28m╵[38;2;223;226;226;48;2;45;52;55m▁[38;2;231;232;234;48;2;83;91;91m▃[38;2;229;231;231;48;2;38;45;49m▅[38;2;247;248;248;48;2;62;69;71m▆[38;2;252;252;252;48;2;244;245;245m╴[38;2;250;252;251;48;2;252;252;252m▗[38;2;252;252;252;48;2;246;247;246m╵[38;2;75;79;83;48;2;250;250;250m▂[38;2;223;225;224;48;2;39;44;49m▘[38;2;14;20;22;48;2;13;20;25m╴[38;2;13;20;25;48;2;12;20;24m▏[48;2;13;21;24m [38;2;13;21;24;48;2;12;20;25m▂[38;2;13;20;26;48;2;12;19;25m▃[0m
[38;2;12;21;26;48;2;12;20;25m╸[48;2;13;20;26m [38;2;13;20;26;48;2;12;19;25m╴[38;2;12;19;25;48;2;13;20;24m▃[48;2;13;20;25m▁[38;2;13;20;26m╴╵[38;2;13;21;24;48;2;18;25;29m╴[38;2;15;22;25;48;2;183;186;186m▆[38;2;28;33;36;48;2;240;240;240m▅[38;2;28;33;35;48;2;238;238;238m▃[38;2;85;89;90;48;2;250;250;250m▂[38;2;251;252;252;48;2;247;248;248m┊[38;2;252;252;252;48;2;252;251;251m▇[48;2;246;247;247m╴[38;2;249;249;249;48;2;74;79;84m▆[38;2;233;234;234;48;2;23;30;35m▅[38;2;233;233;234;48;2;22;30;34m▃[38;2;218;220;221;48;2;25;32;37m▁[38;2;12;19;25;48;2;14;20;26m╴[38;2;13;19;25;48;2;12;19;25m╵ [38;2;14;22;25;48;2;12;20;25m▁[38;2;161;167;166;48;2;16;24;29m▁[38;2;241;244;245;48;2;32;39;43m▂[38;2;242;244;244;48;2;32;40;45m▄[38;2;240;242;242;48;2;34;41;47m▆[38;2;249;251;251;48;2;138;143;142m▇[38;2;252;252;252;48;2;251;252;252m╴[38;2;252;252;253;48;2;251;251;251m┊[38;2;60;65;66;48;2;242;241;242m▁[38;2;38;45;48;48;2;244;244;244m▃[38;2;15;23;28;48;2;219;220;220m▄[38;2;20;27;31;48;2;212;213;213m▆[38;2;13;19;25;48;2;82;88;89m▇[38;2;13;20;25;48;2;14;20;26m▇[38;2;13;20;26;48;2;13;20;25m╴[38;2;12;19;25m▆[48;2;12;20;24m▆━[38;2;12;20;23;48;2;13;21;24m▖[38;2;13;21;24;48;2;13;20;25m━[0m
[7m[38;2;13;20;26m [0m[38;2;0;0;0;48;2;13;20;26m  [48;2;12;19;25m [38;2;13;20;24m▄[38;2;12;19;25;48;2;13;20;24m▁[48;2;13;20;25m▁[38;2;13;20;26;48;2;13;20;24m▃[48;2;13;20;25m╴[48;2;15;20;24m▇[38;2;13;20;25m▇[38;2;14;21;24;48;2;13;20;25m╵[38;2;14;20;25;48;2;97;100;102m▇[38;2;22;28;32;48;2;224;225;225m▆[38;2;19;24;27;48;2;225;226;227m▄[38;2;48;53;56;48;2;248;247;247m▃[38;2;70;75;75;48;2;245;246;246m▁[38;2;253;252;253;48;2;251;252;252m╴[38;2;252;252;252;48;2;249;251;249m▇[38;2;249;250;250;48;2;132;137;139m▇[38;2;236;238;238;48;2;29;36;41m▆[38;2;247;248;248;48;2;41;48;51m▅[38;2;242;243;244;48;2;64;72;74m▇[38;2;252;252;253;48;2;251;251;252m╴[48;2;251;252;252m┊[38;2;132;135;136;48;2;250;250;250m▁[38;2;32;40;42;48;2;239;240;240m▂[38;2;28;36;39;48;2;239;241;240m▄[38;2;30;37;41;48;2;240;242;240m▆[38;2;16;23;29;48;2;153;155;157m▇[38;2;13;20;26;48;2;16;23;28m▇[38;2;14;22;25;48;2;13;20;26m▘ [38;2;13;20;26;48;2;13;20;25m▉[48;2;12;19;25m╴[38;2;12;19;25;48;2;12;20;25m▆[38;2;13;21;24m╹[38;2;13;20;25;48;2;12;19;25m╴[38;2;12;19;25;48;2;13;20;25m▏[38;2;13;20;26;48;2;13;20;24m▃[48;2;13;20;25m▁[48;2;13;20;26m [0m
[7m[38;2;13;20;26m [0m[38;2;0;0;0;48;2;13;20;26m [38;2;13;20;26;48;2;11;21;26m▄[38;2;12;21;26;48;2;13;20;26m▏[38;2;13;20;26;48;2;13;21;24m▄[38;2;12;20;23;48;2;13;20;24m▅[38;2;13;21;24;48;2;13;20;26m▄[48;2;12;19;25m [38;2;12;19;25;48;2;13;20;26m▂▃  [38;2;13;20;26;48;2;13;20;25m▇▇[38;2;13;21;24m▝ [38;2;13;20;25;48;2;14;20;22m▇[38;2;19;25;29;48;2;173;177;176m▇[38;2;17;22;26;48;2;209;211;211m▅[38;2;38;43;47;48;2;246;246;246m▄[38;2;36;40;43;48;2;243;243;243m▂[38;2;56;62;65;48;2;248;249;248m▂[38;2;22;27;33;48;2;228;229;229m▃[38;2;22;28;34;48;2;229;230;230m▅[38;2;26;32;37;48;2;216;219;217m▇[38;2;14;21;27;48;2;15;22;27m╴[38;2;13;20;26;48;2;15;21;27m▃[48;2;13;20;26m      [48;2;13;20;25m▉[38;2;13;21;24;48;2;12;19;25m▗[38;2;13;20;25m▂[38;2;13;20;26m▄╴╴[48;2;13;20;26m   [0m
[?25h
  )");
  }

  const auto& tt = this->initial_time_;
  const double dt = this->time_step_;
  this->current_time_ = tt;
  const auto& iter = this->initial_iter_;
  auto all_vars = this->CollectAllVariables();
  std::apply(
      [this, iter, tt, dt, all_vars](auto&... coupling) {
        (coupling.initialize(iter, tt, dt, this->vtk_unified_, all_vars), ...);
      },
      couplings_);

  if (this->vtk_unified_) {
    this->save_vtk_unified(iter, this->current_time_);
  }
}

/**
 * @brief Collect a reference to the Variables of every Problem in every
 *        Coupling.
 *
 * @tparam Args Coupling types in this simulation.
 * @return std::vector<VAR*> One pointer per Problem across all Couplings
 *        (not one per Coupling), referencing its `variables_` member
 *        directly (not a copy) — valid for as long as each Coupling and
 *        its Problems are alive.
 */
template <class... Args>
std::vector<typename TimeDiscretization<Args...>::VAR*>
TimeDiscretization<Args...>::CollectAllVariables() {
  std::vector<typename TimeDiscretization<Args...>::VAR*> all_vars;
  std::apply(
      [&all_vars](auto&... coupling) {
        (
            [&] {
              auto coupling_vars = coupling.CollectAllVariables();
              all_vars.insert(all_vars.end(), coupling_vars.begin(), coupling_vars.end());
            }(),
            ...);
      },
      this->couplings_);
  return all_vars;
}

/**
 * @brief Call the post_processing method of each coupling
 *
 * @tparam Args
 * @param iter
 */
template <class... Args>
void TimeDiscretization<Args...>::post_processing(const int& iter) {
  Catch_Time_Section("TimeDiscretization::post_processing");

  const auto& current_time = this->current_time_;
  auto all_vars = this->CollectAllVariables();

  std::apply(
      [this, iter, current_time, all_vars](auto&... coupling) {
        (coupling.post_processing(iter, current_time, this->vtk_unified_, all_vars), ...);
      },
      couplings_);

  if (this->vtk_unified_) {
    this->save_vtk_unified(iter, current_time);
  }
}

/**
 * @brief Call the finalize method of each coupling
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::finalize() {
  Catch_Time_Section("TimeDiscretization::finalize");

  std::apply([](auto&... coupling) { (coupling.finalize(), ...); }, couplings_);
}

/**
 * @brief Executtion of the solving algorithm
 *
 * @tparam Args
 * @param iter
 * @return std::vector<std::vector<std::tuple<bool, double, mfem::Vector>>>
 */
template <class... Args>
void TimeDiscretization<Args...>::execute(const int& iter) {
  Catch_Time_Section("TimeDiscretization::execute");

  auto current_time = this->current_time_;
  auto next_time = this->current_time_;
  const auto& current_time_step = this->current_time_step_;

  this->convergence_.clear();

  std::apply(
      [this, iter, &next_time, current_time, current_time_step](auto&... coupling) {
        double cc_next_time = current_time;
        (
            [&] {
              cc_next_time = current_time;
              coupling.execute(iter, cc_next_time, current_time, current_time_step);
              auto coupling_conv = coupling.get_convergence();
              if (!coupling_conv.empty()) {
                this->convergence_.emplace_back(coupling.get_name(), std::move(coupling_conv));
              }
              next_time = cc_next_time;
            }(),
            ...);
      },
      couplings_);

  // TODO(cci): ici c'est le dernier current_time. A améliorer dans le cadre d'une gestion du pas de
  // temps
  this->current_time_ = next_time;
}

/**
 * @brief Call the update method of each coupling
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::update() {
  Catch_Time_Section("TimeDiscretization::update");

  std::apply([](auto&... coupling) { (coupling.update(), ...); }, couplings_);
}

/**
 * @brief Compute the current value of the time-step
 *
 * @return double
 */
template <class... Args>
void TimeDiscretization<Args...>::time_management() {
  // Adaptive time-stepping: the requested time-step is set by the controller (adapt_time_step,
  // reject_time_step)
  if (!this->adaptive_) {
    this->time_step_ = this->time_step_function_(this->current_time_);
  }
  auto dt_real = this->time_step_;
  this->last_step_ = false;
  const double remaining = this->final_time_ - this->current_time_;
  // Tolerance on the comparisons: a remaining time equal to 1.5 time_step (resp. time_step) up to
  // round-off is never absorbed (resp. is taken in one step), whatever the rounding (same decision
  // on every machine)
  const double tolerance = 1.e-10 * this->time_step_;
  if ((this->current_time_ + this->time_step_) + 0.5 * this->time_step_ >
      this->final_time_ + tolerance) {
    if (!this->adaptive_ || remaining <= this->time_step_ + tolerance) {
      // Last time-step: up to 1.5 time_step without adaptive time-stepping (the remaining time
      // is absorbed), up to the requested time-step otherwise
      this->last_step_ = true;
      dt_real = remaining;
    } else {
      // Adaptive time-stepping, time_step < remaining < 1.5 time_step: two equal time-steps,
      // lower than the requested one (no time-step larger than requested, no tiny last one)
      dt_real = 0.5 * remaining;
    }
  }
  this->current_time_step_ = dt_real;
}

/**
 * @brief Save the state of every coupling at the beginning of a time-step
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::save_state() {
  Catch_Time_Section("TimeDiscretization::save_state");
  std::apply([](auto&... coupling) { (coupling.save_state(), ...); }, couplings_);
  this->saved_time_ = this->current_time_;
}

/**
 * @brief Restore the state of every coupling and the time saved at the beginning of the
 *        time-step
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::restore_state() {
  Catch_Time_Section("TimeDiscretization::restore_state");
  std::apply([](auto&... coupling) { (coupling.restore_state(), ...); }, couplings_);
  this->current_time_ = this->saved_time_;
  this->convergence_.clear();
}

/**
 * @brief Largest number of Newton iterations over all the problems during the last time-step
 *
 * @tparam Args
 * @return int -1 if no problem provides this information (e.g. explicit schemes only)
 */
template <class... Args>
int TimeDiscretization<Args...>::get_nonlinear_iterations() const {
  int iterations = -1;
  std::apply(
      [&iterations](const auto&... coupling) {
        ((iterations = std::max(iterations, coupling.get_nonlinear_iterations())), ...);
      },
      couplings_);
  return iterations;
}

/**
 * @brief Try to perform the time-step (solve and update of the variables)
 *
 * @details A TimeStepFailure stops the computation if the time-stepping is not adaptive.
 *
 * @tparam Args
 * @param iter Current iteration.
 * @return std::optional<std::string> empty if the time-step succeeded, reason of the failure
 *         otherwise (the time-step must then be rejected)
 */
template <class... Args>
std::optional<std::string> TimeDiscretization<Args...>::try_time_step(const int& iter) {
  this->time_info(iter);
  try {
    this->execute(iter);
  } catch (const TimeStepFailure& failure) {
    if (!this->adaptive_) {
      mfem::mfem_error(failure.what());
    }
    if (mfem::Mpi::WorldRank() == 0) {
      SlothInfo::print("Time-step rejected at time ", this->current_time_, " (time-step ",
                       this->current_time_step_, "): ", failure.what());
    }
    return std::string(failure.what());
  }
  this->update();
  return std::nullopt;
}

/**
 * @brief Largest ratio between two successive time-steps allowed by the time schemes
 *
 * @tparam Args
 * @return double infinity if no time scheme limits the ratio
 */
template <class... Args>
double TimeDiscretization<Args...>::get_max_time_step_ratio() const {
  double ratio = std::numeric_limits<double>::infinity();
  std::apply(
      [&ratio](const auto&... coupling) {
        ((ratio = std::min(ratio, coupling.get_max_time_step_ratio())), ...);
      },
      couplings_);
  return ratio;
}

/**
 * @brief Reduce the time-step, whatever the reason (rejected time-step, Newton criterion)
 *
 * @details Stops the computation if the number of successive reductions exceeds
 *          max_time_step_rejections, or if the time-step would fall below time_step_min.
 *
 * @tparam Args
 * @param dt_new Reduced time-step.
 * @param reason Reason of the reduction.
 */
template <class... Args>
void TimeDiscretization<Args...>::cut_time_step(const double& dt_new, const std::string& reason) {
  ++this->successive_cuts_;
  if (this->successive_cuts_ > this->max_rejections_) {
    const std::string msg = "Adaptive time-stepping: more than " +
                            std::to_string(this->max_rejections_) +
                            " successive reductions of the time-step (" + reason + ").";
    mfem::mfem_error(msg.c_str());
  }
  if (dt_new < this->time_step_min_) {
    const std::string msg =
        "Adaptive time-stepping: the time-step would fall below time_step_min (" + reason + ").";
    mfem::mfem_error(msg.c_str());
  }
  this->time_step_ = dt_new;
}

/**
 * @brief Reject the time-step: restore the state saved at its beginning and reduce the time-step
 *        (time_step_cutback_factor)
 *
 * @tparam Args
 * @param reason Reason of the rejection.
 */
template <class... Args>
void TimeDiscretization<Args...>::reject_time_step(const std::string& reason) {
  this->restore_state();
  this->cut_time_step(this->cutback_factor_ * this->current_time_step_, reason);
  this->time_management();
}

/**
 * @brief Time-step requested for the next iteration, from the largest number of Newton iterations
 *        of the accepted time-step
 *
 * @details A decrease is a reduction of the time-step (see cut_time_step). No increase right
 *          after a rejection. Without Newton solve (explicit schemes), the time-step is kept.
 *          The ratio to the accepted time-step is limited by time_step_max_ratio.
 *
 * @tparam Args
 * @param rejections Number of rejections of the accepted time-step.
 */
template <class... Args>
void TimeDiscretization<Args...>::adapt_time_step(const int& rejections) {
  const int iterations = this->get_nonlinear_iterations();
  if (iterations >= 0 && iterations >= this->newton_iterations_high_) {
    const double dt_new = std::max(this->time_step_ / this->growth_factor_, this->time_step_min_);
    this->cut_time_step(dt_new, std::to_string(iterations) + " Newton iterations");
    return;
  }
  // Time-step accepted without reduction
  this->successive_cuts_ = 0;
  double dt = this->time_step_;
  if (iterations >= 0 && iterations <= this->newton_iterations_low_ && rejections == 0) {
    dt *= this->growth_factor_;
  }
  // Ratio between two successive time-steps (zero-stability of BDF2)
  dt = std::min(dt, this->max_time_step_ratio_ * this->current_time_step_);
  this->time_step_ = std::clamp(dt, this->time_step_min_, this->time_step_max_);
}

/**
 * @brief Print time-step information
 *
 * @tparam PST
 * @tparam OPE
 * @param iter
 * @param dt_requested
 * @param dt_real
 */
template <class... Args>
void TimeDiscretization<Args...>::time_info(const int& iter) {
  int rank = mfem::Mpi::WorldRank();
  if (rank == 0) {
    SlothInfo::verbose("============================== ");
    SlothInfo::verbose("==== Iteration : ", iter);
    SlothInfo::verbose("     - time : ", this->current_time_);
    SlothInfo::verbose("     - time-step requested : ", this->time_step_);
    SlothInfo::verbose("     - time-step accepted  : ", this->current_time_step_);
  }
}

/**
 * @brief Checks for duplicate coupling names and renames duplicates.
 *
 */
template <class... Args>
void TimeDiscretization<Args...>::check_duplicate_coupling_name() {
  std::set<std::string> coupling_names;

  std::apply(
      [&](auto&... coupling) {
        (
            [&] {
              const std::string original_name = coupling.get_name();
              std::string new_name = original_name;

              int suffix = 0;
              while (coupling_names.contains(new_name)) {
                new_name = original_name + std::to_string(++suffix);
              }

              if (new_name != original_name) {
                coupling.set_name(new_name);
              }

              coupling_names.insert(new_name);
            }(),
            ...);
      },
      couplings_);
}

/**
 * @brief Checks for duplicate post-processing directories and add prefix to avoid duplicates in
 * CSV files.
 */
template <class... Args>
void TimeDiscretization<Args...>::check_duplicate_post_processing_directory() {
  const std::size_t nb_couplings = std::tuple_size_v<decltype(couplings_)>;
  std::map<std::string, int> directory_count;

  std::apply(
      [&](auto&... coupling) {
        (coupling.get_post_processing_directory_count(directory_count), ...);
      },
      couplings_);

  std::apply(
      [&](auto&... coupling) {
        (coupling.check_duplicate_post_processing_directory(nb_couplings, directory_count), ...);
      },
      couplings_);
}

/**
 * @brief Perform a single unified VTK save across every Problem in every
 *        Coupling.
 *
 * @details No-op unless `vtk_unified` was enabled (see the
 *          `Parameters`-based constructor). Collects every Problem's
 *          fields into a single map before registering and saving them
 *          all at once through the DataCollection shared by the first
 *          Coupling
 *
 * @tparam Args Coupling types in this simulation.
 * @param iter Current iteration number.
 * @param current_time Current simulation time.
 */
template <class... Args>
void TimeDiscretization<Args...>::save_vtk_unified(const int& iter, const double& current_time) {
  if (!this->vtk_unified_) return;

  if (!std::get<0>(this->couplings_).need_to_be_saved(iter, current_time)) return;

  std::map<std::string, mfem::ParGridFunction*> all_fields;

  std::apply([&all_fields](auto&... coupling) { (coupling.collect_vtk_fields(all_fields), ...); },
             this->couplings_);

  std::map<std::string, mfem::ParGridFunction*> all_coefficients;

  std::apply(
      [&all_coefficients, current_time](auto&... coupling) {
        (coupling.collect_vtk_coefficients(all_coefficients, current_time), ...);
      },
      this->couplings_);

  auto dc = std::get<0>(this->couplings_).get_shared_dc();
  dc->SetCycle(iter);
  dc->SetTime(current_time);
  for (auto& [name, gf_ptr] : all_fields) {
    dc->RegisterField(name, gf_ptr);
  }
  for (auto& [name, coef_ptr] : all_coefficients) {
    dc->RegisterField(name, coef_ptr);
  }
  dc->Save();
}

/**
 * @brief Run the calculation
 *
 */
template <class... Args>
void TimeDiscretization<Args...>::solve() {
  Catch_Time_Section("TimeDiscretization::solve");

  this->begin_solve();
  while (!this->finished_) {
    this->step();
  }
  this->end_solve();
}

/**
 * @brief Start the time marching: initialization of every coupling and first iteration index
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::begin_solve() {
  //=============================================
  //            INITIALIZATION
  //=============================================
  this->initialize();
  this->iter_ = this->initial_iter_ + 1;
  this->finished_ = this->last_step_;
}

/**
 * @brief Perform one iteration of the time marching (time-step, solve with rejections if
 * adaptive, post-processing, next time-step, stationary state)
 *
 * @tparam Args
 * @return true if the time marching goes on, false if it is over
 */
template <class... Args>
bool TimeDiscretization<Args...>::step() {
  MFEM_VERIFY(!this->finished_,
              "TimeDiscretization::step called after the end of the time marching");
  const auto iter = this->iter_;
  //------------
  // Time-step
  //------------
  this->time_management();
  if (this->adaptive_) this->save_state();

  //------------
  // Solve and update. A failed time-step is rejected and retried with a smaller time-step
  // (adaptive time-stepping only, the computation stops otherwise)
  //------------
  int rejections = 0;
  for (auto failure = this->try_time_step(iter); failure.has_value();
       failure = this->try_time_step(iter)) {
    ++rejections;
    this->reject_time_step(*failure);
  }
  //-------------------
  // Save current
  //-------------------
  this->post_processing(iter);

  //------------
  // Time-step requested for the next iteration
  //------------
  if (this->adaptive_) {
    this->adapt_time_step(rejections);
    if (mfem::Mpi::WorldRank() == 0) {
      SlothInfo::debug("     - adaptive time-step: ", rejections, " rejection(s), ",
                       this->get_nonlinear_iterations(),
                       " Newton iterations, next time-step requested ", this->time_step_);
    }
  }

  //------------
  // Check convergence
  //------------
  if (checkTimeStepConvergence(this->convergence_)) {
    this->finished_ = true;
    return false;
  }
  this->iter_ = iter + 1;
  this->finished_ = this->last_step_;
  return !this->finished_;
}

/**
 * @brief End the time marching: global data saved (csv...)
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::end_solve() {
  //-------------------
  // Save global data
  // Build csv...
  //-------------------
  this->finalize();
}

/**
 * @brief Return the numerical coupling tree (recursively over the couplings and the problems)
 *
 * @tparam Args
 */
template <class... Args>
void TimeDiscretization<Args...>::get_tree() {
  // TODO(cci): pas terrible, il faudrait un get_info, get_dod...

  int rank = mfem::Mpi::WorldRank();
  if (rank == 0) {
    SlothInfo::verbose(" ============================== ");
    SlothInfo::verbose(" ====  Solving algorithm   ==== ");
    SlothInfo::verbose(" ============================== ");
    SlothInfo::verbose(" >> Time discretization: ");
    SlothInfo::verbose("    - Initial time: ", this->initial_time_);
    SlothInfo::verbose("    - Final time: ", this->final_time_);
    if (this->adaptive_) {
      SlothInfo::verbose("    - Adaptive time-step: initial ", this->time_step_, ", min ",
                         this->time_step_min_, ", max ", this->time_step_max_);
      SlothInfo::verbose("      cutback factor ", this->cutback_factor_, ", growth factor ",
                         this->growth_factor_, ", Newton iterations [",
                         this->newton_iterations_low_, ", ", this->newton_iterations_high_,
                         "], max rejections ", this->max_rejections_);
      if (std::isfinite(this->max_time_step_ratio_)) {
        SlothInfo::verbose("      max ratio between two time-steps ", this->max_time_step_ratio_);
      }
    } else {
      SlothInfo::verbose("    - Maximum time-step: ", this->time_step_);
    }
    std::apply(
        [](auto&... coupling) {
          (SlothInfo::verbose(" >> Coupling: ", coupling.get_name()), ...);
          (coupling.get_tree(), ...);
        },
        couplings_);
  }
}

/**
 * @brief Check if all problems of all couplings have converged for each variable
 *
 * @tparam Args
 * @param convergence
 * @return true
 * @return false
 */
template <class... Args>
bool TimeDiscretization<Args...>::checkTimeStepConvergence(const auto& convergence) {
  if (convergence.empty()) return false;
  for (const auto& [coup_name, coup_vect] : convergence) {
    if (coup_vect.empty()) return false;

    for (const auto& [pb_name, pb_vect] : coup_vect) {
      if (pb_vect.empty()) return false;

      for (const auto& [var_name, has_cvg, criterion] : pb_vect) {
        if (!has_cvg) return false;
      }
    }
  }
  return true;
}

/**
 * @brief Destroy the Time Discretization:: Time Discretization object
 *
 */
template <class... Args>
TimeDiscretization<Args...>::~TimeDiscretization() {}
