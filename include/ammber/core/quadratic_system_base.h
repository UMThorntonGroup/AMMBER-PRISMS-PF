#pragma once

#include <ammber/core/scales.h>

#include <prismspf/core/field_attributes.h>
#include <prismspf/core/solve_block.h>

#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/base/tensor.h>
#include <deal.II/lac/full_matrix.h>

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <map>
#include <nlohmann/json.hpp>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace prismspf;

/**
 * @brief Parameters of one phase that every quadratic system stores. With temperature
 * dependence, A, B, C and c_ref are linear in T (A + A1 T, ...) and D is Arrhenius,
 * D exp(-Q / (R T)). The temperature terms (A1, B1, C1, c_ref_1, Q) are optional in the
 * JSON and default to zero; isothermal systems store them but do not use them.
 */
template <unsigned _num_comps>
struct QuadraticPhaseBase
{
  static constexpr unsigned int num_comps = _num_comps;

  template <typename T>
  using CompVector = dealii::Tensor<1, num_comps, T>;
  template <typename T>
  using CompMatrix = dealii::Tensor<2, num_comps, T>;

  std::string        name;
  CompMatrix<double> A, A1, D, Q;
  CompVector<double> B, B1, c_ref, c_ref_1, c0;
  double             C = 0.0, C1 = 0.0;

  const CompVector<double> &
  get_c0() const
  {
    return c0;
  }

  template <typename T>
  CompMatrix<T>
  get_A1(const T &temperature) const
  {
    return A1;
  }

  template <typename T>
  CompVector<T>
  get_B1(const T &temperature) const
  {
    return B1;
  }

  template <typename T>
  T
  get_C1(const T &temperature) const
  {
    return C1;
  }

  template <typename T>
  CompVector<T>
  get_c_ref_1(const T &temperature) const
  {
    return c_ref_1;
  }

  /**
   * @brief Recompute parameters that derive from the loaded ones (none by default)
   */
  void
  update_derived_parameters()
  {}

  static void
  print_comp_matrix(const char *label, const CompMatrix<double> &matrix, int col_width)
  {
    std::cout << label << "\n";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        for (unsigned int j = 0; j < num_comps; ++j)
          {
            std::cout << std::setw(col_width) << matrix[i][j];
          }
        std::cout << "\n";
      }
  }
};

/**
 * @brief The parameters of a quadratic system that do not depend on its phase type,
 * so that a system of one type can copy them into another in one assignment.
 */
struct QuadraticSystemCommon
{
  std::vector<std::string>   comp_names;
  std::string                solution_component;
  std::vector<unsigned int>  order_params;
  dealii::FullMatrix<double> sigma;
  dealii::FullMatrix<double> mu_int;
  /**
   * @brief Activation energies of the interface mobilities (J/mol): optional
   * "mu_int_Q", zero if absent. Used only by temperature-dependent systems.
   */
  dealii::FullMatrix<double> mu_int_Q;
  double                     Vm    = 0.0;
  double                     l_int = 0.0;

  /**
   * @brief Anti-trapping current (optional "antitrapping" key in the JSON):
   * whether it is on, the phase whose order parameters are the liquid, and the
   * coefficient k (1 removes the thin-interface chemical-potential jump; see
   * tools/antitrapping_coefficient.py)
   */
  bool         antitrapping             = false;
  unsigned int liquid_phase_index       = 0;
  double       antitrapping_coefficient = 1.0;
};

/**
 * @brief Shared part of the quadratic grand-potential systems: JSON loading,
 * nondimensionalization, printing, field layout and solve blocks.
 *
 * The phase type provides the temperature-evaluated getters (get_A, get_D, ...),
 * print(col_width) and update_derived_parameters(); the derived system provides
 * get_mu_int(alpha, beta, temperature).
 *
 * @tparam _num_comps Number of independent components
 * @tparam PhaseType The phase type (a QuadraticPhaseBase)
 */
template <unsigned _num_comps, typename PhaseType>
class QuadraticSystemBase : public QuadraticSystemCommon
{
public:
  static constexpr unsigned int num_comps = _num_comps;

  template <typename T>
  using CompVector = dealii::Tensor<1, num_comps, T>;
  template <typename T>
  using CompMatrix = dealii::Tensor<2, num_comps, T>;
  template <typename T>
  using CompSymmet = dealii::SymmetricTensor<2, num_comps, T>;

  using Phase = PhaseType;

  std::vector<Phase> phases;

  /**
   * @brief Load the parameters from a JSON object
   *
   * "phases" is an object mapping each phase name to its parameters: C, D, A, B,
   * c_ref and c0, and optionally the temperature terms C1, A1, B1, c_ref_1 and Q
   * (zero if absent). "phase_order"
   * lists every phase name once and sets the phase indices, i.e. the row/column
   * order of "sigma" and "mu_int". If "phase_order" is omitted, phases are ordered
   * by name (the key order of nlohmann::json).
   *
   * @param j JSON object containing the parameters
   */
  void
  from_json(const nlohmann::json &j)
  {
    Vm                     = j.at("Vm").get<double>();
    l_int                  = j.at("l_int").get<double>();
    const bool volumetrize = j.at("convert_fractional_to_volumetric_energy").get<bool>();
    solution_component     = j.at("solution_component").get<std::string>();

    comp_names = j.at("components").get<std::vector<std::string>>();
    if (comp_names.size() != num_comps)
      {
        throw std::invalid_argument("Quadratic system component count does not match its template");
      }

    const nlohmann::json &phases_json = j.at("phases");
    if (!phases_json.is_object())
      {
        throw std::invalid_argument("Quadratic system \"phases\" must be an object keyed by phase name");
      }

    std::vector<std::string> order;
    if (j.contains("phase_order"))
      {
        order = j.at("phase_order").get<std::vector<std::string>>();
      }
    else
      {
        for (const auto &[phase_name, phase_json] : phases_json.items())
          {
            order.push_back(phase_name);
          }
      }
    if (order.size() != phases_json.size())
      {
        throw std::invalid_argument("Quadratic system \"phase_order\" must list each of the " +
                                    std::to_string(phases_json.size()) + " phases exactly once");
      }

    phases.clear();
    std::vector<std::string> phase_names;
    for (const std::string &phase_name : order)
      {
        if (!phases_json.contains(phase_name))
          {
            throw std::invalid_argument("Phase in \"phase_order\" has no entry in \"phases\": " + phase_name);
          }
        if (std::find(phase_names.begin(), phase_names.end(), phase_name) != phase_names.end())
          {
            throw std::invalid_argument("Duplicate phase name in \"phase_order\": " + phase_name);
          }

        Phase phase;
        phase.name = phase_name;
        parse_phase(phases_json.at(phase_name), phase);

        phase_names.push_back(phase.name);
        phases.push_back(std::move(phase));
      }

    sigma  = parse_phase_matrix(j.at("sigma"), phases.size());
    mu_int = parse_phase_matrix(j.at("mu_int"), phases.size());
    mu_int_Q.reinit(phases.size(), phases.size());
    if (j.contains("mu_int_Q"))
      {
        mu_int_Q = parse_phase_matrix(j.at("mu_int_Q"), phases.size());
      }

    const auto phase_index = [&](const std::string &phase_name, const std::string &what)
      {
        const auto phase_iter = std::find(phase_names.begin(), phase_names.end(), phase_name);
        if (phase_iter == phase_names.end())
          {
            throw std::invalid_argument("Unknown " + what + ": " + phase_name);
          }
        return static_cast<unsigned int>(phase_iter - phase_names.begin());
      };

    order_params.clear();
    for (const auto &phase_name_json : j.at("order_parameters"))
      {
        order_params.push_back(phase_index(phase_name_json.get<std::string>(), "order parameter phase"));
      }

    antitrapping = j.contains("antitrapping");
    if (antitrapping)
      {
        const nlohmann::json &at_json = j.at("antitrapping");
        liquid_phase_index =
          phase_index(at_json.at("liquid_phase").get<std::string>(), "anti-trapping liquid phase");
        antitrapping_coefficient = at_json.value("coefficient", 1.0);
      }

    if (volumetrize)
      {
        if (Vm <= 0.0)
          {
            throw std::invalid_argument(
              "Vm must be positive to convert fractional energy to volumetric energy");
          }
        for (Phase &phase : phases)
          {
            phase.A /= Vm;
            phase.B /= Vm;
            phase.C /= Vm;

            phase.A1 /= Vm;
            phase.B1 /= Vm;
            phase.C1 /= Vm;
          }
      }

    update_derived_parameters();
  }

  double
  max_gradient_coefficient() const
  {
    double max_gradient_coefficient = 0.0;
    for (const auto &phase : phases)
      {
        auto eigen_pairs = dealii::eigenvectors(dealii::symmetrize(phase.D));
        for (const auto &eigen_pair : eigen_pairs)
          {
            max_gradient_coefficient = std::max(max_gradient_coefficient, eigen_pair.first);
          }
        for (unsigned int i = 0; i < num_phases(); ++i)
          {
            for (unsigned int j = 0; j < num_phases(); ++j)
              {
                max_gradient_coefficient = std::max(max_gradient_coefficient, mu_int(i, j) * sigma(i, j));
              }
          }
      }
    return max_gradient_coefficient;
  }

  /**
   * @brief Non-dimensionalize the parameters using the provided unit scales
   */
  void
  nondimensionalize(const Scales &scales)
  {
    if (scales.length_scale <= 0.0 || scales.time_scale <= 0.0 || scales.energy_scale <= 0.0)
      {
        throw std::invalid_argument(
          "Quadratic system dimensions must all be positive before nondimensionalizing");
      }

    const double l0 = scales.length_scale;
    const double t0 = scales.time_scale;
    const double E0 = scales.energy_scale;
    Vm /= (l0 * l0 * l0);
    l_int /= l0;
    sigma /= (E0 * l0);
    mu_int /= (l0 / (E0 * t0));
    for (Phase &phase : phases)
      {
        phase.D /= ((l0 * l0) / t0);
        phase.A /= E0;
        phase.B /= E0;
        phase.C /= E0;

        phase.A1 /= E0;
        phase.B1 /= E0;
        phase.C1 /= E0;
      }
    update_derived_parameters();
  }

  /**
   * @brief Print the parameters to the console
   */
  void
  print_parameters() const
  {
    const int col_width = 15;
    std::cout << std::left << std::setw(col_width) << "Name" << std::setw(col_width) << "Value"
              << "\n";
    std::cout << std::string(2 * col_width, '-') << "\n";
    std::cout << std::setw(col_width) << "Vm:" << std::setw(col_width) << Vm << "\n";
    std::cout << std::setw(col_width) << "l_int:" << std::setw(col_width) << l_int << "\n";
    if (antitrapping)
      {
        std::cout << "anti-trapping: liquid phase " << phases[liquid_phase_index].name << ", coefficient "
                  << antitrapping_coefficient << "\n";
      }
    std::cout << "\n";

    for (const Phase &phase : phases)
      {
        std::cout << std::setw(col_width) << phase.name << "\n";
        phase.print(col_width);
      }

    print_phase_matrix("sigma:", sigma, col_width);
    std::cout << "\n";
    print_phase_matrix("mu_int:", mu_int, col_width);
    std::cout << "\n";
    print_phase_matrix("mu_int_Q:", mu_int_Q, col_width);
  }

  /**
   * @brief Get names of order parameters
   * @return A vector of order parameter names
   */
  std::vector<std::string>
  get_order_parameter_names() const
  {
    std::vector<std::string> op_names;
    std::map<uint, uint>     phase_counter;
    for (uint phase_index : order_params)
      {
        const std::string var_name =
          phases[phase_index].name + "_" + std::to_string(phase_counter[phase_index]++);
        op_names.push_back(var_name);
      }
    return op_names;
  }

  /**
   * @brief Get names of components
   * @return A vector of component names
   */
  const std::vector<std::string> &
  get_component_names() const
  {
    return comp_names;
  }

  /**
   * @brief Declare the fields needed for the PDE in PRISMS-PF
   * @param loader Pointer to the attribute loader (equations.cc)
   */
  void
  load_variables()
  {}

  /**
   * @brief Recompute each phase's derived parameters
   */
  void
  update_derived_parameters()
  {
    for (Phase &phase : phases)
      {
        phase.update_derived_parameters();
      }
  }

  template <typename T>
  T
  get_sigma(unsigned int alpha_index, unsigned int beta_index, const T &temperature) const
  {
    return sigma(alpha_index, beta_index);
  }

  /**
   * @brief  Get number of phases
   * @return The number of phases
   */
  inline size_t
  num_phases() const
  {
    return phases.size();
  }

  /**
   * @brief Get number of order parameters
   * @return The number of order parameters
   */
  inline size_t
  num_ops() const
  {
    return order_params.size();
  }

  /**
   * @brief Get base index for diffusion potentials
   * @return The base index for diffusion potentials
   */
  inline size_t
  mu_base() const
  {
    return 0;
  }

  /**
   * @brief Get base index for order parameters
   * @return The base index for order parameters
   */
  inline size_t
  eta_base() const
  {
    return mu_base() + num_comps;
  }

  /**
   * @brief  Get base index for order parameters time derivatives
   * @return The base index for order parameters time derivatives
   */
  inline size_t
  detadt_base() const
  {
    return eta_base() + num_ops();
  }

  /**
   * @brief  Get base index for total concentration
   * @return The base index for total concentration
   */
  inline size_t
  c_tot_base() const
  {
    return detadt_base() + num_ops();
  }

  /**
   * @brief  Get base index for phase fraction h
   * @return The base index for phase fraction h
   */
  inline size_t
  h_base() const
  {
    return c_tot_base() + num_comps;
  }

  /**
   * @brief  Get base index for grand potential density omega
   * @return The base index for grand potential density omega
   */
  inline size_t
  omega_base() const
  {
    return h_base() + num_phases();
  }

  /**
   * @brief  Get index of the temperature change field
   * @return The index of the temperature change field
   */
  inline size_t
  delta_T_base() const
  {
    return omega_base() + num_phases();
  }

  static constexpr unsigned int explicit_block_id    = 0;
  static constexpr unsigned int detadt_block_id      = 1;
  static constexpr unsigned int pp_block_id          = 2;
  static constexpr unsigned int temperature_block_id = 3;

  /**
   * @brief Declare the fields needed for the PDE in PRISMS-PF
   */
  std::vector<FieldAttributes>
  load_fields()
  {
    // Get names for order parameter fields
    std::vector<std::string> op_names = get_order_parameter_names();

    std::vector<FieldAttributes> fields;
    fields.reserve(2 * num_comps + 2 * num_ops() + 2 * num_phases() + 1);
    for (const auto &comp_name : comp_names)
      {
        fields.emplace_back("mu_" + comp_name);
      }
    for (const auto &op_name : op_names)
      {
        fields.emplace_back("eta_" + op_name);
      }
    for (const auto &op_name : op_names)
      {
        fields.emplace_back("detadt_" + op_name);
      }
    for (const auto &comp_name : comp_names)
      {
        fields.emplace_back("c_" + comp_name);
      }
    for (const auto &phase : phases)
      {
        fields.emplace_back("h_" + phase.name);
      }
    for (const auto &phase : phases)
      {
        fields.emplace_back("omega_" + phase.name);
      }
    fields.emplace_back("delta_T");
    return fields;
  }

  /**
   * @brief Declare the solve blocks needed for the PDE in PRISMS-PF
   */
  std::vector<SolveBlock>
  load_blocks()
  {
    static const Dependency old_1_val_and_grad(EvalFlags::nothing,
                                               EvalFlags::nothing,
                                               {EvalFlags::values | EvalFlags::gradients});
    static const Dependency current_val_and_grad(EvalFlags::values | EvalFlags::gradients);
    static const Dependency current_val(EvalFlags::values);
    static const Dependency current_and_old_val(EvalFlags::values, EvalFlags::nothing, {EvalFlags::values});

    SolveBlock mu_and_eta;
    SolveBlock detadt;
    SolveBlock pp;
    SolveBlock temperature;

    for (uint var_index = mu_base(); var_index < mu_base() + num_comps; var_index++)
      {
        mu_and_eta.field_indices.insert(var_index);
      }
    for (uint var_index = eta_base(); var_index < eta_base() + num_ops(); var_index++)
      {
        mu_and_eta.field_indices.insert(var_index);
      }
    for (uint var_index = detadt_base(); var_index < detadt_base() + num_ops(); var_index++)
      {
        detadt.field_indices.insert(var_index);
      }
    for (uint var_index = c_tot_base(); var_index < c_tot_base() + num_comps; var_index++)
      {
        pp.field_indices.insert(var_index);
      }
    for (uint var_index = h_base(); var_index < h_base() + num_phases(); var_index++)
      {
        pp.field_indices.insert(var_index);
      }
    for (uint var_index = omega_base(); var_index < omega_base() + num_phases(); var_index++)
      {
        pp.field_indices.insert(var_index);
      }
    temperature.field_indices.insert(delta_T_base());

    mu_and_eta.id           = explicit_block_id;
    mu_and_eta.solve_type   = Explicit;
    mu_and_eta.solve_timing = Primary;
    for (uint field_index : mu_and_eta.field_indices)
      {
        mu_and_eta.dependencies_rhs[field_index] = old_1_val_and_grad;
      }
    for (uint field_index : detadt.field_indices)
      {
        mu_and_eta.dependencies_rhs[field_index] = old_1_val_and_grad;
      }
    mu_and_eta.dependencies_rhs[delta_T_base()] = current_and_old_val;

    detadt.id           = detadt_block_id;
    detadt.solve_type   = Explicit;
    detadt.solve_timing = Secondary;
    for (uint field_index : mu_and_eta.field_indices)
      {
        detadt.dependencies_rhs[field_index] = current_val_and_grad;
      }
    detadt.dependencies_rhs[delta_T_base()] = current_val;

    pp.id           = pp_block_id;
    pp.solve_type   = Explicit;
    pp.solve_timing = PostProcess;
    for (uint field_index : mu_and_eta.field_indices)
      {
        pp.dependencies_rhs[field_index] = current_val;
      }
    pp.dependencies_rhs[delta_T_base()] = current_val;

    temperature.id           = temperature_block_id;
    temperature.solve_type   = Explicit;
    temperature.solve_timing = Initialized;

    return std::vector<SolveBlock>({temperature, mu_and_eta, detadt, pp});
  }

  /**
   * @brief Function to set the initial conditions with the proper tanh profile given a
   * level-set function
   */
  template <typename number>
  [[nodiscard]] auto
  interface(const number &sdf) const
  {
    using std::tanh;
    return 0.5 * (1.0 + tanh(2.0 * sdf / l_int));
  }

protected:
  QuadraticSystemBase() = default;

  explicit QuadraticSystemBase(unsigned int num_phases)
    : phases(num_phases)
  {
    sigma.reinit(num_phases, num_phases);
    mu_int.reinit(num_phases, num_phases);
    mu_int_Q.reinit(num_phases, num_phases);
  }

  /**
   * @brief Read a phase's parameters; the temperature terms default to zero
   */
  static void
  parse_phase(const nlohmann::json &phase_json, Phase &phase)
  {
    phase.C     = phase_json.at("C").get<double>();
    phase.D     = parse_component_matrix(phase_json.at("D"));
    phase.A     = parse_component_matrix(phase_json.at("A"));
    phase.B     = parse_vector(phase_json.at("B"));
    phase.c_ref = parse_vector(phase_json.at("c_ref"));
    phase.c0    = parse_vector(phase_json.at("c0"));

    phase.C1 = phase_json.value("C1", 0.0);
    if (phase_json.contains("Q"))
      {
        phase.Q = parse_component_matrix(phase_json.at("Q"));
      }
    if (phase_json.contains("A1"))
      {
        phase.A1 = parse_component_matrix(phase_json.at("A1"));
      }
    if (phase_json.contains("B1"))
      {
        phase.B1 = parse_vector(phase_json.at("B1"));
      }
    if (phase_json.contains("c_ref_1"))
      {
        phase.c_ref_1 = parse_vector(phase_json.at("c_ref_1"));
      }
  }

  static CompVector<double>
  parse_vector(const nlohmann::json &j)
  {
    if (!j.is_array() || j.size() != num_comps)
      {
        throw std::invalid_argument("Quadratic phase vector has an unexpected size");
      }

    CompVector<double> result;
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        result[i] = j.at(i).get<double>();
      }
    return result;
  }

  static CompMatrix<double>
  parse_component_matrix(const nlohmann::json &j)
  {
    if (!j.is_array() || j.size() != num_comps)
      {
        throw std::invalid_argument("Quadratic system matrix has an unexpected row count");
      }

    CompMatrix<double> result;
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        if (!j.at(i).is_array() || j.at(i).size() != num_comps)
          {
            throw std::invalid_argument("Quadratic system matrix has an unexpected column count");
          }
        for (unsigned int k = 0; k < num_comps; ++k)
          {
            result[i][k] = j.at(i).at(k).get<double>();
          }
      }
    return result;
  }

  static dealii::FullMatrix<double>
  parse_phase_matrix(const nlohmann::json &j, const std::size_t size)
  {
    if (!j.is_array() || j.size() != size)
      {
        throw std::invalid_argument("Quadratic system matrix has an unexpected row count");
      }

    dealii::FullMatrix<double> result(size, size);
    for (std::size_t i = 0; i < size; ++i)
      {
        if (!j.at(i).is_array() || j.at(i).size() != size)
          {
            throw std::invalid_argument("Quadratic system matrix has an unexpected column count");
          }
        for (std::size_t k = 0; k < size; ++k)
          {
            result(i, k) = j.at(i).at(k).get<double>();
          }
      }
    return result;
  }

  static void
  print_phase_matrix(const char *name, const dealii::FullMatrix<double> &matrix, int col_width)
  {
    std::cout << name << "\n";
    for (std::size_t i = 0; i < matrix.size()[0]; ++i)
      {
        for (std::size_t j = 0; j < matrix.size()[1]; ++j)
          {
            std::cout << std::setw(col_width) << matrix(i, j);
          }
        std::cout << "\n";
      }
  }
};
