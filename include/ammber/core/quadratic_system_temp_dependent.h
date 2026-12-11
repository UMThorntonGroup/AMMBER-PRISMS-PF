#pragma once

#include <ammber/core/quadratic_system_base.h>
#include <ammber/core/quadratic_system_isothermal.h>
#include <ammber/utilities/mat_inversion.h>

#include <deal.II/base/tensor.h>
#include <deal.II/lac/full_matrix.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <nlohmann/json.hpp>

/**
 * @brief Parameters of one phase of a temperature-dependent quadratic system: A, B, C
 * and c_ref are linear in T, and D is Arrhenius with activation energies Q.
 */
template <unsigned _num_comps>
struct QuadraticPhaseTemperatureDependent : public QuadraticPhaseBase<_num_comps>
{
  using Base = QuadraticPhaseBase<_num_comps>;
  using Base::num_comps;
  template <typename T>
  using CompVector = typename Base::template CompVector<T>;
  template <typename T>
  using CompMatrix = typename Base::template CompMatrix<T>;

  static constexpr double gas_constant = 8.31446261815324; // J / (mol K)

  template <typename T>
  CompMatrix<T>
  get_D(const T &temperature) const
  {
    CompMatrix<T> full_D;
    for (unsigned int i = 0; i < num_comps; i++)
      {
        for (unsigned int j = 0; j < num_comps; j++)
          {
            // Q = 0 means no temperature dependence, also at T = 0
            full_D[i][j] = this->Q[i][j] == 0.0
                             ? T(this->D[i][j])
                             : this->D[i][j] * std::exp(-this->Q[i][j] / (gas_constant * temperature));
          }
      }
    return full_D;
  }

  template <typename T>
  CompMatrix<T>
  get_A(const T &temperature) const
  {
    return this->A + this->A1 * temperature;
  }

  template <typename T>
  CompVector<T>
  get_B(const T &temperature) const
  {
    return this->B + this->B1 * temperature;
  }

  template <typename T>
  T
  get_C(const T &temperature) const
  {
    return this->C + this->C1 * temperature;
  }

  template <typename T>
  CompVector<T>
  get_c_ref(const T &temperature) const
  {
    return this->c_ref + this->c_ref_1 * temperature;
  }

  template <typename T>
  CompMatrix<T>
  get_suscept(const T &temperature) const
  {
    return inverse_from_cholesky(dealii::symmetrize(get_A(temperature)));
  }

  QuadraticPhaseIsothermal<num_comps>
  get_isothermal_phase(double temperature) const
  {
    QuadraticPhaseIsothermal<num_comps> iso_phase;
    iso_phase.name    = this->name;
    iso_phase.A       = get_A(temperature);
    iso_phase.B       = get_B(temperature);
    iso_phase.C       = get_C(temperature);
    iso_phase.c_ref   = get_c_ref(temperature);
    iso_phase.A1      = this->A1;
    iso_phase.B1      = this->B1;
    iso_phase.C1      = this->C1;
    iso_phase.c_ref_1 = this->c_ref_1;
    iso_phase.c0      = this->get_c0();
    iso_phase.D       = get_D(temperature);

    return iso_phase;
  }

  void
  print(int col_width) const
  {
    Base::print_comp_matrix("D:", this->D, col_width);
    Base::print_comp_matrix("Q:", this->Q, col_width);

    std::cout << "A:" << "\n";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        for (unsigned int j = 0; j < num_comps; ++j)
          {
            std::cout << std::setw(col_width) << this->A[i][j] << "+" << this->A1[i][j] << "*T";
          }
        std::cout << "\n";
      }

    std::cout << "B:";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        std::cout << std::setw(col_width) << this->B[i] << " + " << this->B1[i] << "*T";
      }
    std::cout << "\nc_ref:";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        std::cout << std::setw(col_width) << this->c_ref[i] << " + " << this->c_ref_1[i] << "*T";
      }
    std::cout << "\nc0:";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        std::cout << std::setw(col_width) << this->c0[i];
      }
    std::cout << "\nC:" << std::setw(col_width) << this->C << " + " << this->C1 << "*T\n\n";
  }
};

/**
 * @brief Class containing the thermodynamic and kinetic parameters needed for the grand
 * potential based model using second-order polynomials, with temperature-dependent
 * coefficients
 */
template <unsigned _num_comps>
class QuadraticSystemTemperatureDependent
  : public QuadraticSystemBase<QuadraticPhaseTemperatureDependent<_num_comps>>
{
public:
  using Base = QuadraticSystemBase<QuadraticPhaseTemperatureDependent<_num_comps>>;
  using Base::num_comps;
  using typename Base::Phase;

  static constexpr double gas_constant = Phase::gas_constant; // J / (mol K)

  QuadraticSystemTemperatureDependent() = default;

  explicit QuadraticSystemTemperatureDependent(unsigned int num_phases)
    : Base(num_phases)
  {}

  /**
   * @brief JSON Constructor
   * @param j JSON object containing the parameters
   */
  explicit QuadraticSystemTemperatureDependent(const nlohmann::json &j)
  {
    this->from_json(j);
  }

  template <typename T>
  T
  get_mu_int(unsigned int alpha_index, unsigned int beta_index, const T &temperature) const
  {
    const double Q = this->mu_int_Q(alpha_index, beta_index);
    if (Q == 0.0)
      {
        // No temperature dependence, also at T = 0
        return this->mu_int(alpha_index, beta_index);
      }
    return this->mu_int(alpha_index, beta_index) * std::exp(-Q / (gas_constant * temperature));
  }

  QuadraticSystemIsothermal<num_comps>
  get_isothermal_system(double temperature) const
  {
    QuadraticSystemIsothermal<num_comps> iso_sys(this->num_phases());
    static_cast<QuadraticSystemCommon &>(iso_sys) = *this;
    for (unsigned int phase_index = 0; phase_index < this->num_phases(); ++phase_index)
      {
        iso_sys.phases[phase_index] = this->phases[phase_index].get_isothermal_phase(temperature);
      }
    for (unsigned int i = 0; i < this->num_phases(); ++i)
      {
        for (unsigned int j = 0; j < this->num_phases(); ++j)
          {
            iso_sys.mu_int(i, j) = get_mu_int(i, j, temperature);
          }
      }
    // mu_int above is already evaluated at the temperature
    iso_sys.mu_int_Q = 0.0;
    iso_sys.update_derived_parameters();
    return iso_sys;
  }
};

template <unsigned _num_comps>
using TemperatureDependentQuadraticSystem = QuadraticSystemTemperatureDependent<_num_comps>;