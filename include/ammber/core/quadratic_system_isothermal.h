#pragma once

#include <ammber/core/quadratic_system_base.h>
#include <ammber/utilities/mat_inversion.h>

#include <deal.II/base/tensor.h>
#include <deal.II/lac/full_matrix.h>

#include <iomanip>
#include <iostream>
#include <nlohmann/json.hpp>

/**
 * @brief Parameters of one phase of an isothermal quadratic system. The temperature
 * terms of the base are generally unused, but needed in a specific scenario.
 */
template <unsigned _num_comps>
struct QuadraticPhaseIsothermal : public QuadraticPhaseBase<_num_comps>
{
  using Base = QuadraticPhaseBase<_num_comps>;
  using Base::num_comps;
  template <typename T>
  using CompVector = typename Base::template CompVector<T>;
  template <typename T>
  using CompMatrix = typename Base::template CompMatrix<T>;

  CompMatrix<double> suscept;

  template <typename T>
  CompMatrix<T>
  get_D(const T &temperature) const
  {
    return this->D;
  }

  template <typename T>
  CompMatrix<T>
  get_A(const T &temperature) const
  {
    return this->A;
  }

  template <typename T>
  CompVector<T>
  get_B(const T &temperature) const
  {
    return this->B;
  }

  template <typename T>
  T
  get_C(const T &temperature) const
  {
    return this->C;
  }

  template <typename T>
  CompVector<T>
  get_c_ref(const T &temperature) const
  {
    return this->c_ref;
  }

  template <typename T>
  CompMatrix<T>
  get_suscept(const T &temperature) const
  {
    return suscept;
  }

  /**
   * @brief Compute the susceptibility, the inverse of A
   */
  void
  update_derived_parameters()
  {
    suscept = inverse_from_cholesky(dealii::symmetrize(this->A));
  }

  void
  print(int col_width) const
  {
    Base::print_comp_matrix("D:", this->D, col_width);
    Base::print_comp_matrix("A:", this->A, col_width);
    std::cout << "B:";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        std::cout << std::setw(col_width) << this->B[i];
      }
    std::cout << "\nc_ref:";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        std::cout << std::setw(col_width) << this->c_ref[i];
      }
    std::cout << "\nc0:";
    for (unsigned int i = 0; i < num_comps; ++i)
      {
        std::cout << std::setw(col_width) << this->c0[i];
      }
    std::cout << "\nC:" << std::setw(col_width) << this->C << "\n\n";
  }
};

/**
 * @brief Class containing the thermodynamic and kinetic parameters needed for the grand
 * potential based model using second-order polynomials
 */
template <unsigned _num_comps>
class QuadraticSystemIsothermal : public QuadraticSystemBase<QuadraticPhaseIsothermal<_num_comps>>
{
public:
  using Base = QuadraticSystemBase<QuadraticPhaseIsothermal<_num_comps>>;
  using Base::num_comps;
  using typename Base::Phase;

  QuadraticSystemIsothermal() = default;

  explicit QuadraticSystemIsothermal(unsigned int num_phases)
    : Base(num_phases)
  {}

  /**
   * @brief JSON Constructor
   * @param j JSON object containing the parameters
   */
  explicit QuadraticSystemIsothermal(const nlohmann::json &j)
  {
    this->from_json(j);
  }

  template <typename T>
  T
  get_mu_int(unsigned int alpha_index, unsigned int beta_index, const T &temperature) const
  {
    return this->mu_int(alpha_index, beta_index);
  }
};

template <unsigned _num_comps>
using IsothermalQuadraticSystem = QuadraticSystemIsothermal<_num_comps>;