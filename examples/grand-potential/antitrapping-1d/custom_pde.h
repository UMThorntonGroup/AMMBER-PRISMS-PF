#pragma once

#include <ammber/core/quadratic_pde.h>

#include <prismspf/core/pde_operator_base.h>
#include <prismspf/utilities/logger.h>

#include <vector>

PRISMS_PF_BEGIN_NAMESPACE

/**
 * Solute trapping test: a planar alpha-Al (FCC_A1) front grows isothermally into
 * supersaturated Al-Cu liquid along y, in a strip a few cells wide (effectively 1D).
 *
 * The solid diffuses negligibly (D = 1e-15 m^2/s), so the composition each slice of
 * solid takes as the front passes stays frozen behind it. analyze.py compares that
 * composition with the equilibrium solid composition at the chemical potential of the
 * liquid extrapolated to the front: the difference is the solute trapped by the
 * diffuse interface, which the anti-trapping current ("antitrapping" in system.json)
 * should remove.
 *
 * Initial condition: FCC_A1 below y = seed_height, liquid above, each at the c0 of
 * system.json. The temperature is uniform (the "temperature" model constant, K).
 */
template <unsigned int dim, unsigned int degree, typename number, typename system_type>
class CustomPDE : public QuadraticGrandPotentialPDE<dim, degree, number, system_type>
{
public:
  using ScalarValue = dealii::VectorizedArray<number>;
  using QuadraticGrandPotentialPDE<dim, degree, number, system_type>::sys;
  using QuadraticGrandPotentialPDE<dim, degree, number, system_type>::submit_ic_from_fields;
  using PDEOperatorBase<dim, degree, number>::get_user_inputs;
  using PDEOperatorBase<dim, degree, number>::get_pf_tools;

  // Order parameter indices, in the order of "order_parameters" in system.json
  static constexpr unsigned int liquid = 0;
  static constexpr unsigned int solid  = 1;
  /// Growth direction: y in 2D, z in 3D
  static constexpr unsigned int growth = dim - 1;

  double seed_height; // length units
  double temperature; // K

  CustomPDE(const UserInputParameters<dim> &_user_inputs,
            PhaseFieldTools<dim>           &_pf_tools,
            const system_type              &_sys)
    : QuadraticGrandPotentialPDE<dim, degree, number, system_type>(_user_inputs, _pf_tools, _sys)
    , seed_height(get_user_inputs().user_constants.get_double("seed_height"))
    , temperature(get_user_inputs().user_constants.get_double("temperature"))
  {
    AssertThrow(sys.num_ops() == 2, dealii::ExcMessage("Expected 2 order parameters: LIQUID, FCC_A1_0"));
    AssertThrow(temperature > 0.0, dealii::ExcMessage("temperature must be positive (K)"));
    Logger::instance() << "Anti-trapping test: T = " << temperature << " K, anti-trapping "
                       << (sys.antitrapping ? "on" : "off") << "\n";
  }

  ScalarValue
  get_local_temperature([[maybe_unused]] const FieldContainer<dim, degree, number> &variable_list,
                        [[maybe_unused]] const SimulationTimer                     &sim_timer) const override
  {
    return ScalarValue(temperature);
  }

  void
  set_initial_condition([[maybe_unused]] const unsigned int       &index,
                        [[maybe_unused]] const unsigned int       &component,
                        [[maybe_unused]] const dealii::Point<dim> &point,
                        [[maybe_unused]] number                   &scalar_value,
                        [[maybe_unused]] number                   &vector_component_value) const override
  {
    const auto  &mesh  = get_user_inputs().spatial_discretization.rectangular_mesh;
    const double front = mesh.lower_bound[growth] + seed_height - point[growth];

    std::vector<number> eta0(sys.num_ops(), 0.0);
    eta0[liquid] = sys.interface(-front);
    eta0[solid]  = sys.interface(front);
    submit_ic_from_fields(eta0, index, scalar_value, number(temperature));
  }
};

PRISMS_PF_END_NAMESPACE
