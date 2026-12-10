#pragma once

#include <ammber/core/quadratic_pde.h>

#include <prismspf/core/pde_operator_base.h>
#include <prismspf/utilities/logger.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

PRISMS_PF_BEGIN_NAMESPACE

/**
 * Directional solidification of the Al-Cu eutectic, LIQUID -> alpha-Al (FCC_A1) + theta
 * (Al2Cu), with temperature-dependent quadratic free energies (system.json, from
 * generate_system.py).
 *
 * Temperature: the frozen-temperature approximation along y (the growth direction),
 *
 *     T(y, t) = interface_temperature + temperature_gradient * (y - y_front - pulling_velocity * t)
 *
 * with y_front the initial top of the seed, so the isotherms move up at the pulling
 * velocity and the seed front starts at interface_temperature.
 *
 * Initial condition: a lamellar eutectic seed of height seed_height along the bottom
 * of the domain, liquid above. Each lamellar period is mirror-symmetric,
 *
 *     | alpha/2 | theta | alpha/2 |
 *
 * with widths from the lever rule on the phases' c0 (so the seed has the liquid's
 * average composition), and the x size holds a whole number of periods. Zero-flux
 * (natural) boundaries on x are then the symmetry planes of an infinite array.
 */
template <unsigned int dim, unsigned int degree, typename number, typename system_type>
class CustomPDE : public QuadraticGrandPotentialPDE<dim, degree, number, system_type>
{
public:
  static constexpr unsigned int num_comps = system_type::num_comps;
  using ScalarValue                       = dealii::VectorizedArray<number>;
  using QuadraticGrandPotentialPDE<dim, degree, number, system_type>::sys;
  using QuadraticGrandPotentialPDE<dim, degree, number, system_type>::submit_ic_from_fields;
  using PDEOperatorBase<dim, degree, number>::get_user_inputs;
  using PDEOperatorBase<dim, degree, number>::get_pf_tools;

  static_assert(num_comps == 1, "Al-Cu is a binary system: one independent component (Cu)");

  // Order parameter indices, in the order of "order_parameters" in system.json
  static constexpr unsigned int liquid = 0;
  static constexpr unsigned int alpha  = 1; // alpha-Al, FCC_A1
  static constexpr unsigned int theta  = 2; // Al2Cu
  /// Growth direction: y in 2D, z in 3D
  static constexpr unsigned int growth = dim - 1;

  double seed_height;           // length units
  double lamellar_spacing;      // length units
  double interface_temperature; // K
  double temperature_gradient;  // K per length unit
  double pulling_velocity;      // length units per time unit
  double theta_fraction = 0.0;  // lever-rule fraction of theta in the seed

  CustomPDE(const UserInputParameters<dim> &_user_inputs,
            PhaseFieldTools<dim>           &_pf_tools,
            const system_type              &_sys)
    : QuadraticGrandPotentialPDE<dim, degree, number, system_type>(_user_inputs, _pf_tools, _sys)
    , seed_height(get_user_inputs().user_constants.get_double("seed_height"))
    , lamellar_spacing(get_user_inputs().user_constants.get_double("lamellar_spacing"))
    , interface_temperature(get_user_inputs().user_constants.get_double("interface_temperature"))
    , temperature_gradient(get_user_inputs().user_constants.get_double("temperature_gradient"))
    , pulling_velocity(get_user_inputs().user_constants.get_double("pulling_velocity"))
  {
    AssertThrow(sys.num_ops() == 3,
                dealii::ExcMessage("Expected 3 order parameters: LIQUID, FCC_A1_0, AL2CU"));
    AssertThrow(lamellar_spacing > 0.0, dealii::ExcMessage("lamellar_spacing must be positive"));
    AssertThrow(interface_temperature > 0.0,
                dealii::ExcMessage("interface_temperature must be positive (K)"));

    const auto  &mesh    = get_user_inputs().spatial_discretization.rectangular_mesh;
    const double periods = mesh.size[0] / lamellar_spacing;
    if (std::abs(periods - std::round(periods)) > 1e-6 * periods)
      Logger::instance() << "Warning: the x size is " << periods
                         << " lamellar spacings; use a whole number so the zero-flux x "
                            "boundaries are symmetry planes\n";

    // Lever rule: c0_liquid = (1 - f) c0_alpha + f c0_theta
    const double c_l = sys.phases[sys.order_params[liquid]].c0[0];
    const double c_a = sys.phases[sys.order_params[alpha]].c0[0];
    const double c_t = sys.phases[sys.order_params[theta]].c0[0];
    theta_fraction   = std::clamp((c_l - c_a) / (c_t - c_a), 0.0, 1.0);

    Logger::instance() << "Al-Cu directional solidification: theta fraction " << theta_fraction
                       << ", " << periods << " lamellar period(s); T = " << interface_temperature
                       << " K at the initial front, gradient " << temperature_gradient
                       << " K and pulling velocity " << pulling_velocity
                       << " (nondimensional length and time units)\n";
  }

  /**
   * @brief Temperature (K) at growth coordinate g and time t (see the class comment).
   */
  template <typename T>
  T
  temperature(const T &g, double t) const
  {
    const auto  &mesh    = get_user_inputs().spatial_discretization.rectangular_mesh;
    const double g_front = mesh.lower_bound[growth] + seed_height;
    return interface_temperature + temperature_gradient * (g - g_front - pulling_velocity * t);
  }

  /**
   * @brief Local temperature for the system parameters, at each quadrature point.
   */
  ScalarValue
  get_local_temperature(const FieldContainer<dim, degree, number> &variable_list,
                        const SimulationTimer                     &sim_timer) const override
  {
    const dealii::Point<dim, ScalarValue> q_point = variable_list.get_q_point_location();
    return temperature(q_point[growth], sim_timer.get_time());
  }

  /**
   * @brief Lamellar seed below a flat front, liquid above (see the class comment).
   */
  void
  set_initial_condition([[maybe_unused]] const unsigned int       &index,
                        [[maybe_unused]] const unsigned int       &component,
                        [[maybe_unused]] const dealii::Point<dim> &point,
                        [[maybe_unused]] number                   &scalar_value,
                        [[maybe_unused]] number                   &vector_component_value) const override
  {
    const auto &mesh = get_user_inputs().spatial_discretization.rectangular_mesh;
    // Signed distance to the seed's top surface, positive inside the seed
    const double front = mesh.lower_bound[growth] + seed_height - point[growth];

    // Position within the period, mirrored onto [0, 1/2]: theta occupies the middle
    // of the period, |s - 1/2| < theta_fraction / 2, alpha the rest
    double s = (point[0] - mesh.lower_bound[0]) / lamellar_spacing;
    s -= std::floor(s);
    const double from_center = std::abs(s - 0.5) * lamellar_spacing;
    // Signed distance into theta (positive inside), negative of the distance into alpha
    const double into_theta = 0.5 * theta_fraction * lamellar_spacing - from_center;

    std::vector<number> eta0(sys.num_ops(), 0.0);
    eta0[liquid] = sys.interface(-front);
    eta0[theta]  = sys.interface(std::min(into_theta, front));
    eta0[alpha]  = sys.interface(std::min(-into_theta, front));

    submit_ic_from_fields(eta0, index, scalar_value, number(temperature(point[growth], 0.0)));
  }
};

PRISMS_PF_END_NAMESPACE
