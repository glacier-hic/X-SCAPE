/*******************************************************************************
 * Copyright (c) The JETSCAPE Collaboration, 2018
 *
 * Modular, task-based framework for simulating all aspects of heavy-ion
 *collisions
 *
 * For the list of contributors see AUTHORS.
 *
 * Report issues at https://github.com/JETSCAPE/JETSCAPE/issues
 *
 * or via email to bugs.jetscape@gmail.com
 *
 * Distributed under the GNU General Public License 3.0 (GPLv3 or later).
 * See COPYING for details.
 ******************************************************************************/

#ifndef HISTORYVISCOUS_H
#define HISTORYVISCOUS_H

#include <vector>

#include "FluidEvolutionHistory.h"
#include "SurfaceCellInfo.h"

namespace Jetscape {

/**
 * Transport coefficients of MUSIC's parametrization 3 (T-dependent eta/s with
 * a kink, skewed-Cauchy zeta/s) and the relaxation coefficients MUSIC keeps
 * (transport_coeffs.cpp / dissipative.cpp). Temperatures in GeV.
 */
struct HistoryViscousParams {
  // eta/s(T) = at_kink + slope (T - T_kink), slope low/high of the kink
  double shear_T_kink = 0.206;
  double shear_at_kink = 0.108;
  double shear_low_T_slope = -1.999;
  double shear_high_T_slope = 1.999;
  // zeta/s(T) = max / (1 + ((T - T_peak) / (width (1 + lambda sign))) ^ 2)
  double bulk_max = 0.092;
  double bulk_T_peak = 0.180;
  double bulk_width = 0.067;
  double bulk_lambda_asymm = -0.8;
  // tau_pi = shear_relax_time_factor eta / (e + P)
  double shear_relax_time_factor = 5.0;
  // tau_Pi = bulk_relax_time_factor zeta / ((1/3 - c_s^2)^2 (e + P))
  double bulk_relax_time_factor = 1.0 / 14.55;
  double delta_pipi = 4.0 / 3.0;
  double delta_PiPi = 2.0 / 3.0;
  double lambda_piPi = 6.0 / 5.0;  ///< shear-bulk coupling, + lambda tau_pi Pi sigma
  double relax_time_min = 0.06;    ///< MUSIC: 3 delta_tau [fm]
  double relax_time_max = 10.0;    ///< [fm]
  /// grid points below this temperature [GeV] are not evolved: pi = Pi = 0
  /// there (cold matter outside the T_sw surface; 0 evolves every point)
  double T_cut = 0.10;
  bool shear = true;               ///< false: pi^{mu nu} = 0
  bool bulk = true;                ///< false: Pi = 0
  /// opt-in: run on the GPU (music4gpu's HistoryViscousGPU, Metal or CUDA, in
  /// float) when the build has one; otherwise, or if it fails, the CPU path
  bool gpu = false;
};

/**
 * @brief pi^{mu nu} and Pi rebuilt from a stored (tau, x, y, eta_s) history
 * that holds only e and the flow velocity.
 *
 * Integrates MUSIC's relaxation equations through the stored frames,
 *
 *   tau_Pi D Pi = -zeta theta - Pi (1 + delta_PiPi tau_Pi theta)
 *   tau_pi D pi = (2 eta + lambda_piPi tau_pi Pi) sigma
 *                 - pi (1 + delta_pipi tau_pi theta),
 *
 * from pi = Pi = 0 on the first frame: semi-Lagrangian advection with the
 * velocity of the previous frame, then exact exponential relaxation toward
 * the target over dtau / u^tau. Gradients by central differences on the grid
 * (np.gradient's), with the Christoffel terms of the Milne metric; sigma is
 * projected transverse and traceless. Each surface cell gets the values
 * interpolated to its (tau, x, y, eta_s), pi projected to the cell's u^mu.
 * Left out: tau_pipi, phi7, lambda_Pipi, vorticity and the Christoffel terms
 * of the tensor transport. pi in MUSIC's orthonormal Milne basis (tau, x, y,
 * tau eta), GeV/fm^3.
 *
 * Only two frames are kept: memory ~ 30 doubles per grid point.
 */
class HistoryViscous {
 public:
  /**
   * @param hist the stored history: records with energy_density [GeV/fm^3]
   *             and vx, vy, vz (Cartesian lab), not boost invariant
   * @param eos_e, eos_P, eos_T the equation of state as a table: e and P in
   *             GeV/fm^3, T in GeV, e increasing (MUSIC's hotQCD table)
   */
  HistoryViscous(const EvolutionHistory &hist, std::vector<double> eos_e,
                 std::vector<double> eos_P, std::vector<double> eos_T,
                 HistoryViscousParams params = HistoryViscousParams());

  /** Sets pi[10] and bulk_Pi of every cell. */
  void Fill(std::vector<SurfaceCellInfo> &cells) const;

  /** The last Fill() ran on the GPU. */
  bool UsedGpu() const { return used_gpu_; }

  /** A GPU path is compiled in and has a device (HistoryViscousGPU). */
  static bool GpuAvailable();

  double EtaOverS(double T) const;   ///< T in GeV
  double ZetaOverS(double T) const;  ///< T in GeV

 private:
  void VelocityAt(int k, std::vector<double> &u) const;
  bool FillGpu(std::vector<SurfaceCellInfo> &cells) const;
  double Interp(const std::vector<double> &tab, double e) const;

  const EvolutionHistory &hist_;
  std::vector<double> eos_e_, eos_P_, eos_T_, eos_cs2_;
  HistoryViscousParams p_;
  int ie_ = -1, ivx_ = -1, ivy_ = -1, ivz_ = -1;
  mutable bool used_gpu_ = false;
};

}  // namespace Jetscape

#endif  // HISTORYVISCOUS_H
