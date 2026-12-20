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

// HistoryViscous on a Bjorken flow at constant temperature: theta = 1/tau,
// sigma^{zz} = -2/(3 tau), sigma^{xx} = sigma^{yy} = 1/(3 tau). With the
// relaxation times at their minimum the relaxed values reach their
// Navier-Stokes limits within a few steps:
//   Pi = -zeta theta / (1 + delta_PiPi tau_Pi theta),
//   pi^{mu nu} = (2 eta + lambda tau_pi Pi) sigma^{mu nu} /
//                (1 + delta_pipi tau_pi theta).

#include <cmath>
#include <cstdio>
#include <vector>

#include "FluidEvolutionHistory.h"
#include "HistoryViscous.h"
#include "SurfaceCellInfo.h"
#include "gtest/gtest.h"

using namespace Jetscape;

namespace {

constexpr double kHbarC = 0.19733;
const int kNx = 16, kNy = 16, kNeta = 16, kNtau = 40;
const float kTau0 = 0.5f, kDtau = 0.1f, kX0 = -3.f, kDx = 0.4f,
            kEta0 = -2.f, kDeta = 0.25f;

// e = 1 GeV/fm^3 everywhere, Bjorken flow vz = tanh(eta_s)
EvolutionHistory Bjorken() {
  const std::vector<std::string> fields = {"energy_density", "vx", "vy", "vz"};
  std::vector<float> data;
  for (int l = 0; l < kNtau; l++)
    for (int i = 0; i < kNx; i++)
      for (int j = 0; j < kNy; j++)
        for (int k = 0; k < kNeta; k++) {
          data.push_back(1.f);
          data.push_back(0.f);
          data.push_back(0.f);
          data.push_back(static_cast<float>(std::tanh(kEta0 + k * kDeta)));
        }
  EvolutionHistory h;
  h.FromVector(data, fields, kTau0, kDtau, kX0, kDx, kNx, kX0, kDx, kNy,
               kEta0, kDeta, kNeta, false);
  h.boost_invariant = false;
  return h;
}

// a conformal-like table: P = e/4 (c_s^2 = 1/4), T = 0.2 GeV e^{1/4}
void Eos(std::vector<double> &e, std::vector<double> &P, std::vector<double> &T) {
  for (int i = 1; i <= 400; i++) {
    const double x = 0.01 * i;
    e.push_back(x);
    P.push_back(x / 4);
    T.push_back(0.2 * std::pow(x, 0.25));
  }
}

SurfaceCellInfo Cell(double tau, double eta) {
  SurfaceCellInfo c{};
  c.tau = tau;
  c.x = 0.1;
  c.y = -0.2;
  c.eta = eta;
  c.umu[0] = 1.;   // Bjorken: at rest in Milne
  c.umu[1] = c.umu[2] = c.umu[3] = 0.;
  return c;
}

}  // namespace

TEST(HistoryViscous, BjorkenReachesNavierStokes) {
  auto hist = Bjorken();
  std::vector<double> e, P, T;
  Eos(e, P, T);
  HistoryViscousParams p;
  p.shear_relax_time_factor = 1e-6;   // -> relax_time_min
  p.bulk_relax_time_factor = 1e-6;
  HistoryViscous hv(hist, e, P, T, p);
  std::vector<SurfaceCellInfo> cells = {Cell(3.0, 0.3), Cell(3.05, -0.7),
                                        Cell(3.5, 1.0)};
  hv.Fill(cells);

  const double Tc = 0.2;                 // e = 1
  const double epP = 1.25, s = epP / Tc;
  const double eta_v = hv.EtaOverS(Tc) * s, zeta_v = hv.ZetaOverS(Tc) * s;
  for (const auto &c : cells) {
    const double th = 1. / c.tau, tm = p.relax_time_min;
    const double Pi = -zeta_v * th * kHbarC / (1 + p.delta_PiPi * tm * th);
    const double szz = -2. / (3. * c.tau), sxx = 1. / (3. * c.tau);
    const double f = (2 * eta_v * kHbarC + p.lambda_piPi * tm * Pi) /
                     (1 + p.delta_pipi * tm * th);
    EXPECT_NEAR(c.bulk_Pi, Pi, 0.03 * std::abs(Pi));
    EXPECT_NEAR(c.pi[9], f * szz, 0.03 * std::abs(f * szz));   // pi^{33}
    EXPECT_NEAR(c.pi[4], f * sxx, 0.03 * std::abs(f * sxx));   // pi^{11}
    EXPECT_NEAR(c.pi[7], f * sxx, 0.03 * std::abs(f * sxx));   // pi^{22}
    EXPECT_NEAR(c.pi[0], 0., 1e-6);
    EXPECT_NEAR(c.pi[1], 0., 1e-6);
    EXPECT_NEAR(c.pi[3], 0., 1e-6);
    EXPECT_NEAR(c.pi[4] + c.pi[7] + c.pi[9], 0., 1e-6);  // traceless
  }
}

TEST(HistoryViscous, RelaxationLagsBehindNavierStokes) {
  // with MUSIC's tau_pi (~ 1 fm at T = 0.2) pi starts at 0 and stays below
  // its Navier-Stokes value early on
  auto hist = Bjorken();
  std::vector<double> e, P, T;
  Eos(e, P, T);
  HistoryViscous hv(hist, e, P, T);
  std::vector<SurfaceCellInfo> cells = {Cell(0.5, 0.), Cell(0.8, 0.),
                                        Cell(3.5, 0.)};
  hv.Fill(cells);
  EXPECT_EQ(cells[0].pi[9], 0.);         // first frame: pi = 0
  EXPECT_LT(cells[1].pi[9], 0.);
  EXPECT_LT(std::abs(cells[1].pi[9]), std::abs(cells[2].pi[9]) * 3.5 / 0.8);
}

TEST(HistoryViscous, SwitchesOff) {
  auto hist = Bjorken();
  std::vector<double> e, P, T;
  Eos(e, P, T);
  HistoryViscousParams p;
  p.shear = false;
  HistoryViscous hv(hist, e, P, T, p);
  std::vector<SurfaceCellInfo> cells = {Cell(2.0, 0.5)};
  hv.Fill(cells);
  for (int c = 0; c < 10; c++) EXPECT_EQ(cells[0].pi[c], 0.);
  EXPECT_LT(cells[0].bulk_Pi, 0.);
  p.shear = true;
  p.bulk = false;
  HistoryViscous hv2(hist, e, P, T, p);
  hv2.Fill(cells);
  EXPECT_EQ(cells[0].bulk_Pi, 0.);
  EXPECT_LT(cells[0].pi[9], 0.);
}

TEST(HistoryViscous, RejectsCartesianHistories) {
  const std::vector<std::string> fields = {"energy_density", "vx", "vy", "vz"};
  std::vector<float> data(4 * 2 * 2 * 2 * 2, 0.f);
  EvolutionHistory h;
  h.FromVector(data, fields, 0.5f, 0.1f, 0.f, 1.f, 2, 0.f, 1.f, 2, 0.f, 1.f, 2,
               true);
  h.boost_invariant = false;
  std::vector<double> e, P, T;
  Eos(e, P, T);
  EXPECT_THROW(HistoryViscous(h, e, P, T), std::invalid_argument);
}

// The GPU path (opt-in, float) against the CPU path (double) on a flow with
// transverse expansion and a longitudinal offset that changes along the grid.
TEST(HistoryViscous, GpuMatchesCpu) {
  if (!HistoryViscous::GpuAvailable()) {
    std::printf("HistoryViscous.GpuMatchesCpu: no GPU path in this build, not run\n");
    return;
  }
  const std::vector<std::string> fields = {"temperature", "energy_density",
                                           "vx", "vy", "vz"};
  std::vector<float> data;
  for (int l = 0; l < kNtau; l++)
    for (int i = 0; i < kNx; i++)
      for (int j = 0; j < kNy; j++)
        for (int k = 0; k < kNeta; k++) {
          const double tau = kTau0 + l * kDtau, x = kX0 + i * kDx,
                       y = kX0 + j * kDx, eta = kEta0 + k * kDeta;
          const double e = 2.0 * std::exp(-(x * x + y * y) / 8.) / (tau / kTau0);
          const double ux = 0.05 * x * tau, uy = 0.04 * y * tau,
                       ue = 0.03 * std::sin(eta);
          const double ut = std::sqrt(1 + ux * ux + uy * uy + ue * ue);
          const double lt = ut * std::cosh(eta) + ue * std::sinh(eta);
          const double lz = ut * std::sinh(eta) + ue * std::cosh(eta);
          data.push_back(0.2f);
          data.push_back(static_cast<float>(e));
          data.push_back(static_cast<float>(ux / lt));
          data.push_back(static_cast<float>(uy / lt));
          data.push_back(static_cast<float>(lz / lt));
        }
  EvolutionHistory hist;
  hist.FromVector(data, fields, kTau0, kDtau, kX0, kDx, kNx, kX0, kDx, kNy,
                  kEta0, kDeta, kNeta, false);
  hist.boost_invariant = false;
  std::vector<double> e, P, T;
  Eos(e, P, T);
  std::vector<SurfaceCellInfo> cells;
  for (int c = 0; c < 400; c++) {
    auto cell = Cell(0.6 + 0.0085 * c, -1.5 + 0.0075 * c);
    cell.x = -2.5 + 0.0125 * c;
    cell.y = 2.0 - 0.01 * c;
    cell.umu[1] = 0.05 * cell.x * cell.tau;
    cell.umu[2] = 0.04 * cell.y * cell.tau;
    cell.umu[3] = 0.03 * std::sin(cell.eta);
    cell.umu[0] = std::sqrt(1 + cell.umu[1] * cell.umu[1] +
                            cell.umu[2] * cell.umu[2] + cell.umu[3] * cell.umu[3]);
    cells.push_back(cell);
  }
  auto gpu_cells = cells;
  HistoryViscousParams p;
  p.T_cut = 0.;
  HistoryViscous cpu(hist, e, P, T, p);
  cpu.Fill(cells);
  EXPECT_FALSE(cpu.UsedGpu());
  p.gpu = true;
  HistoryViscous gpu(hist, e, P, T, p);
  gpu.Fill(gpu_cells);
  ASSERT_TRUE(gpu.UsedGpu());
  double num = 0., den = 0., bn = 0., bd = 0.;
  for (std::size_t c = 0; c < cells.size(); c++) {
    for (int k = 0; k < 10; k++) {
      num += std::pow(cells[c].pi[k] - gpu_cells[c].pi[k], 2);
      den += std::pow(cells[c].pi[k], 2);
    }
    bn += std::pow(cells[c].bulk_Pi - gpu_cells[c].bulk_Pi, 2);
    bd += std::pow(cells[c].bulk_Pi, 2);
  }
  EXPECT_GT(den, 0.);
  EXPECT_LT(std::sqrt(num / den), 1e-4);
  EXPECT_LT(std::sqrt(bn / bd), 1e-4);
}
