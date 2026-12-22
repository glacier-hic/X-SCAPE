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

// EvolutionHistory::milne_velocity: between eta_s grid points the flow
// velocity is interpolated in Milne components, so a Bjorken flow stays
// vz = tanh(eta_s) everywhere and a flow constant in Milne components is
// returned exactly; the linear interpolation of the lab vz pulls the
// longitudinal flow toward mid-rapidity. get() and GetInterpolated() still
// agree bit for bit.

#include <array>
#include <cmath>
#include <cstring>
#include <new>
#include <random>
#include <string>
#include <vector>

#include "FluidEvolutionHistory.h"
#include "gtest/gtest.h"

using namespace Jetscape;

namespace {

const std::vector<std::string> kFields = {"energy_density", "temperature",
                                          "vx", "vy", "vz"};
const int kNx = 64, kNy = 64, kNeta = 32, kNtau = 6;
const float kTau0 = 0.5f, kDtau = 0.1f, kX0 = -12.20625f, kDx = 0.3875f,
            kEta0 = -4.84375f, kDeta = 0.3125f;

// A history whose cell (i, j, k) at frame l has the velocity f(eta_k).
template <class F>
EvolutionHistory MakeHistory(F velocity, bool cartesian = false) {
  std::vector<float> data;
  data.reserve(static_cast<std::size_t>(kNtau) * kNx * kNy * kNeta *
               kFields.size());
  for (int l = 0; l < kNtau; l++)
    for (int i = 0; i < kNx; i++)
      for (int j = 0; j < kNy; j++)
        for (int k = 0; k < kNeta; k++) {
          const double eta = kEta0 + k * kDeta;
          double v[3];
          velocity(eta, i, j, l, v);
          data.push_back(1.0f);   // energy_density
          data.push_back(0.2f);   // temperature
          data.push_back(static_cast<float>(v[0]));
          data.push_back(static_cast<float>(v[1]));
          data.push_back(static_cast<float>(v[2]));
        }
  EvolutionHistory hist;
  hist.FromVector(data, kFields, kTau0, kDtau, kX0, kDx, kNx, kX0, kDx, kNy,
                  kEta0, kDeta, kNeta, cartesian);
  hist.boost_invariant = false;
  return hist;
}

// Lab velocities of u^mu = (u^tau, ux, uy, tau u^eta) at eta.
void LabVelocity(double utau, double ux, double uy, double ueta, double eta,
                 double *v) {
  const double ut = utau * std::cosh(eta) + ueta * std::sinh(eta);
  const double uz = utau * std::sinh(eta) + ueta * std::cosh(eta);
  v[0] = ux / ut;
  v[1] = uy / ut;
  v[2] = uz / ut;
}

void Bjorken(double eta, int, int, int, double *v) {
  v[0] = v[1] = 0.;
  v[2] = std::tanh(eta);
}

// Random points inside the grid (away from its last cells).
std::vector<std::array<double, 4>> Points(unsigned seed, int n = 2000) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> ut(kTau0, kTau0 + (kNtau - 2) * kDtau);
  std::uniform_real_distribution<double> ux(kX0 + 1., -kX0 - 1.);
  std::uniform_real_distribution<double> ue(kEta0 + 0.1, -kEta0 - 0.1);
  std::vector<std::array<double, 4>> p(n);
  for (auto &q : p)
    q = {ut(rng), ux(rng), ux(rng), ue(rng)};
  return p;
}

bool SameBits(float a, float b) { return std::memcmp(&a, &b, sizeof a) == 0; }

}  // namespace

TEST(EvolutionMilneVelocity, BjorkenFlowStaysTanhEta) {
  auto hist = MakeHistory(Bjorken);
  double worst = 0.;
  for (const auto &p : Points(1)) {
    const auto c = hist.GetInterpolated(p[0], p[1], p[2], p[3]);
    // vz to float precision (near 1 at |eta_s| ~ 4.7 that is still ~2e-4 in
    // rapidity, so the rapidity is checked where |eta_s| < 3)
    EXPECT_NEAR(c.vz, std::tanh(p[3]), 3e-7);
    if (std::abs(p[3]) < 3.)
      worst = std::max(worst, std::abs(std::atanh(double(c.vz)) - p[3]));
    EXPECT_NEAR(c.vx, 0., 1e-7);
    EXPECT_NEAR(c.vy, 0., 1e-7);
  }
  EXPECT_LT(worst, 2e-5);
}

TEST(EvolutionMilneVelocity, LinearLabVzPullsTowardMidRapidity) {
  auto hist = MakeHistory(Bjorken);
  hist.milne_velocity = false;
  // half way between two grid points at eta_s ~ 2: the chord of tanh
  const double eta = kEta0 + 21.5 * kDeta;   // 1.875
  const auto c = hist.get(0.7, 0.1, 0.1, eta);
  const double dy = std::atanh(double(c.vz)) - eta;
  // deta^2 / 8 * |tanh''| * cosh^2 = deta^2 tanh(eta) / 4 = 0.0233
  EXPECT_LT(dy, -0.02);
  EXPECT_GT(dy, -0.03);
  hist.milne_velocity = true;
  const auto m = hist.get(0.7, 0.1, 0.1, eta);
  EXPECT_NEAR(std::atanh(double(m.vz)), eta, 1e-5);
}

TEST(EvolutionMilneVelocity, ConstantMilneFlowIsExact) {
  const double utau0 = std::sqrt(1. + 0.3 * 0.3 + 0.2 * 0.2 + 0.1 * 0.1);
  auto flow = [&](double eta, int, int, int, double *v) {
    LabVelocity(utau0, 0.3, -0.2, 0.1, eta, v);
  };
  auto hist = MakeHistory(flow);
  for (const auto &p : Points(2)) {
    const auto c = hist.get(p[0], p[1], p[2], p[3]);
    double v[3];
    LabVelocity(utau0, 0.3, -0.2, 0.1, p[3], v);
    EXPECT_NEAR(c.vx, v[0], 2e-6);
    EXPECT_NEAR(c.vy, v[1], 2e-6);
    EXPECT_NEAR(c.vz, v[2], 2e-6);
  }
}

TEST(EvolutionMilneVelocity, GetAndGetInterpolatedAgree) {
  // a varying, physical flow: transverse expansion plus a longitudinal
  // rapidity offset that changes along the grid
  auto flow = [](double eta, int i, int j, int l, double *v) {
    const double x = kX0 + i * kDx, y = kX0 + j * kDx;
    const double ux = 0.06 * x * (1 + 0.1 * l), uy = 0.05 * y;
    const double ueta = 0.05 * std::sin(eta) + 0.01 * l;
    LabVelocity(std::sqrt(1 + ux * ux + uy * uy + ueta * ueta), ux, uy, ueta,
                eta, v);
  };
  auto hist = MakeHistory(flow);
  for (const auto &p : Points(3)) {
    const auto a = hist.get(p[0], p[1], p[2], p[3]);
    const auto b = hist.GetInterpolated(p[0], p[1], p[2], p[3]);
    ASSERT_TRUE(SameBits(a.vx, b.vx));
    ASSERT_TRUE(SameBits(a.vy, b.vy));
    ASSERT_TRUE(SameBits(a.vz, b.vz));
    ASSERT_TRUE(SameBits(a.energy_density, b.energy_density));
    const double v2 = a.vx * a.vx + a.vy * a.vy + a.vz * a.vz;
    ASSERT_LT(v2, 1.);
  }
}

TEST(EvolutionMilneVelocity, CartesianHistoriesUnchanged) {
  // (t, x, y, z) histories interpolate the lab velocities as before
  auto on = MakeHistory(Bjorken, true);
  auto off = MakeHistory(Bjorken, true);
  off.milne_velocity = false;
  for (const auto &p : Points(4, 200)) {
    const auto a = on.get(p[0], p[1], p[2], p[3]);
    const auto b = off.get(p[0], p[1], p[2], p[3]);
    ASSERT_TRUE(SameBits(a.vz, b.vz));
  }
}

TEST(EvolutionMilneVelocity, DefaultHistoryHasItsFlagsCleared) {
  // A hydro module's bulk_info is default-constructed and then filled member
  // by member; MpiMusic sets the grid and boost_invariant, never
  // tau_eta_is_tz. Without initializers the flag was whatever the memory
  // held, and a non-zero byte read as "Cartesian": get() then skipped the
  // Milne interpolation for the whole job. So: a history constructed in
  // memory that held other data has both flags false and an empty grid.
  alignas(EvolutionHistory) unsigned char buf[sizeof(EvolutionHistory)];
  std::memset(buf, 0xFF, sizeof buf);
  auto *hist = new (buf) EvolutionHistory;
  EXPECT_FALSE(hist->tau_eta_is_tz);
  EXPECT_FALSE(hist->boost_invariant);
  EXPECT_TRUE(hist->milne_velocity);
  EXPECT_EQ(hist->ntau, 0);
  EXPECT_EQ(hist->nx, 0);
  EXPECT_EQ(hist->ny, 0);
  EXPECT_EQ(hist->neta, 0);
  EXPECT_EQ(hist->dtau, 0.f);
  EXPECT_EQ(hist->deta, 0.f);
  hist->~EvolutionHistory();
}
