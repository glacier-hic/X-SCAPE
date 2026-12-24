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

// EvolutionHistory::GetCellTemperature and GetInterpolated, which the
// SurfaceFinder uses, and get(), which takes GetInterpolated's record path on
// a record store, must return exactly what GetFluidCell and GetByCells() (the
// interpolation of whole cells) return: the same bits, field by field.

#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "FluidEvolutionHistory.h"
#include "gtest/gtest.h"

using namespace Jetscape;

namespace {

const std::vector<std::string> kAllFields = {
    "energy_density", "entropy_density", "temperature", "pressure",
    "qgp_fraction",   "mu_b",            "mu_c",        "mu_s",
    "vx",             "vy",              "vz",          "pi00",
    "pi01",           "pi02",            "pi03",        "pi11",
    "pi12",           "pi13",            "pi22",        "pi23",
    "pi33",           "bulk_pi"};

// The FNO's grid (64 x 64 x 32 cells at 0.3875 fm, 0.3125), fewer frames.
EvolutionHistory MakeHistory(const std::vector<std::string> &fields,
                             unsigned seed, int ntau = 6) {
  const int nx = 64, ny = 64, neta = 32;
  std::mt19937 rng(seed);
  std::uniform_real_distribution<float> val(-1.f, 2.f);
  std::vector<float> data(static_cast<std::size_t>(ntau) * nx * ny * neta *
                          fields.size());
  for (auto &d : data)
    d = val(rng);
  EvolutionHistory hist;
  hist.FromVector(data, fields, 0.5f, 0.1f, -12.20625f, 0.3875f, nx,
                  -12.20625f, 0.3875f, ny, -4.84375f, 0.3125f, neta, false);
  hist.boost_invariant = false;
  return hist;
}

bool SameBits(float a, float b) { return std::memcmp(&a, &b, sizeof a) == 0; }

void ExpectSameCell(const FluidCellInfo &a, const FluidCellInfo &b) {
  const float fa[] = {a.energy_density, a.entropy_density, a.temperature,
                      a.pressure,       a.qgp_fraction,    a.mu_B,
                      a.mu_C,           a.mu_S,            a.vx,
                      a.vy,             a.vz,              a.bulk_Pi};
  const float fb[] = {b.energy_density, b.entropy_density, b.temperature,
                      b.pressure,       b.qgp_fraction,    b.mu_B,
                      b.mu_C,           b.mu_S,            b.vx,
                      b.vy,             b.vz,              b.bulk_Pi};
  for (int i = 0; i < 12; i++)
    ASSERT_TRUE(SameBits(fa[i], fb[i])) << "field " << i << ": " << fa[i]
                                        << " vs " << fb[i];
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      ASSERT_TRUE(SameBits(a.pi[i][j], b.pi[i][j]))
          << "pi[" << i << "][" << j << "]";
}

void ExpectSameAsCells(const EvolutionHistory &hist, real tau, real x, real y,
                       real eta) {
  const auto ref = hist.GetByCells(tau, x, y, eta);
  ExpectSameCell(hist.GetInterpolated(tau, x, y, eta), ref);
  if (::testing::Test::HasFatalFailure())
    return;
  ExpectSameCell(hist.get(tau, x, y, eta), ref);
}

void CheckInterpolation(const EvolutionHistory &hist, unsigned seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<float> ut(hist.tau_min, hist.TauMax());
  std::uniform_real_distribution<float> ux(hist.x_min, hist.XMax());
  std::uniform_real_distribution<float> uy(hist.y_min, hist.YMax());
  std::uniform_real_distribution<float> ue(hist.eta_min, hist.EtaMax());
  for (int n = 0; n < 200000; n++) {
    real tau = ut(rng), x = ux(rng), y = uy(rng), eta = ue(rng);
    ExpectSameAsCells(hist, tau, x, y, eta);
    if (::testing::Test::HasFatalFailure())
      return;
  }
  // nodes, cell centres and the edges of the grid
  for (int it = 0; it < hist.ntau; it++)
    for (int i = 0; i < hist.nx; i += 7)
      for (int l = 0; l < hist.neta; l += 3)
        for (real off : {0.f, 0.5f, 1.f}) {
          real tau = hist.TauCoord(it);
          real x = hist.XCoord(i) + off * hist.dx;
          real y = hist.YCoord(i) + off * hist.dy;
          real eta = hist.EtaCoord(l) + off * hist.deta;
          ExpectSameAsCells(hist, tau, x, y, eta);
          if (::testing::Test::HasFatalFailure())
            return;
        }
  ExpectSameAsCells(hist, hist.TauMax(), hist.XMax(), hist.YMax(),
                    hist.EtaMax());
  // outside the history on each side: the zero cell from all three
  for (real d : {-1.f, 1.f}) {
    ExpectSameAsCells(hist, d < 0 ? hist.tau_min - 0.3f : hist.TauMax() + 0.3f,
                      0.1f, 0.2f, 0.3f);
    ExpectSameAsCells(hist, hist.TauCoord(1), hist.XMax() * 1.5f * d, 0.2f,
                      0.3f);
    ExpectSameAsCells(hist, hist.TauCoord(1), 0.1f, hist.YMax() * 1.5f * d,
                      0.3f);
    ExpectSameAsCells(hist, hist.TauCoord(1), 0.1f, 0.2f,
                      hist.EtaMax() * 1.5f * d);
  }
}

}  // namespace

TEST(EvolutionFastReads, TemperatureOfEveryCell) {
  for (const auto &fields :
       {kAllFields, std::vector<std::string>{"energy_density", "temperature",
                                             "vx", "vy", "vz"},
        std::vector<std::string>{"vx", "vy", "vz"}}) {
    auto hist = MakeHistory(fields, 7);
    for (int it = 0; it < hist.ntau; it++)
      for (int i = 0; i < hist.nx; i++)
        for (int j = 0; j < hist.ny; j++)
          for (int l = 0; l < hist.neta; l++)
            ASSERT_TRUE(SameBits(hist.GetCellTemperature(it, i, j, l),
                                 hist.GetFluidCell(it, i, j, l).temperature));
  }
}

TEST(EvolutionFastReads, InterpolationAllFields) {
  CheckInterpolation(MakeHistory(kAllFields, 11), 12);
}

TEST(EvolutionFastReads, InterpolationSlimFields) {
  CheckInterpolation(MakeHistory({"energy_density", "entropy_density",
                                  "temperature", "vx", "vy", "vz"},
                                 13),
                     14);
}

TEST(EvolutionFastReads, InterpolationOutOfRangeIsZero) {
  auto hist = MakeHistory(kAllFields, 15);
  ExpectSameCell(hist.GetInterpolated(0.1, 0., 0., 0.), FluidCellInfo());
  ExpectSameCell(hist.GetInterpolated(0.8, 20., 0., 0.), FluidCellInfo());
}
