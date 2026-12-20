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

// SurfaceFinder's 3+1D search on the GPU (set_gpu) against the CPU search: the
// same surface cells in the same order, to float precision. In a build without
// the GPU search, or without a GPU, set_gpu(true) searches on the CPU and the
// cells are the CPU's exactly.

#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "FluidEvolutionHistory.h"
#include "SurfaceFinder.h"
#include "gtest/gtest.h"

using namespace Jetscape;

namespace {

// a fireball on a 32 x 32 x 16 grid (0.3875 fm, 0.3125) over 24 frames that
// cools through T = 0.15 GeV, with a radial flow and a little noise
EvolutionHistory MakeFireball(unsigned seed) {
  const int nx = 32, ny = 32, neta = 16, ntau = 24;
  const std::vector<std::string> fields = {
      "energy_density", "temperature", "pressure", "entropy_density",
      "vx",             "vy",          "vz"};
  const float x0 = -6.00625f, dx = 0.3875f, eta0 = -2.34375f, deta = 0.3125f;
  const float tau0 = 0.5f, dtau = 0.2f;
  std::mt19937 rng(seed);
  std::uniform_real_distribution<float> noise(-0.002f, 0.002f);
  std::vector<float> data(static_cast<std::size_t>(ntau) * nx * ny * neta *
                          fields.size());
  std::size_t k = 0;
  for (int it = 0; it < ntau; ++it)
    for (int i = 0; i < nx; ++i)
      for (int j = 0; j < ny; ++j)
        for (int l = 0; l < neta; ++l) {
          const float tau = tau0 + it * dtau, x = x0 + i * dx, y = x0 + j * dx,
                      eta = eta0 + l * deta;
          const float r2 = (x * x + y * y) / 25.f + eta * eta / 4.f;
          const float T = 0.3f * std::exp(-r2) * std::pow(tau0 / tau, 0.3f) +
                          noise(rng);
          const float e = 0.243f * std::pow(T / 0.15f, 4.f);
          data[k++] = e;
          data[k++] = T;
          data[k++] = e / 3.f;
          data[k++] = 4.f * e / 3.f / std::max(T, 1e-3f);
          data[k++] = 0.05f * x;
          data[k++] = 0.05f * y;
          data[k++] = std::tanh(eta) * 0.9f;
        }
  EvolutionHistory hist;
  hist.FromVector(data, fields, tau0, dtau, x0, dx, nx, x0, dx, ny, eta0, deta,
                  neta, false);
  hist.boost_invariant = false;
  return hist;
}

std::vector<SurfaceCellInfo> Search(const EvolutionHistory &hist, bool gpu) {
  SurfaceFinder sf(0.15f, hist);
  sf.set_lattice_spacing(hist.dtau, hist.dx, hist.deta);   // the stored grid
  sf.set_gpu(gpu);
  sf.Find_full_hypersurface();
  return sf.get_surface_cells();
}

}  // namespace

TEST(SurfaceFinderGpu, SameCellsAsTheCpu) {
  const EvolutionHistory hist = MakeFireball(3);
  const auto cpu = Search(hist, false);
  const auto gpu = Search(hist, true);
  ASSERT_GT(cpu.size(), 1000u);
  ASSERT_EQ(gpu.size(), cpu.size());
  double flux_cpu = 0., flux_gpu = 0., worst_x = 0., worst_s = 0.;
  for (std::size_t c = 0; c < cpu.size(); ++c) {
    const auto &a = cpu[c], &b = gpu[c];
    worst_x = std::max({worst_x, (double)std::fabs(a.tau - b.tau),
                        (double)std::fabs(a.x - b.x), (double)std::fabs(a.y - b.y),
                        (double)std::fabs(a.eta - b.eta)});
    for (int d = 0; d < 4; ++d)
      worst_s = std::max(worst_s, (double)std::fabs(a.d3sigma_mu[d] -
                                                    b.d3sigma_mu[d]));
    flux_cpu += a.umu[0] * a.d3sigma_mu[0] + a.umu[3] * a.d3sigma_mu[3];
    flux_gpu += b.umu[0] * b.d3sigma_mu[0] + b.umu[3] * b.d3sigma_mu[3];
  }
  EXPECT_LT(worst_x, 1e-5);      // fm (and in eta)
  EXPECT_LT(worst_s, 1e-6);      // the lattice's face is ~0.04 fm^3
  EXPECT_NEAR(flux_gpu, flux_cpu, 1e-5 * std::fabs(flux_cpu));
  if (!SurfaceFinder::gpu_compiled())
    GTEST_LOG_(INFO) << "no GPU search in this build: set_gpu(true) searched on "
                        "the CPU";
}
