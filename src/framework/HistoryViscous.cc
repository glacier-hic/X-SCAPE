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

#include "HistoryViscous.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

#ifdef JETSCAPE_SURFACE_GPU
#include <mutex>
#include "gpu/HistoryViscousGPU.h"
#endif
#include "JetScapeLogger.h"

namespace Jetscape {

namespace {

constexpr double kHbarC = 0.19733;  // GeV fm
constexpr int kPi = 10;             // pi components: 00 01 02 03 11 12 13 22 23 33
constexpr int kState = kPi + 1;     // + Pi
constexpr int kIdx[kPi][2] = {{0, 0}, {0, 1}, {0, 2}, {0, 3}, {1, 1},
                              {1, 2}, {1, 3}, {2, 2}, {2, 3}, {3, 3}};

// trilinear sample of field f (n per component, x-major then y then eta, as
// EvolutionHistory stores a frame) at fractional indices, clamped to the grid
// (scipy's map_coordinates(order=1, mode="nearest"))
inline void Corner(double f, int n, int &i0, double &w) {
  f = std::min(std::max(f, 0.), double(n - 1));
  i0 = std::min(int(f), std::max(n - 2, 0));
  w = f - i0;
  if (n == 1) {
    i0 = 0;
    w = 0.;
  }
}

}  // namespace

HistoryViscous::HistoryViscous(const EvolutionHistory &hist,
                               std::vector<double> eos_e,
                               std::vector<double> eos_P,
                               std::vector<double> eos_T,
                               HistoryViscousParams params)
    : hist_(hist), eos_e_(std::move(eos_e)), eos_P_(std::move(eos_P)),
      eos_T_(std::move(eos_T)), p_(params) {
  const int m = eos_e_.size();
  if (m < 3 || int(eos_P_.size()) != m || int(eos_T_.size()) != m)
    throw std::invalid_argument("HistoryViscous: the EoS table needs e, P, T "
                                "of the same length (>= 3)");
  for (int i = 1; i < m; i++)
    if (!(eos_e_[i] > eos_e_[i - 1]))
      throw std::invalid_argument("HistoryViscous: EoS e must increase");
  // c_s^2 = dP/de as numpy.gradient(P, e): second order inside, first at ends
  eos_cs2_.resize(m);
  eos_cs2_[0] = (eos_P_[1] - eos_P_[0]) / (eos_e_[1] - eos_e_[0]);
  eos_cs2_[m - 1] =
      (eos_P_[m - 1] - eos_P_[m - 2]) / (eos_e_[m - 1] - eos_e_[m - 2]);
  for (int i = 1; i < m - 1; i++) {
    const double hs = eos_e_[i] - eos_e_[i - 1], hd = eos_e_[i + 1] - eos_e_[i];
    eos_cs2_[i] = (hs * hs * eos_P_[i + 1] + (hd * hd - hs * hs) * eos_P_[i] -
                   hd * hd * eos_P_[i - 1]) /
                  (hs * hd * (hd + hs));
  }
  if (hist_.tau_eta_is_tz || hist_.boost_invariant || hist_.neta <= 1)
    throw std::invalid_argument("HistoryViscous: needs a (tau, x, y, eta_s) "
                                "history that is not boost invariant");
  const int n = hist_.data_info.size();
  if (n == 0 || hist_.data_ids.size() != hist_.data_info.size() ||
      hist_.data_vector.empty())
    throw std::invalid_argument("HistoryViscous: needs a history stored as "
                                "records (data_vector, data_info)");
  for (int i = 0; i < n; i++) {
    switch (hist_.data_ids[i]) {
      case ENTRY_ENERGY_DENSITY: ie_ = i; break;
      case ENTRY_VX: ivx_ = i; break;
      case ENTRY_VY: ivy_ = i; break;
      case ENTRY_VZ: ivz_ = i; break;
      default: break;
    }
  }
  if (ie_ < 0 || ivx_ < 0 || ivy_ < 0 || ivz_ < 0)
    throw std::invalid_argument("HistoryViscous: the history must hold "
                                "energy_density, vx, vy, vz");
}

double HistoryViscous::Interp(const std::vector<double> &tab, double e) const {
  // numpy.interp on (eos_e_, tab): clamped at both ends
  if (e <= eos_e_.front()) return tab.front();
  if (e >= eos_e_.back()) return tab.back();
  const auto it = std::upper_bound(eos_e_.begin(), eos_e_.end(), e);
  const int i = int(it - eos_e_.begin());
  const double w = (e - eos_e_[i - 1]) / (eos_e_[i] - eos_e_[i - 1]);
  return tab[i - 1] + w * (tab[i] - tab[i - 1]);
}

double HistoryViscous::EtaOverS(double T) const {
  const double slope =
      T < p_.shear_T_kink ? p_.shear_low_T_slope : p_.shear_high_T_slope;
  return std::max(p_.shear_at_kink + slope * (T - p_.shear_T_kink), 1e-3);
}

double HistoryViscous::ZetaOverS(double T) const {
  const double d = T - p_.bulk_T_peak;
  const double sign = (d > 0) - (d < 0);
  const double r = d / (p_.bulk_width * (p_.bulk_lambda_asymm * sign + 1));
  return p_.bulk_max / (1 + r * r);
}

// u^mu = (u^tau, u^x, u^y, u^eta) (contravariant, u^eta in 1/fm) of frame k
// on every grid point; u[c * N + point]
void HistoryViscous::VelocityAt(int k, std::vector<double> &u) const {
  const int nx = hist_.nx, ny = hist_.ny, neta = hist_.neta;
  const long N = long(nx) * ny * neta;
  const int n = hist_.data_info.size();
  u.resize(4 * N);
  const double tau = hist_.TauCoord(k);
  const float *base = hist_.data_vector.data() +
                      static_cast<std::size_t>(hist_.CellIndex(k, 0, 0, 0)) * n;
  std::vector<double> chs(neta), shs(neta);
  for (int l = 0; l < neta; l++) {
    chs[l] = std::cosh(hist_.EtaCoord(l));
    shs[l] = std::sinh(hist_.EtaCoord(l));
  }
#pragma omp parallel for schedule(static)
  for (long q = 0; q < N; q++) {
    const int l = q % neta;
    const float *r = base + static_cast<std::size_t>(q) * n;
    const double vx = r[ivx_], vy = r[ivy_], vz = r[ivz_];
    const double v2 = std::min(vx * vx + vy * vy + vz * vz, 1. - 1e-10);
    const double g = 1. / std::sqrt(1. - v2);
    const double ch = chs[l], sh = shs[l];
    u[q] = g * (ch - vz * sh);
    u[N + q] = g * vx;
    u[2 * N + q] = g * vy;
    u[3 * N + q] = g * (vz * ch - sh) / tau;
  }
}

bool HistoryViscous::GpuAvailable() {
#ifdef JETSCAPE_SURFACE_GPU
  return HistoryViscousGPU::available();
#else
  return false;
#endif
}

// the cells' order by tau and the frame after which each is filled: the same
// rule as Fill's CPU path (tau <= TauCoord(k); the last frame takes the rest)
bool HistoryViscous::FillGpu(std::vector<SurfaceCellInfo> &cells) const {
#ifdef JETSCAPE_SURFACE_GPU
  if (!HistoryViscousGPU::available()) return false;
  const int nt = hist_.ntau;
  const unsigned n = unsigned(hist_.nx) * hist_.ny * hist_.neta;
  if (hist_.data_vector.size() <
      std::size_t(nt) * n * hist_.data_info.size())
    return false;
  std::vector<std::size_t> order(cells.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    return cells[a].tau < cells[b].tau;
  });
  std::vector<float> c8(cells.size() * 8), out(cells.size() * 11);
  std::vector<unsigned> frame_end(nt);
  std::size_t next = 0;
  for (int k = 0; k < nt; k++) {
    while (next < order.size() &&
           (k == nt - 1 || cells[order[next]].tau <= hist_.TauCoord(k)))
      next++;
    frame_end[k] = unsigned(next);
  }
  for (std::size_t o = 0; o < order.size(); o++) {
    const auto &c = cells[order[o]];
    const float v[8] = {float(c.tau), float(c.x), float(c.y), float(c.eta),
                        float(c.umu[0]), float(c.umu[1]), float(c.umu[2]),
                        float(c.umu[3])};
    std::copy(v, v + 8, c8.begin() + o * 8);
  }
  std::vector<float> eos(eos_e_.size() * 4);
  for (std::size_t i = 0; i < eos_e_.size(); i++) {
    eos[4 * i] = float(eos_e_[i]);
    eos[4 * i + 1] = float(eos_P_[i]);
    eos[4 * i + 2] = float(eos_T_[i]);
    eos[4 * i + 3] = float(eos_cs2_[i]);
  }
  GPUViscParams g{};
  g.nx = hist_.nx;
  g.ny = hist_.ny;
  g.neta = hist_.neta;
  g.n = n;
  g.nrec = hist_.data_info.size();
  g.ie = ie_;
  g.ivx = ivx_;
  g.ivy = ivy_;
  g.ivz = ivz_;
  g.m = eos_e_.size();
  g.shear = p_.shear;
  g.bulk = p_.bulk;
  g.tau_min = hist_.tau_min;
  g.dtau = hist_.dtau;
  g.x_min = hist_.x_min;
  g.dx = hist_.dx;
  g.y_min = hist_.y_min;
  g.dy = hist_.dy;
  g.eta_min = hist_.eta_min;
  g.deta = hist_.deta;
  g.sh_T_kink = p_.shear_T_kink;
  g.sh_at_kink = p_.shear_at_kink;
  g.sh_low = p_.shear_low_T_slope;
  g.sh_high = p_.shear_high_T_slope;
  g.bk_max = p_.bulk_max;
  g.bk_T_peak = p_.bulk_T_peak;
  g.bk_width = p_.bulk_width;
  g.bk_lambda = p_.bulk_lambda_asymm;
  g.relax_shear = p_.shear_relax_time_factor;
  g.relax_bulk = p_.bulk_relax_time_factor;
  g.delta_pipi = p_.delta_pipi;
  g.delta_PiPi = p_.delta_PiPi;
  g.lambda_piPi = p_.lambda_piPi;
  g.relax_min = p_.relax_time_min;
  g.relax_max = p_.relax_time_max;
  g.T_cut = p_.T_cut;
  // one GPU object per process, as the GPU surface search keeps its own
  static std::mutex mtx;
  static HistoryViscousGPU *gpu = nullptr;
  std::lock_guard<std::mutex> lock(mtx);
  if (!gpu) gpu = new HistoryViscousGPU();
  if (!gpu->fill(hist_.data_vector.data(), nt, g, eos.data(), c8.data(),
                 unsigned(cells.size()), frame_end.data(), out.data()))
    return false;
  for (std::size_t o = 0; o < order.size(); o++) {
    auto &c = cells[order[o]];
    for (int k = 0; k < kPi; k++) c.pi[k] = out[o * 11 + k];
    c.bulk_Pi = out[o * 11 + kPi];
  }
  return true;
#else
  (void)cells;
  return false;
#endif
}

void HistoryViscous::Fill(std::vector<SurfaceCellInfo> &cells) const {
  used_gpu_ = false;
  if (p_.gpu) {
    if (FillGpu(cells)) {
      used_gpu_ = true;
      return;
    }
    static bool warned = false;
    if (!warned) {
      JSWARN << "HistoryViscous: no GPU path in this build or no device; the "
                "viscous terms are computed on the CPU.";
      warned = true;
    }
  }
  const int nx = hist_.nx, ny = hist_.ny, neta = hist_.neta;
  const int nt = hist_.ntau;
  const long N = long(nx) * ny * neta;
  const int nrec = hist_.data_info.size();
  const double dx = hist_.dx, dy = hist_.dy, deta = hist_.deta,
               dtau = hist_.dtau;
  const long sx = long(ny) * neta, sy = neta;  // strides of x and y

  // cells in the order of their tau
  std::vector<std::size_t> order(cells.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    return cells[a].tau < cells[b].tau;
  });
  std::size_t next_cell = 0;

  std::vector<double> u_prev, u_cur, u_next;
  std::vector<double> s_old(kState * N, 0.), s_new(kState * N, 0.);
  std::vector<double> vel_old(3 * N), vel_new(3 * N);

  auto velocity3 = [&](const std::vector<double> &u, std::vector<double> &vel) {
#pragma omp parallel for schedule(static)
    for (long q = 0; q < N; q++) {
      vel[q] = u[N + q] / u[q];
      vel[N + q] = u[2 * N + q] / u[q];
      vel[2 * N + q] = u[3 * N + q] / u[q];
    }
  };

  // sample state s (kState * N) at fractional grid indices
  auto sample = [&](const std::vector<double> &s, double fx, double fy,
                    double fe, double *out) {
    int i0, j0, l0;
    double wx, wy, we;
    Corner(fx, nx, i0, wx);
    Corner(fy, ny, j0, wy);
    Corner(fe, neta, l0, we);
    const int i1 = std::min(i0 + 1, nx - 1), j1 = std::min(j0 + 1, ny - 1),
              l1 = std::min(l0 + 1, neta - 1);
    const long c[8] = {i0 * sx + j0 * sy + l0, i0 * sx + j0 * sy + l1,
                       i0 * sx + j1 * sy + l0, i0 * sx + j1 * sy + l1,
                       i1 * sx + j0 * sy + l0, i1 * sx + j0 * sy + l1,
                       i1 * sx + j1 * sy + l0, i1 * sx + j1 * sy + l1};
    const double w[8] = {(1 - wx) * (1 - wy) * (1 - we), (1 - wx) * (1 - wy) * we,
                         (1 - wx) * wy * (1 - we),       (1 - wx) * wy * we,
                         wx * (1 - wy) * (1 - we),       wx * (1 - wy) * we,
                         wx * wy * (1 - we),             wx * wy * we};
    for (int m = 0; m < kState; m++) {
      double acc = 0.;
      for (int k = 0; k < 8; k++) acc += w[k] * s[m * N + c[k]];
      out[m] = acc;
    }
  };

  // the surface cells up to frame k (state s_a at frame k - 1, s_b at k)
  auto fill_cells = [&](int k, const std::vector<double> &s_a,
                        const std::vector<double> &s_b, bool last) {
    std::size_t end = next_cell;
    while (end < order.size() &&
           (last || cells[order[end]].tau <= hist_.TauCoord(k)))
      end++;
#pragma omp parallel for schedule(static)
    for (std::size_t o = next_cell; o < end; o++) {
      auto &cell = cells[order[o]];
      const double fx = (cell.x - hist_.x_min) / dx;
      const double fy = (cell.y - hist_.y_min) / dy;
      const double fe = (cell.eta - hist_.eta_min) / deta;
      double a[kState], b[kState], st[kState];
      double ft = (cell.tau - hist_.tau_min) / dtau;
      ft = std::min(std::max(ft, 0.), double(nt - 1));
      double wt = (k == 0) ? 1. : std::min(std::max(ft - (k - 1), 0.), 1.);
      sample(s_b, fx, fy, fe, b);
      if (k > 0 && wt < 1.) {
        sample(s_a, fx, fy, fe, a);
        for (int m = 0; m < kState; m++) st[m] = (1 - wt) * a[m] + wt * b[m];
      } else {
        for (int m = 0; m < kState; m++) st[m] = b[m];
      }
      // project pi transverse and traceless to the cell's u (orthonormal)
      const double g[4] = {1., -1., -1., -1.};
      const double u[4] = {cell.umu[0], cell.umu[1], cell.umu[2], cell.umu[3]};
      double ul[4], p[4][4], Dm[4][4], q[4][4];
      for (int m = 0; m < 4; m++) ul[m] = g[m] * u[m];
      for (int c = 0; c < kPi; c++)
        p[kIdx[c][0]][kIdx[c][1]] = p[kIdx[c][1]][kIdx[c][0]] = st[c];
      for (int m = 0; m < 4; m++)
        for (int a2 = 0; a2 < 4; a2++)
          Dm[m][a2] = (m == a2 ? 1. : 0.) - u[m] * ul[a2];
      double tr = 0.;
      for (int m = 0; m < 4; m++)
        for (int v = 0; v < 4; v++) {
          double acc = 0.;
          for (int a2 = 0; a2 < 4; a2++)
            for (int b2 = 0; b2 < 4; b2++)
              acc += Dm[m][a2] * p[a2][b2] * Dm[v][b2];
          q[m][v] = acc;
        }
      for (int m = 0; m < 4; m++) tr += g[m] * q[m][m];
      for (int c = 0; c < kPi; c++) {
        const int m = kIdx[c][0], v = kIdx[c][1];
        const double Delta = (m == v ? g[m] : 0.) - u[m] * u[v];
        cell.pi[c] = p_.shear ? q[m][v] - Delta * tr / 3. : 0.;
      }
      cell.bulk_Pi = p_.bulk ? st[kPi] : 0.;
    }
    next_cell = end;
  };

  VelocityAt(0, u_cur);
  if (nt > 1) VelocityAt(1, u_next);
  velocity3(u_cur, vel_old);
  fill_cells(0, s_old, s_old, nt == 1);

  for (int k = 1; k < nt; k++) {
    std::swap(u_prev, u_cur);
    std::swap(u_cur, u_next);
    if (k + 1 < nt) VelocityAt(k + 1, u_next);
    const std::vector<double> &uf = (k + 1 < nt) ? u_next : u_cur;
    const double inv_dt = (k + 1 < nt) ? 1. / (2 * dtau) : 1. / dtau;
    const double tau = hist_.TauCoord(k);
    const float *rec = hist_.data_vector.data() +
                       static_cast<std::size_t>(hist_.CellIndex(k, 0, 0, 0)) *
                           nrec;

#pragma omp parallel for schedule(static)
    for (long q = 0; q < N; q++) {
      const int i = q / sx, j = (q / sy) % ny, l = q % neta;
      const double e =
          std::max(double(rec[static_cast<std::size_t>(q) * nrec + ie_]), 1e-8);
      const double T = std::max(Interp(eos_T_, e), 1e-4);
      vel_new[q] = u_cur[N + q] / u_cur[q];
      vel_new[N + q] = u_cur[2 * N + q] / u_cur[q];
      vel_new[2 * N + q] = u_cur[3 * N + q] / u_cur[q];
      if (T < p_.T_cut) {
        for (int m = 0; m < kState; m++) s_new[m * N + q] = 0.;
        continue;
      }
      // advect the old state from the departure point
      double adv[kState];
      sample(s_old, i - vel_old[q] * dtau / dx, j - vel_old[N + q] * dtau / dy,
             l - vel_old[2 * N + q] * dtau / deta, adv);

      // gradients d_alpha u^nu (alpha = tau, x, y, eta), numpy.gradient's
      double du[4][4], u[4];
      const long qxm = q - (i > 0 ? sx : 0), qxp = q + (i < nx - 1 ? sx : 0);
      const long qym = q - (j > 0 ? sy : 0), qyp = q + (j < ny - 1 ? sy : 0);
      const long qem = q - (l > 0 ? 1 : 0), qep = q + (l < neta - 1 ? 1 : 0);
      const double hx = dx * ((qxp - qxm) / sx), hy = dy * ((qyp - qym) / sy),
                   he = deta * (qep - qem);
      for (int c = 0; c < 4; c++) {
        const double *U = u_cur.data() + c * N;
        u[c] = U[q];
        du[0][c] = (uf[c * N + q] - u_prev[c * N + q]) * inv_dt;
        du[1][c] = (U[qxp] - U[qxm]) / hx;
        du[2][c] = (U[qyp] - U[qym]) / hy;
        du[3][c] = (U[qep] - U[qem]) / he;
      }
      // Christoffel terms of ds^2 = dtau^2 - dx^2 - dy^2 - tau^2 deta^2
      du[3][0] += tau * u[3];
      du[0][3] += u[3] / tau;
      du[3][3] += u[0] / tau;
      const double theta = du[0][0] + du[1][1] + du[2][2] + du[3][3];
      const double gd[4] = {1., -1., -1., -tau * tau};
      const double gi[4] = {1., -1., -1., -1. / (tau * tau)};
      double Delta[4][4], Pmix[4][4], B[4][4];
      for (int m = 0; m < 4; m++)
        for (int v = 0; v < 4; v++) {
          Delta[m][v] = (m == v ? gi[m] : 0.) - u[m] * u[v];
          Pmix[m][v] = (m == v ? 1. : 0.) - gd[m] * u[m] * u[v];
        }
      double DP[4][4];
      for (int a = 0; a < 4; a++)
        for (int v = 0; v < 4; v++) {
          double acc = 0.;
          for (int b = 0; b < 4; b++) acc += du[a][b] * Pmix[b][v];
          DP[a][v] = acc;
        }
      double trB = 0.;
      for (int m = 0; m < 4; m++)
        for (int v = 0; v < 4; v++) {
          double acc = 0.;
          for (int a = 0; a < 4; a++) acc += Delta[m][a] * DP[a][v];
          B[m][v] = acc;
        }
      for (int m = 0; m < 4; m++) trB += gd[m] * B[m][m];
      const double L[4] = {1., 1., 1., tau};
      double sigma[kPi];
      for (int c = 0; c < kPi; c++) {
        const int m = kIdx[c][0], v = kIdx[c][1];
        sigma[c] = (0.5 * (B[m][v] + B[v][m]) - Delta[m][v] * trB / 3.) * L[m] *
                   L[v];
      }

      // thermodynamics and transport coefficients
      const double epP = e + Interp(eos_P_, e);           // GeV/fm^3
      const double s = epP / T;                           // 1/fm^3
      const double eta_v = EtaOverS(T) * s, zeta_v = ZetaOverS(T) * s;
      const double epP_fm = epP / kHbarC;                 // 1/fm^4
      const double tau_pi =
          std::min(std::max(p_.shear_relax_time_factor * eta_v / epP_fm,
                            p_.relax_time_min), p_.relax_time_max);
      const double cs2 = Interp(eos_cs2_, e);
      const double cf = std::max(1. / 3. - cs2, 1e-3);
      const double tau_Pi =
          std::min(std::max(p_.bulk_relax_time_factor / (cf * cf) * zeta_v / epP_fm,
                            p_.relax_time_min), p_.relax_time_max);

      // relax: Pi first, then pi with the shear-bulk coupling
      const double g_b = std::max(1 + p_.delta_PiPi * tau_Pi * theta, 0.1);
      const double tgt_b = -zeta_v * theta * kHbarC / g_b;
      const double dec_b = std::exp(-dtau * g_b / (u[0] * tau_Pi));
      const double Pi = tgt_b + (adv[kPi] - tgt_b) * dec_b;
      s_new[kPi * N + q] = Pi;
      const double g_p = std::max(1 + p_.delta_pipi * tau_pi * theta, 0.1);
      const double dec_p = std::exp(-dtau * g_p / (u[0] * tau_pi));
      for (int c = 0; c < kPi; c++) {
        const double tgt =
            (2 * eta_v * sigma[c] * kHbarC + p_.lambda_piPi * tau_pi * Pi * sigma[c]) /
            g_p;
        s_new[c * N + q] = tgt + (adv[c] - tgt) * dec_p;
      }
    }
    fill_cells(k, s_old, s_new, k == nt - 1);
    std::swap(s_old, s_new);
    std::swap(vel_old, vel_new);
  }
}

}  // namespace Jetscape
