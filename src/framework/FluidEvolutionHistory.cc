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
// This is a general basic class for hydrodynamics

#include <string>
#include <MakeUniqueHelper.h>
#include "FluidEvolutionHistory.h"
#include "FluidCellInfo.h"
#include "LinearInterpolation.h"
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include "JetScapeLogger.h"

namespace Jetscape {

/**
 * @brief Converts a string representation of an entry name to the corresponding
 * enum type EntryName.
 *
 * This function takes a string as input and attempts to resolve it to a
 * corresponding EntryName enum value. If the input string matches a known entry
 * name, the associated enum value is returned. If no match is found,
 * ENTRY_INVALID is returned.
 *
 * @param input A string representing the entry name.
 * @return The corresponding EntryName enum value, or ENTRY_INVALID if the input
 * is not recognized.
 */
EntryName ResolveEntryName(std::string input) {
  static const std::map<std::string, EntryName> optionStrings = {
      {"energy_density", ENTRY_ENERGY_DENSITY},
      {"entropy_density", ENTRY_ENTROPY_DENSITY},
      {"temperature", ENTRY_TEMPERATURE},
      {"pressure", ENTRY_PRESSURE},
      {"qgp_fraction", ENTRY_QGP_FRACTION},
      {"mu_b", ENTRY_MU_B},
      {"mu_c", ENTRY_MU_C},
      {"mu_s", ENTRY_MU_S},
      {"vx", ENTRY_VX},
      {"vy", ENTRY_VY},
      {"vz", ENTRY_VZ},
      {"pi00", ENTRY_PI00},
      {"pi01", ENTRY_PI01},
      {"pi02", ENTRY_PI02},
      {"pi03", ENTRY_PI03},
      {"pi11", ENTRY_PI11},
      {"pi12", ENTRY_PI12},
      {"pi13", ENTRY_PI13},
      {"pi22", ENTRY_PI22},
      {"pi23", ENTRY_PI23},
      {"pi33", ENTRY_PI33},
      {"bulk_pi", ENTRY_BULK_PI},
  };
  auto itr = optionStrings.find(input);
  if (itr != optionStrings.end()) {
    return itr->second;
  } else {
    return ENTRY_INVALID;
  }
}

/**
 * @brief Checks whether a given space-time point is within the evolution
 * history range.
 *
 * This function determines if the provided light-cone coordinates (tau, eta)
 * and spatial coordinates (x, y) fall within the defined limits of the
 * evolution history. If any of the coordinates are out of bounds, a warning
 * message is generated, and the function returns 0. Otherwise, it returns 1.
 *
 * @param tau Light-cone coordinate representing proper time.
 * @param x   Spatial coordinate in the x-direction.
 * @param y   Spatial coordinate in the y-direction.
 * @param eta Light-cone coordinate representing space-time rapidity.
 * @return int Returns 1 if the point is within range, 0 otherwise.
 */
int EvolutionHistory::CheckInRange(Jetscape::real tau, Jetscape::real x,
                                   Jetscape::real y, Jetscape::real eta) const {
  // Only the status is used: the messages this function once built for a
  // warning or an exception (four std::to_string per coordinate out of range)
  // were never read, and a shower asks for many points outside the history
  // (after the hydro has ended, beyond the grid): a quarter of the time of
  // Matter's and LBT's medium lookups went into formatting them.
  int status = 1;
  if (tau < tau_min || tau > TauMax())
    status = 0;
  if (x < x_min || x > XMax())
    status = 0;
  if (y < y_min || y > YMax())
    status = 0;
  if (!boost_invariant) {
    if (eta < eta_min || eta > EtaMax())
      status = 0;
  }
  return (status);
}

/**
 * @brief Reads hydro evolution history from an external fluid dynamic module.
 *
 * This function processes evolution history data stored in a
 * std::vector<float>. The data must be structured such that its size equals
 * @f$ ntau \times nx \times ny \times neta \times data\_info\_.size() @f$.
 * Each segment of length `data_info_.size()` contains float values
 * corresponding to the names in `data_info_`.
 *
 * @param data_ The input vector containing hydro evolution history data.
 * @param data_info_ A vector of strings indicating the meaning of each data
 * field.
 * @param tau_min Minimum proper time value.
 * @param dtau Proper time step size.
 * @param x_min Minimum x-coordinate.
 * @param dx Step size in x-direction.
 * @param nx Number of grid points in the x-direction.
 * @param y_min Minimum y-coordinate.
 * @param dy Step size in y-direction.
 * @param ny Number of grid points in the y-direction.
 * @param eta_min Minimum space-time rapidity.
 * @param deta Step size in the eta direction.
 * @param neta Number of grid points in the eta direction.
 * @param tau_eta_is_tz Flag indicating whether tau-eta coordinates are used.
 */
void EvolutionHistory::FromVector(const std::vector<float> &data_,
                                  const std::vector<std::string> &data_info_,
                                  float tau_min_, float dtau_, float x_min_,
                                  float dx_, int nx_, float y_min_, float dy_,
                                  int ny_, float eta_min_, float deta_,
                                  int neta_, bool tau_eta_is_tz_) {
  data_vector = data_;
  SetDataInfo(data_info_);
  tau_min = tau_min_;
  x_min = x_min_;
  y_min = y_min_;
  eta_min = eta_min_;
  dtau = dtau_;
  dx = dx_;
  dy = dy_;
  deta = deta_;
  nx = nx_;
  ny = ny_;
  neta = neta_;
  tau_eta_is_tz = tau_eta_is_tz_;
  ntau = data_.size() / (data_info_.size() * nx * ny * neta);
}

void EvolutionHistory::SetDataInfo(const std::vector<std::string> &names) {
  data_info = names;
  data_ids.clear();
  for (const auto &name : names)
    data_ids.push_back(ResolveEntryName(name));
}

/**
 * @brief Retrieves fluid cell information for a given lattice cell.
 *
 * This function reads the sparse data stored in `data_` with associated
 * information from `data_info_` to construct a `FluidCellInfo` object.
 * If the data is not stored in a sparse format, it retrieves the
 * corresponding `FluidCellInfo` object directly from `data_`.
 *
 * @param id_tau Temporal index of the cell.
 * @param id_x Spatial index along the x-axis.
 * @param id_y Spatial index along the y-axis.
 * @param id_eta Spatial index along the eta-axis. In 2+1D mode, this
 *               value is set to zero internally.
 * @return FluidCellInfo The reconstructed fluid cell information.
 */
FluidCellInfo EvolutionHistory::GetFluidCell(int id_tau, int id_x, int id_y,
                                             int id_eta) const {
  int entries_per_record = data_info.size();
  int id_eta_corrected = id_eta;
  // set id_eta=0 if hydro is in 2+1D mode
  if (neta == 0 || neta == 1) {
    id_eta_corrected = 0;
  }

  int record_starting_id = CellIndex(id_tau, id_x, id_y, id_eta_corrected);

  // if data_vector and data_info are not used to construct evolution history
  // then the data should have the format of vector<FluidCellInfo>.
  if (entries_per_record == 0) {
    return data.at(record_starting_id);
  }
  // otherwise construct the fluid cell info from data_vector and data_info,
  // with the names resolved once by SetDataInfo where they are current
  const std::size_t first =
      static_cast<std::size_t>(record_starting_id) * entries_per_record;
  if (first + entries_per_record > data_vector.size())
    throw std::out_of_range("EvolutionHistory::GetFluidCell: cell " +
                            std::to_string(record_starting_id) +
                            " lies beyond the stored data");
  return CellFromRecord(data_vector.data() + first);
}

/**
 * @brief Builds a FluidCellInfo from one stored record (data_info.size()
 * values in data_info's order); fields the record does not name stay zero.
 */
FluidCellInfo EvolutionHistory::CellFromRecord(const float *record) const {
  const int entries_per_record = data_info.size();
  FluidCellInfo cell;
  FluidCellInfo *const fluid_cell_ptr = &cell;
  const bool resolved = data_ids.size() == data_info.size();
  for (int i = 0; i < entries_per_record; i++) {
    auto entry_name =
        resolved ? data_ids[i] : ResolveEntryName(data_info.at(i));
    auto entry_data = record[i];
    switch (entry_name) {
      case ENTRY_ENERGY_DENSITY:
        fluid_cell_ptr->energy_density = entry_data;
        break;
      case ENTRY_ENTROPY_DENSITY:
        fluid_cell_ptr->entropy_density = entry_data;
        break;
      case ENTRY_TEMPERATURE:
        fluid_cell_ptr->temperature = entry_data;
        break;
      case ENTRY_PRESSURE:
        fluid_cell_ptr->pressure = entry_data;
        break;
      case ENTRY_QGP_FRACTION:
        fluid_cell_ptr->qgp_fraction = entry_data;
        break;
      case ENTRY_MU_B:
        fluid_cell_ptr->mu_B = entry_data;
        break;
      case ENTRY_MU_C:
        fluid_cell_ptr->mu_C = entry_data;
        break;
      case ENTRY_MU_S:
        fluid_cell_ptr->mu_S = entry_data;
        break;
      case ENTRY_VX:
        fluid_cell_ptr->vx = entry_data;
        break;
      case ENTRY_VY:
        fluid_cell_ptr->vy = entry_data;
        break;
      case ENTRY_VZ:
        fluid_cell_ptr->vz = entry_data;
        break;
      case ENTRY_PI00:
        fluid_cell_ptr->pi[0][0] = entry_data;
        break;
      case ENTRY_PI01:
        fluid_cell_ptr->pi[0][1] = entry_data;
        fluid_cell_ptr->pi[1][0] = entry_data;
        break;
      case ENTRY_PI02:
        fluid_cell_ptr->pi[0][2] = entry_data;
        fluid_cell_ptr->pi[2][0] = entry_data;
        break;
      case ENTRY_PI03:
        fluid_cell_ptr->pi[0][3] = entry_data;
        fluid_cell_ptr->pi[3][0] = entry_data;
        break;
      case ENTRY_PI11:
        fluid_cell_ptr->pi[1][1] = entry_data;
        break;
      case ENTRY_PI12:
        fluid_cell_ptr->pi[1][2] = entry_data;
        fluid_cell_ptr->pi[2][1] = entry_data;
        break;
      case ENTRY_PI13:
        fluid_cell_ptr->pi[1][3] = entry_data;
        fluid_cell_ptr->pi[3][1] = entry_data;
        break;
      case ENTRY_PI22:
        fluid_cell_ptr->pi[2][2] = entry_data;
        break;
      case ENTRY_PI23:
        fluid_cell_ptr->pi[2][3] = entry_data;
        fluid_cell_ptr->pi[3][2] = entry_data;
        break;
      case ENTRY_PI33:
        fluid_cell_ptr->pi[3][3] = entry_data;
        break;
      case ENTRY_BULK_PI:
        fluid_cell_ptr->bulk_Pi = entry_data;
        break;
      default:
        JSWARN << "The entry name in data_info_ must be one of the \
                        energy_density, entropy_density, temperature, pressure, qgp_fraction, \
                        mu_b, mu_c, mu_s, vx, vy, vz, pi00, pi01, pi02, pi03, pi11, pi12, \
                        pi13, pi22, pi23, pi33, bulk_pi";
        break;
    }
  }

  return cell;
}

/**
 * @brief Retrieves the FluidCellInfo at a given spatial point and time step.
 *
 * This function fetches the fluid cell information at a specific
 * (x, y, eta) coordinate for a given time step id_tau. If boost invariance
 * is not assumed, it interpolates in the eta direction as well.
 *
 * @param id_tau The tau-step number (time step index).
 * @param x The x-coordinate of the spatial point.
 * @param y The y-coordinate of the spatial point.
 * @param eta The light-cone coordinate.
 * @return The FluidCellInfo at the specified (x, y, eta) location and time
 * step.
 */
FluidCellInfo EvolutionHistory::GetAtTimeStep(int id_tau, Jetscape::real x,
                                              Jetscape::real y,
                                              Jetscape::real eta) const {
  int id_x = GetIdX(x);
  int id_y = GetIdY(y);
  int id_eta = 0;
  if (!boost_invariant)
    id_eta = GetIdEta(eta);

  auto c000 = GetFluidCell(id_tau, id_x, id_y, id_eta);
  auto c001 = GetFluidCell(id_tau, id_x, id_y, id_eta + 1);
  auto c010 = GetFluidCell(id_tau, id_x, id_y + 1, id_eta);
  auto c011 = GetFluidCell(id_tau, id_x, id_y + 1, id_eta + 1);
  auto c100 = GetFluidCell(id_tau, id_x + 1, id_y, id_eta);
  auto c101 = GetFluidCell(id_tau, id_x + 1, id_y, id_eta + 1);
  auto c110 = GetFluidCell(id_tau, id_x + 1, id_y + 1, id_eta);
  auto c111 = GetFluidCell(id_tau, id_x + 1, id_y + 1, id_eta + 1);
  real x0 = XCoord(id_x);
  real x1 = XCoord(id_x + 1);
  real y0 = YCoord(id_y);
  real y1 = YCoord(id_y + 1);
  real eta0 = EtaCoord(id_eta);
  auto eta1 = 0.0;
  if (!boost_invariant)
    eta1 = EtaCoord(id_eta + 1);

  return TrilinearInt(x0, x1, y0, y1, eta0, eta1, c000, c001, c010, c011, c100,
                      c101, c110, c111, x, y, eta);
}

/**
 * @brief Interpolates FluidCellInfo along the time direction.
 *
 * This function performs interpolation to retrieve the FluidCellInfo at a
 * specified space-time point. It interpolates along the time direction (tau)
 * between the two closest time steps. If the requested point is outside the
 * valid range, or the history holds no cells (an event without a medium, e.g.
 * no string from 3dMCGlauber), a default "zero" fluid cell is returned.
 *
 * @param tau The light-cone time coordinate to retrieve the fluid information
 * at.
 * @param x The spatial x-coordinate.
 * @param y The spatial y-coordinate.
 * @param eta The eta coordinate, which is a light-cone coordinate.
 * @return FluidCellInfo The interpolated fluid information at the given
 * space-time point.
 */
FluidCellInfo EvolutionHistory::get(Jetscape::real tau, Jetscape::real x,
                                    Jetscape::real y,
                                    Jetscape::real eta) const {
  // A record store on a 3D grid (MUSIC's slim copy, the FNO routes): the same
  // interpolation on the record's entries, without sixteen FluidCellInfo and
  // the arithmetic on all their members.  The values are GetByCells()'s bit
  // for bit (examples/unittests/evolution_fast_reads.cc).
  // XSCAPE_HISTORY_GET=cells: every lookup through GetByCells() (to compare).
  static const bool by_cells = [] {
    const char *e = std::getenv("XSCAPE_HISTORY_GET");
    return e != nullptr && std::string(e) == "cells";
  }();
  const int n = data_info.size();
  if (!by_cells && n > 0 && data_ids.size() == data_info.size() &&
      !boost_invariant && neta > 1)
    return GetInterpolated(tau, x, y, eta);
  return GetByCells(tau, x, y, eta);
}

FluidCellInfo EvolutionHistory::GetByCells(Jetscape::real tau,
                                           Jetscape::real x, Jetscape::real y,
                                           Jetscape::real eta) const {
  // An empty history keeps the grid of the last event that had one (only the
  // cells are cleared), so the range check alone would let the lookup run
  // into the empty storage.
  if (get_data_size() == 0) {
    FluidCellInfo zero_cell;
    return (zero_cell);
  }
  int status = CheckInRange(tau, x, y, eta);
  if (status == 0) {
    FluidCellInfo zero_cell;
    return (zero_cell);
  }
  int id_tau = GetIdTau(tau);
  auto tau0 = TauCoord(id_tau);
  auto tau1 = TauCoord(id_tau + 1);
  auto bulk0 = GetAtTimeStep(id_tau, x, y, eta);
  auto bulk1 = GetAtTimeStep(id_tau + 1, x, y, eta);
  auto cell = LinearInt(tau0, tau1, bulk0, bulk1, tau);
  ApplyMilneVelocity(tau, x, y, eta, cell);
  return cell;
}

/**
 * @brief The flow velocity interpolated in Milne components (milne_velocity).
 *
 * The stored vx, vy, vz are Cartesian lab velocities. Between two eta_s grid
 * points vz ~ tanh(eta_s) is curved, so the linear interpolation of get()
 * undershoots it and pulls the longitudinal flow toward mid-rapidity, by
 * about deta^2 tanh(eta_s) / 4 in rapidity. Here each of the 16 corners gives
 * u^mu = gamma (cosh eta_c - vz sinh eta_c, vx, vy, vz cosh eta_c - sinh
 * eta_c) in Milne components at its own eta_c; u^mu is interpolated with the
 * weights of get() and turned back into lab velocities at the requested eta.
 * A convex sum of future timelike vectors is timelike, so |v| < 1.
 */
void EvolutionHistory::ApplyMilneVelocity(Jetscape::real tau, Jetscape::real x,
                                          Jetscape::real y, Jetscape::real eta,
                                          FluidCellInfo &cell) const {
  if (!milne_velocity || tau_eta_is_tz || boost_invariant || neta <= 1)
    return;
  if (get_data_size() == 0 || CheckInRange(tau, x, y, eta) == 0)
    return;
  const int n = data_info.size();
  const bool records = n > 0 && data_ids.size() == data_info.size();
  int ivx = -1, ivy = -1, ivz = -1;   // the last of each, as CellFromRecord
  if (records) {
    for (int i = 0; i < n; i++) {
      if (data_ids[i] == ENTRY_VX) ivx = i;
      if (data_ids[i] == ENTRY_VY) ivy = i;
      if (data_ids[i] == ENTRY_VZ) ivz = i;
    }
    if (ivx < 0 || ivy < 0 || ivz < 0)
      return;
  }
  const int id_tau = GetIdTau(tau);
  const int id_x = GetIdX(x), id_y = GetIdY(y), id_eta = GetIdEta(eta);
  const double t = (x - XCoord(id_x)) / (XCoord(id_x + 1) - XCoord(id_x));
  const double u = (y - YCoord(id_y)) / (YCoord(id_y + 1) - YCoord(id_y));
  const double v =
      (eta - EtaCoord(id_eta)) / (EtaCoord(id_eta + 1) - EtaCoord(id_eta));
  const double a = (tau - TauCoord(id_tau)) /
                   (TauCoord(id_tau + 1) - TauCoord(id_tau));
  if (!(std::isfinite(t) && std::isfinite(u) && std::isfinite(v) &&
        std::isfinite(a)))
    return;
  // cosh and sinh of the two eta_s the sixteen corners have (as CellIndex
  // clamps them): once each instead of once per corner, the same values
  double ch_c[2], sh_c[2];
  for (int de = 0; de < 2; de++) {
    const int ie = std::min(neta - 1, std::max(0, id_eta + de));
    const double eta_c = EtaCoord(ie);
    ch_c[de] = std::cosh(eta_c);
    sh_c[de] = std::sinh(eta_c);
  }
  double U[4] = {0., 0., 0., 0.};
  for (int k = 0; k < 2; k++) {
    const double wk = k ? a : 1. - a;
    for (int c = 0; c < 8; c++) {
      const int dx = (c >> 2) & 1, dy = (c >> 1) & 1, de = c & 1;
      const double w = wk * (dx ? t : 1. - t) * (dy ? u : 1. - u) *
                       (de ? v : 1. - v);
      double vx, vy, vz;
      if (records) {
        const std::size_t first =
            static_cast<std::size_t>(
                CellIndex(id_tau + k, id_x + dx, id_y + dy, id_eta + de)) * n;
        if (first + n > data_vector.size())
          return;
        vx = data_vector[first + ivx];
        vy = data_vector[first + ivy];
        vz = data_vector[first + ivz];
      } else {
        const auto corner =
            GetFluidCell(id_tau + k, id_x + dx, id_y + dy, id_eta + de);
        vx = corner.vx;
        vy = corner.vy;
        vz = corner.vz;
      }
      const double v2 = vx * vx + vy * vy + vz * vz;
      if (!std::isfinite(v2) || v2 >= 1.)
        return;
      const double gamma = 1. / std::sqrt(1. - v2);
      const double ch = ch_c[de], sh = sh_c[de];
      U[0] += w * gamma * (ch - vz * sh);
      U[1] += w * gamma * vx;
      U[2] += w * gamma * vy;
      U[3] += w * gamma * (vz * ch - sh);
    }
  }
  const double ch = std::cosh(eta), sh = std::sinh(eta);
  const double ut = U[0] * ch + U[3] * sh;
  const double uz = U[0] * sh + U[3] * ch;
  if (!(ut > 0.))
    return;
  cell.vx = U[1] / ut;
  cell.vy = U[2] / ut;
  cell.vz = uz / ut;
}

Jetscape::real EvolutionHistory::GetCellTemperature(int id_tau, int id_x,
                                                    int id_y,
                                                    int id_eta) const {
  const int entries_per_record = data_info.size();
  if (entries_per_record == 0 || data_ids.size() != data_info.size())
    return GetFluidCell(id_tau, id_x, id_y, id_eta).temperature;
  // the last temperature entry, as GetFluidCell's switch keeps the last one
  int offset = -1;
  for (int i = 0; i < entries_per_record; i++)
    if (data_ids[i] == ENTRY_TEMPERATURE)
      offset = i;
  if (offset < 0)
    return 0.;
  const int id_eta_corrected = (neta == 0 || neta == 1) ? 0 : id_eta;
  const std::size_t first =
      static_cast<std::size_t>(CellIndex(id_tau, id_x, id_y, id_eta_corrected)) *
      entries_per_record;
  return data_vector.at(first + offset);
}

// The products and sums below are separate statements on purpose: as in
// TrilinearInt and LinearInt, where each product is a FluidCellInfo operator
// call, no multiply-add may be fused, so that the values stay those of get().
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
FluidCellInfo EvolutionHistory::GetInterpolated(Jetscape::real tau,
                                                Jetscape::real x,
                                                Jetscape::real y,
                                                Jetscape::real eta) const {
  constexpr int kMaxEntries = 32;
  const int n = data_info.size();
  if (n == 0 || n > kMaxEntries || data_ids.size() != data_info.size() ||
      boost_invariant || neta <= 1)
    return GetByCells(tau, x, y, eta);
  if (get_data_size() == 0 || CheckInRange(tau, x, y, eta) == 0)
    return FluidCellInfo();

  const int id_tau = GetIdTau(tau);
  const int id_x = GetIdX(x), id_y = GetIdY(y), id_eta = GetIdEta(eta);
  const real tau0 = TauCoord(id_tau), tau1 = TauCoord(id_tau + 1);
  const real x0 = XCoord(id_x), x1 = XCoord(id_x + 1);
  const real y0 = YCoord(id_y), y1 = YCoord(id_y + 1);
  const real eta0 = EtaCoord(id_eta), eta1 = EtaCoord(id_eta + 1);
  // TrilinearInt's weights, in its order of operations
  const real t = (x - x0) / (x1 - x0);
  const real u = (y - y0) / (y1 - y0);
  const real v = (eta - eta0) / (eta1 - eta0);
  if (!(std::isfinite(u) && std::isfinite(t) && std::isfinite(v)))
    return GetByCells(tau, x, y, eta);
  const real w[8] = {(1 - t) * (1 - u) * (1 - v), (1 - t) * (1 - u) * v,
                     (1 - t) * u * (1 - v),       (1 - t) * u * v,
                     t * (1 - u) * (1 - v),       t * (1 - u) * v,
                     t * u * (1 - v),             t * u * v};

  float at[2][kMaxEntries];
  for (int k = 0; k < 2; k++) {
    const int it = id_tau + k;
    // the corners in TrilinearInt's order: f000, f001, f010, ..., f111
    // (x, y, eta offsets as GetAtTimeStep passes them)
    const float *rec[8];
    for (int c = 0; c < 8; c++) {
      const std::size_t first =
          static_cast<std::size_t>(CellIndex(it, id_x + ((c >> 2) & 1),
                                             id_y + ((c >> 1) & 1),
                                             id_eta + (c & 1))) * n;
      if (first + n > data_vector.size())
        return GetByCells(tau, x, y, eta);
      rec[c] = data_vector.data() + first;
    }
    for (int i = 0; i < n; i++) {
      float acc = rec[0][i];
      acc *= w[0];
      for (int c = 1; c < 8; c++) {
        float term = rec[c][i];
        term *= w[c];
        acc = acc + term;
      }
      at[k][i] = acc;
    }
  }
  // LinearInt(tau0, tau1, bulk0, bulk1, tau):
  // ((tau - tau0) * bulk1 + (tau1 - tau) * bulk0) / (tau1 - tau0)
  const real a1 = tau - tau0;
  const real a0 = tau1 - tau;
  const real den = tau1 - tau0;
  // FluidCellInfo's operator/: a *= 1.0 / b, through operator*=(real), so the
  // factor is rounded to real before it multiplies
  const real inv = 1.0 / den;
  float out[kMaxEntries];
  for (int i = 0; i < n; i++) {
    float p1 = at[1][i];
    p1 *= a1;
    float p0 = at[0][i];
    p0 *= a0;
    float r = p1 + p0;
    r *= inv;
    out[i] = r;
  }
  auto cell = CellFromRecord(out);
  ApplyMilneVelocity(tau, x, y, eta, cell);
  return cell;
}
#if defined(__clang__)
#pragma clang fp contract(on)
#endif

/**
 * @brief Computes the fluid cell information at a given spacetime point.
 *
 * This function calculates the fluid cell information for a given time, spatial
 * coordinates (x, y), and the longitudinal position (z) in spacetime. It first
 * checks if the point lies within the light cone (i.e., if t^2 > z^2) and, if
 * valid, computes the proper time (tau) and the rapidity (eta) based on the
 * provided coordinates. If the point is outside the light cone, a warning is
 * logged.
 *
 * @param t The time coordinate of the spacetime point.
 * @param x The spatial x-coordinate of the point.
 * @param y The spatial y-coordinate of the point.
 * @param z The longitudinal spatial coordinate of the point.
 *
 * @return A FluidCellInfo object containing the computed fluid cell data for
 * the given spacetime point.
 *
 * @note The function assumes the spacetime coordinates are consistent with the
 * relativistic framework and that the point is within the light cone for valid
 * results.
 */
FluidCellInfo EvolutionHistory::get_tz(Jetscape::real t, Jetscape::real x,
                                       Jetscape::real y,
                                       Jetscape::real z) const {
  Jetscape::real tau = 0.0;
  Jetscape::real eta = 0.0;
  if (t * t > z * z) {
    tau = sqrt(t * t - z * z);
    eta = 0.5 * log((t + z) / (t - z));
  } else {
    VERBOSE(4) << "the quest point is outside the light cone! "
               << "t = " << t << ", z = " << z;
  }
  auto cell = get(tau, x, y, eta);
  if (boost_invariant) {
    cell.vz = z / t;
    Jetscape::real gammaL = 1.0 / sqrt(1.0 - cell.vz * cell.vz);
    cell.vx /= gammaL;
    cell.vy /= gammaL;
  }
  return (cell);
}

}  // end namespace Jetscape
