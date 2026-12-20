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
// This is a general basic class for a hyper-surface finder

#include "SurfaceFinder.h"

#include <Cornelius/Cornelius.h>
#ifdef JETSCAPE_SURFACE_GPU
#include <chrono>
#include <cstdio>
#include <memory>
#include <mutex>
#include "gpu/IsosurfaceGPU.h"
#endif
using JetscapeCornelius::Cornelius;
#include <cmath>

#include "FluidEvolutionHistory.h"
#include "JetScapeLogger.h"
#include "RealType.h"

namespace Jetscape {

namespace {
// Number of lattice cells of size d that fit in length L. Jetscape::real is
// float, so e.g. 4 / 0.2f = 19.99999; a plain truncation would drop the last
// cell in every direction.
int n_lattice_cells(double L, double d) {
  return static_cast<int>(std::floor(L / d + 1e-4));
}
}  // namespace

/**
 * @brief Prepares a `SurfaceCellInfo` object with the given parameters.
 *
 * This function constructs a `SurfaceCellInfo` object by populating its fields
 * with the provided space-time coordinates, normal vector components, and
 * fluid cell properties. The resulting `SurfaceCellInfo` encapsulates all
 * necessary information about a surface element for further processing or
 * output.
 *
 * @param tau Proper time coordinate of the surface cell.
 * @param x X coordinate of the surface cell.
 * @param y Y coordinate of the surface cell.
 * @param eta Pseudorapidity coordinate of the surface cell.
 * @param da0 Normal vector component in the tau direction.
 * @param da1 Normal vector component in the x direction.
 * @param da2 Normal vector component in the y direction.
 * @param da3 Normal vector component in the eta direction.
 * @param fluid_cell The `FluidCellInfo` object containing fluid properties at
 * the surface cell location.
 * @return A fully populated `SurfaceCellInfo` object representing the surface
 * element.
 */
SurfaceFinder::SurfaceFinder(const Jetscape::real T_in,
                             const EvolutionHistory &bulk_data)
    : bulk_info(bulk_data) {
  T_cut = T_in;
  JSINFO << "Find a surface with temperature T = " << T_cut;
  boost_invariant = bulk_info.is_boost_invariant();
  if (boost_invariant) {
    JSINFO << "Hydro medium is boost invariant.";
  } else {
    JSINFO << "Hydro medium is not boost invariant.";
  }
  JSINFO << "Number of fluid cells = " << bulk_info.get_data_size();
}

/**
 * @brief Destructor for the `SurfaceFinder` class.
 *
 * This destructor clears the `surface_cell_list` to free up memory resources.
 * It ensures that all dynamically allocated memory for surface cells is
 * released when a `SurfaceFinder` object goes out of scope or is explicitly
 * deleted.
 */
SurfaceFinder::~SurfaceFinder() { surface_cell_list.clear(); }

/**
 * @brief Finds and constructs the full hypersurface in a 3D space-time grid.
 *
 * This function iterates through a predefined space-time grid to identify
 * the freeze-out hypersurface using the Cornelius algorithm. It initializes
 * a 3D grid, iterates over time and spatial coordinates, checks for
 * intersections, and extracts surface elements to store them in
 * `surface_cell_list`.
 */
void SurfaceFinder::Find_full_hypersurface() {
  char *surf_path = std::getenv("SURF_PATH");
  std::string surf_path_str;
  std::string filename;
  if (surf_path != NULL) {
    JSINFO << "SURF_PATH is set to " << surf_path;
    surf_path_str = std::string(surf_path);
    filename = surf_path_str + "/hypersurface.dat";
  } else {
    JSINFO << "SURF_PATH is not set.";
    filename = "hypersurface.dat";
  }

  if (boost_invariant) {
    JSINFO << "Finding a 2+1D hyper-surface at T = " << T_cut << " GeV ...";
    Find_full_hypersurface_3D();
  } else {
    JSINFO << "Finding a 3+1D hyper-surface at T = " << T_cut << " GeV ...";
    Find_full_hypersurface_4D();
  }
}

/**
 * @brief Checks if the temperature values in the cube intersect the cutoff
 * temperature.
 *
 * @param tau Central value of tau.
 * @param x Central value of x.
 * @param y Central value of y.
 * @param dt Time step size.
 * @param dx X step size.
 * @param dy Y step size.
 * @param cube 3D array to store temperature values of the grid cell.
 * @return True if the temperature values intersect the cutoff temperature,
 * false otherwise.
 */
bool SurfaceFinder::check_intersect_3D(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real dt,
    Jetscape::real dx, Jetscape::real dy,
    std::array<std::array<std::array<double, 2>, 2>, 2> &cube) {
  bool intersect = true;

  auto tau_low = tau - dt / 2.;
  auto tau_high = tau + dt / 2.;
  auto x_left = x - dx / 2.;
  auto x_right = x + dx / 2.;
  auto y_left = y - dy / 2.;
  auto y_right = y + dy / 2.;

  auto fluid_cell = bulk_info.get(tau_low, x_left, y_left, 0.0);
  cube[0][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_right, 0.0);
  cube[0][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_left, 0.0);
  cube[0][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_right, 0.0);
  cube[0][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_left, 0.0);
  cube[1][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_right, 0.0);
  cube[1][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_left, 0.0);
  cube[1][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_right, 0.0);
  cube[1][1][1] = fluid_cell.temperature;

  if ((T_cut - cube[0][0][0]) * (cube[1][1][1] - T_cut) < 0.0)
    if ((T_cut - cube[0][1][0]) * (cube[1][0][1] - T_cut) < 0.0)
      if ((T_cut - cube[0][1][1]) * (cube[1][0][0] - T_cut) < 0.0)
        if ((T_cut - cube[0][0][1]) * (cube[1][1][0] - T_cut) < 0.0)
          intersect = false;

  return (intersect);
}

/**
 * @brief Finds and constructs the full hypersurface in a 3D space-time grid.
 *
 * This function iterates through a predefined space-time grid to identify
 * the freeze-out hypersurface using the Cornelius algorithm. It initializes
 * a 3D grid, iterates over time and spatial coordinates, checks for
 * intersections, and extracts surface elements to store them in
 * `surface_cell_list`.
 *
 * @note This function dynamically allocates memory for a 3D cube and ensures
 * proper cleanup.
 */
void SurfaceFinder::Find_full_hypersurface_3D() {
  auto grid_tau0 = bulk_info.Tau0();
  auto grid_tauf = bulk_info.TauMax();
  auto grid_x0 = bulk_info.XMin();
  auto grid_y0 = bulk_info.YMin();

  Jetscape::real grid_dt = grid_dt_;
  Jetscape::real grid_dx = grid_dx_;
  Jetscape::real grid_dy = grid_dx_;

  const int dim = 3;
  std::array<double, 4> lattice_spacing{{grid_dt, grid_dx, grid_dy, 1.0}};

  const int ntime = n_lattice_cells(grid_tauf - grid_tau0, grid_dt);
  const int nx = n_lattice_cells(std::abs(2. * grid_x0), grid_dx);
  const int ny = n_lattice_cells(std::abs(2. * grid_y0), grid_dy);

  int surface_cell_list_sz = ntime * nx * ny;
  std::vector<std::vector<SurfaceCellInfo>> surface_cell_list_local;
  surface_cell_list_local.resize(surface_cell_list_sz);

#pragma omp parallel
  {
    std::array<std::array<std::array<double, 2>, 2>, 2>
        cube{};  // zero-initialized 2x2x2 cube

    std::unique_ptr<Cornelius> cornelius_ptr(new Cornelius());
    cornelius_ptr->init_cornelius(dim, T_cut, lattice_spacing);

#pragma omp for collapse(3)
    for (int itime = 0; itime < ntime; itime++) {
      for (int i = 0; i < nx; i++) {
        for (int j = 0; j < ny; j++) {
          // loop over time evolution
          auto tau_local = grid_tau0 + (itime + 0.5) * grid_dt;

          // loops over the transverse plane
          auto x_local = grid_x0 + (i + 0.5) * grid_dx;

          auto y_local = grid_y0 + (j + 0.5) * grid_dy;
          bool intersect = check_intersect_3D(tau_local, x_local, y_local,
                                              grid_dt, grid_dx, grid_dy, cube);
          if (intersect) {
            cornelius_ptr->find_surface_3d(cube);
            for (int isurf = 0; isurf < cornelius_ptr->get_number_elements();
                 isurf++) {
              auto tau_center = (cornelius_ptr->get_centroid_element(isurf, 0) +
                                 tau_local - grid_dt / 2.);
              auto x_center = (cornelius_ptr->get_centroid_element(isurf, 1) +
                               x_local - grid_dx / 2.);
              auto y_center = (cornelius_ptr->get_centroid_element(isurf, 2) +
                               y_local - grid_dy / 2.);

              auto da_tau = cornelius_ptr->get_normal_element(isurf, 0);
              auto da_x = cornelius_ptr->get_normal_element(isurf, 1);
              auto da_y = cornelius_ptr->get_normal_element(isurf, 2);

              auto fluid_cell =
                  bulk_info.get(tau_center, x_center, y_center, 0.0);
              auto surface_cell =
                  PrepareASurfaceCell(tau_center, x_center, y_center, 0.0,
                                      da_tau, da_x, da_y, 0.0, fluid_cell);
              surface_cell_list_local[itime * nx * ny + i * ny + j].push_back(
                  surface_cell);
            }
          }
        }
      }
    }  // end of omp for loop
  }    // end of omp parallel region

  // reduction of local 2D vector to 1D class member vector
  for (int i = 0; i < surface_cell_list_sz; i++) {
    for (int j = 0; j < surface_cell_list_local[i].size(); j++) {
      surface_cell_list.push_back(surface_cell_list_local[i][j]);
    }
  }
}

/**
 * @brief Checks for an intersection between the hypersurface and a 4D
 * space-time grid cell.
 *
 * This function determines whether the freeze-out hypersurface intersects
 * a given space-time grid cell by evaluating the temperature values at its
 * corners. If an intersection is detected, it updates the provided `cube` with
 * temperature values.
 *
 * @param tau   Proper time coordinate at the center of the cell.
 * @param x     X coordinate at the center of the cell.
 * @param y     Y coordinate at the center of the cell.
 * @param eta   Pseudorapidity coordinate at the center of the cell.
 * @param dt    Proper time step size.
 * @param dx    X step size.
 * @param dy    Y step size.
 * @param deta  Eta step size.
 * @param cube  4D array to store temperature values at grid points.
 * @return True if an intersection occurs, false otherwise.
 */
bool SurfaceFinder::check_intersect_4D(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real eta,
    Jetscape::real dt, Jetscape::real dx, Jetscape::real dy,
    Jetscape::real deta,
    std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2> &cube) {
  bool intersect = true;

  auto tau_low = tau - dt / 2.;
  auto tau_high = tau + dt / 2.;
  auto x_left = x - dx / 2.;
  auto x_right = x + dx / 2.;
  auto y_left = y - dy / 2.;
  auto y_right = y + dy / 2.;
  auto eta_left = eta - deta / 2.;
  auto eta_right = eta + deta / 2.;

  auto fluid_cell = bulk_info.get(tau_low, x_left, y_left, eta_left);
  cube[0][0][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_left, eta_right);
  cube[0][0][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_right, eta_left);
  cube[0][0][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_left, y_right, eta_right);
  cube[0][0][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_left, eta_left);
  cube[0][1][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_left, eta_right);
  cube[0][1][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_right, eta_left);
  cube[0][1][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_low, x_right, y_right, eta_right);
  cube[0][1][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_left, eta_left);
  cube[1][0][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_left, eta_right);
  cube[1][0][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_right, eta_left);
  cube[1][0][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_left, y_right, eta_right);
  cube[1][0][1][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_left, eta_left);
  cube[1][1][0][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_left, eta_right);
  cube[1][1][0][1] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_right, eta_left);
  cube[1][1][1][0] = fluid_cell.temperature;
  fluid_cell = bulk_info.get(tau_high, x_right, y_right, eta_right);
  cube[1][1][1][1] = fluid_cell.temperature;

  intersect = cube_intersects_4D(cube);
  return (intersect);
}

bool SurfaceFinder::cube_intersects_4D(
    const std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2>
        &cube) const {
  // MUSIC's test, unchanged: no surface if each of the 8 diagonals has both
  // ends on the same side of T_cut
  if ((T_cut - cube[0][0][0][0]) * (cube[1][1][1][1] - T_cut) < 0.0)
    if ((T_cut - cube[0][0][1][1]) * (cube[1][1][0][0] - T_cut) < 0.0)
      if ((T_cut - cube[0][1][0][1]) * (cube[1][0][1][0] - T_cut) < 0.0)
        if ((T_cut - cube[0][1][1][0]) * (cube[1][0][0][1] - T_cut) < 0.0)
          if ((T_cut - cube[0][0][0][1]) * (cube[1][1][1][0] - T_cut) < 0.0)
            if ((T_cut - cube[0][0][1][0]) * (cube[1][1][0][1] - T_cut) < 0.0)
              if ((T_cut - cube[0][1][0][0]) * (cube[1][0][1][1] - T_cut) < 0.0)
                if ((T_cut - cube[0][1][1][1]) * (cube[1][0][0][0] - T_cut) <
                    0.0)
                  return false;
  return true;
}

/**
 * @brief Finds the full hypersurface in 4D space-time by identifying isothermal
 * surfaces.
 *
 * This function iterates over a 4D grid in space-time (τ, x, y, η) and extracts
 * hypersurface elements where the temperature crosses the critical value
 * (`T_cut`). It employs the Cornelius isosurface finder to locate and store
 * surface elements.
 *
 * @details
 * - Initializes the grid and retrieves limits from `bulk_info`.
 * - Allocates a 4D array (`cube`) to store temperature values at neighboring
 * grid points.
 * - Loops over time (`τ`), space-time rapidity (`η`), and transverse plane (`x,
 * y`).
 * - Calls `check_intersect_4D()` to determine intersections.
 * - If an intersection is detected, `Cornelius` finds the isothermal
 * hypersurface.
 * - Surface elements are extracted, including centroids and normal vectors.
 * - Fluid properties are retrieved and stored as `SurfaceCell` elements.
 * - Cleans up dynamically allocated memory at the end.
 *
 * @note This function is computationally expensive due to its iteration over a
 * 4D space-time grid. Parallelization with OpenMP or Kokkos can improve
 * performance.
 *
 * @see check_intersect_4D(), Cornelius::find_surface_4d(),
 * PrepareASurfaceCell()
 */
void SurfaceFinder::Find_full_hypersurface_4D() {
  auto grid_tau0 = bulk_info.Tau0();
  auto grid_tauf = bulk_info.TauMax();
  auto grid_x0 = bulk_info.XMin();
  auto grid_y0 = bulk_info.YMin();
  auto grid_eta0 = bulk_info.EtaMin();

  Jetscape::real grid_dt = grid_dt_;
  Jetscape::real grid_dx = grid_dx_;
  Jetscape::real grid_dy = grid_dx_;
  Jetscape::real grid_deta = grid_deta_;

  const int dim = 4;
  std::array<double, 4> lattice_spacing{{grid_dt, grid_dx, grid_dy, grid_deta}};

  const int ntime = n_lattice_cells(grid_tauf - grid_tau0, grid_dt);
  const int nx = n_lattice_cells(std::abs(2. * grid_x0), grid_dx);
  const int ny = n_lattice_cells(std::abs(2. * grid_y0), grid_dy);
  const int neta = n_lattice_cells(std::abs(2. * grid_eta0), grid_deta);

  // The temperature at every node of the Cornelius lattice, once.  A cube's 16
  // corners are lattice nodes shared with its neighbours (up to 16 cubes per
  // node), and almost all cubes lie wholly inside or outside the surface, so
  // reading the corners from this cache instead of interpolating the evolution
  // 16 times per cube (220 M EvolutionHistory::get calls on a 64x64x32x112 grid)
  // makes the scan about an order of magnitude cheaper.  A node's coordinate is
  // the one the corner loop used before (cube centre -/+ half a step), so the
  // surface is the same up to float rounding of the interpolation.
  const long nt1 = ntime + 1, nx1 = nx + 1, ny1 = ny + 1, ne1 = neta + 1;
  auto node = [](Jetscape::real x0, Jetscape::real d, int k, int n) {
    return k < n ? (x0 + (k + 0.5) * d) - d / 2. : (x0 + (n - 0.5) * d) + d / 2.;
  };
  std::vector<double> T_node(nt1 * nx1 * ny1 * ne1);
  // When the lattice is the stored grid itself (same steps, the same number of
  // nodes as stored cells: the lattice runs from the first stored cell to the
  // last), every node is a stored cell: read its temperature directly instead of
  // interpolating at it. Interpolating there returns the same value up to float
  // rounding of the coordinates, at ~16 cell reads per node: on a 64x64x32x112
  // grid this table was 83 % of the search (1.85 s of 2.2 s on 20 threads).
  auto same = [](double a, double b) {
    return std::abs(a - b) <= 1e-4 * std::abs(b);
  };
  const bool nodes_are_cells =
      bulk_info.neta > 1 && same(grid_dt, bulk_info.dtau) &&
      same(grid_dx, bulk_info.dx) && same(grid_dy, bulk_info.dy) &&
      same(grid_deta, bulk_info.deta) && same(grid_tau0, bulk_info.tau_min) &&
      same(grid_x0, bulk_info.x_min) && same(grid_y0, bulk_info.y_min) &&
      same(grid_eta0, bulk_info.eta_min) && nt1 == bulk_info.ntau &&
      nx1 == bulk_info.nx && ny1 == bulk_info.ny && ne1 == bulk_info.neta;
  if (nodes_are_cells) {
    JSINFO << "SurfaceFinder: the lattice is the stored grid; node "
              "temperatures read from the stored cells";
  }
#pragma omp parallel for collapse(2) schedule(static)
  for (long it = 0; it < nt1; it++) {
    for (long l = 0; l < ne1; l++) {
      const auto tau_n = node(grid_tau0, grid_dt, it, ntime);
      const auto eta_n = node(grid_eta0, grid_deta, l, neta);
      for (long i = 0; i < nx1; i++) {
        const auto x_n = node(grid_x0, grid_dx, i, nx);
        for (long j = 0; j < ny1; j++) {
          const auto y_n = node(grid_y0, grid_dy, j, ny);
          T_node[((it * ne1 + l) * nx1 + i) * ny1 + j] =
              nodes_are_cells
                  ? bulk_info.GetCellTemperature(it, i, j, l)
                  : bulk_info.GetInterpolated(tau_n, x_n, y_n, eta_n)
                        .temperature;
        }
      }
    }
  }
  auto T_at = [&](long it, long l, long i, long j) {
    return T_node[((it * ne1 + l) * nx1 + i) * ny1 + j];
  };

  if (use_gpu_ && Find_full_hypersurface_4D_gpu(T_node, ntime, neta, nx, ny,
                                                lattice_spacing, nodes_are_cells))
    return;

  int surface_cell_list_sz = ntime * nx * ny * neta;
  std::vector<std::vector<SurfaceCellInfo>> surface_cell_list_local;
  surface_cell_list_local.resize(surface_cell_list_sz);

#pragma omp parallel
  {
    std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2>
        cube{};  // zero-initialized 2x2x2x2 cube

    std::unique_ptr<Cornelius> cornelius_ptr(new Cornelius());
    cornelius_ptr->init_cornelius(dim, T_cut, lattice_spacing);

#pragma omp for collapse(4)

    for (int itime = 0; itime < ntime; itime++) {
      for (int l = 0; l < neta; l++) {
        for (int i = 0; i < nx; i++) {
          for (int j = 0; j < ny; j++) {
            // cube[tau][x][y][eta], as check_intersect_4D fills it
            for (int a = 0; a < 2; a++)
              for (int b = 0; b < 2; b++)
                for (int c = 0; c < 2; c++)
                  for (int d = 0; d < 2; d++)
                    cube[a][b][c][d] = T_at(itime + a, l + d, i + b, j + c);
            if (!cube_intersects_4D(cube))
              continue;

            auto tau_local = grid_tau0 + (itime + 0.5) * grid_dt;

            auto eta_local = grid_eta0 + (l + 0.5) * grid_deta;

            auto x_local = grid_x0 + (i + 0.5) * grid_dx;

            auto y_local = grid_y0 + (j + 0.5) * grid_dy;
            cornelius_ptr->find_surface_4d(cube);
            for (int isurf = 0; isurf < cornelius_ptr->get_number_elements();
                 isurf++) {
              auto tau_center =
                  (cornelius_ptr->get_centroid_element(isurf, 0) + tau_local -
                   grid_dt / 2.);
              auto x_center = (cornelius_ptr->get_centroid_element(isurf, 1) +
                               x_local - grid_dx / 2.);
              auto y_center = (cornelius_ptr->get_centroid_element(isurf, 2) +
                               y_local - grid_dy / 2.);
              auto eta_center =
                  (cornelius_ptr->get_centroid_element(isurf, 3) + eta_local -
                   grid_deta / 2.);

              auto da_tau = (cornelius_ptr->get_normal_element(isurf, 0));
              auto da_x = (cornelius_ptr->get_normal_element(isurf, 1));
              auto da_y = (cornelius_ptr->get_normal_element(isurf, 2));
              auto da_eta = (cornelius_ptr->get_normal_element(isurf, 3));

              auto fluid_cell = bulk_info.GetInterpolated(
                  tau_center, x_center, y_center, eta_center);
              auto surface_cell = PrepareASurfaceCell(
                  tau_center, x_center, y_center, eta_center, da_tau, da_x,
                  da_y, da_eta, fluid_cell);
              surface_cell_list_local[itime * nx * ny * neta + l * nx * ny +
                                      i * ny + j]
                  .push_back(surface_cell);
            }
          }
        }
      }
    }  // end of omp for loop
  }    // end of omp parallel region

  for (int i = 0; i < surface_cell_list_sz; i++) {
    for (int j = 0; j < surface_cell_list_local[i].size(); j++) {
      surface_cell_list.push_back(surface_cell_list_local[i][j]);
    }
  }
}

bool SurfaceFinder::gpu_compiled() {
#ifdef JETSCAPE_SURFACE_GPU
  return true;
#else
  return false;
#endif
}

/**
 * @brief Find_full_hypersurface_4D's search on the GPU (music4gpu
 * IsosurfaceGPU): the cubes the surface may cross, by cube_intersects_4D's test
 * on the same node temperatures (exact), and Cornelius in them in float; then,
 * as on the CPU, the centres, the fields interpolated there and the surface
 * cells, in the CPU's order (cube by cube, tau, eta, x, y). A cube that
 * Cornelius cannot do in float is done on the CPU. Returns false (and the
 * caller searches on the CPU) where it cannot run: no GPU build or device, a
 * lattice that is not the stored grid (its node temperatures would be
 * interpolated values, not floats), a non-finite node temperature, a lattice
 * too large for 32-bit indices.
 */
bool SurfaceFinder::Find_full_hypersurface_4D_gpu(
    const std::vector<double> &T_node, int ntime, int neta, int nx, int ny,
    const std::array<double, 4> &spacing, bool nodes_are_cells) {
#ifndef JETSCAPE_SURFACE_GPU
  static bool said = false;
  if (!said) {
    JSWARN << "SurfaceFinder: a GPU search was asked for, but this build has "
              "none (X-SCAPE with MUSIC and USE_CUDA or USE_METAL): on the CPU";
    said = true;
  }
  return false;
#else
  auto refuse = [](const std::string &why) {
    JSWARN << "SurfaceFinder: the GPU search " << why << "; on the CPU";
    return false;
  };
  if (!nodes_are_cells)
    return refuse("needs the Cornelius lattice to be the stored grid (the "
                  "nodes the stored cells)");
  if (!IsosurfaceGPU::fits(ntime, neta, nx, ny))
    return refuse("cannot index a lattice this large");
  // one searcher per process, its device buffers kept from event to event
  static std::mutex mtx;
  static std::unique_ptr<IsosurfaceGPU> iso;
  std::lock_guard<std::mutex> lock(mtx);
  if (!IsosurfaceGPU::available())
    return refuse("has no GPU or no kernels");
  if (!iso)
    iso.reset(new IsosurfaceGPU());

  using clock = std::chrono::steady_clock;
  auto ms = [](clock::time_point a, clock::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
  };
  const auto t0 = clock::now();
  // the node temperatures are stored floats: as floats they are exact
  std::vector<float> nodes(T_node.size());
  bool finite = true;
#pragma omp parallel for reduction(&& : finite) schedule(static)
  for (long k = 0; k < (long)T_node.size(); ++k) {
    nodes[k] = static_cast<float>(T_node[k]);
    finite = finite && std::isfinite(T_node[k]);
  }
  if (!finite)
    return refuse("needs finite node temperatures");
  const double L[4] = {spacing[0], spacing[1], spacing[2], spacing[3]};
  IsosurfaceGPUResult r;
  const auto t1 = clock::now();
  if (!iso->find(nodes.data(), ntime, neta, nx, ny, T_cut, L, r))
    return refuse("failed");
  const auto t2 = clock::now();

  const long nx1 = nx + 1, ny1 = ny + 1, ne1 = neta + 1;
  auto T_at = [&](long it, long l, long i, long j) {
    return T_node[((it * ne1 + l) * nx1 + i) * ny1 + j];
  };
  const auto grid_tau0 = bulk_info.Tau0();
  const auto grid_x0 = bulk_info.XMin();
  const auto grid_y0 = bulk_info.YMin();
  const auto grid_eta0 = bulk_info.EtaMin();
  const double grid_dt = spacing[0], grid_dx = spacing[1], grid_dy = spacing[2],
               grid_deta = spacing[3];
  const long n = (long)iso->listed();
  std::vector<std::vector<SurfaceCellInfo>> cells(n);
  long on_cpu = 0;
#pragma omp parallel reduction(+ : on_cpu)
  {
    std::unique_ptr<Cornelius> cornelius_ptr;   // for the cubes float cannot do
    std::array<std::array<std::array<std::array<double, 2>, 2>, 2>, 2> cube{};
#pragma omp for schedule(dynamic, 256)
    for (long c = 0; c < n; ++c) {
      const unsigned q = iso->cube(c);
      const int j = q % ny, i = (q / ny) % nx, l = (q / ny / nx) % neta,
                itime = q / ny / nx / neta;
      const auto tau_local = grid_tau0 + (itime + 0.5) * grid_dt;
      const auto eta_local = grid_eta0 + (l + 0.5) * grid_deta;
      const auto x_local = grid_x0 + (i + 0.5) * grid_dx;
      const auto y_local = grid_y0 + (j + 0.5) * grid_dy;
      int count = iso->count(c);
      if (count < 0) {
        if (!cornelius_ptr) {
          cornelius_ptr.reset(new Cornelius());
          cornelius_ptr->init_cornelius(4, T_cut, spacing);
        }
        for (int a = 0; a < 2; a++)
          for (int b = 0; b < 2; b++)
            for (int cc = 0; cc < 2; cc++)
              for (int d = 0; d < 2; d++)
                cube[a][b][cc][d] = T_at(itime + a, l + d, i + b, j + cc);
        cornelius_ptr->find_surface_4d(cube);
        count = cornelius_ptr->get_number_elements();
        on_cpu++;
      }
      cells[c].reserve(count);
      for (int e = 0; e < count; ++e) {
        double cen[4], nor[4];
        if (iso->count(c) < 0) {
          for (int d = 0; d < 4; ++d) {
            cen[d] = cornelius_ptr->get_centroid_element(e, d);
            nor[d] = cornelius_ptr->get_normal_element(e, d);
          }
        } else {
          const float *el = iso->element(c, e);
          for (int d = 0; d < 4; ++d) {
            cen[d] = el[d];
            nor[d] = el[4 + d];
          }
        }
        const auto tau_center = (cen[0] + tau_local - grid_dt / 2.);
        const auto x_center = (cen[1] + x_local - grid_dx / 2.);
        const auto y_center = (cen[2] + y_local - grid_dy / 2.);
        const auto eta_center = (cen[3] + eta_local - grid_deta / 2.);
        auto fluid_cell = bulk_info.GetInterpolated(tau_center, x_center,
                                                    y_center, eta_center);
        cells[c].push_back(PrepareASurfaceCell(tau_center, x_center, y_center,
                                               eta_center, nor[0], nor[1],
                                               nor[2], nor[3], fluid_cell));
      }
    }
  }
  std::size_t total = 0;
  for (const auto &v : cells) total += v.size();
  surface_cell_list.reserve(surface_cell_list.size() + total);
  for (auto &v : cells)
    for (auto &cell : v) surface_cell_list.push_back(cell);
  const auto t3 = clock::now();
  char tm[160];
  std::snprintf(tm, sizeof tm, " (nodes %.0f ms, GPU search %.0f ms, cells %.0f ms)",
                ms(t0, t1), ms(t1, t2), ms(t2, t3));
  JSINFO << "SurfaceFinder: on the GPU: " << r.crossed << " of " << r.cubes
         << " cubes crossed, " << total << " surface cells"
         << (on_cpu ? ", " + std::to_string(on_cpu) + " cubes on the CPU" : "") << tm;
  return true;
#endif
}

/**
 * @brief Prepares a SurfaceCellInfo object containing surface and fluid
 * properties.
 *
 * This function constructs a `SurfaceCellInfo` structure by populating it with
 * spatial coordinates, normal vectors, hydrodynamic properties, and flow
 * velocities from a given `FluidCellInfo` object.
 *
 * @param tau Proper time coordinate of the surface cell.
 * @param x X-coordinate of the surface cell.
 * @param y Y-coordinate of the surface cell.
 * @param eta Space-time rapidity of the surface cell.
 * @param da0 Normal vector component in the τ-direction.
 * @param da1 Normal vector component in the x-direction.
 * @param da2 Normal vector component in the y-direction.
 * @param da3 Normal vector component in the η-direction.
 * @param fluid_cell The hydrodynamic fluid cell containing thermodynamic
 * properties.
 *
 * @return A `SurfaceCellInfo` object populated with spatial, normal vector,
 *         thermodynamic, and flow velocity data.
 *
 *
 * @note The four-velocity transformation ensures compatibility with the
 * space-time rapidity coordinate.
 * @see SurfaceCellInfo, FluidCellInfo
 */
SurfaceCellInfo SurfaceFinder::PrepareASurfaceCell(
    Jetscape::real tau, Jetscape::real x, Jetscape::real y, Jetscape::real eta,
    Jetscape::real da0, Jetscape::real da1, Jetscape::real da2,
    Jetscape::real da3, const FluidCellInfo fluid_cell) {
  SurfaceCellInfo temp_cell;
  temp_cell.tau = tau;
  temp_cell.x = x;
  temp_cell.y = y;
  temp_cell.eta = eta;
  temp_cell.d3sigma_mu[0] = da0;
  temp_cell.d3sigma_mu[1] = da1;
  temp_cell.d3sigma_mu[2] = da2;
  temp_cell.d3sigma_mu[3] = da3;

  temp_cell.energy_density = fluid_cell.energy_density;
  temp_cell.entropy_density = fluid_cell.entropy_density;
  temp_cell.temperature = fluid_cell.temperature;
  temp_cell.pressure = fluid_cell.pressure;
  temp_cell.qgp_fraction = fluid_cell.qgp_fraction;
  // FluidCellInfo carries no net charge densities: set them, or the cell would hand
  // uninitialised memory to iSS (which reads the baryon density in its delta f)
  temp_cell.baryon_density = 0.;
  temp_cell.electric_charge_density = 0.;
  temp_cell.strangeness_density = 0.;
  temp_cell.mu_B = fluid_cell.mu_B;
  temp_cell.mu_Q = fluid_cell.mu_C;
  temp_cell.mu_S = fluid_cell.mu_S;

  // vx, vy, vz are Cartesian lab-frame three-velocities (the FluidCellInfo
  // convention, followed by MUSIC, freestream-milne, HydroFromFile and
  // FastHydro), so u^t = gamma = 1/sqrt(1 - v^2) and u^i = gamma v^i.
  // The clamp keeps an interpolated cell with v^2 >= 1 from giving a NaN.
  double v2 = fluid_cell.vx * fluid_cell.vx + fluid_cell.vy * fluid_cell.vy +
              fluid_cell.vz * fluid_cell.vz;
  const double v2_max = 1. - 1e-10;
  if (v2 > v2_max)
    v2 = v2_max;
  double u0 = 1. / sqrt(1. - v2);
  double uz = u0 * fluid_cell.vz;
  // boost (u^t, u^z) to Milne: umu = (u^tau, u^x, u^y, tau u^eta)
  temp_cell.umu[0] = u0 * cosh(eta) - uz * sinh(eta);
  temp_cell.umu[1] = u0 * fluid_cell.vx;
  temp_cell.umu[2] = u0 * fluid_cell.vy;
  temp_cell.umu[3] = -u0 * sinh(eta) + uz * cosh(eta);

  // pi^{mu nu} is copied unchanged, i.e. it must already be in Milne
  // components (tau, x, y, tau*eta). Harmless for pi = 0; warn once otherwise.
  if (eta != 0. &&
      (fluid_cell.pi[0][3] != 0. || fluid_cell.pi[3][3] != 0. ||
       fluid_cell.pi[0][0] != 0.) &&
      !warned_pi_frame_.exchange(true)) {
    JSWARN << "SurfaceFinder: non-zero pi^{mu nu} at eta != 0 is passed to "
              "the surface unchanged; it must be in Milne components.";
  }

  temp_cell.pi[0] = fluid_cell.pi[0][0];
  temp_cell.pi[1] = fluid_cell.pi[0][1];
  temp_cell.pi[2] = fluid_cell.pi[0][2];
  temp_cell.pi[3] = fluid_cell.pi[0][3];
  temp_cell.pi[4] = fluid_cell.pi[1][1];
  temp_cell.pi[5] = fluid_cell.pi[1][2];
  temp_cell.pi[6] = fluid_cell.pi[1][3];
  temp_cell.pi[7] = fluid_cell.pi[2][2];
  temp_cell.pi[8] = fluid_cell.pi[2][3];
  temp_cell.pi[9] = fluid_cell.pi[3][3];

  temp_cell.bulk_Pi = fluid_cell.bulk_Pi;

  return (temp_cell);
}

/**
 * @brief Writes the surface cell information to a specified file.
 *
 * This function appends the string representation of each `SurfaceCellInfo`
 * object in the provided vector to a file with the given filename. Each
 * surface cell's data is written in a formatted manner for easy readability.
 *
 * @param surface_cells A vector containing `SurfaceCellInfo` objects to be
 * written to the file.
 * @param filename The name of the file where the surface cell information will
 * be appended.
 */
void SurfaceFinder::WriteSurfaceToFile(
    const std::vector<SurfaceCellInfo> &surface_cells, std::string filename) {
  std::ofstream file;
  file.open(filename, std::ios::app);

  for (int i = 0; i < surface_cell_list.size(); i++) {
    file << surface_cell_list[i].sfi_to_string();
  }

  file.close();
}

}  // namespace Jetscape
