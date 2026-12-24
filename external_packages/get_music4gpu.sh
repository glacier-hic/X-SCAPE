#!/usr/bin/env bash

###############################################################################
# Copyright (c) The JETSCAPE Collaboration, 2018
#
# For the list of contributors see AUTHORS.
#
# Report issues at https://github.com/JETSCAPE/JETSCAPE/issues
#
# or via email to bugs.jetscape@gmail.com
#
# Distributed under the GNU General Public License 3.0 (GPLv3 or later).
# See COPYING for details.
##############################################################################

# using a commit from the MUSIC repository that is compatible with the current X-SCAPE version
folderName="music4gpu"
# XSCAPE branch with the jet source slot (add_hydro_source_terms_from_jet, which
# MusicWrapper calls since X-SCAPE PR #138), per-step jet droplet pruning, the
# freeze_out_surface switch, and the GPU-path source fill speed-ups (MUSIC4GPU PR #10:
# skip steps where no source can deposit -- HydroSourceJETSCAPE reports the jet side
# since X-SCAPE PR #144 -- and bin the strings by transverse reach; output bit-identical),
# and StringFind4 failing loudly on a parameter file without EndOfData instead of
# hanging (MUSIC4GPU PR #11), the parallel, deterministic freeze-out surface search
# (MUSIC4GPU PR #12), and the GPU fix for grids freezing in dilute regions: vacuum
# cells at rest, a guard against non-finite W^{mu nu}/Pi with a counter and warning
# (MUSIC_ABORT_ON_NONFINITE=1 stops instead), see MUSIC4GPU docs/VacReset_BUG.md (PR #13),
# the in-memory evolution store releasing its memory when an event is cleaned
# instead of keeping its largest size for the whole run (MUSIC4GPU PR #15),
# and less host CPU per event (MUSIC4GPU PR #18): MUSIC_CUDA_SYNC=block|yield|spin|auto
# selects how the host waits for the GPU (unset keeps CUDA's default), and the string
# source computes per-string constants once per step and skips zero envelopes and,
# without preflow, the transverse-flow terms (output bit-identical),
# and less host work per run (MUSIC4GPU PR #19): no source fills for charges that
# are not evolved, the output_momentum_anisotropy_vs_etas switch, frames packed in
# place into a huge-page store (pinned staging on discrete GPUs), the no-surface
# edge test as a GPU reduction, and store_hydro_info_frames (output bit-identical),
# and MusicCheckpoint (MUSIC4GPU PR #20): a run starts from another run's
# saved state, the jet leg of the two-stage chain from the background's,
# and a cheaper freeze-out search (MUSIC4GPU PR #21): no full grid copies,
# only e from the GPU plus the cells of the cubes the surface crosses
# (surface bit-identical; MUSIC_FREEZEOUT_GATHER=0 copies everything),
# and (MUSIC4GPU PR #22) the reconstruction solvers stopping at float
# resolution (-29 % GPU time per step) and the larger late time step
# late_delta_tau / late_tau_switch (HydroSourceBase::hydro_dtau_changed, which
# HydroSourceJETSCAPE implements); neither is bit-identical; and Cornelius
# without per-element heap allocations, one per thread (bit-identical);
# (MUSIC4GPU PR #23) the Metal shaders take their minimum macOS from
# CMAKE_OSX_DEPLOYMENT_TARGET when it is set (the macOS wheel); unchanged otherwise;
# (MUSIC4GPU PR #24) the jet source of a step is filled only in the cells
# the source reports (HydroSourceBase::get_hydro_energy_source_on_grid, which
# HydroSourceJETSCAPE implements), 12 -> 1.1 ms per fill, bit-identical;
# (MUSIC4GPU PR #25) two optional conservation fixes, both off by default
# (bit-identical): symmetric_flux_fallback (a failed KT half-cell
# reconstruction falls back to the cell on its side of the interface) and
# quest_revert_as_cpu (the GPU shear regulator sets W to 0 for a negative
# pi.pi, as the CPU does);
# (MUSIC4GPU PR #26) active_region_eps > 0: the GPU evolves only the blocks
# near matter (opt-in; 0, the default, evolves the whole grid as before);
# (MUSIC4GPU PR #27) symmetric_flux_fallback and quest_revert_as_cpu on by
# default (X-SCAPE sets both explicitly in jetscape_main.xml as well);
# (a31f166) Metal: a missing or stale music_kernels.metallib stops the run
# (exit 1) instead of running the hydro on the CPU unnoticed; MUSIC_FORCE_CPU=1
# runs on the CPU on purpose. Also docs: Metal validated (README_CUDA Phase 9)
# (MUSIC4GPU PR #28) FreeStreamGPU: free streaming's streaming and stress tensor on
# the GPU (2+1D), for <Preequilibrium><FreestreamMilne><gpu>1; StringSourceGPU: the
# 3dMCGlauber strings' source filled on the GPU, for <Hydro><MUSIC><string_source_gpu>1
# (both opt-in, Metal and CUDA); the Metal buffers of both released (no ARC);
# (MUSIC4GPU #29) FreezeoutGPU: the freeze-out surface
# found on the GPU (Metal and CUDA; Cornelius in float, gpu/cornelius_flat.h;
# the same cubes and cell counts as the CPU, the energy through the surface
# within ~2e-7), the default where the run allows it; <freeze_out_surface_gpu>
# 0 keeps the CPU search, bit for bit; and the CPU search's interpolation field
# by field (bit-identical)
# (MUSIC4GPU #30) the GPU freeze-out surface opt-in: freeze_out_surface_gpu
# defaults to 0 (the CPU search), like string_source_gpu
# (MUSIC4GPU #31) IsosurfaceGPU: X-SCAPE's SurfaceFinder search on the GPU
# (SurfaceFinder::set_gpu)
# (MUSIC4GPU #32) HistoryViscousGPU: X-SCAPE's HistoryViscous (pi, Pi rebuilt
# from a stored history) on the GPU, opt-in (HistoryViscousParams::gpu)
# (MUSIC4GPU #33) the viscous update as one CUDA kernel, the four kernels'
# result bit for bit with nvcc 13; every process tests that and keeps the four
# kernels where the build differs (nvcc 12), MUSIC_VISCOUS_FUSED = 0, 1, check
# (MUSIC4GPU #34) kt_face_flux 1: the KT fluxes once per face (3+1D, opt-in,
# float rounding), for <Hydro><MUSIC><kt_face_flux>
# (MUSIC4GPU #35) Metal ports of both, off unless asked for (no gain on an M3 Max)
# (MUSIC4GPU #36) the active region: a run may start from the checkpoint of a
# run with a larger region (MUSIC_2's own <active_region_eps>, <active_region_halo>)
# (MUSIC4GPU #37) the freeze-out surface vector's storage kept between runs
# (MUSIC4GPU #38) CUDA: the runtime's error cleared after a handled allocation
# failure (no false "kernel launch failed" in the next run)
# (MUSIC4GPU #39) the host side of a job with many runs, bit-identical: the GPU
# grid's buffers kept between runs (CUDA), a substep whose source fill wrote
# nothing run without a source, sinh/cosh of eta_s from a table when stored cells
# are read, MUSIC::release_hydro_info_upto (which MusicWrapper's slim framework
# copy calls), and MUSIC_CUDA_SYNC=poll (opt-in)
commitHash="973ea93c8e0eca181da6c1332880bb1b9223fb33"

# (MUSIC4GPU moved from jhputschke to glacier-hic in 2026-12; same branches and commits)
git clone https://github.com/glacier-hic/MUSIC4GPU.git -b XSCAPE $folderName
cd $folderName
git checkout $commitHash
cd EOS
bash download_hotQCD.sh SMASH_binary
# EOS 9 (UrQMD hadron list), used by e.g. the PyJetscape prod_AuAu_0_10 productions
bash download_hotQCD.sh binary

# Finite muB not supprted on GPU yet!!!
# Download the 4D EoS tables (only needed for EOS 20, only download if necessary, large files)
# bash download_Neos4D.sh UrQMD