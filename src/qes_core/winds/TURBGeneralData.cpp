#include "FixedSpan.h"
#include "dtcc/api/covariance_model.h"
#include "../dtcc/api/turbulence_reference.h"
/****************************************************************************
 * Copyright (c) 2025 University of Utah
 * Copyright (c) 2025 University of Minnesota Duluth
 *
 * Copyright (c) 2025 Behnam Bozorgmehr
 * Copyright (c) 2025 Jeremy A. Gibbs
 * Copyright (c) 2025 Fabien Margairaz
 * Copyright (c) 2025 Eric R. Pardyjak
 * Copyright (c) 2025 Zachary Patterson
 * Copyright (c) 2025 Rob Stoll
 * Copyright (c) 2025 Lucas Ulmer
 * Copyright (c) 2025 Pete Willemsen
 *
 * This file is part of QES-Winds
 *
 * GPL-3.0 License
 *
 * QES-Winds is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 *
 * QES-Winds is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with QES-Winds. If not, see <https://www.gnu.org/licenses/>.
 ****************************************************************************/

/**
 * @file TURBGeneralData.cpp
 * @brief :document this:
 */


#include "util/QESLog.h"
#include "TURBGeneralData.h"
#include "util/QESException.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

namespace {
// Horizontal derivatives of the cell-centred velocity over the fixed 8 m span along one
// grid axis (FixedSpan.h). Returns 1 for the centred span, 2 for the one-sided span
// (only when one_sided is set and the centred span is blocked), 0 for neither.
struct SpanStencil {
  const float *u, *v, *w;
  const int *cell_flags;
  int nx, ny, cx, face_plane;
  float dx, dy;

  int gradient(int axis, int cellID, int i, int j, int f, bool one_sided, std::array<float, 3> &g) const
  {
    const bool along_x = axis == 0;
    const int lo = along_x ? i - 1 : j - 1;
    const int hi = along_x ? nx - 3 - i : ny - 3 - j;
    const int cell_stride = along_x ? 1 : cx;
    const int face_stride = along_x ? 1 : nx;
    auto valid = [&](int offset) {
      const int fl = cell_flags[cellID + offset * cell_stride];
      return fl != 0 && fl != 2;
    };
    auto velocity = [&](int offset) {
      const int fo = f + offset * face_stride;
      return std::array<double, 3>{
        .5 * (u[fo] + u[fo + 1]),
        .5 * (v[fo] + v[fo + nx]),
        .5 * (w[fo] + w[fo + face_plane])};
    };
    const double spacing = along_x ? dx : dy;
    if (fixed_span::derivative(spacing, std::min(lo, hi), valid, velocity, g)) return 1;
    if (one_sided && fixed_span::one_sided(spacing, lo, hi, valid, velocity, g)) return 2;
    return 0;
  }
};
}

TURBGeneralData::TURBGeneralData(const TurbulenceConfig &config, WINDSGeneralData *WGD,
                                 bool allocate_legacy_outputs)
  : icellfluid_storage_(std::make_shared<std::vector<int>>()),
    iturbflag_storage_(std::make_shared<std::vector<int>>()),
    Lm_storage_(std::make_shared<std::vector<float>>()),
    domain(WGD->domain),
    icellfluid(*icellfluid_storage_),
    iturbflag(*iturbflag_storage_),
    Lm(*Lm_storage_)
{

  auto StartTime = std::chrono::high_resolution_clock::now();
  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-TURB]\t Initialization of turbulence model...\n";
  m_WGD = WGD;

  const int method = config.methodLocalMixing;
  if (method != 0 && method != 1) {
    std::ostringstream message;
    message << "Unsupported turbulence mixing-length method: " << method;
    throw qes::InputError(message.str());
  }
  // Flat ground: no terrain raises the 15 m rotation reference.
  const float terrain_top = 0.0f;
  if (domain.z_face.back() < 15.0f + terrain_top) {
    std::ostringstream message;
    message << "Turbulence domain top must reach at least " << 15.0f + terrain_top
            << " m for the 15 m rotation reference";
    throw qes::InputError(message.str());
  }

  allocateMemory(allocate_legacy_outputs);

  // local copies of trubulence parameters
  turbUpperBound = config.turbUpperBound;

  if (config.verticalStretching > 0) {
    flagUniformZGrid = false;
  }

  fixedHorizontalSpan = config.fixedHorizontalSpan;
  mixingLengthBound = config.mixingLengthBound;
  ambientHeights = config.inflowTkeHeights;
  ambientTke = config.inflowTkeValues;

  /*
     vector containing cell id of fluid cell
     do not include 1 cell shell around the domain
     => i=1...nx-2 j=1...ny-2
     do not include 1 cell layer at the top of the domain
     => k=1...nz-2
  */
  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cz = domain.nz() - 1;
  activeColumn.assign(static_cast<std::size_t>(cx) * cy, 0);
  auto &fluid_vec = *icellfluid_storage_;
  if (cx > 2 && cy > 2 && cz > 2) {
    fluid_vec.reserve(static_cast<std::size_t>(cx - 2) * (cy - 2) * (cz - 2));
  }
  const int *cell_flags = m_WGD->icellflag.data();
  int *turb_flags = iturbflag_storage_->data();
  const int cell_plane = cx * cy;
  for (int k = 1; k < domain.nz() - 2; k++) {
    const int k_off = k * cell_plane;
    for (int j = 1; j < domain.ny() - 2; j++) {
      const int row_2d = j * cx;
      const int row_3d = row_2d + k_off;
      for (int i = 1; i < domain.nx() - 2; i++) {
        const int id = i + row_3d;
        const int f = cell_flags[id];
        if (f != 0 && f != 2) {
          fluid_vec.push_back(id);
          turb_flags[id] = 1;
          activeColumn[static_cast<std::size_t>(row_2d + i)] = 1;
        }
      }
    }
  }


  // definition of the solid wall for loglaw
  qes::log::info() << "[QES-TURB]\t Defining Solid Walls...\n";
  wallVec = std::make_shared<std::vector<std::unique_ptr<TURBWall>>>();
  wallVec->push_back(std::make_unique<TURBWallBuilding>(m_WGD, this));
  wallVec->push_back(std::make_unique<TURBWallTerrain>(m_WGD, this));

  // mixing length

  qes::log::info() << "[QES-TURB]\t Defining Local Mixing Length...\n";
  auto mlStartTime = std::chrono::high_resolution_clock::now();
  if (config.methodLocalMixing == 0) {
    qes::log::info() << "[QES-TURB]\t Default Local Mixing Length...\n";
    localMixing = std::make_unique<LocalMixingDefault>();
  } else if (config.methodLocalMixing == 1) {
    qes::log::info() << "[QES-TURB]\t Computing Local Mixing Length using serial code...\n";
    localMixing = std::make_unique<LocalMixingSerial>();
  }

  localMixing->defineMixingLength(config, m_WGD);

  const std::size_t n_fluid = icellfluid.size();
  const int *fluid_ids = icellfluid.data();
  const double *raw_ml = m_WGD->mixingLengths.data();
  float *lm_data = Lm_storage_->data();
  const float kappa = vonKar;
  const float lm_bound = mixingLengthBound;
#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_fluid; ++idx) {
    const int cellId = fluid_ids[idx];
    float val = kappa * raw_ml[cellId];
    // Blackadar (1962): the mixing length saturates at lambda away from walls instead of growing as kappa d.
    if (lm_bound > 0.0f) val = val / (1.0f + val / lm_bound);
    lm_data[cellId] = val;
  }

  auto mlEndTime = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> mlElapsed = mlEndTime - mlStartTime;
  qes::log::info() << "[QES-TURB]\t Local Mixing Defined: elapsed time: " << mlElapsed.count() << " s\n";

  // Caluclating Turbulence quantities (u*,z0,d0) based on morphology of domain.
  zRef = 0.0;
  uRef = 0.0;
  uStar = 0.0;

  qes::log::info() << "[QES-TURB]\t Calculating Morphometric parametrization of trubulence..." << std::endl;

  // dtcc-qes: shared float32 morphometric arithmetic; coordinate/scalar only.
  std::vector<float> heights;
  heights.reserve(m_WGD->allBuildingsV.size());
  for (const auto *building : m_WGD->allBuildingsV) heights.push_back(building->H);
  const auto reference = dtcc_qes::turbulence_reference(std::move(heights), config.site_z0);
  z0d = reference.roughness_length;
  d0d = reference.displacement_height;
  zRef = reference.reference_height;

  qes::log::info() << "[QES-TURB]\t Computing friction velocity..." << std::endl;
  frictionVelocity();

  auto EndTime = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> Elapsed = EndTime - StartTime;

  qes::log::info() << "[QES-TURB]\t Initialization of turbulence model completed.\n";
  qes::log::info() << "\t\t elapsed time: " << Elapsed.count() << " s" << endl;
}

TURBGeneralData::TURBGeneralData(const TURBGeneralData &src, WINDSGeneralData *worker_wgd, WorkerTag)
  : icellfluid_storage_(src.icellfluid_storage_),
    iturbflag_storage_(src.iturbflag_storage_),
    Lm_storage_(src.Lm_storage_),
    domain(worker_wgd->domain),
    icellfluid(*icellfluid_storage_),
    iturbflag(*iturbflag_storage_),
    Lm(*Lm_storage_),
    m_WGD(worker_wgd),
    activeColumn(src.activeColumn),
    fixedHorizontalSpan(src.fixedHorizontalSpan),
    mixingLengthBound(src.mixingLengthBound),
    ambientHeights(src.ambientHeights),
    ambientTke(src.ambientTke),
    wallVec(src.wallVec),
    flagUniformZGrid(src.flagUniformZGrid),
    z0d(src.z0d),
    d0d(src.d0d),
    zRef(src.zRef),
    turbUpperBound(src.turbUpperBound)
{
  // Worker clones skip 3D Gxx..Gzz allocation; single-layer mode uses compact 2D scratch,
  // while full-3D calls allocate Gxx..Gzz lazily via ensureGradientStorage().
}

std::unique_ptr<TURBGeneralData> TURBGeneralData::cloneForWorker(const TURBGeneralData &src,
                                                                 WINDSGeneralData *worker_wgd)
{
  return std::unique_ptr<TURBGeneralData>(new TURBGeneralData(src, worker_wgd, WorkerTag{}));
}



void TURBGeneralData::allocateMemory(bool allocate_legacy_outputs)
{
  qes::log::info() << "[QES-TURB]\t Allocating memory..." << std::flush;

  long numcell_cent = domain.numCellCentered();

  // logic variable
  iturbflag_storage_->resize(numcell_cent, 0);

  // local mixing length
  Lm_storage_->resize(numcell_cent, 0.0);

  ensureGradientStorage();

  if (allocate_legacy_outputs) {
    ensureLegacyOutputs();
  }
}

void TURBGeneralData::ensureGradientStorage()
{
  const std::size_t numcell_cent = static_cast<std::size_t>(domain.numCellCentered());
  if (Gxx.size() == numcell_cent) return;
  Gxx.resize(numcell_cent, 0);
  Gxy.resize(numcell_cent, 0);
  Gxz.resize(numcell_cent, 0);
  Gyx.resize(numcell_cent, 0);
  Gyy.resize(numcell_cent, 0);
  Gyz.resize(numcell_cent, 0);
  Gzx.resize(numcell_cent, 0);
  Gzy.resize(numcell_cent, 0);
  Gzz.resize(numcell_cent, 0);
}

void TURBGeneralData::ensureLegacyOutputs()
{
  const std::size_t numcell_cent = static_cast<std::size_t>(domain.numCellCentered());
  if (txx.size() == numcell_cent) return;

  // comp of the stress tensor
  txx.resize(numcell_cent, 0);
  txy.resize(numcell_cent, 0);
  txz.resize(numcell_cent, 0);
  tyy.resize(numcell_cent, 0);
  tyz.resize(numcell_cent, 0);
  tzz.resize(numcell_cent, 0);

  // derived turbulence quantities
  tke.resize(numcell_cent, 0);
  spectralScale.resize(numcell_cent, 1.0);
  energyCapped.resize(numcell_cent, 0);
  CoEps.resize(numcell_cent, 0);
  nuT.resize(numcell_cent, 0);
}


// compute turbulence fields
void TURBGeneralData::run()
{

  auto StartTime = std::chrono::high_resolution_clock::now();
  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-TURB]\t Running turbulence model..." << std::endl;

  ensureLegacyOutputs();

  qes::log::info() << "[QES-TURB]\t Computing friction velocity..." << std::endl;
  frictionVelocity();

  qes::log::info() << "[QES-TURB]\t Computing Derivatives (Strain Rate)..." << std::endl;
  derivativeVelocity();

  if (stress_observer || production_observer || orientation_observer) {
    qes::log::info() << "[QES-TURB]\t Computing local mixing length model..." << std::endl;
    getTurbulentViscosity();

    qes::log::info() << "[QES-TURB]\t Computing Stess Tensor..." << std::endl;
    stressTensor();

    qes::log::info() << "[QES-TURB]\t Checking Upper Bound of Turbulence Fields..." << std::endl;
    boundTurbFields();
  } else {
    qes::log::info() << "[QES-TURB]\t Computing turbulence fields (fused)..." << std::endl;
    computeFusedLegacy();
  }

  auto EndTime = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> Elapsed = EndTime - StartTime;

  qes::log::info() << "[QES-TURB] \t Turbulence model completed.\n";
  qes::log::info() << "\t\t elapsed time: " << Elapsed.count() << " s" << endl;
}

void TURBGeneralData::frictionVelocity()
{
  // The lower-bound face identifies the reference cell. That cell and its
  // upper w face must both exist, including when zRef is in the top cell.
  const auto reference = std::lower_bound(domain.z_face.begin(), domain.z_face.end(), zRef);
  const auto reference_index = reference - domain.z_face.begin();
  if (reference == domain.z_face.end() || reference_index > domain.nz() - 2) {
    std::ostringstream message;
    message << "Turbulence reference height " << zRef
            << " m has no sampleable layer below domain top " << domain.z_face.back() << " m";
    throw qes::InputError(message.str());
  }
  // The ground ghost is excluded. Interpolate vectors before taking magnitude,
  // and retain a double accumulator independent of horizontal population size.
  const bool has_faces = !m_WGD->u.empty() && !m_WGD->v.empty() && !m_WGD->w.empty();
  referenceSampling = dtcc_qes::sample_reference(domain.z, zRef,
    std::size_t(domain.nx()-1)*(domain.ny()-1), [&](int k, std::size_t column) {
      const int i = column % (domain.nx()-1), j = column / (domain.nx()-1);
      const auto cell = domain.cell(i,j,k), face = domain.face(i,j,k);
      const bool fluid = m_WGD->icellflag[cell] != 0 && m_WGD->icellflag[cell] != 2;
      if (!has_faces) return std::make_pair(fluid, std::array<double,3>{0.0, 0.0, 0.0});
      // Preserve the existing native face-pair addition before widening.
      return std::make_pair(fluid, std::array<double,3>{
        .5*(m_WGD->u[face]+m_WGD->u[face+1]),
        .5*(m_WGD->v[face]+m_WGD->v[face+domain.nx()]),
        .5*(m_WGD->w[face]+m_WGD->w[face+domain.nx()*domain.ny()])});
    }, 1);
  uRef = static_cast<float>(referenceSampling.mean_speed);

  uStar = 0.4 * uRef / log((zRef - d0d) / z0d);
  qes::log::info() << "[QES-TURB]\t Mean reference velocity at zRef = " << zRef << " m ==> uRef = " << uRef << " m/s" << std::endl;
  qes::log::info() << "[QES-TURB]\t Mean friction velocity uStar = " << uStar << " m/s" << std::endl;
}

void TURBGeneralData::derivativeVelocity()
{
  qes::log::info() << "[QES-TURB]\t Computing Velocity Derivatives..." << std::endl;
  ensureGradientStorage();

  const int nx = domain.nx();
  const int ny = domain.ny();
  const int nz = domain.nz();
  const int cx = nx - 1;
  const int cy = ny - 1;
  const int cell_plane = cx * cy;
  const int face_plane = nx * ny;
  const float dx = domain.dx();
  const float dy = domain.dy();
  const float dz = domain.dz();
  const float dx4 = 4.0f * dx;
  const float dy4 = 4.0f * dy;
  const float dz4 = 4.0f * dz;

  const float *u = m_WGD->u.data();
  const float *v = m_WGD->v.data();
  const float *w = m_WGD->w.data();
  const int *cell_flags = m_WGD->icellflag.data();
  const float *z = domain.z.data();
  const float *dz_array = domain.dz_array.data();

  float *gxx = Gxx.data();
  float *gxy = Gxy.data();
  float *gxz = Gxz.data();
  float *gyx = Gyx.data();
  float *gyy = Gyy.data();
  float *gyz = Gyz.data();
  float *gzx = Gzx.data();
  float *gzy = Gzy.data();
  float *gzz = Gzz.data();

  const std::size_t n_fluid = icellfluid.size();
  const int *fluid_ids = icellfluid.data();
  const bool fixed_span_on = fixedHorizontalSpan;
  const bool uniform_z = flagUniformZGrid;
  const SpanStencil span{u, v, w, cell_flags, nx, ny, cx, face_plane, dx, dy};

  std::vector<float> z_w_up, z_w_dn, z_span;
  if (!uniform_z) {
    z_w_up.resize(nz, 0.0f);
    z_w_dn.resize(nz, 0.0f);
    z_span.resize(nz, 1.0f);
    for (int k = 1; k < nz - 2; ++k) {
      const float dz_dn = z[k] - z[k - 1];
      const float dz_up = z[k + 1] - z[k];
      z_w_up[k] = 0.5f * dz_dn / dz_up;
      z_w_dn[k] = 0.5f * dz_up / dz_dn;
      z_span[k] = z[k + 1] - z[k - 1];
    }
  }
  const float *zw_up = z_w_up.data();
  const float *zw_dn = z_w_dn.data();
  const float *zspan = z_span.data();

#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_fluid; ++idx) {
    const int cellID = fluid_ids[idx];
    const int k = cellID / cell_plane;
    const int rem = cellID - k * cell_plane;
    const int j = rem / cx;
    const int i = rem - j * cx;
    const int f = i + j * nx + k * face_plane;

    // Gxx = dudx
    gxx[cellID] = (u[f + 1] - u[f]) / dx;
    // Gyx = dvdx
    gyx[cellID] = ((v[f + 1] + v[f + 1 + nx]) - (v[f - 1] + v[f - 1 + nx])) / dx4;
    // Gzx = dwdx
    gzx[cellID] = ((w[f + 1] + w[f + 1 + face_plane]) - (w[f - 1] + w[f - 1 + face_plane])) / dx4;

    // Gxy = dudy
    gxy[cellID] = ((u[f + nx] + u[f + 1 + nx]) - (u[f - nx] + u[f + 1 - nx])) / dy4;
    // Gyy = dvdy
    gyy[cellID] = (v[f + nx] - v[f]) / dy;
    // Gzy = dwdy
    gzy[cellID] = ((w[f + nx] + w[f + nx + face_plane]) - (w[f - nx] + w[f - nx + face_plane])) / dy4;

    if (fixed_span_on) {
      // Only turbulence sees these derivatives. Wall boundary conditions run afterwards;
      // the one-sided spans are applied after them, below.
      for (int axis = 0; axis < 2; ++axis) {
        const bool along_x = axis == 0;
        std::array<float, 3> g;
        if (span.gradient(axis, cellID, i, j, f, false, g) == 1) {
          (along_x ? gxx : gxy)[cellID] = g[0];
          (along_x ? gyx : gyy)[cellID] = g[1];
          (along_x ? gzx : gzy)[cellID] = g[2];
        }
      }
    }

    if (uniform_z) {
      // Gxz = dudz
      gxz[cellID] = ((u[f + face_plane] + u[f + 1 + face_plane])
                     - (u[f - face_plane] + u[f + 1 - face_plane]))
                    / dz4;
      // Gyz = dvdz
      gyz[cellID] = ((v[f + face_plane] + v[f + nx + face_plane])
                     - (v[f - face_plane] + v[f + nx - face_plane]))
                    / dz4;
      // Gzz = dwdz
      gzz[cellID] = (w[f + face_plane] - w[f]) / dz;
    } else {
      const float wu = zw_up[k];
      const float wd = zw_dn[k];
      const float span = zspan[k];
      const float u_mid = u[f] + u[f + 1];
      const float u_hi = u[f + face_plane] + u[f + 1 + face_plane];
      const float u_lo = u[f - face_plane] + u[f + 1 - face_plane];
      gxz[cellID] = (wu * (u_hi - u_mid) + wd * (u_mid - u_lo)) / span;

      const float v_mid = v[f] + v[f + nx];
      const float v_hi = v[f + face_plane] + v[f + nx + face_plane];
      const float v_lo = v[f - face_plane] + v[f + nx - face_plane];
      gyz[cellID] = (wu * (v_hi - v_mid) + wd * (v_mid - v_lo)) / span;

      gzz[cellID] = (w[f + face_plane] - w[f]) / dz_array[k];
    }
  }

  for (const auto &wall : *wallVec) {
    wall->setWallsVelocityDeriv(m_WGD, this);
  }

  if (fixed_span_on) {
    // Where the centred span is blocked, the one-sided span replaces both the local
    // derivative and the wall's one-cell difference along that axis.
#pragma omp parallel for schedule(static)
    for (std::size_t idx = 0; idx < n_fluid; ++idx) {
      const int cellID = fluid_ids[idx];
      const int k = cellID / cell_plane;
      const int rem = cellID - k * cell_plane;
      const int j = rem / cx;
      const int i = rem - j * cx;
      const int f = i + j * nx + k * face_plane;
      for (int axis = 0; axis < 2; ++axis) {
        const bool along_x = axis == 0;
        std::array<float, 3> g;
        if (span.gradient(axis, cellID, i, j, f, true, g) == 2) {
          (along_x ? gxx : gxy)[cellID] = g[0];
          (along_x ? gyx : gyy)[cellID] = g[1];
          (along_x ? gzx : gzy)[cellID] = g[2];
        }
      }
    }
  }
}

float TURBGeneralData::ambientTkeAt(float height) const
{
  // Linear in log height between table points, constant beyond the ends.
  if (height <= ambientHeights.front()) return ambientTke.front();
  if (height >= ambientHeights.back()) return ambientTke.back();
  const auto upper = std::upper_bound(ambientHeights.begin(), ambientHeights.end(), height) - ambientHeights.begin();
  const auto lower = upper - 1;
  const float t = std::log(height / ambientHeights[lower]) / std::log(ambientHeights[upper] / ambientHeights[lower]);
  return ambientTke[lower] + t * (ambientTke[upper] - ambientTke[lower]);
}

void TURBGeneralData::getTurbulentViscosity()
{
  float tkeBound = turbUpperBound * uStar * uStar;
  // The stress's half-trace is (sigU + sigV + sigW)Const / 3 times the internal k where the strain's
  // diagonal is small (stressTensor), so this internal floor gives half-trace = the ambient k.
  const float ambientScale = 3.0f / (sigUConst + sigVConst + sigWConst);
  const double cPopeD = static_cast<double>(cPope);
  ambientFloorCells = 0;

  for (int cellID : icellfluid) {

    float Sxx = Gxx[cellID];
    float Syy = Gyy[cellID];
    float Szz = Gzz[cellID];
    float Sxy = static_cast<float>(0.5 * (Gxy[cellID] + Gyx[cellID]));
    float Sxz = static_cast<float>(0.5 * (Gxz[cellID] + Gzx[cellID]));
    float Syz = static_cast<float>(0.5 * (Gyz[cellID] + Gzy[cellID]));

    float LM = Lm[cellID];

    float SijSij = static_cast<float>(
      Sxx * Sxx + Syy * Syy + Szz * Szz + 2.0 * (Sxy * Sxy + Sxz * Sxz + Syz * Syz));

    float NU_T = static_cast<float>(static_cast<double>(LM * LM) * std::sqrt(2.0 * SijSij));
    const double ratio = static_cast<double>(NU_T / (cPope * LM));
    float TKE = static_cast<float>(ratio * ratio);

    if (production_observer) production_observer(cellID,NU_T,TKE);

    energyCapped[cellID] = TKE > tkeBound;
    if (energyCapped[cellID]) {
      // Limit the complete constitutive covariance by the same positive
      // factor. Capping k alone changes its shape and can make it indefinite.
      // The uncapped mixing-length relation no longer holds after limiting.
      NU_T *= tkeBound / TKE;
      TKE = tkeBound;
    }
    if (!ambientTke.empty()) {
      // Ambient (advected inflow) turbulence is a floor on the locally produced k; the eddy viscosity
      // follows the model's own relation k = (nu_T / (cPope Lm))^2. The cap still bounds the floor.
      auto [i, j, k] = domain.getCellIdx(cellID);
      const float height = domain.z[k] - m_WGD->terrain[domain.cell2d(i, j)];
      const float ambient = std::min(ambientScale * ambientTkeAt(height),
                                     tkeBound > 0 ? tkeBound : std::numeric_limits<float>::infinity());
      if (TKE < ambient) {
        TKE = ambient;
        NU_T = cPope * LM * std::sqrt(TKE);
        ++ambientFloorCells;
      }
    }

    const double a = std::sqrt(static_cast<double>(TKE)) * cPopeD;
    nuT[cellID] = NU_T;
    CoEps[cellID] = static_cast<float>(5.7 * (a * a * a) / static_cast<double>(LM));
    tke[cellID] = TKE;
  }
}

std::array<double, 2> TURBGeneralData::computeRotationDirection(int i, int j, bool &used_fallback) const
{
  const float height = 15.0f + m_WGD->terrain[domain.cell2d(i, j)];
  const int reference = static_cast<int>(std::lower_bound(domain.z_face.begin(), domain.z_face.end(), height)
                                         - domain.z_face.begin());
  std::array<double, 2> direction;
  const auto sample = [&](int k) {
    // The top face has no cell flag: candidates must be physical cell levels.
    if (k < 1 || k > domain.nz() - 2) return false;
    const int flag = m_WGD->icellflag[domain.cell(i, j, k)];
    if (flag == 0 || flag == 2) return false;
    const double u = m_WGD->u[domain.face(i, j, k)], v = m_WGD->v[domain.face(i, j, k)];
    const double speed = std::hypot(u, v);
    if (!std::isfinite(speed) || speed == 0) return false;
    direction = {u / speed, v / speed};
    return true;
  };
  if (sample(reference)) {
    used_fallback = false;
    return direction;
  }

  used_fallback = true;
  // Horizontal velocities live at z cell centres. Select alternatives by
  // those heights, retaining the original reference index when it is usable.
  // Nearest fluid centre wins; prefer the higher level on a tie.
  int above = static_cast<int>(std::lower_bound(domain.z.begin() + 1, domain.z.end(), height)
                               - domain.z.begin());
  int below = above - 1;
  while (above <= domain.nz() - 2 || below >= 1) {
    const bool higher = above <= domain.nz() - 2
      && (below < 1 || domain.z[above] - height <= height - domain.z[below]);
    const int candidate = higher ? above++ : below--;
    if (sample(candidate)) return direction;
  }
  // No measured horizontal direction exists in this column (e.g. calm wind).
  // The fixed x axis keeps zero stresses finite and is explicitly diagnosed.
  return {1.0, 0.0};
}

std::array<double, 2> TURBGeneralData::rotationDirection(int i, int j)
{
  bool used_fallback = false;
  auto dir = computeRotationDirection(i, j, used_fallback);
  if (used_fallback) ++rotationFallbackColumns;
  return dir;
}

std::vector<std::array<double, 2>> TURBGeneralData::precomputeRotationDirections()
{
  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  std::vector<std::array<double, 2>> directions(static_cast<std::size_t>(cx) * cy, {1.0, 0.0});
  std::size_t fallback_cols = 0;

#pragma omp parallel for reduction(+ : fallback_cols) schedule(static) collapse(2)
  for (int j = 1; j < cy - 1; ++j) {
    for (int i = 1; i < cx - 1; ++i) {
      const std::size_t col = static_cast<std::size_t>(i) + static_cast<std::size_t>(cx) * j;
      if (!activeColumn[col]) continue;
      bool used_fallback = false;
      directions[col] = computeRotationDirection(i, j, used_fallback);
      if (used_fallback) ++fallback_cols;
    }
  }
  rotationFallbackColumns = fallback_cols;
  return directions;
}

void TURBGeneralData::computeFusedLegacy()
{
  const auto directions = precomputeRotationDirections();
  const std::array<double, 2> *dir_data = directions.data();

  const float tkeBound = turbUpperBound * uStar * uStar;
  const float ambientScale = 3.0f / (sigUConst + sigVConst + sigWConst);
  const bool has_ambient = !ambientTke.empty();
  const float ambientCap = tkeBound > 0.0f ? tkeBound : std::numeric_limits<float>::infinity();
  const double sigU = static_cast<double>(sigUConst);
  const double sigV = static_cast<double>(sigVConst);
  const double sigW = static_cast<double>(sigWConst);
  const double cPopeD = static_cast<double>(cPope);

  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cell_plane = cx * cy;

  const float *gxx = Gxx.data(), *gxy = Gxy.data(), *gxz = Gxz.data();
  const float *gyx = Gyx.data(), *gyy = Gyy.data(), *gyz = Gyz.data();
  const float *gzx = Gzx.data(), *gzy = Gzy.data(), *gzz = Gzz.data();
  const float *lm_data = Lm.data();
  const float *z_data = domain.z.data();
  const float *terrain_data = m_WGD->terrain.data();

  float *txx_out = txx.data(), *txy_out = txy.data(), *txz_out = txz.data();
  float *tyy_out = tyy.data(), *tyz_out = tyz.data(), *tzz_out = tzz.data();
  float *nut_out = nuT.data(), *tke_out = tke.data(), *coeps_out = CoEps.data();
  double *scale_out = spectralScale.data();
  unsigned char *ecap_out = energyCapped.data();

  const std::size_t n_fluid = icellfluid.size();
  const int *fluid_ids = icellfluid.data();
  std::size_t floor_cells = 0;

#pragma omp parallel for reduction(+ : floor_cells) schedule(static)
  for (std::size_t idx = 0; idx < n_fluid; ++idx) {
    const int cellID = fluid_ids[idx];
    const int k = cellID / cell_plane;
    const int col = cellID - k * cell_plane;

    const float Sxx = gxx[cellID], Syy = gyy[cellID], Szz = gzz[cellID];
    const float Sxy = static_cast<float>(0.5 * (gxy[cellID] + gyx[cellID]));
    const float Sxz = static_cast<float>(0.5 * (gxz[cellID] + gzx[cellID]));
    const float Syz = static_cast<float>(0.5 * (gyz[cellID] + gzy[cellID]));
    const float LM = lm_data[cellID];

    const float SijSij = static_cast<float>(
      Sxx * Sxx + Syy * Syy + Szz * Szz + 2.0 * (Sxy * Sxy + Sxz * Sxz + Syz * Syz));
    float NU_T = static_cast<float>(static_cast<double>(LM * LM) * std::sqrt(2.0 * SijSij));
    const double ratio = static_cast<double>(NU_T / (cPope * LM));
    float TKE = static_cast<float>(ratio * ratio);

    const unsigned char e_capped = TKE > tkeBound ? 1 : 0;
    if (e_capped) {
      NU_T *= tkeBound / TKE;
      TKE = tkeBound;
    }
    if (has_ambient) {
      const float height = z_data[k] - terrain_data[col];
      const float ambient = std::min(ambientScale * ambientTkeAt(height), ambientCap);
      if (TKE < ambient) {
        TKE = ambient;
        NU_T = cPope * LM * std::sqrt(TKE);
        ++floor_cells;
      }
    }

    const float TKE_stress = TKE > tkeBound ? tkeBound : TKE;
    const double a = std::sqrt(static_cast<double>(TKE_stress)) * cPopeD;
    const float co_eps = static_cast<float>(5.7 * (a * a * a) / static_cast<double>(LM));

    const float txx0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Sxx));
    const float tyy0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Syy));
    const float tzz0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Szz));
    const float txy0 = static_cast<float>(-2.0 * (NU_T * Sxy));
    const float txz0 = static_cast<float>(-2.0 * (NU_T * Sxz));
    const float tyz0 = static_cast<float>(-2.0 * (NU_T * Syz));

    const auto [c, s] = dir_data[col];
    const double c2 = c * c;
    const double s2 = s * s;
    const double cs = c * s;
    const double c2_s2 = c2 - s2;
    const double txx_d = static_cast<double>(txx0);
    const double txy_d = static_cast<double>(txy0);
    const double tyy_d = static_cast<double>(tyy0);

    const double txx_w = std::fabs(sigU * (c2 * txx_d + 2.0 * cs * txy_d + s2 * tyy_d));
    const double tyy_w = std::fabs(sigV * (s2 * txx_d - 2.0 * cs * txy_d + c2 * tyy_d));
    const double txy_w = c2_s2 * txy_d + cs * (tyy_d - txx_d);
    const double tzz_f = std::fabs(sigW * static_cast<double>(tzz0));

    const double txx_f = c2 * txx_w - 2.0 * cs * txy_w + s2 * tyy_w;
    const double tyy_f = s2 * txx_w + 2.0 * cs * txy_w + c2 * tyy_w;
    const double txy_f = c2_s2 * txy_w + cs * (txx_w - tyy_w);

    dtcc_qes::StressTensor stress{
      static_cast<float>(txx_f), static_cast<float>(txy_f), txz0,
      static_cast<float>(tyy_f), tyz0, static_cast<float>(tzz_f)};
    const double scale = dtcc_qes::spectral_limit(stress, tkeBound);

    nut_out[cellID] = NU_T;
    tke_out[cellID] = TKE;
    coeps_out[cellID] = co_eps;
    ecap_out[cellID] = e_capped;
    scale_out[cellID] = scale;
    txx_out[cellID] = stress[0];
    txy_out[cellID] = stress[1];
    txz_out[cellID] = stress[2];
    tyy_out[cellID] = stress[3];
    tyz_out[cellID] = stress[4];
    tzz_out[cellID] = stress[5];
  }
  ambientFloorCells = floor_cells;
}

void TURBGeneralData::runFused(FusedOutput &out)
{
  auto StartTime = std::chrono::high_resolution_clock::now();
  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-TURB]\t Running turbulence model (fused)..." << std::endl;

  frictionVelocity();
  derivativeVelocity();

  const auto directions = precomputeRotationDirections();
  const std::array<double, 2> *dir_data = directions.data();

  const float tkeBound = turbUpperBound * uStar * uStar;
  const float ambientScale = 3.0f / (sigUConst + sigVConst + sigWConst);
  const bool has_ambient = !ambientTke.empty();
  const float ambientCap = tkeBound > 0.0f ? tkeBound : std::numeric_limits<float>::infinity();
  const double sigU = static_cast<double>(sigUConst);
  const double sigV = static_cast<double>(sigVConst);
  const double sigW = static_cast<double>(sigWConst);
  const double cPopeD = static_cast<double>(cPope);

  const int cx = domain.nx() - 1;
  const int cy = domain.ny() - 1;
  const int cell_plane = cx * cy;

  const float *gxx = Gxx.data(), *gxy = Gxy.data(), *gxz = Gxz.data();
  const float *gyx = Gyx.data(), *gyy = Gyy.data(), *gyz = Gyz.data();
  const float *gzx = Gzx.data(), *gzy = Gzy.data(), *gzz = Gzz.data();
  const float *lm_data = Lm.data();
  const float *z_data = domain.z.data();
  const float *terrain_data = m_WGD->terrain.data();

  float *stress_out = out.stress;
  float *tke_out = out.tke;
  float *coeps_out = out.co_eps;
  float *ml_out = out.mixing_length;
  std::uint8_t *state_out = out.state;
  std::uint8_t *valid_out = out.stress_valid;
  const std::size_t plane_offset = out.plane_offset;

  const std::size_t n_fluid = icellfluid.size();
  const int *fluid_ids = icellfluid.data();
  std::size_t floor_cells = 0;
  std::size_t spectral_limited = 0;
  std::size_t energy_capped = 0;
  std::size_t capped_cells = 0;
  std::size_t invalid_stress = 0;

#pragma omp parallel for reduction(+ : floor_cells, spectral_limited, energy_capped, capped_cells, invalid_stress) schedule(static)
  for (std::size_t idx = 0; idx < n_fluid; ++idx) {
    const int cellID = fluid_ids[idx];
    const int k = cellID / cell_plane;
    const int col = cellID - k * cell_plane;

    const float Sxx = gxx[cellID], Syy = gyy[cellID], Szz = gzz[cellID];
    const float Sxy = static_cast<float>(0.5 * (gxy[cellID] + gyx[cellID]));
    const float Sxz = static_cast<float>(0.5 * (gxz[cellID] + gzx[cellID]));
    const float Syz = static_cast<float>(0.5 * (gyz[cellID] + gzy[cellID]));
    const float LM = lm_data[cellID];

    const float SijSij = static_cast<float>(
      Sxx * Sxx + Syy * Syy + Szz * Szz + 2.0 * (Sxy * Sxy + Sxz * Sxz + Syz * Syz));
    float NU_T = static_cast<float>(static_cast<double>(LM * LM) * std::sqrt(2.0 * SijSij));
    const double ratio = static_cast<double>(NU_T / (cPope * LM));
    float TKE = static_cast<float>(ratio * ratio);

    const bool e_capped = TKE > tkeBound;
    if (e_capped) {
      NU_T *= tkeBound / TKE;
      TKE = tkeBound;
    }
    if (has_ambient) {
      const float height = z_data[k] - terrain_data[col];
      const float ambient = std::min(ambientScale * ambientTkeAt(height), ambientCap);
      if (TKE < ambient) {
        TKE = ambient;
        NU_T = cPope * LM * std::sqrt(TKE);
        ++floor_cells;
      }
    }

    const float TKE_stress = TKE > tkeBound ? tkeBound : TKE;
    const double a = std::sqrt(static_cast<double>(TKE_stress)) * cPopeD;
    const float co_eps = static_cast<float>(5.7 * (a * a * a) / static_cast<double>(LM));

    const float txx0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Sxx));
    const float tyy0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Syy));
    const float tzz0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Szz));
    const float txy0 = static_cast<float>(-2.0 * (NU_T * Sxy));
    const float txz0 = static_cast<float>(-2.0 * (NU_T * Sxz));
    const float tyz0 = static_cast<float>(-2.0 * (NU_T * Syz));

    const auto [c, s] = dir_data[col];
    const double c2 = c * c;
    const double s2 = s * s;
    const double cs = c * s;
    const double c2_s2 = c2 - s2;
    const double txx_d = static_cast<double>(txx0);
    const double txy_d = static_cast<double>(txy0);
    const double tyy_d = static_cast<double>(tyy0);

    const double txx_w = std::fabs(sigU * (c2 * txx_d + 2.0 * cs * txy_d + s2 * tyy_d));
    const double tyy_w = std::fabs(sigV * (s2 * txx_d - 2.0 * cs * txy_d + c2 * tyy_d));
    const double txy_w = c2_s2 * txy_d + cs * (tyy_d - txx_d);
    const double tzz_f = std::fabs(sigW * static_cast<double>(tzz0));

    const double txx_f = c2 * txx_w - 2.0 * cs * txy_w + s2 * tyy_w;
    const double tyy_f = s2 * txx_w + 2.0 * cs * txy_w + c2 * tyy_w;
    const double txy_f = c2_s2 * txy_w + cs * (txx_w - tyy_w);

    dtcc_qes::StressTensor stress{
      static_cast<float>(txx_f), static_cast<float>(txy_f), txz0,
      static_cast<float>(tyy_f), tyz0, static_cast<float>(tzz_f)};
    const double scale = dtcc_qes::spectral_limit(stress, tkeBound);

    const std::size_t dst_cell = static_cast<std::size_t>(cellID) - plane_offset;
    float *s_dst = stress_out + 6 * dst_cell;
    s_dst[0] = stress[0];
    s_dst[1] = stress[1];
    s_dst[2] = stress[2];
    s_dst[3] = stress[3];
    s_dst[4] = stress[4];
    s_dst[5] = stress[5];
    tke_out[dst_cell] = TKE;
    coeps_out[dst_cell] = co_eps;
    ml_out[dst_cell] = LM;

    const bool spectral = tkeBound > 0.0f && scale < 1.0;
    const bool energy = tkeBound > 0.0f && e_capped;
    const bool capped = spectral || energy;
    if (spectral) ++spectral_limited;
    if (energy) ++energy_capped;
    if (capped) ++capped_cells;
    state_out[dst_cell] = capped ? 2 : 1;
    const std::uint8_t valid = dtcc_qes::stress_is_valid(stress) ? 1 : 0;
    valid_out[dst_cell] = valid;
    if (!valid) ++invalid_stress;
  }

  ambientFloorCells = floor_cells;
  out.computed_cells = n_fluid;
  out.spectral_limited_cells = spectral_limited;
  out.energy_capped_cells = energy_capped;
  out.capped_cells = capped_cells;
  out.invalid_stress_cells = invalid_stress;

  auto EndTime = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> Elapsed = EndTime - StartTime;
  qes::log::info() << "[QES-TURB] \t Turbulence model completed.\n";
  qes::log::info() << "\t\t elapsed time: " << Elapsed.count() << " s" << endl;
}

void TURBGeneralData::runFusedLayerDual(int k_native, FusedOutput &primary_out, FusedOutput *local_out)
{
  auto StartTime = std::chrono::high_resolution_clock::now();
  qes::log::info() << "-------------------------------------------------------------------" << std::endl;
  qes::log::info() << "[QES-TURB]\t Running single-layer turbulence model (k=" << k_native << ")..." << std::endl;

  frictionVelocity();

  const int nx = domain.nx();
  const int ny = domain.ny();
  const int nz = domain.nz();
  const int cx = nx - 1;
  const int cy = ny - 1;
  const int cell_plane = cx * cy;
  const int face_plane = nx * ny;
  const int cell_lo = k_native * cell_plane;
  const int cell_hi = cell_lo + cell_plane;

  auto begin_k = std::lower_bound(icellfluid.begin(), icellfluid.end(), cell_lo);
  auto end_k = std::lower_bound(begin_k, icellfluid.end(), cell_hi);
  const std::size_t n_layer = static_cast<std::size_t>(end_k - begin_k);

  auto reset_counts = [](FusedOutput &o) {
    o.computed_cells = 0;
    o.spectral_limited_cells = 0;
    o.energy_capped_cells = 0;
    o.capped_cells = 0;
    o.invalid_stress_cells = 0;
  };
  if (n_layer == 0 || k_native < 1 || k_native >= nz - 2) {
    ambientFloorCells = 0;
    rotationFallbackColumns = 0;
    reset_counts(primary_out);
    if (local_out) reset_counts(*local_out);
    return;
  }

  const int *layer_ids = &(*begin_k);

  // Precompute 15 m rotation directions once for the active fluid cells on this layer.
  std::vector<std::array<double, 2>> layer_dirs(n_layer, {1.0, 0.0});
  std::size_t fallback_cols = 0;
#pragma omp parallel for reduction(+ : fallback_cols) schedule(static)
  for (std::size_t idx = 0; idx < n_layer; ++idx) {
    const int col = layer_ids[idx] - cell_lo;
    const int j = col / cx;
    const int i = col - j * cx;
    bool used_fallback = false;
    layer_dirs[idx] = computeRotationDirection(i, j, used_fallback);
    if (used_fallback) ++fallback_cols;
  }
  rotationFallbackColumns = fallback_cols;

  const float dx = domain.dx();
  const float dy = domain.dy();
  const float dz = domain.dz();
  const float dx4 = 4.0f * dx;
  const float dy4 = 4.0f * dy;
  const float dz4 = 4.0f * dz;

  const float *u = m_WGD->u.data();
  const float *v = m_WGD->v.data();
  const float *w = m_WGD->w.data();
  const int *cell_flags = m_WGD->icellflag.data();
  const SpanStencil span{u, v, w, cell_flags, nx, ny, cx, face_plane, dx, dy};
  const float *z = domain.z.data();
  const float *dz_array = domain.dz_array.data();
  const float *lm_data = Lm.data();
  const float *terrain_data = m_WGD->terrain.data();

  // Compact 2D gradient planes for layer k_native only (fits in L2 cache).
  std::vector<float> gxx(cell_plane, 0.0f), gxy(cell_plane, 0.0f), gxz(cell_plane, 0.0f);
  std::vector<float> gyx(cell_plane, 0.0f), gyy(cell_plane, 0.0f), gyz(cell_plane, 0.0f);
  std::vector<float> gzx(cell_plane, 0.0f), gzy(cell_plane, 0.0f), gzz(cell_plane, 0.0f);

  // Vertical derivatives depend only on mean wind (shared between fixed_8m and local).
  const bool uniform_z = flagUniformZGrid;
  const float dz_dn = !uniform_z ? (z[k_native] - z[k_native - 1]) : 0.0f;
  const float dz_up = !uniform_z ? (z[k_native + 1] - z[k_native]) : 0.0f;
  const float wu = !uniform_z ? (0.5f * dz_dn / dz_up) : 0.0f;
  const float wd = !uniform_z ? (0.5f * dz_up / dz_dn) : 0.0f;
  const float zspan = !uniform_z ? (z[k_native + 1] - z[k_native - 1]) : 1.0f;
  const float dzk = !uniform_z ? dz_array[k_native] : dz;

#pragma omp parallel for schedule(static)
  for (std::size_t idx = 0; idx < n_layer; ++idx) {
    const int col = layer_ids[idx] - cell_lo;
    const int j = col / cx;
    const int i = col - j * cx;
    const int f = i + j * nx + k_native * face_plane;
    if (uniform_z) {
      gxz[col] = ((u[f + face_plane] + u[f + 1 + face_plane]) - (u[f - face_plane] + u[f + 1 - face_plane])) / dz4;
      gyz[col] = ((v[f + face_plane] + v[f + nx + face_plane]) - (v[f - face_plane] + v[f + nx - face_plane])) / dz4;
      gzz[col] = (w[f + face_plane] - w[f]) / dz;
    } else {
      const float u_mid = u[f] + u[f + 1];
      const float u_hi = u[f + face_plane] + u[f + 1 + face_plane];
      const float u_lo = u[f - face_plane] + u[f + 1 - face_plane];
      gxz[col] = (wu * (u_hi - u_mid) + wd * (u_mid - u_lo)) / zspan;

      const float v_mid = v[f] + v[f + nx];
      const float v_hi = v[f + face_plane] + v[f + nx + face_plane];
      const float v_lo = v[f - face_plane] + v[f + nx - face_plane];
      gyz[col] = (wu * (v_hi - v_mid) + wd * (v_mid - v_lo)) / zspan;

      gzz[col] = (w[f + face_plane] - w[f]) / dzk;
    }
  }
  for (const auto &wall : *wallVec) {
    wall->setWallsVelocityDerivLayer(m_WGD, k_native, nullptr, gxz.data(), nullptr, gyz.data(), nullptr, nullptr,
                                     /*apply_horizontal=*/false, /*apply_vertical=*/true);
  }

  const float tkeBound = turbUpperBound * uStar * uStar;
  const float ambientScale = 3.0f / (sigUConst + sigVConst + sigWConst);
  const bool has_ambient = !ambientTke.empty();
  const float ambientCap = tkeBound > 0.0f ? tkeBound : std::numeric_limits<float>::infinity();
  const double sigU = static_cast<double>(sigUConst);
  const double sigV = static_cast<double>(sigVConst);
  const double sigW = static_cast<double>(sigWConst);
  const double cPopeD = static_cast<double>(cPope);
  const float zk = z[k_native];

  const auto evaluate_pass = [&](FusedOutput &out, bool use_fixed_span) {
    float *gxx_p = gxx.data(), *gxy_p = gxy.data(), *gyx_p = gyx.data();
    float *gyy_p = gyy.data(), *gzx_p = gzx.data(), *gzy_p = gzy.data();
    const float *gxz_p = gxz.data(), *gyz_p = gyz.data(), *gzz_p = gzz.data();

#pragma omp parallel for schedule(static)
    for (std::size_t idx = 0; idx < n_layer; ++idx) {
      const int cellID = layer_ids[idx];
      const int col = cellID - cell_lo;
      const int j = col / cx;
      const int i = col - j * cx;
      const int f = i + j * nx + k_native * face_plane;

      gxx_p[col] = (u[f + 1] - u[f]) / dx;
      gyx_p[col] = ((v[f + 1] + v[f + 1 + nx]) - (v[f - 1] + v[f - 1 + nx])) / dx4;
      gzx_p[col] = ((w[f + 1] + w[f + 1 + face_plane]) - (w[f - 1] + w[f - 1 + face_plane])) / dx4;

      gxy_p[col] = ((u[f + nx] + u[f + 1 + nx]) - (u[f - nx] + u[f + 1 - nx])) / dy4;
      gyy_p[col] = (v[f + nx] - v[f]) / dy;
      gzy_p[col] = ((w[f + nx] + w[f + nx + face_plane]) - (w[f - nx] + w[f - nx + face_plane])) / dy4;

      if (use_fixed_span) {
        for (int axis = 0; axis < 2; ++axis) {
          const bool along_x = axis == 0;
          std::array<float, 3> g;
          if (span.gradient(axis, cellID, i, j, f, false, g) == 1) {
            (along_x ? gxx_p : gxy_p)[col] = g[0];
            (along_x ? gyx_p : gyy_p)[col] = g[1];
            (along_x ? gzx_p : gzy_p)[col] = g[2];
          }
        }
      }
    }

    for (const auto &wall : *wallVec) {
      wall->setWallsVelocityDerivLayer(m_WGD, k_native, gxy_p, nullptr, gyx_p, nullptr, gzx_p, gzy_p,
                                       /*apply_horizontal=*/true, /*apply_vertical=*/false);
    }

    if (use_fixed_span) {
      // As in derivativeVelocity: one-sided spans replace the local and wall derivatives.
#pragma omp parallel for schedule(static)
      for (std::size_t idx = 0; idx < n_layer; ++idx) {
        const int cellID = layer_ids[idx];
        const int col = cellID - cell_lo;
        const int j = col / cx;
        const int i = col - j * cx;
        const int f = i + j * nx + k_native * face_plane;
        for (int axis = 0; axis < 2; ++axis) {
          const bool along_x = axis == 0;
          std::array<float, 3> g;
          if (span.gradient(axis, cellID, i, j, f, true, g) == 2) {
            (along_x ? gxx_p : gxy_p)[col] = g[0];
            (along_x ? gyx_p : gyy_p)[col] = g[1];
            (along_x ? gzx_p : gzy_p)[col] = g[2];
          }
        }
      }
    }

    float *stress_out = out.stress;
    float *tke_out = out.tke;
    float *coeps_out = out.co_eps;
    float *ml_out = out.mixing_length;
    std::uint8_t *state_out = out.state;
    std::uint8_t *valid_out = out.stress_valid;

    std::size_t floor_cells = 0;
    std::size_t spectral_limited = 0;
    std::size_t energy_capped = 0;
    std::size_t capped_cells = 0;
    std::size_t invalid_stress = 0;

#pragma omp parallel for reduction(+ : floor_cells, spectral_limited, energy_capped, capped_cells, invalid_stress) schedule(static)
    for (std::size_t idx = 0; idx < n_layer; ++idx) {
      const int cellID = layer_ids[idx];
      const int col = cellID - cell_lo;

      const float Sxx = gxx_p[col], Syy = gyy_p[col], Szz = gzz_p[col];
      const float Sxy = static_cast<float>(0.5 * (gxy_p[col] + gyx_p[col]));
      const float Sxz = static_cast<float>(0.5 * (gxz_p[col] + gzx_p[col]));
      const float Syz = static_cast<float>(0.5 * (gyz_p[col] + gzy_p[col]));
      const float LM = lm_data[cellID];

      const float SijSij = static_cast<float>(
        Sxx * Sxx + Syy * Syy + Szz * Szz + 2.0 * (Sxy * Sxy + Sxz * Sxz + Syz * Syz));
      float NU_T = static_cast<float>(static_cast<double>(LM * LM) * std::sqrt(2.0 * SijSij));
      const double ratio = static_cast<double>(NU_T / (cPope * LM));
      float TKE = static_cast<float>(ratio * ratio);

      const bool e_capped = TKE > tkeBound;
      if (e_capped) {
        NU_T *= tkeBound / TKE;
        TKE = tkeBound;
      }
      if (has_ambient) {
        const float height = zk - terrain_data[col];
        const float ambient = std::min(ambientScale * ambientTkeAt(height), ambientCap);
        if (TKE < ambient) {
          TKE = ambient;
          NU_T = cPope * LM * std::sqrt(TKE);
          ++floor_cells;
        }
      }

      const float TKE_stress = TKE > tkeBound ? tkeBound : TKE;
      const double a = std::sqrt(static_cast<double>(TKE_stress)) * cPopeD;
      const float co_eps = static_cast<float>(5.7 * (a * a * a) / static_cast<double>(LM));

      const float txx0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Sxx));
      const float tyy0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Syy));
      const float tzz0 = static_cast<float>((2.0 / 3.0) * TKE_stress - 2.0 * (NU_T * Szz));
      const float txy0 = static_cast<float>(-2.0 * (NU_T * Sxy));
      const float txz0 = static_cast<float>(-2.0 * (NU_T * Sxz));
      const float tyz0 = static_cast<float>(-2.0 * (NU_T * Syz));

      const auto [c, s] = layer_dirs[idx];
      const double c2 = c * c;
      const double s2 = s * s;
      const double cs = c * s;
      const double c2_s2 = c2 - s2;
      const double txx_d = static_cast<double>(txx0);
      const double txy_d = static_cast<double>(txy0);
      const double tyy_d = static_cast<double>(tyy0);

      const double txx_w = std::fabs(sigU * (c2 * txx_d + 2.0 * cs * txy_d + s2 * tyy_d));
      const double tyy_w = std::fabs(sigV * (s2 * txx_d - 2.0 * cs * txy_d + c2 * tyy_d));
      const double txy_w = c2_s2 * txy_d + cs * (tyy_d - txx_d);
      const double tzz_f = std::fabs(sigW * static_cast<double>(tzz0));

      const double txx_f = c2 * txx_w - 2.0 * cs * txy_w + s2 * tyy_w;
      const double tyy_f = s2 * txx_w + 2.0 * cs * txy_w + c2 * tyy_w;
      const double txy_f = c2_s2 * txy_w + cs * (txx_w - tyy_w);

      dtcc_qes::StressTensor stress{
        static_cast<float>(txx_f), static_cast<float>(txy_f), txz0,
        static_cast<float>(tyy_f), tyz0, static_cast<float>(tzz_f)};
      const double scale = dtcc_qes::spectral_limit(stress, tkeBound);

      const std::size_t dst_cell = static_cast<std::size_t>(col);
      float *s_dst = stress_out + 6 * dst_cell;
      s_dst[0] = stress[0];
      s_dst[1] = stress[1];
      s_dst[2] = stress[2];
      s_dst[3] = stress[3];
      s_dst[4] = stress[4];
      s_dst[5] = stress[5];
      if (tke_out) tke_out[dst_cell] = TKE;
      if (coeps_out) coeps_out[dst_cell] = co_eps;
      if (ml_out) ml_out[dst_cell] = LM;

      const bool spectral = tkeBound > 0.0f && scale < 1.0;
      const bool energy = tkeBound > 0.0f && e_capped;
      const bool capped = spectral || energy;
      if (spectral) ++spectral_limited;
      if (energy) ++energy_capped;
      if (capped) ++capped_cells;
      state_out[dst_cell] = capped ? 2 : 1;
      const std::uint8_t valid = dtcc_qes::stress_is_valid(stress) ? 1 : 0;
      valid_out[dst_cell] = valid;
      if (!valid) ++invalid_stress;
    }

    ambientFloorCells = floor_cells;
    out.computed_cells = n_layer;
    out.spectral_limited_cells = spectral_limited;
    out.energy_capped_cells = energy_capped;
    out.capped_cells = capped_cells;
    out.invalid_stress_cells = invalid_stress;
  };

  evaluate_pass(primary_out, fixedHorizontalSpan);
  if (local_out) {
    evaluate_pass(*local_out, false);
  }

  auto EndTime = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> Elapsed = EndTime - StartTime;
  qes::log::info() << "[QES-TURB] \t Single-layer turbulence completed.\n";
  qes::log::info() << "\t\t elapsed time: " << Elapsed.count() << " s" << endl;
}

void TURBGeneralData::stressTensor()
{
  const float tkeBound = turbUpperBound * uStar * uStar;
  const double sigU = static_cast<double>(sigUConst);
  const double sigV = static_cast<double>(sigVConst);
  const double sigW = static_cast<double>(sigWConst);
  const double cPopeD = static_cast<double>(cPope);
  rotationFallbackColumns = 0;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  std::vector<std::array<double, 2>> directions(
    (domain.nx() - 1) * (domain.ny() - 1), {nan, nan});

  for (int cellID : icellfluid) {
    auto [i, j, k] = domain.getCellIdx(cellID);

    const float Sxx = Gxx[cellID];
    const float Syy = Gyy[cellID];
    const float Szz = Gzz[cellID];
    const float Sxy = static_cast<float>(0.5 * (Gxy[cellID] + Gyx[cellID]));
    const float Sxz = static_cast<float>(0.5 * (Gxz[cellID] + Gzx[cellID]));
    const float Syz = static_cast<float>(0.5 * (Gyz[cellID] + Gzy[cellID]));

    const float NU_T = nuT[cellID];
    float TKE = tke[cellID];
    const float LM = Lm[cellID];

    if (TKE > tkeBound)
      TKE = tkeBound;

    const double a = std::sqrt(static_cast<double>(TKE)) * cPopeD;
    CoEps[cellID] = static_cast<float>(5.7 * (a * a * a) / static_cast<double>(LM));

    const float txx0 = static_cast<float>((2.0 / 3.0) * TKE - 2.0 * (NU_T * Sxx));
    const float tyy0 = static_cast<float>((2.0 / 3.0) * TKE - 2.0 * (NU_T * Syy));
    const float tzz0 = static_cast<float>((2.0 / 3.0) * TKE - 2.0 * (NU_T * Szz));
    const float txy0 = static_cast<float>(-2.0 * (NU_T * Sxy));
    const float txz0 = static_cast<float>(-2.0 * (NU_T * Sxz));
    const float tyz0 = static_cast<float>(-2.0 * (NU_T * Syz));

    txx[cellID] = txx0;
    tyy[cellID] = tyy0;
    tzz[cellID] = tzz0;
    txy[cellID] = txy0;
    txz[cellID] = txz0;
    tyz[cellID] = tyz0;

    if (stress_observer) stress_observer(0,cellID,
      {txx0,txy0,txz0,tyy0,tyz0,tzz0});

    auto &direction = directions[domain.cell2d(i, j)];
    if (!std::isfinite(direction[0])) direction = rotationDirection(i, j);
    const auto [c, s] = direction;
    if (orientation_observer) orientation_observer(cellID,c,s);

    const double c2 = c * c;
    const double s2 = s * s;
    const double cs = c * s;
    const double c2_s2 = c2 - s2;
    const double txx_d = static_cast<double>(txx0);
    const double txy_d = static_cast<double>(txy0);
    const double tyy_d = static_cast<double>(tyy0);

    const double txx_w = std::fabs(sigU * (c2 * txx_d + 2.0 * cs * txy_d + s2 * tyy_d));
    const double tyy_w = std::fabs(sigV * (s2 * txx_d - 2.0 * cs * txy_d + c2 * tyy_d));
    const double txy_w = c2_s2 * txy_d + cs * (tyy_d - txx_d);
    const double tzz_f = std::fabs(sigW * static_cast<double>(tzz0));

    const double txx_f = c2 * txx_w - 2.0 * cs * txy_w + s2 * tyy_w;
    const double tyy_f = s2 * txx_w + 2.0 * cs * txy_w + c2 * tyy_w;
    const double txy_f = c2_s2 * txy_w + cs * (txx_w - tyy_w);

    txx[cellID] = static_cast<float>(txx_f);
    txy[cellID] = static_cast<float>(txy_f);
    txz[cellID] = txz0;
    tyy[cellID] = static_cast<float>(tyy_f);
    tyz[cellID] = tyz0;
    tzz[cellID] = static_cast<float>(tzz_f);
    if (stress_observer) stress_observer(1,cellID,
      {txx[cellID],txy[cellID],txz[cellID],tyy[cellID],tyz[cellID],tzz[cellID]});
  }
}

void TURBGeneralData::matMult(const double &A11,
                              const double &A12,
                              const double &A13,
                              const double &A21,
                              const double &A22,
                              const double &A23,
                              const double &A31,
                              const double &A32,
                              const double &A33,
                              const double &B11,
                              const double &B12,
                              const double &B13,
                              const double &B21,
                              const double &B22,
                              const double &B23,
                              const double &B31,
                              const double &B32,
                              const double &B33,
                              double &C11,
                              double &C12,
                              double &C13,
                              double &C21,
                              double &C22,
                              double &C23,
                              double &C31,
                              double &C32,
                              double &C33)

{
  C11 = A11 * B11 + A12 * B21 + A13 * B31;
  C12 = A11 * B12 + A12 * B22 + A13 * B32;
  C13 = A11 * B13 + A12 * B23 + A13 * B33;
  C21 = A21 * B11 + A22 * B21 + A23 * B31;
  C22 = A21 * B12 + A22 * B22 + A23 * B32;
  C23 = A21 * B13 + A22 * B23 + A23 * B33;
  C31 = A31 * B11 + A32 * B21 + A33 * B31;
  C32 = A31 * B12 + A32 * B22 + A33 * B32;
  C33 = A31 * B13 + A32 * B23 + A33 * B33;
}


void TURBGeneralData::boundTurbFields()
{
  float stressBound = turbUpperBound * uStar * uStar;
  for (int cellID : icellfluid) {
    dtcc_qes::StressTensor stress{txx[cellID],txy[cellID],txz[cellID],tyy[cellID],tyz[cellID],tzz[cellID]};
    spectralScale[cellID] = dtcc_qes::spectral_limit(stress, stressBound);
    txx[cellID]=stress[0]; txy[cellID]=stress[1]; txz[cellID]=stress[2];
    tyy[cellID]=stress[3]; tyz[cellID]=stress[4]; tzz[cellID]=stress[5];
    if (stress_observer) stress_observer(2,cellID,stress);
  }
}
