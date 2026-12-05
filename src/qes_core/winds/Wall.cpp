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
 * @file Wall.cpp
 * @brief :brief here:
 *
 * :long desc here if necessary:
 */

#include "util/QESLog.h"
#include "Wall.h"

#include "WINDSGeneralData.h"


void Wall::defineWalls(WINDSGeneralData *WGD)
{
  const int nx = WGD->domain.nx(), ny = WGD->domain.ny(), nz = WGD->domain.nz();

#pragma omp parallel for schedule(static)
  for (int k = 1; k < nz - 1; k++) {
    for (int j = 0; j < ny - 1; j++) {
      for (int i = 0; i < nx - 1; i++) {
        long icell_cent = WGD->domain.cell(i, j, k);
        if (WGD->e[icell_cent] < 0.05) {
          WGD->e[icell_cent] = 0.0;
        }
        if (WGD->f[icell_cent] < 0.05) {
          WGD->f[icell_cent] = 0.0;
        }
        if (WGD->g[icell_cent] < 0.05) {
          WGD->g[icell_cent] = 0.0;
        }
        if (WGD->h[icell_cent] < 0.05) {
          WGD->h[icell_cent] = 0.0;
        }
        if (WGD->m[icell_cent] < 0.05) {
          WGD->m[icell_cent] = 0.0;
        }
        if (WGD->n[icell_cent] < 0.05) {
          WGD->n[icell_cent] = 0.0;
        }

        if (WGD->e[icell_cent] > 1.0) {
          WGD->e[icell_cent] = 1.0;
        }
        if (WGD->f[icell_cent] > 1.0) {
          WGD->f[icell_cent] = 1.0;
        }
        if (WGD->g[icell_cent] > 1.0) {
          WGD->g[icell_cent] = 1.0;
        }
        if (WGD->h[icell_cent] > 1.0) {
          WGD->h[icell_cent] = 1.0;
        }
        if (WGD->m[icell_cent] > 1.0) {
          WGD->m[icell_cent] = 1.0;
        }
        if (WGD->n[icell_cent] > 1.0) {
          WGD->n[icell_cent] = 1.0;
        }
      }
    }
  }

#pragma omp parallel for schedule(static)
  for (int k = 1; k < nz - 2; k++) {
    for (int j = 0; j < ny - 1; j++) {
      for (int i = 0; i < nx - 1; i++) {
        long icell_cent = WGD->domain.cell(i, j, k);
        if (WGD->icellflag[icell_cent] != 0 && WGD->icellflag[icell_cent] != 2) {

          // Wall below
          if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, 0, -1)] == 0 || WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, 0, -1)] == 2) {
            WGD->n[icell_cent] = 0.0;
          }
          // Wall above
          if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, 0, +1)] == 0 || WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, 0, +1)] == 2) {
            WGD->m[icell_cent] = 0.0;
          }
          // Wall in back
          if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, -1, 0, 0)] == 0 || WGD->icellflag[WGD->domain.cellAdd(icell_cent, -1, 0, 0)] == 2) {
            if (i > 0) {
              WGD->f[icell_cent] = 0.0;
            }
          }
          // Wall in front
          if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, +1, 0, 0)] == 0 || WGD->icellflag[WGD->domain.cellAdd(icell_cent, +1, 0, 0)] == 2) {
            WGD->e[icell_cent] = 0.0;
          }
          // Wall on right
          if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, -1, 0)] == 0 || WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, -1, 0)] == 2) {
            if (j > 0) {
              WGD->h[icell_cent] = 0.0;
            }
          }
          // Wall on left
          if (WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, +1, 0)] == 0 || WGD->icellflag[WGD->domain.cellAdd(icell_cent, 0, +1, 0)] == 2) {
            WGD->g[icell_cent] = 0.0;
          }
        }
      }
    }
  }

#pragma omp parallel for schedule(static)
  for (int k = 1; k < nz - 1; k++) {
    for (int j = 0; j < ny - 1; j++) {
      for (int i = 0; i < nx - 1; i++) {
        long icell_cent = WGD->domain.cell(i, j, k);
        if (WGD->e[icell_cent] == 0.0 && WGD->f[icell_cent] == 0.0 && WGD->g[icell_cent] == 0.0
            && WGD->h[icell_cent] == 0.0 && WGD->m[icell_cent] == 0.0 && WGD->n[icell_cent] == 0.0
            && WGD->icellflag[icell_cent] == 0) {
          WGD->icellflag[icell_cent] = 0;
          WGD->e[icell_cent] = 1.0;
          WGD->f[icell_cent] = 1.0;
          WGD->g[icell_cent] = 1.0;
          WGD->h[icell_cent] = 1.0;
          WGD->m[icell_cent] = 1.0;
          WGD->n[icell_cent] = 1.0;
        }

        if (WGD->e[icell_cent] == 0.0 && WGD->f[icell_cent] == 0.0 && WGD->g[icell_cent] == 0.0
            && WGD->h[icell_cent] == 0.0 && WGD->m[icell_cent] == 0.0 && WGD->n[icell_cent] == 0.0
            && WGD->icellflag[icell_cent] == 2) {
          WGD->icellflag[icell_cent] = 2;
          WGD->e[icell_cent] = 1.0;
          WGD->f[icell_cent] = 1.0;
          WGD->g[icell_cent] = 1.0;
          WGD->h[icell_cent] = 1.0;
          WGD->m[icell_cent] = 1.0;
          WGD->n[icell_cent] = 1.0;
        }
      }
    }
  }
}


void Wall::setVelocityZero(WINDSGeneralData *WGD)
{
  const int nx = WGD->domain.nx(), ny = WGD->domain.ny(), nz = WGD->domain.nz();
  const int *flags = WGD->icellflag.data();
  float *u0 = WGD->u0.data();
  float *v0 = WGD->v0.data();
  float *w0 = WGD->w0.data();

  // Each thread owns a disjoint k-plane of u0, v0, and w0 faces (single writer per face).
#pragma omp parallel for schedule(static)
  for (int k = 0; k < nz; ++k) {
    if (k < nz - 1) {
      for (int j = 1; j < ny - 1; ++j) {
        const long c_row = WGD->domain.cell(0, j, k);
        const long f_row = WGD->domain.face(0, j, k);
        for (int i = 1; i < nx - 1; ++i) {
          const int flag = flags[c_row + i];
          if (flag == 0 || flag == 2) {
            const long f = f_row + i;
            u0[f] = 0.0f;
            u0[f + 1] = 0.0f;
            v0[f] = 0.0f;
            v0[f + nx] = 0.0f;
            w0[f] = 0.0f;
          }
        }
      }
    }
    if (k > 0) {
      for (int j = 1; j < ny - 1; ++j) {
        const long c_prev_row = WGD->domain.cell(0, j, k - 1);
        const long f_row = WGD->domain.face(0, j, k);
        for (int i = 1; i < nx - 1; ++i) {
          const int flag = flags[c_prev_row + i];
          if (flag == 0 || flag == 2) {
            w0[f_row + i] = 0.0f;
          }
        }
      }
    }
  }
}


void Wall::solverCoefficients(WINDSGeneralData *WGD)
{
  // New boundary condition implementation
  // This needs to be done only once
  const int nx = WGD->domain.nx(), ny = WGD->domain.ny(), nz = WGD->domain.nz();
  const float dx = WGD->domain.dx(), dy = WGD->domain.dy();
  const float inv_dx2 = 1.0f / (dx * dx);
  const float inv_dy2 = 1.0f / (dy * dy);
#pragma omp parallel for schedule(static)
  for (int k = 1; k < nz - 2; k++) {
    const float dz_k = WGD->domain.dz_array[k];
    const float inv_dz_m = 1.0f / (dz_k * 0.5f * (dz_k + WGD->domain.dz_array[k + 1]));
    const float inv_dz_n = 1.0f / (dz_k * 0.5f * (dz_k + WGD->domain.dz_array[k - 1]));
    for (int j = 0; j < ny - 1; j++) {
      for (int i = 0; i < nx - 1; i++) {
        long icell_cent = WGD->domain.cell(i, j, k);
        WGD->e[icell_cent] *= inv_dx2;
        WGD->f[icell_cent] *= inv_dx2;
        WGD->g[icell_cent] *= inv_dy2;
        WGD->h[icell_cent] *= inv_dy2;
        WGD->m[icell_cent] *= inv_dz_m;
        WGD->n[icell_cent] *= inv_dz_n;
      }
    }
  }
}
