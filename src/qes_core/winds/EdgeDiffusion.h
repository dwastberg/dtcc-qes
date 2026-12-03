// SPDX-License-Identifier: GPL-3.0-only
#pragma once
/** @file EdgeDiffusion.h
 * @brief Shear-layer diffusion of the parameterized perturbation (docs/edge-diffusion.md).
 *
 * The empirical zones write hard edges into the initial field. Behind a building a real
 * shear layer spreads at a fixed rate with distance from the obstacle that started it.
 * After every zone is written, the horizontal perturbation D = u0 - u_inflow of each layer
 * is spread by a Gaussian of width sigma = rate * s, across the wind and then along it.
 * s is the age of the youngest shear layer at the point: a layer leaving a solid spreads
 * across the wind at 2 rate, so it reaches a point xi along and eta across the wind at the
 * age max(xi, |eta| / (2 rate)); s is the smallest over all solids, up- or downstream, capped
 * at max_fetch. Nothing diffuses through solids or the domain edge: kernel samples beyond
 * them are taken at their mirror image (no flux), and wall faces are neither changed nor used.
 */
#include <vector>

class WINDSGeneralData;

namespace edge_diffusion {
constexpr double max_fetch = 150.0;      ///< m: cap on the shear-layer age s
constexpr double min_sigma_cells = 0.3;  ///< faces with sigma below this many cells are left unchanged

/** The inflow written before any zone: per layer when horizontally uniform, else whole fields. */
struct Inflow
{
  std::vector<float> layer_u, layer_v;
  std::vector<float> u, v;  ///< only when some layer is not horizontally uniform
};

Inflow capture(const WINDSGeneralData &wind);

/** rate: sigma per metre of fetch (> 0). floor_cells: lower bound on sigma in cells (0 for none).
 *  keep_far_wake: no across-wind spread on faces between two code-2 far-wake cells (flag 5), whose
 *  lateral profile and decay the empirical model already gives; they still feed their neighbours.
 *  Changes only u0 and v0 on fluid faces between two fluid cells. Returns seconds spent. */
double apply(WINDSGeneralData &wind, const Inflow &inflow, double rate, double floor_cells, bool keep_far_wake = false);
}
