// SPDX-License-Identifier: GPL-3.0-only
#pragma once
/** @file CanyonCirculation.h
 * @brief Closed, divergence-free street-canyon circulation (canyon_vortex = closed_loop_v1).
 *
 * The street-canyon search (StreetCanyon.cpp) records a stream-function value psi on the lower
 * edge of each horizontal face it writes, instead of writing the legacy cross-street vortex.
 * After every other building model, apply() limits psi, adds its discrete curl to u0/v0/w0 and
 * checks that the increment has no local divergence. The projection is linear, so the increment
 * passes through the mass-consistent solve unchanged.
 *
 * For a horizontal velocity component with signed cross-street reference speed U,
 *
 *   psi = A U min(H, s) max(0, 4r(1 - r)) g(eta),   g(eta) = eta (1 - eta^2),   A = 0.25,
 *
 * where H is the height of the lower face of the roof reference cell, s the canyon width along the
 * search line, r the fractional distance across it and eta the edge height over H. The horizontal
 * increment reverses at eta = 1/sqrt(3). The slope limit uses the profile's own largest slopes,
 * 4 M g / s across the canyon and 2 M / H in height with M = A |U| min(H, s), so it never cuts the
 * profile itself; where the active canyon ends, psi falls to zero no faster than it does at a real
 * wall or at the roof (the "1x" limit). Provenance: dtcc-sim-comparison/SMOOTH_VORTEX.md,
 * MASS_VORTEX.md and docs/SKEWED_VORTEX_PLAN.md. Flat ground only: H and eta use absolute heights.
 */
#include "dtcc/api/canyon_types.h"
#include <map>

class WINDSGeneralData;
namespace dtcc_qes { namespace solver { class PoissonOperator; } }

namespace canyon_circulation {

inline constexpr double amplitude = 0.25;

/** One loop on the lower edge of a horizontal face: key 2 * face + axis (0: u, 1: v). */
struct Edge {
  double psi = 0;        /**< stream function (m^2/s) */
  double slope_across = 0; /**< largest |d psi / d x| across the canyon (m/s) */
  double slope_height = 0; /**< largest |d psi / d z| in height (m/s) */
  double limit = 0;      /**< working upper bound on |psi| */
};
using Edges = std::map<long, Edge>;

using Stats = dtcc_qes::CanyonCirculationStats;

/** Record psi for one horizontal face written by the canyon search. The last write wins. */
void collect(Edges &edges, long face, int axis, double speed, double normal, double H, double z_edge,
             double s, double r);

/** No terrain: every terrain height zero and every column's first fluid face at k = 1. */
bool flat_ground(const WINDSGeneralData &wind);

/** Limit, filter and add the loops to u0/v0/w0, then clear the edges. Throws on terrain or on
 *  a failed local conservation check. */
Stats apply(WINDSGeneralData &wind, const dtcc_qes::solver::PoissonOperator &op);

}  // namespace canyon_circulation
