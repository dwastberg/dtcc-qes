// SPDX-License-Identifier: GPL-3.0-only
#pragma once
/** @file DistrictBackground.h
 * @brief The slowdown of the wind inside a dense district, where no zone reaches (CASE_D_PLAN.md
 * section 10; docs/district-background.md).
 *
 * The initial field is the approach profile everywhere, so streets no building zone reaches keep the
 * approach speed. In a dense district (skimming flow) the wind there is much slower; in a sparse one
 * (isolated roughness, wake interference) it is not. Per neighbourhood (a disk of `radius` around each
 * point) the area-weighted mean building height H and the frontal area index lambda_f for the wind
 * direction give a weight w = smoothstep((lambda_f - low) / (high - low)) and, below z_b = blending H,
 * the speed (1 - w) U_a(z) + w U_c(z), with U_c the shifted log law of roughness `roughness` H matched to
 * the approach profile U_a at z_b. The direction is unchanged.
 */
#include <vector>

class WINDSGeneralData;

namespace district_background {
constexpr double radius = 200.0;    ///< m, the neighbourhood
constexpr double coarse = 10.0;     ///< m, cells of the density fields
constexpr double low = 0.2;         ///< lambda_f where the slowdown starts (the regime band, roughness-length peak)
constexpr double high = 0.3;        ///< lambda_f where it is complete
constexpr double blending = 1.8;    ///< z_b / H (roughness-sublayer depth of arrays, Cheng et al.)
constexpr double roughness = 0.05;  ///< z0_u / H

/** Weight and mean height per coarse cell, and the approach speed per layer. */
struct Field
{
  int nx = 0, ny = 0;
  std::vector<float> weight, height;
  std::vector<float> approach;  ///< approach speed per layer (index k)
  bool active = false;          ///< some neighbourhood has w > 0
};

/** Build the fields from the buildings, the wind direction and the current (approach) initial field. */
Field build(const WINDSGeneralData &wind);

/** Speed factor of the background at (x, y) in layer k: 1 outside dense districts and above z_b. */
double factor(const Field &field, const WINDSGeneralData &wind, double x, double y, int k);

/** Scale u0 and v0 by the factor on every face. */
void apply(WINDSGeneralData &wind, const Field &field);
}  // namespace district_background
