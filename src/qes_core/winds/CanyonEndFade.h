// SPDX-License-Identifier: GPL-3.0-only
#pragma once
/** @file CanyonEndFade.h
 * @brief Fade the street-canyon zone towards the field it replaced at the canyon's open ends.
 *
 * The canyon zone overwrites every face of a qualifying ray with along-canyon flow plus a cross
 * vortex 4(x/s)(1 - x/s) of width s; where the neighbouring ray does not qualify the field drops
 * back to the wake it replaced. The canyon's change is weighted by w = t(2 - t), t = 2d/s < 1, else 1,
 * where d is the in-layer distance from the face to the nearest fluid cell outside the canyon: the
 * same profile as across the canyon, so the vortex does not end in less than its own radius s/2.
 * Walls are not ends. See docs/edge-diffusion.md.
 */
#include <vector>

class WINDSGeneralData;

namespace canyon_end_fade {
/** before_u/v: u0/v0 before the canyon stage. Uses canyonWidthU/V and the canyon flags (6). */
void apply(WINDSGeneralData &wind, const std::vector<float> &before_u, const std::vector<float> &before_v);
}
