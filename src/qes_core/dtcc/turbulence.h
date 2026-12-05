// SPDX-License-Identifier: GPL-3.0-only
#pragma once

// Bridge only: bindings include the QES-free wind_config.h instead.
#include "wind_config.h"
#include "api/monitor_types.h"

struct TurbulenceConfig;
class TURBGeneralData;
class WINDSGeneralData;

namespace dtcc_qes {
struct ModelInputs;
void configure_turbulence(TurbulenceConfig &, const TurbulenceSettings &);
void check_turbulence_margin(const ModelInputs &, const WINDSGeneralData &, const GridConfig &);
TurbulenceData turbulence_fields(const TURBGeneralData &, const GridConfig &);
TurbulenceData run_turbulence(TURBGeneralData &, const GridConfig &);
std::pair<TurbulenceData, std::optional<TurbulenceData>> run_turbulence_layer(
    TURBGeneralData &, const GridConfig &, int physical_layer, bool also_local);
MonitorReceptorRecord::TurbulenceSample turbulence_sample(const TURBGeneralData &, const WINDSGeneralData &,
                                                         MonitorLocation);
}
