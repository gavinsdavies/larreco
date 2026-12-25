////////////////////////////////////////////////////////////////////////
// \file ShowerCalorimetryAlg.h
//
// \brief Calorimetry of one reconstructed shower, plane by plane.
//        Extracted from ShowerCalorimetry_module.cc; no framework dependency.
//
////////////////////////////////////////////////////////////////////////
#ifndef CALO_SHOWERCALORIMETRYALG_H
#define CALO_SHOWERCALORIMETRYALG_H

#include "larcorealg/Geometry/fwd.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"

#include <cstddef>
#include <functional>
#include <vector>

namespace recob {
  class Hit;
  class Shower;
  class SpacePoint;
}

namespace spacecharge {
  class SpaceCharge;
}

namespace calo {

  struct ShowerCalorimetryConfig {
    bool correctSCE; ///< correct pitch and position for space charge, if the provider enables it
  };

  /// dE/dx [MeV/cm] of a hit, given the pitch [cm]
  using HitdEdxFunction = std::function<double(recob::Hit const& hit, double pitch)>;

  /**
   * @brief Returns the calorimetry of one shower: one object per readout plane, in plane order
   * @param cfg algorithm configuration
   * @param shower the shower
   * @param hits the hits of the shower
   * @param hitKeys for each entry of `hits`, its index in the original hit collection
   * @param spacePoints for each entry of `hits`, its space point, or null if it has none
   * @param wireReadoutGeom wire readout geometry
   * @param sce space charge provider
   * @param hitdEdx dE/dx from the area of a hit
   *
   * `hits`, `hitKeys` and `spacePoints` must have the same size, and no entry of `hits` may be
   * null. Every plane gets an object, also when it has no hits. A hit without a space point keeps
   * its place and its key, with the other quantities left at 0.
   */
  std::vector<anab::Calorimetry> computeShowerCalorimetry(
    ShowerCalorimetryConfig const& cfg,
    recob::Shower const& shower,
    std::vector<recob::Hit const*> const& hits,
    std::vector<std::size_t> const& hitKeys,
    std::vector<recob::SpacePoint const*> const& spacePoints,
    geo::WireReadoutGeom const& wireReadoutGeom,
    spacecharge::SpaceCharge const& sce,
    HitdEdxFunction const& hitdEdx);

} // namespace calo

#endif // CALO_SHOWERCALORIMETRYALG_H
