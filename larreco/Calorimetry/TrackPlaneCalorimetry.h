////////////////////////////////////////////////////////////////////////
// Calorimetry of a reconstructed track, one result per wire plane.
//
// Extracted from Calorimetry_module.cc. No framework dependency: products
// arrive as pointers and references to data objects, detector information as
// service providers, and the charge-to-energy conversion as two callables.
////////////////////////////////////////////////////////////////////////
#ifndef LARRECO_CALORIMETRY_TRACKPLANECALORIMETRY_H
#define LARRECO_CALORIMETRY_TRACKPLANECALORIMETRY_H

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "larcorealg/Geometry/fwd.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/RecoBase/TrackHitMeta.h"

namespace detinfo {
  class DetectorClocksData;
  class DetectorPropertiesData;
}

namespace lariov {
  class ChannelStatusProvider;
}

namespace spacecharge {
  class SpaceCharge;
}

namespace calo {

  /// Settings of the track calorimetry. The defaults live in the module's FHiCL lookup.
  struct TrackPlaneCalorimetryConfig {
    bool useArea;        ///< use the hit integral as charge, otherwise the peak amplitude
    bool correctSCE;     ///< correct positions and pitches for the space charge effect
    bool flipTrack_dQdx; ///< flip track direction if significant rise of dQ/dx at the track start
    std::optional<double> notOnTrackZcut; ///< exclude trajectory points with _z_ below this [cm]
  };

  /// Converts a hit, its pitch [cm] and the track T0 into dE/dx [MeV/cm].
  using HitDEdxFunction = std::function<double(recob::Hit const&, double pitch, double T0)>;

  /// The two charge-to-energy conversions; `TrackPlaneCalorimetryConfig::useArea` picks one.
  struct HitDEdx {
    HitDEdxFunction area;
    HitDEdxFunction amplitude;
  };

  /// One entry of the track-hit association that carries a `recob::TrackHitMeta`.
  struct TrackHitPoint {
    std::size_t hitKey; ///< index of the hit in its collection
    recob::Hit const* hit;
    recob::TrackHitMeta const* meta;
  };

  /// All that is known about one track.
  struct TrackCalorimetryInput {
    std::size_t trackIndex; ///< position of the track in its collection (messages only)
    recob::Track const& track;
    std::vector<recob::Hit const*> hits; ///< hits of the track, in association order
    std::vector<std::size_t> hitKeys;    ///< for each of `hits`, its index in the hit collection

    /// For each plane, positions in `hits`; see `groupHitsByPlane()`.
    std::vector<std::vector<unsigned int>> hitsByPlane;

    /// For each of `hits`, its space points. Read only for planes with two or more hits.
    std::vector<std::vector<recob::SpacePoint const*>> spacePoints;

    /// Trajectory point of each hit. Unset if the input has no such association; the
    /// position and pitch of the hits then come from `pitchFromSpacePoints()`.
    std::optional<std::vector<TrackHitPoint>> trajectoryHits;

    double T0; ///< time of the track [ns], 0 if not known
  };

  /// Returns, for each of the `nplanes` planes, the positions in `hits` of the hits on it.
  std::vector<std::vector<unsigned int>> groupHitsByPlane(
    std::vector<recob::Hit const*> const& hits,
    std::size_t nplanes);

  /// Calorimetry of one track on plane `ipl`.
  anab::Calorimetry calorimetryForPlane(TrackPlaneCalorimetryConfig const& cfg,
                                        TrackCalorimetryInput const& input,
                                        unsigned int ipl,
                                        detinfo::DetectorClocksData const& clock_data,
                                        detinfo::DetectorPropertiesData const& det_prop,
                                        geo::GeometryCore const& geom,
                                        geo::WireReadoutGeom const& wireReadoutGeom,
                                        lariov::ChannelStatusProvider const& channelStatus,
                                        spacecharge::SpaceCharge const& sce,
                                        HitDEdx const& hitDEdx);

  /// Calorimetry of one track: one element for each plane in `input.hitsByPlane`, in order.
  std::vector<anab::Calorimetry> calorimetryForTrack(
    TrackPlaneCalorimetryConfig const& cfg,
    TrackCalorimetryInput const& input,
    detinfo::DetectorClocksData const& clock_data,
    detinfo::DetectorPropertiesData const& det_prop,
    geo::GeometryCore const& geom,
    geo::WireReadoutGeom const& wireReadoutGeom,
    lariov::ChannelStatusProvider const& channelStatus,
    spacecharge::SpaceCharge const& sce,
    HitDEdx const& hitDEdx);

  /**
   * @brief Position and pitch of a hit, from a fit to the nearest space points.
   * @param[out] xyz3d position of the hit (three elements) [cm]
   * @param[out] pitch track pitch at the hit [cm], -1 if it could not be found
   *
   * Used when there is no trajectory point for the hits. The space points of all hits on
   * the plane are given as parallel vectors: position (`trkx`, `trky`, `trkz`), wire number
   * of the hit (`trkw`) and _x_ from the hit time (`trkx0`).
   *
   * Not safe to run concurrently: it fits with ROOT's `TGraph::Fit()` and named functions.
   */
  void pitchFromSpacePoints(TrackPlaneCalorimetryConfig const& cfg,
                            detinfo::DetectorPropertiesData const& det_prop,
                            geo::WireReadoutGeom const& wireReadoutGeom,
                            spacecharge::SpaceCharge const& sce,
                            recob::Hit const& hit,
                            std::vector<double> const& trkx,
                            std::vector<double> const& trky,
                            std::vector<double> const& trkz,
                            std::vector<double> const& trkw,
                            std::vector<double> const& trkx0,
                            double* xyz3d,
                            double& pitch,
                            double TickT0);

} // namespace calo

#endif // LARRECO_CALORIMETRY_TRACKPLANECALORIMETRY_H
