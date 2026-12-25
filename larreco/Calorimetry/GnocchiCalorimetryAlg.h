/**
 * @file   larreco/Calorimetry/GnocchiCalorimetryAlg.h
 * @brief  Calorimetry of one track from its hits, without framework dependencies.
 * @see    larreco/Calorimetry/GnocchiCalorimetry_module.cc
 *
 * Extracted from the GnocchiCalorimetry module by Gray Putnam (grayputnam@uchicago.edu).
 */
#ifndef LARRECO_CALORIMETRY_GNOCCHICALORIMETRYALG_H
#define LARRECO_CALORIMETRY_GNOCCHICALORIMETRYALG_H

#include "larcorealg/Geometry/fwd.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_vectors.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"

#include <cstddef>
#include <functional>
#include <utility>
#include <vector>

namespace detinfo {
  class DetectorPropertiesData;
}

namespace recob {
  class Hit;
  class Track;
  class TrackHitMeta;
}

namespace spacecharge {
  class SpaceCharge;
}

namespace calo::gnocchi {

  /// Method used to extract charge from a hit.
  enum ChargeMethod : unsigned {
    cmAmplitude = 0,
    cmIntegral = 1,
    cmSummedADC = 2,
    cmSummedIntegral = 3,
  };

  /// Settings read by the algorithm, named after the module's FHiCL parameters.
  struct Config {
    unsigned ChargeMethod;
    bool FieldDistortion;
    bool FieldDistortionEfield;
    bool TrackIsFieldDistortionCorrected;
    unsigned Cryostat;
    float FieldDistortionCorrectionXSign;
  };

  /// Index of the hit to use, and indices of the other hits on the same snippet.
  using OrganizedHits = std::pair<unsigned, std::vector<unsigned>>;

  /// Returns dQ/dx with the detector response normalized out.
  using NormalizeFunction = std::function<double(double dQdx,
                                                 recob::Hit const& hit,
                                                 geo::Point_t const& location,
                                                 geo::Vector_t const& direction,
                                                 double t0)>;

  /// Returns dE/dx for a normalized dQ/dx; `phi` is in degrees.
  using DEdxFunction = std::function<
    double(double dQdx, double time, unsigned int plane, double T0, double EField, double phi)>;

  /// Whether a hit has a usable point on the track. Only such hits are read.
  bool HitIsValid(const recob::TrackHitMeta* thm, const recob::Track& track);

  /// Groups the valid hits by plane: one entry per hit, or per snippet, depending on ChargeMethod.
  std::vector<std::vector<OrganizedHits>> OrganizeHits(
    Config const& cfg,
    const std::vector<recob::Hit const*>& hits,
    const std::vector<const recob::TrackHitMeta*>& thms,
    const recob::Track& track,
    unsigned nplanes);

  double GetCharge(Config const& cfg,
                   const recob::Hit& hit,
                   const std::vector<recob::Hit const*>& sharedHits);

  geo::Point_t WireToTrajectoryPosition(Config const& cfg,
                                        const geo::Point_t& loc,
                                        const geo::TPCID& tpc,
                                        spacecharge::SpaceCharge const* sce);

  geo::Point_t TrajectoryToWirePosition(Config const& cfg,
                                        const geo::Point_t& loc,
                                        const geo::TPCID& tpc,
                                        geo::GeometryCore const& geom,
                                        spacecharge::SpaceCharge const* sce);

  double GetPitch(Config const& cfg,
                  const recob::Track& track,
                  const recob::Hit& hit,
                  const recob::TrackHitMeta* meta,
                  geo::GeometryCore const& geom,
                  geo::WireReadoutGeom const& wireReadoutGeom,
                  spacecharge::SpaceCharge const* sce);

  double GetEfield(Config const& cfg,
                   const detinfo::DetectorPropertiesData& dprop,
                   const recob::Track& track,
                   const recob::Hit& hit,
                   const recob::TrackHitMeta* meta,
                   spacecharge::SpaceCharge const* sce);

  /**
   * @brief Computes the calorimetry of one track.
   * @param hits hits of the track; entries that fail HitIsValid() are not read and may be null
   * @param hitKeys index of each hit in its data product, stored as the trajectory point index
   * @param thms metadata of each hit, parallel to `hits`
   * @param T0 time of the track, passed to `normalize` and `calc_dEdx`
   * @param nplanes number of planes
   * @param sce space charge provider; may be null only if no hit passes HitIsValid()
   * @param normalize called once per used hit, in plane then hit order
   * @param calc_dEdx called once per used hit, right after `normalize`
   * @return one object per plane, in plane order; bogus values for planes with fewer than two hits
   */
  std::vector<anab::Calorimetry> MakeTrackCalorimetry(
    Config const& cfg,
    const recob::Track& track,
    const std::vector<recob::Hit const*>& hits,
    const std::vector<std::size_t>& hitKeys,
    const std::vector<const recob::TrackHitMeta*>& thms,
    double T0,
    unsigned nplanes,
    const detinfo::DetectorPropertiesData& det_prop,
    geo::GeometryCore const& geom,
    geo::WireReadoutGeom const& wireReadoutGeom,
    spacecharge::SpaceCharge const* sce,
    NormalizeFunction const& normalize,
    DEdxFunction const& calc_dEdx);

} // namespace calo::gnocchi

#endif // LARRECO_CALORIMETRY_GNOCCHICALORIMETRYALG_H
