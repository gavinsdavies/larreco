/**
 * @file   test/Calorimetry/GnocchiCalorimetryTestHelpers.h
 * @brief  Hand-built inputs and fakes shared by the GnocchiCalorimetry algorithm tests.
 */
#ifndef TEST_CALORIMETRY_GNOCCHICALORIMETRYTESTHELPERS_H
#define TEST_CALORIMETRY_GNOCCHICALORIMETRYTESTHELPERS_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_vectors.h"
#include "lardataalg/DetectorInfo/DetectorProperties.h"
#include "lardataalg/DetectorInfo/DetectorPropertiesData.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/RecoBase/TrackHitMeta.h"
#include "larevt/SpaceCharge/SpaceCharge.h"
#include "larreco/Calorimetry/GnocchiCalorimetryAlg.h"

namespace gnocchitest {

  /// All switches off, cryostat 0, X sign +1.
  inline calo::gnocchi::Config makeConfig(unsigned method)
  {
    return calo::gnocchi::Config{method, false, false, false, 0u, 1.f};
  }

  // The algorithm reads these hit fields: StartTick, EndTick, PeakTime, PeakAmplitude,
  // ROISummedADC, Integral, View (GetPitch only) and WireID. The rest are fixed.
  struct HitSpec {
    unsigned tpc = 0;
    unsigned plane = 0;
    unsigned wire = 0;
    int startTick = 100;
    int endTick = 120;
    float peakTime = 110.f;
    float amplitude = 1.f;
    float roiSummedADC = 2.f;
    float integral = 3.f;
    geo::View_t view = geo::kUnknown;
  };

  inline HitSpec onPlane(unsigned plane, unsigned wire, float integral)
  {
    HitSpec spec;
    spec.plane = plane;
    spec.wire = wire;
    spec.integral = integral;
    return spec;
  }

  inline recob::Hit makeHit(HitSpec const& s)
  {
    return recob::Hit(0, // channel
                      s.startTick,
                      s.endTick,
                      s.peakTime,
                      1.f, // sigma peak time
                      1.f, // RMS
                      s.amplitude,
                      1.f, // sigma amplitude
                      s.roiSummedADC,
                      9999.f, // hit summed ADC: not read, so visibly different
                      s.integral,
                      1.f, // sigma integral
                      1,   // multiplicity
                      0,   // local index
                      1.f, // goodness of fit
                      1,   // degrees of freedom
                      s.view,
                      geo::kCollection,
                      geo::WireID(0u, s.tpc, s.plane, s.wire));
  }

  /// The hits of one track with their metadata and product keys.
  struct TrackHits {
    std::vector<recob::Hit> hitStore;
    std::vector<recob::TrackHitMeta> metaStore;
    std::vector<std::size_t> keys;

    void add(HitSpec const& spec, unsigned point, std::size_t key = 0)
    {
      hitStore.push_back(makeHit(spec));
      metaStore.emplace_back(point);
      keys.push_back(key);
    }

    std::vector<recob::Hit const*> hits() const
    {
      std::vector<recob::Hit const*> out;
      for (auto const& hit : hitStore)
        out.push_back(&hit);
      return out;
    }

    std::vector<recob::TrackHitMeta const*> thms() const
    {
      std::vector<recob::TrackHitMeta const*> out;
      for (auto const& meta : metaStore)
        out.push_back(&meta);
      return out;
    }
  };

  /**
   * A track through `points`, with the same direction at every point. The momenta are
   * flagged as absent, so DirectionAtPoint() returns `direction` exactly as given.
   * The points listed in `noPoint` are flagged as invalid.
   */
  inline recob::Track makeTrack(std::vector<geo::Point_t> points,
                                geo::Vector_t const& direction,
                                std::vector<std::size_t> const& noPoint = {})
  {
    std::vector<geo::Vector_t> momenta(points.size(), direction);
    std::vector<recob::TrajectoryPointFlags> flags(points.size());
    for (std::size_t const i : noPoint) {
      flags.at(i) =
        recob::TrajectoryPointFlags(recob::TrajectoryPointFlags::InvalidHitIndex,
                                    recob::TrajectoryPointFlags::flag::NoPoint);
    }
    return recob::Track(std::move(points),
                        std::move(momenta),
                        std::move(flags),
                        false, // hasMomenta
                        13,    // PDG ID
                        1.f,   // chi2
                        1,     // degrees of freedom
                        recob::tracking::SMatrixSym55{},
                        recob::tracking::SMatrixSym55{},
                        1); // track ID
  }

  /// Offset = constant + slope * coordinate, separately for each coordinate.
  struct LinearOffset {
    geo::Vector_t constant{};
    geo::Vector_t slope{};

    geo::Vector_t at(geo::Point_t const& p) const
    {
      return geo::Vector_t{constant.X() + slope.X() * p.X(),
                           constant.Y() + slope.Y() * p.Y(),
                           constant.Z() + slope.Z() * p.Z()};
    }
  };

  /// Space charge provider with settable switches and offsets; records what was asked.
  class FakeSpaceCharge : public spacecharge::SpaceCharge {
  public:
    bool calSpatial = false;
    bool simEfield = false;
    bool calEfield = false;
    LinearOffset posOffset;    ///< returned by GetPosOffsets
    LinearOffset calPosOffset; ///< returned by GetCalPosOffsets
    geo::Vector_t efieldOffset{};
    geo::Vector_t calEfieldOffset{};

    mutable std::vector<geo::Point_t> posQueries;
    mutable std::vector<geo::Point_t> calPosQueries;
    mutable std::vector<int> calPosTPCs;
    mutable std::vector<geo::Point_t> efieldQueries;

    bool EnableSimSpatialSCE() const override { return false; }
    bool EnableSimEfieldSCE() const override { return simEfield; }
    bool EnableCorrSCE() const override { return false; }
    bool EnableCalSpatialSCE() const override { return calSpatial; }
    bool EnableCalEfieldSCE() const override { return calEfield; }

    geo::Vector_t GetPosOffsets(geo::Point_t const& point) const override
    {
      posQueries.push_back(point);
      return posOffset.at(point);
    }
    geo::Vector_t GetEfieldOffsets(geo::Point_t const& point) const override
    {
      efieldQueries.push_back(point);
      return efieldOffset;
    }
    geo::Vector_t GetCalPosOffsets(geo::Point_t const& point, int const& tpc) const override
    {
      calPosQueries.push_back(point);
      calPosTPCs.push_back(tpc);
      return calPosOffset.at(point);
    }
    geo::Vector_t GetCalEfieldOffsets(geo::Point_t const&, int const&) const override
    {
      return calEfieldOffset;
    }
  };

  /**
   * Detector properties for GetEfield(). The algorithm calls only
   * DetectorPropertiesData::Efield(), which forwards to DetectorProperties::Efield().
   * The other methods exist only because the base class is abstract.
   */
  class FakeDetectorProperties : public detinfo::DetectorProperties {
  public:
    explicit FakeDetectorProperties(double efield) : fEfield(efield) {}

    detinfo::DetectorPropertiesData data() const
    {
      return detinfo::DetectorPropertiesData(*this, 0., {}, {});
    }

    double Efield(unsigned int) const override { return fEfield; }
    double DriftVelocity(double, double) const override { return 0.; }
    double BirksCorrection(double) const override { return 0.; }
    double BirksCorrection(double, double) const override { return 0.; }
    double ModBoxCorrection(double) const override { return 0.; }
    double ModBoxCorrection(double, double) const override { return 0.; }
    double ElectronLifetime() const override { return 0.; }
    using detinfo::DetectorProperties::Density;
    double Density(double) const override { return 0.; }
    double Temperature() const override { return 0.; }
    double Eloss(double, double, double) const override { return 0.; }
    double ElossVar(double, double) const override { return 0.; }
    double ElectronsToADC() const override { return 0.; }
    unsigned int NumberTimeSamples() const override { return 0; }
    unsigned int ReadOutWindowSize() const override { return 0; }
    double TimeOffsetU() const override { return 0.; }
    double TimeOffsetV() const override { return 0.; }
    double TimeOffsetZ() const override { return 0.; }
    bool SimpleBoundary() const override { return false; }
    detinfo::DetectorPropertiesData DataFor(detinfo::DetectorClocksData const&) const override
    {
      return data();
    }

  private:
    double fEfield;
  };

} // namespace gnocchitest

#endif // TEST_CALORIMETRY_GNOCCHICALORIMETRYTESTHELPERS_H
