/**
 * @file   test/Calorimetry/GnocchiCalorimetryAlgGeometry_test.cc
 * @brief  Characterization tests of the calo::gnocchi functions that take a geometry.
 *
 * Expected values are traced from GnocchiCalorimetry_module.cc at larreco v11_00_03;
 * "L123" in a comment is a line of that file. Tests whose names end in `_issueN` pin
 * suspected pre-existing issue N of the migration notes; `_quirk` marks an oddity that
 * the notes do not list.
 *
 * The geometry is the "standard" LArTPC detector shipped with larcorealg
 * (LArTPCdetector.gdml, found through FW_SEARCH_PATH), with the standard wire readout:
 * one TPC drifting towards -x; planes 0 and 1 are induction planes with wires at 30
 * degrees to the z axis (one each way), plane 2 has vertical wires; 0.3 cm wire pitch.
 */

#define BOOST_TEST_MODULE (GnocchiCalorimetryAlgGeometry_test)
#include "boost/test/unit_test.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "GnocchiCalorimetryTestHelpers.h"

#include "fhiclcpp/ParameterSet.h"
#include "larcorealg/Geometry/GeoObjectSorterStandard.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/PlaneGeo.h"
#include "larcorealg/Geometry/StandaloneGeometrySetup.h"
#include "larcorealg/Geometry/TPCGeo.h"
#include "larcorealg/Geometry/WireReadoutGeom.h"

using namespace gnocchitest;

namespace {

  //----------------------------------------------------------------------------
  // Geometry

  struct Detector {
    std::unique_ptr<geo::GeometryCore> geom;
    std::unique_ptr<geo::WireReadoutGeom> readout;
  };

  Detector const& detector()
  {
    // Never destroyed, so that ROOT's geometry manager is not torn down during static
    // destruction.
    static Detector const* const instance = [] {
      auto const pset = fhicl::ParameterSet::make(std::string{R"(
        SurfaceY: 200.0
        Name: "lartpcdetector"
        GDML: "LArTPCdetector.gdml"
        ROOT: "LArTPCdetector.gdml"
        SortingParameters: { tool_type: GeoObjectSorterStandard }
      )"});
      auto* det = new Detector;
      det->geom = lar::standalone::SetupGeometry<geo::GeoObjectSorterStandard>(pset);
      det->readout = lar::standalone::SetupReadout({}, det->geom.get());
      return det;
    }();
    return *instance;
  }

  geo::PlaneGeo const& planeGeo(unsigned plane)
  {
    return detector().readout->Plane(geo::PlaneID{0, 0, plane});
  }

  double wirePitch(unsigned plane)
  {
    return planeGeo(plane).WirePitch();
  }

  /// A hit with the view of its plane, which GetPitch() uses to find the wire angle.
  HitSpec spec(unsigned plane, unsigned wire, float integral)
  {
    HitSpec s = onPlane(plane, wire, integral);
    s.view = planeGeo(plane).View();
    return s;
  }

  //----------------------------------------------------------------------------
  // Comparisons. Only computed values come here; stored ones are float, hence 1e-5.

  void checkClose(double actual, double expected)
  {
    BOOST_CHECK_SMALL(actual - expected, 1e-5 * std::max(1., std::abs(expected)));
  }

  void checkPoint(geo::Point_t const& actual, geo::Point_t const& expected)
  {
    checkClose(actual.X(), expected.X());
    checkClose(actual.Y(), expected.Y());
    checkClose(actual.Z(), expected.Z());
  }

  void checkVector(geo::Vector_t const& actual, geo::Vector_t const& expected)
  {
    checkClose(actual.X(), expected.X());
    checkClose(actual.Y(), expected.Y());
    checkClose(actual.Z(), expected.Z());
  }

  void checkValues(std::vector<float> const& actual, std::vector<double> const& expected)
  {
    BOOST_TEST_REQUIRE(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i) {
      BOOST_TEST_CONTEXT("element " << i) { checkClose(actual[i], expected[i]); }
    }
  }

  void checkKeys(std::vector<std::size_t> const& actual, std::vector<std::size_t> const& expected)
  {
    BOOST_TEST_REQUIRE(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i)
      BOOST_TEST(actual[i] == expected[i]);
  }

  void checkPlaneID(anab::Calorimetry const& calo, unsigned plane, unsigned cryostat)
  {
    // L282-285: the TPC is always 0 and the cryostat comes from the configuration.
    BOOST_TEST(calo.PlaneID().Plane == plane);
    BOOST_TEST(calo.PlaneID().TPC == 0u);
    BOOST_TEST(calo.PlaneID().Cryostat == cryostat);
    BOOST_TEST(calo.PlaneID().isValid);
  }

  void checkBogus(anab::Calorimetry const& calo, unsigned plane, unsigned cryostat)
  {
    // L411-412: util::kBogusD for the two scalars, every vector empty.
    BOOST_TEST(calo.KineticEnergy() == -999.f);
    BOOST_TEST(calo.Range() == -999.f);
    BOOST_TEST(calo.dEdx().empty());
    BOOST_TEST(calo.dQdx().empty());
    BOOST_TEST(calo.ResidualRange().empty());
    BOOST_TEST(calo.DeadWireResRC().empty());
    BOOST_TEST(calo.TrkPitchVec().empty());
    BOOST_TEST(calo.XYZ().empty());
    BOOST_TEST(calo.TpIndices().empty());
    BOOST_TEST(calo.Efield().empty());
    BOOST_TEST(calo.Phi().empty());
    checkPlaneID(calo, plane, cryostat);
  }

  //----------------------------------------------------------------------------
  // Recording stand-ins for the normalization and dE/dx callables

  struct NormalizeCall {
    double dQdx;
    recob::Hit const* hit;
    geo::Point_t location;
    geo::Vector_t direction;
    double t0;
  };

  struct DEdxCall {
    double dQdx;
    double time;
    unsigned int plane;
    double t0;
    double efield;
    double phi;
  };

  struct Callbacks {
    std::vector<NormalizeCall> normalized;
    std::vector<DEdxCall> converted;
    std::string sequence;            ///< 'n' and 'e' in call order
    std::vector<double> dEdxResults; ///< if not empty, returned by call number

    /// Returns dQdx + 1, so that its use can be seen.
    calo::gnocchi::NormalizeFunction normalize()
    {
      return [this](double dQdx,
                    recob::Hit const& hit,
                    geo::Point_t const& location,
                    geo::Vector_t const& direction,
                    double t0) {
        sequence += 'n';
        normalized.push_back({dQdx, &hit, location, direction, t0});
        return dQdx + 1.;
      };
    }

    /// Returns dQdx / 10 unless dEdxResults is set.
    calo::gnocchi::DEdxFunction calc_dEdx()
    {
      return [this](
               double dQdx, double time, unsigned int plane, double t0, double efield, double phi) {
        sequence += 'e';
        converted.push_back({dQdx, time, plane, t0, efield, phi});
        if (dEdxResults.empty()) return dQdx / 10.;
        return dEdxResults.at(converted.size() - 1);
      };
    }
  };

  constexpr double kT0 = 123.5;
  constexpr double kNominalEfield = 0.5;

  /// MakeTrackCalorimetry() for three planes.
  std::vector<anab::Calorimetry> run(calo::gnocchi::Config const& cfg,
                                     recob::Track const& track,
                                     TrackHits const& input,
                                     spacecharge::SpaceCharge const* sce,
                                     Callbacks& calls)
  {
    FakeDetectorProperties const properties(kNominalEfield);
    auto const data = properties.data();
    return calo::gnocchi::MakeTrackCalorimetry(cfg,
                                               track,
                                               input.hits(),
                                               input.keys,
                                               input.thms(),
                                               kT0,
                                               3,
                                               data,
                                               *detector().geom,
                                               *detector().readout,
                                               sce,
                                               calls.normalize(),
                                               calls.calc_dEdx());
  }

  /// A unit direction with a negative x component: phi = acos(0.6).
  geo::Vector_t const kDirection{-0.6, 0., 0.8};
  double const kPhi = std::acos(0.6) * 180. / M_PI;

  /// The point at distance s along kDirection from (50, 10, 100).
  geo::Point_t point(double s)
  {
    return geo::Point_t{50. - 0.6 * s, 10., 100. + 0.8 * s};
  }

  /// Trajectory points at s = 0, 1, 3 and 4 (point indices 0 to 3).
  recob::Track slantedTrack()
  {
    return makeTrack({point(0), point(1), point(3), point(4)}, kDirection);
  }

  double pitchFor(calo::gnocchi::Config const& cfg,
                  unsigned plane,
                  geo::Vector_t const& direction,
                  spacecharge::SpaceCharge const& sce)
  {
    auto const track = makeTrack({{50., 10., 100.}, {50., 10., 101.}}, direction);
    auto const hit = makeHit(spec(plane, 0, 1.f));
    recob::TrackHitMeta const meta(0u);
    return calo::gnocchi::GetPitch(
      cfg, track, hit, &meta, *detector().geom, *detector().readout, &sce);
  }

  calo::gnocchi::Config distortionConfig(bool corrected)
  {
    auto cfg = makeConfig(1);
    cfg.FieldDistortion = true;
    cfg.TrackIsFieldDistortionCorrected = corrected;
    return cfg;
  }

} // namespace

//------------------------------------------------------------------------------
// The fixture itself

BOOST_AUTO_TEST_CASE(fixture_geometry_is_as_assumed)
{
  // If this fails, the expected values of the other cases do not apply.
  BOOST_TEST_REQUIRE(detector().readout->Nplanes() == 3u);
  BOOST_TEST(detector().geom->TPC(geo::TPCID{0, 0}).DriftDir().X() == -1.);
  for (unsigned const plane : {0u, 1u, 2u}) {
    BOOST_TEST_CONTEXT("plane " << plane) { BOOST_CHECK_SMALL(wirePitch(plane) - 0.3, 1e-4); }
  }
  BOOST_TEST(planeGeo(0).View() != planeGeo(1).View());
  checkClose(std::abs(planeGeo(0).GetIncreasingWireDirection().Z()), 0.5);
  checkClose(std::abs(planeGeo(1).GetIncreasingWireDirection().Z()), 0.5);
  checkClose(std::abs(planeGeo(2).GetIncreasingWireDirection().Z()), 1.);
}

//------------------------------------------------------------------------------
// TrajectoryToWirePosition

BOOST_AUTO_TEST_CASE(trajectory_to_wire_does_nothing_when_either_switch_is_off)
{
  // L575: needs both EnableCalSpatialSCE and FieldDistortion.
  FakeSpaceCharge serviceOff;
  serviceOff.posOffset.constant = {1., 2., 3.};
  FakeSpaceCharge serviceOn;
  serviceOn.calSpatial = true;
  serviceOn.posOffset.constant = {1., 2., 3.};

  checkPoint(calo::gnocchi::TrajectoryToWirePosition(distortionConfig(false),
                                                     {10., 20., 30.},
                                                     geo::TPCID{0, 0},
                                                     *detector().geom,
                                                     &serviceOff),
             {10., 20., 30.});
  checkPoint(calo::gnocchi::TrajectoryToWirePosition(makeConfig(1),
                                                     {10., 20., 30.},
                                                     geo::TPCID{0, 0},
                                                     *detector().geom,
                                                     &serviceOn),
             {10., 20., 30.});
  BOOST_TEST(serviceOff.posQueries.empty());
  BOOST_TEST(serviceOn.posQueries.empty());
}

BOOST_AUTO_TEST_CASE(trajectory_to_wire_applies_position_offsets_with_the_drift_sign)
{
  // L577: corr = drift direction x = -1. L579 uses GetPosOffsets, not the calibration
  // offsets. L581: x + (-1) * sign * 1; L582-583 add y and z.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset.constant = {1., 2., 3.};
  sce.calPosOffset.constant = {100., 100., 100.};

  auto cfg = distortionConfig(false);
  checkPoint(calo::gnocchi::TrajectoryToWirePosition(
               cfg, {10., 20., 30.}, geo::TPCID{0, 0}, *detector().geom, &sce),
             {9., 22., 33.});
  cfg.FieldDistortionCorrectionXSign = -1.f;
  checkPoint(calo::gnocchi::TrajectoryToWirePosition(
               cfg, {10., 20., 30.}, geo::TPCID{0, 0}, *detector().geom, &sce),
             {11., 22., 33.});

  BOOST_TEST_REQUIRE(sce.posQueries.size() == 2u);
  checkPoint(sce.posQueries[0], {10., 20., 30.});
  BOOST_TEST(sce.calPosQueries.empty());
}

//------------------------------------------------------------------------------
// GetPitch

BOOST_AUTO_TEST_CASE(pitch_on_vertical_wires_is_wire_pitch_over_z_direction)
{
  // L627: angle to vertical is 0, so cosgamma = |dir.Z|; L629 then L637 gives a length of
  // wirePitch / 0.8 along the unit direction. The sign of the direction does not matter.
  FakeSpaceCharge const off;
  auto const cfg = makeConfig(1);
  double const expected = wirePitch(2) / 0.8;
  checkClose(pitchFor(cfg, 2, {0.6, 0., 0.8}, off), expected);
  checkClose(pitchFor(cfg, 2, {-0.6, 0., -0.8}, off), expected);
  checkClose(pitchFor(cfg, 2, {0., 0.6, 0.8}, off), expected);
}

BOOST_AUTO_TEST_CASE(pitch_on_induction_planes_uses_the_wire_angle_of_the_view)
{
  // L596-597 and L627: cosgamma is the projection of the direction on the in-plane
  // normal of the wires. For direction z it is 0.5 on both induction planes. For
  // (0, 0.6, 0.8) it is |0.4 +- 0.6 * sqrt(3)/2|, one sign for each plane.
  FakeSpaceCharge const off;
  auto const cfg = makeConfig(1);
  for (unsigned const plane : {0u, 1u}) {
    BOOST_TEST_CONTEXT("plane " << plane)
    {
      checkClose(pitchFor(cfg, plane, {0., 0., 1.}, off), 2. * wirePitch(plane));
      geo::Vector_t const direction{0., 0.6, 0.8};
      double const projection =
        std::abs(direction.Dot(planeGeo(plane).GetIncreasingWireDirection()));
      checkClose(pitchFor(cfg, plane, direction, off), wirePitch(plane) / projection);
    }
  }
  double const p0 = wirePitch(0) / pitchFor(cfg, 0, {0., 0.6, 0.8}, off);
  double const p1 = wirePitch(1) / pitchFor(cfg, 1, {0., 0.6, 0.8}, off);
  checkClose(std::max(p0, p1), 0.4 + 0.3 * std::sqrt(3.));
  checkClose(std::min(p0, p1), 0.3 * std::sqrt(3.) - 0.4);
}

BOOST_AUTO_TEST_CASE(track_along_the_drift_has_zero_pitch_issue5)
{
  // L627-629: cosgamma is exactly 0, so the pitch on the wires stays 0 and L637 is 0.
  FakeSpaceCharge const off;
  for (unsigned const plane : {0u, 1u, 2u}) {
    BOOST_TEST_CONTEXT("plane " << plane)
    {
      BOOST_TEST(pitchFor(makeConfig(1), plane, {1., 0., 0.}, off) == 0.);
    }
  }
}

BOOST_AUTO_TEST_CASE(pitch_of_uncorrected_track_is_stretched_by_calibration_offsets)
{
  // L624: dir is the track direction. L629: p = wp / 0.8, so p * dir = (0.75, 0, 1) wp.
  // L634-637 correct both ends with offset z = 0.5 z, giving (0.75, 0, 1.5) wp.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.calPosOffset.slope = {0., 0., 0.5};
  checkClose(pitchFor(distortionConfig(false), 2, {0.6, 0., 0.8}, sce),
             wirePitch(2) * std::sqrt(0.75 * 0.75 + 1.5 * 1.5));
  BOOST_TEST(sce.posQueries.empty());
}

BOOST_AUTO_TEST_CASE(pitch_of_corrected_track_uses_the_direction_seen_by_the_wires)
{
  // L606-619: both ends of a wire-pitch segment go through TrajectoryToWirePosition with
  // x -> x - 0.5 x (drift sign -1) and z -> 1.25 z, so the wire direction is along
  // (0.3, 0, 1). L629: p * dir = (0.3, 0, 1) wp. L632-637 then apply the calibration
  // offset z = 0.5 z to get (0.3, 0, 1.5) wp.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset.slope = {0.5, 0., 0.25};
  sce.calPosOffset.slope = {0., 0., 0.5};
  checkClose(pitchFor(distortionConfig(true), 2, {0.6, 0., 0.8}, sce),
             wirePitch(2) * std::sqrt(0.3 * 0.3 + 1.5 * 1.5));

  // L632 with L562-563: loc_w is the track point (50, 10, 100) taken to the wires, with
  // offsets (25, 0, 25) there: x = 50 - 25, z = 100 + 25. L634 queries the calibration
  // offsets for loc_w + p * dir first, then L635 for loc_w itself.
  BOOST_TEST_REQUIRE(sce.calPosQueries.size() == 2u);
  checkPoint(sce.calPosQueries[1], {25., 10., 125.});
}

BOOST_AUTO_TEST_CASE(pitch_of_corrected_track_ignores_offsets_unless_both_switches_are_on)
{
  // L606 false, and L575 and L547 false for the same reason: the pitch is wp / 0.8.
  FakeSpaceCharge sce;
  sce.posOffset.slope = {0.5, 0., 0.25};
  sce.calPosOffset.slope = {0., 0., 0.5};
  checkClose(pitchFor(distortionConfig(true), 2, {0.6, 0., 0.8}, sce), wirePitch(2) / 0.8);

  sce.calSpatial = true;
  auto cfg = distortionConfig(true);
  cfg.FieldDistortion = false;
  checkClose(pitchFor(cfg, 2, {0.6, 0., 0.8}, sce), wirePitch(2) / 0.8);
}

//------------------------------------------------------------------------------
// MakeTrackCalorimetry

BOOST_AUTO_TEST_CASE(track_without_hits_gives_a_bogus_object_per_plane)
{
  // L266 loops over every plane; L396 is false, so L411-412. The space charge provider
  // may be null and neither callable is called.
  auto cfg = makeConfig(2);
  cfg.Cryostat = 5;
  TrackHits const input;
  Callbacks calls;

  auto const out = run(cfg, slantedTrack(), input, nullptr, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  for (unsigned const plane : {0u, 1u, 2u}) {
    BOOST_TEST_CONTEXT("plane " << plane) { checkBogus(out[plane], plane, 5); }
  }
  BOOST_TEST(calls.sequence.empty());
}

BOOST_AUTO_TEST_CASE(track_with_only_invalid_hits_gives_bogus_objects)
{
  // L452: invalid entries are dropped before the hit is read, so null pointers are safe.
  TrackHits input;
  input.add(spec(2, 1, 10.f), static_cast<unsigned>(INT_MAX));
  input.add(spec(2, 2, 10.f), 99);
  std::vector<recob::Hit const*> const nullHits(2, nullptr);
  FakeDetectorProperties const properties(kNominalEfield);
  auto const data = properties.data();
  Callbacks calls;

  auto const out = calo::gnocchi::MakeTrackCalorimetry(makeConfig(1),
                                                       slantedTrack(),
                                                       nullHits,
                                                       input.keys,
                                                       input.thms(),
                                                       kT0,
                                                       3,
                                                       data,
                                                       *detector().geom,
                                                       *detector().readout,
                                                       nullptr,
                                                       calls.normalize(),
                                                       calls.calc_dEdx());

  BOOST_TEST_REQUIRE(out.size() == 3u);
  for (unsigned const plane : {0u, 1u, 2u}) {
    BOOST_TEST_CONTEXT("plane " << plane) { checkBogus(out[plane], plane, 0); }
  }
  BOOST_TEST(calls.sequence.empty());
}

BOOST_AUTO_TEST_CASE(per_hit_method_fills_each_plane_and_calls_in_plane_then_hit_order)
{
  // Method 1. Plane 0 has one hit, plane 1 none, plane 2 three (input entries 0, 2, 3 at
  // s = 0, 1, 3).
  TrackHits input;
  auto const add = [&input](unsigned plane, float charge, float time, unsigned pt, unsigned key) {
    HitSpec s = spec(plane, static_cast<unsigned>(input.keys.size()), charge);
    s.peakTime = time;
    input.add(s, pt, key);
  };
  add(2, 30.f, 1000.f, 0, 100);
  add(0, 12.f, 1001.f, 1, 5);
  add(2, 60.f, 1002.f, 1, 7);
  add(2, 90.f, 1003.f, 2, 42);
  FakeSpaceCharge const off;
  Callbacks calls;

  auto const out = run(makeConfig(1), slantedTrack(), input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  // Plane 0: one hit, so L396 is false and the object is bogus. Plane 1: no hit.
  checkBogus(out[0], 0, 0);
  checkBogus(out[1], 1, 0);

  // L627-637: pitch = wire pitch / |dir.Z| = wp / 0.8 on plane 2.
  double const pitch = wirePitch(2) / 0.8;
  // L312 then L315: stored dQdx = charge / pitch, normalized (+1); L323: dEdx = that / 10.
  std::vector<double> const dQdx{30. / pitch + 1., 60. / pitch + 1., 90. / pitch + 1.};
  std::vector<double> const dEdx{dQdx[0] / 10., dQdx[1] / 10., dQdx[2] / 10.};
  auto const& calo = out[2];
  checkPlaneID(calo, 2, 0);
  checkValues(calo.dQdx(), dQdx);
  checkValues(calo.dEdx(), dEdx);
  checkValues(calo.TrkPitchVec(), {pitch, pitch, pitch});
  checkValues(calo.Efield(), {kNominalEfield, kNominalEfield, kNominalEfield});
  // L310: abs() of the negative x component.
  checkValues(calo.Phi(), {kPhi, kPhi, kPhi});
  // L352: sum of dEdx * pitch.
  checkClose(calo.KineticEnergy(), (dEdx[0] + dEdx[1] + dEdx[2]) * pitch);
  // L342-345 lengths {0, 1, 2}; L369 range 3. L374-376: 0 + 1 < 4 + 3, downstream, so
  // L380-382 give {4, 3, 1}.
  checkClose(calo.Range(), 3.);
  checkValues(calo.ResidualRange(), {4., 3., 1.});
  BOOST_TEST(calo.DeadWireResRC().empty()); // never filled
  BOOST_TEST_REQUIRE(calo.XYZ().size() == 3u);
  checkPoint(calo.XYZ()[0], point(0));
  checkPoint(calo.XYZ()[1], point(1));
  checkPoint(calo.XYZ()[2], point(3));
  // L363: the hit's key.
  checkKeys(calo.TpIndices(), {100, 7, 42});

  // L266 and L288: the plane 0 hit is processed first, then plane 2 in input order, each
  // with Normalize (L315) before dE/dx (L323). The single plane 0 hit is still processed.
  BOOST_TEST(calls.sequence == "nenenene");
  BOOST_TEST_REQUIRE(calls.normalized.size() == 4u);
  BOOST_TEST_REQUIRE(calls.converted.size() == 4u);
  unsigned const order[] = {1, 0, 2, 3};
  unsigned const planes[] = {0, 2, 2, 2};
  double const times[] = {1001., 1000., 1002., 1003.};
  double const along[] = {1., 0., 1., 3.};
  double const charges[] = {12., 30., 60., 90.};
  for (unsigned k = 0; k < 4; ++k) {
    BOOST_TEST_CONTEXT("call " << k)
    {
      auto const& normalized = calls.normalized[k];
      auto const& converted = calls.converted[k];
      // plane 0: |dir . n| = 0.8 * 0.5
      double const raw = charges[k] / (wirePitch(planes[k]) / (planes[k] == 0 ? 0.4 : 0.8));
      checkClose(normalized.dQdx, raw);
      BOOST_TEST(normalized.hit == &input.hitStore[order[k]]);
      checkPoint(normalized.location, point(along[k]));
      checkVector(normalized.direction, kDirection);
      BOOST_TEST(normalized.t0 == kT0);
      checkClose(converted.dQdx, raw + 1.);
      BOOST_TEST(converted.time == times[k]);
      BOOST_TEST(converted.plane == planes[k]);
      BOOST_TEST(converted.t0 == kT0);
      BOOST_TEST(converted.efield == kNominalEfield);
      checkClose(converted.phi, kPhi);
    }
  }
}

BOOST_AUTO_TEST_CASE(upstream_hit_order_gives_increasing_residual_range)
{
  // Hits listed at s = 3, 1, 0: lengths {0, 2, 1}. L374-376: 3 + 4 < 1 + 0 is false, so
  // L386-388 give {1, 3, 4}. Hits are not reordered along the track.
  TrackHits input;
  input.add(spec(2, 0, 10.f), 2, 0);
  input.add(spec(2, 1, 10.f), 1, 1);
  input.add(spec(2, 2, 10.f), 0, 2);
  FakeSpaceCharge const off;
  Callbacks calls;

  auto const out = run(makeConfig(1), slantedTrack(), input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  checkValues(out[2].ResidualRange(), {1., 3., 4.});
  checkClose(out[2].Range(), 3.);
  BOOST_TEST_REQUIRE(out[2].XYZ().size() == 3u);
  checkPoint(out[2].XYZ()[0], point(3));
  checkPoint(out[2].XYZ()[2], point(0));
  checkKeys(out[2].TpIndices(), {0, 1, 2});
}

BOOST_AUTO_TEST_CASE(equal_end_distances_count_as_upstream)
{
  // L374-376 use a strict "<". The two hit points are equally far from the start and from
  // the end, so L386-388 give {lengths[1] / 2, that + lengths[1]} = {1, 3}. Two hits are
  // enough for a filled object (L396).
  auto const track =
    makeTrack({{0., 0., 0.}, {1., 0., 5.}, {-1., 0., 5.}, {0., 0., 10.}}, {0., 0., 1.});
  TrackHits input;
  input.add(spec(2, 0, 10.f), 1);
  input.add(spec(2, 1, 10.f), 2);
  FakeSpaceCharge const off;
  Callbacks calls;

  auto const out = run(makeConfig(1), track, input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  checkValues(out[2].ResidualRange(), {1., 3.});
  checkClose(out[2].Range(), 2.);
}

BOOST_AUTO_TEST_CASE(tp_indices_are_hit_keys_not_trajectory_indices_issue1)
{
  // L363 stores hits[hit_index].key(); the trajectory indices here are 2 and 0.
  TrackHits input;
  input.add(spec(2, 0, 10.f), 2, 900);
  input.add(spec(2, 1, 10.f), 0, 901);
  FakeSpaceCharge const off;
  Callbacks calls;

  auto const out = run(makeConfig(1), slantedTrack(), input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  checkKeys(out[2].TpIndices(), {900, 901});
}

BOOST_AUTO_TEST_CASE(kinetic_energy_is_rounded_to_float_after_each_hit)
{
  // L268 declares a float; L352 adds each double product to it. With products 1e8, 3, 3
  // the float sum stays 1e8 (float spacing there is 8); a double sum would be stored as
  // 100000008.
  auto const track =
    makeTrack({{50., 10., 100.}, {50., 10., 101.}, {50., 10., 102.}}, {0., 0., 1.});
  TrackHits input;
  for (unsigned i = 0; i < 3; ++i)
    input.add(spec(2, i, 10.f), i);
  FakeSpaceCharge const off;
  Callbacks calls;
  double const pitch = wirePitch(2);
  calls.dEdxResults = {1e8 / pitch, 3. / pitch, 3. / pitch};

  auto const out = run(makeConfig(1), track, input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  BOOST_TEST(out[2].KineticEnergy() == 100000000.f);
}

BOOST_AUTO_TEST_CASE(range_is_summed_in_double_and_residual_range_in_float)
{
  // Lengths {0, 2^24, 1, 1}. L369 accumulates from the double 0., giving 16777218; a float
  // sum would give 16777216. Downstream: L380-382 add floats from 0.5: 1.5, 2.5, and
  // 2.5 + 2^24, which rounds to 16777218.
  auto const track = makeTrack(
    {{0., 0., 0.}, {0., 0., 16777216.}, {0., 0., 16777217.}, {0., 0., 16777218.}}, {0., 0., 1.});
  TrackHits input;
  for (unsigned i = 0; i < 4; ++i)
    input.add(spec(2, i, 10.f), i);
  FakeSpaceCharge const off;
  Callbacks calls;

  auto const out = run(makeConfig(1), track, input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  BOOST_TEST(out[2].Range() == 16777218.f);
  BOOST_TEST_REQUIRE(out[2].ResidualRange().size() == 4u);
  BOOST_TEST(out[2].ResidualRange()[0] == 16777218.f);
  BOOST_TEST(out[2].ResidualRange()[1] == 2.5f);
  BOOST_TEST(out[2].ResidualRange()[2] == 1.5f);
  BOOST_TEST(out[2].ResidualRange()[3] == 0.5f);
}

namespace {
  /// Snippet A: entries 0 and 2 (integrals 30 and 50); snippet B: entry 1 (integral 10).
  TrackHits twoSnippets()
  {
    TrackHits input;
    HitSpec first = spec(2, 4, 30.f);
    first.roiSummedADC = 300.f;
    first.peakTime = 1000.f;
    input.add(first, 0, 100);
    HitSpec other = spec(2, 5, 10.f);
    other.roiSummedADC = 200.f;
    other.peakTime = 1001.f;
    input.add(other, 2, 42);
    HitSpec larger = spec(2, 4, 50.f);
    larger.roiSummedADC = 500.f;
    larger.peakTime = 1002.f;
    input.add(larger, 1, 7);
    return input;
  }

  /// Checks what methods 2 and 3 share; `charges` are those of snippets A and B.
  void checkSnippetOutput(unsigned method, double chargeA, double chargeB)
  {
    auto const track = makeTrack(
      {{50., 10., 100.}, {50., 10., 101.}, {50., 10., 103.}}, {0., 0., 1.});
    auto const input = twoSnippets();
    FakeSpaceCharge const off;
    Callbacks calls;

    auto const out = run(makeConfig(method), track, input, &off, calls);

    // Snippet A keeps its place (first seen) but its primary is now entry 2, so location,
    // charge, time and key come from entry 2; entry 0 gets no point of its own.
    BOOST_TEST_REQUIRE(out.size() == 3u);
    auto const& calo = out[2];
    double const pitch = wirePitch(2);
    checkValues(calo.dQdx(), {chargeA / pitch + 1., chargeB / pitch + 1.});
    BOOST_TEST_REQUIRE(calo.XYZ().size() == 2u);
    checkPoint(calo.XYZ()[0], {50., 10., 101.});
    checkPoint(calo.XYZ()[1], {50., 10., 103.});
    checkKeys(calo.TpIndices(), {7, 42});
    checkClose(calo.Range(), 2.);
    BOOST_TEST_REQUIRE(calls.converted.size() == 2u);
    BOOST_TEST(calls.converted[0].time == 1002.);
    BOOST_TEST(calls.converted[1].time == 1001.);
  }
}

BOOST_AUTO_TEST_CASE(summed_adc_method_makes_one_point_per_snippet_from_the_primary_hit)
{
  // L440 and L648: ROISummedADC of the primary only (500, then 200).
  checkSnippetOutput(2, 500., 200.);
}

BOOST_AUTO_TEST_CASE(summed_integral_method_passes_the_shared_hits_to_the_charge)
{
  // L293-294 and L649-654: integrals 50 + 30 for snippet A, 10 for snippet B.
  checkSnippetOutput(3, 80., 10.);
}

BOOST_AUTO_TEST_CASE(distortion_moves_points_and_efield_but_not_the_normalization_inputs)
{
  // Uncorrected track, X sign -1, calibration offsets (1, 2, 3): L536 and L550-552 store
  // raw + (-1, 2, 3). L318-319 pass the raw trajectory point and direction to Normalize.
  // Constant offsets cancel in L637, so the pitch is wp / 0.8. L687-691 give 2.5 kV/cm,
  // which L330/L338 pass to dE/dx.
  auto cfg = distortionConfig(false);
  cfg.FieldDistortionEfield = true;
  cfg.FieldDistortionCorrectionXSign = -1.f;
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.simEfield = true;
  sce.calPosOffset.constant = {1., 2., 3.};
  sce.efieldOffset = {2., 4., 0.};
  TrackHits input;
  for (unsigned i = 0; i < 3; ++i)
    input.add(spec(2, i, 10.f), i, i);
  Callbacks calls;

  auto const out = run(cfg, slantedTrack(), input, &sce, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  auto const& calo = out[2];
  double const along[] = {0., 1., 3.};
  double const pitch = wirePitch(2) / 0.8;
  BOOST_TEST_REQUIRE(calo.XYZ().size() == 3u);
  BOOST_TEST_REQUIRE(calls.normalized.size() == 3u);
  BOOST_TEST_REQUIRE(calls.converted.size() == 3u);
  for (unsigned k = 0; k < 3; ++k) {
    BOOST_TEST_CONTEXT("hit " << k)
    {
      auto const raw = point(along[k]);
      checkPoint(calo.XYZ()[k], {raw.X() - 1., raw.Y() + 2., raw.Z() + 3.});
      checkPoint(calls.normalized[k].location, raw);
      checkVector(calls.normalized[k].direction, kDirection);
      checkClose(calls.converted[k].efield, 2.5);
    }
  }
  checkValues(calo.TrkPitchVec(), {pitch, pitch, pitch});
  checkValues(calo.Efield(), {2.5, 2.5, 2.5});
  checkValues(calo.ResidualRange(), {4., 3., 1.});
}

BOOST_AUTO_TEST_CASE(corrected_track_keeps_its_trajectory_points)
{
  // L536-537: no correction of the stored point. Constant offsets cancel in the pitch.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset.constant = {5., 5., 5.};
  sce.calPosOffset.constant = {1., 2., 3.};
  TrackHits input;
  input.add(spec(2, 0, 10.f), 0);
  input.add(spec(2, 1, 10.f), 1);
  Callbacks calls;

  auto const out = run(distortionConfig(true), slantedTrack(), input, &sce, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  BOOST_TEST_REQUIRE(out[2].XYZ().size() == 2u);
  checkPoint(out[2].XYZ()[0], point(0));
  checkPoint(out[2].XYZ()[1], point(1));
  checkValues(out[2].TrkPitchVec(), {wirePitch(2) / 0.8, wirePitch(2) / 0.8});
}

BOOST_AUTO_TEST_CASE(corrected_points_are_compared_with_uncorrected_track_ends_quirk)
{
  // L374-376 compare the stored (corrected) points with Start() and End() of the
  // uncorrected trajectory. Hits at z = 1 and 2 on a track from 0 to 10 are downstream
  // without distortion: {1.5, 0.5}. With a z offset of 100 the two sums are both 193, so
  // the strict "<" is false and the order flips to {0.5, 1.5}.
  auto const track =
    makeTrack({{0., 0., 0.}, {0., 0., 1.}, {0., 0., 2.}, {0., 0., 10.}}, {0., 0., 1.});
  TrackHits input;
  input.add(spec(2, 0, 10.f), 1);
  input.add(spec(2, 1, 10.f), 2);

  FakeSpaceCharge off;
  Callbacks callsOff;
  auto const straight = run(distortionConfig(false), track, input, &off, callsOff);
  BOOST_TEST_REQUIRE(straight.size() == 3u);
  checkValues(straight[2].ResidualRange(), {1.5, 0.5});

  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.calPosOffset.constant = {0., 0., 100.};
  Callbacks callsOn;
  auto const shifted = run(distortionConfig(false), track, input, &sce, callsOn);
  BOOST_TEST_REQUIRE(shifted.size() == 3u);
  checkValues(shifted[2].ResidualRange(), {0.5, 1.5});
}

BOOST_AUTO_TEST_CASE(track_along_the_drift_gives_infinite_dQdx_issue5)
{
  // Pitch 0 (L629, L637), so L312 divides by zero: dQdx and dEdx are infinite and L352
  // adds inf * 0, which is NaN. phi = acos(1) = 0.
  auto const track = makeTrack({{50., 10., 100.}, {51., 10., 100.}}, {1., 0., 0.});
  TrackHits input;
  input.add(spec(2, 0, 30.f), 0);
  input.add(spec(2, 1, 60.f), 1);
  FakeSpaceCharge const off;
  Callbacks calls;

  auto const out = run(makeConfig(1), track, input, &off, calls);

  BOOST_TEST_REQUIRE(out.size() == 3u);
  auto const& calo = out[2];
  BOOST_TEST_REQUIRE(calo.dQdx().size() == 2u);
  BOOST_TEST(std::isinf(calo.dQdx()[0]));
  BOOST_TEST(std::isinf(calo.dQdx()[1]));
  BOOST_TEST_REQUIRE(calo.dEdx().size() == 2u);
  BOOST_TEST(std::isinf(calo.dEdx()[0]));
  BOOST_TEST(std::isnan(calo.KineticEnergy()));
  checkValues(calo.TrkPitchVec(), {0., 0.});
  checkValues(calo.Phi(), {0., 0.});
  checkClose(calo.Range(), 1.);
}
