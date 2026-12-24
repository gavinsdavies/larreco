////////////////////////////////////////////////////////////////////////
// Characterization tests of calo::TrackPlaneCalorimetry.
//
// They record what Calorimetry_module.cc computed before its algorithm was
// extracted (larreco v11_00_03), including behaviour that looks wrong. "orig L"
// in the comments is a line of that version of the module.
//
// Geometry: the "standard" LArTPC detector of larcorealg, built without any
// framework service. One cryostat, one TPC. Most cases work on plane 2: its wires
// are vertical (view kZ), numbered along z, with a pitch of 0.3 cm, so that the
// angle to the vertical in the pitch formula is zero.
//
// No case here depends on the values the module leaves uninitialised (a hit
// without any entry in the trajectory association).
////////////////////////////////////////////////////////////////////////

#define BOOST_TEST_MODULE (TrackPlaneCalorimetry_test)
#include "boost/test/unit_test.hpp"

#include "larreco/Calorimetry/TrackPlaneCalorimetry.h"

#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/PlaneGeo.h"
#include "larcorealg/Geometry/StandaloneGeometrySetup.h"
#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "larcoreobj/SimpleTypesAndConstants/PhysicalConstants.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_vectors.h"
#include "lardataalg/DetectorInfo/DetectorClocksData.h"
#include "lardataalg/DetectorInfo/DetectorProperties.h"
#include "lardataalg/DetectorInfo/DetectorPropertiesData.h"
#include "lardataalg/DetectorInfo/ElecClock.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusProvider.h"
#include "larevt/SpaceCharge/SpaceCharge.h"

#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"

#include <cmath>
#include <cstddef>
#include <deque>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace btt = boost::test_tools; // not `tt`: fhiclcpp has a namespace of that name

namespace {

  constexpr unsigned int noTrajectoryIndex = std::numeric_limits<int>::max();
  constexpr double lowest = std::numeric_limits<double>::lowest();

  //----------------------------------------------------------------------------
  // Geometry

  struct Detector {
    std::unique_ptr<geo::GeometryCore> geom;
    std::unique_ptr<geo::WireReadoutGeom> wires;
  };

  Detector const& detector()
  {
    // Built once and never destroyed, to stay clear of ROOT's shutdown order.
    static Detector const* const instance = [] {
      fhicl::ParameterSet pset;
      pset.put("GDML", std::string{"LArTPCdetector.gdml"});
      pset.put("SurfaceY", 690.0);
      auto* d = new Detector;
      d->geom = lar::standalone::SetupGeometry(pset);
      d->wires = lar::standalone::SetupReadout(fhicl::ParameterSet{}, d->geom.get());
      return d;
    }();
    return *instance;
  }

  double wirePitch(unsigned int plane)
  {
    return detector().wires->Plane(geo::PlaneID{0, 0, plane}).WirePitch();
  }

  raw::ChannelID_t channelOfWire(unsigned int wire) // plane 2
  {
    return detector().wires->PlaneWireToChannel(geo::WireID{0, 0, 2, wire});
  }

  //----------------------------------------------------------------------------
  // Service providers

  /// Only needed to construct DetectorPropertiesData: ConvertTicksToX(), the one
  /// method the algorithm calls, reads the numbers given to that object and never
  /// asks the provider.
  class UnusedDetectorProperties : public detinfo::DetectorProperties {
  public:
    using detinfo::DetectorProperties::Density;
    double Efield(unsigned int) const override { return 0.; }
    double DriftVelocity(double, double) const override { return 0.; }
    double BirksCorrection(double) const override { return 0.; }
    double BirksCorrection(double, double) const override { return 0.; }
    double ModBoxCorrection(double) const override { return 0.; }
    double ModBoxCorrection(double, double) const override { return 0.; }
    double ElectronLifetime() const override { return 0.; }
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
    bool SimpleBoundary() const override { return true; }
    detinfo::DetectorPropertiesData DataFor(detinfo::DetectorClocksData const&) const override
    {
      throw std::logic_error("UnusedDetectorProperties::DataFor");
    }
  };

  /// x = (ticks - ticksOffset) * 0.5 cm, for all three planes.
  detinfo::DetectorPropertiesData makeDetProp(double ticksOffset)
  {
    static UnusedDetectorProperties const properties{};
    std::vector<std::vector<std::vector<double>>> offsets{
      {{ticksOffset, ticksOffset, ticksOffset}}};
    std::vector<std::vector<double>> directions{{1.0}};
    return detinfo::DetectorPropertiesData{
      properties, 0.5, std::move(offsets), std::move(directions)};
  }

  /// TPC clock at 2 MHz: sampling_rate() is 500 ns.
  detinfo::DetectorClocksData makeClocks()
  {
    detinfo::ElecClock const clock{0., 1600., 2.};
    return detinfo::DetectorClocksData{0., 0., 0., 0., clock, clock, clock, clock};
  }

  class ChannelStatusStub : public lariov::ChannelStatusProvider {
  public:
    std::set<raw::ChannelID_t> bad;

    bool IsPresent(raw::ChannelID_t) const override { return true; }
    bool IsBad(raw::ChannelID_t channel) const override { return bad.count(channel) > 0; }
    bool IsNoisy(raw::ChannelID_t) const override { return false; }
    ChannelSet_t GoodChannels() const override { return {}; }
    ChannelSet_t BadChannels() const override { return bad; }
    ChannelSet_t NoisyChannels() const override { return {}; }
  };

  /// Position offsets (0.1 z, 0.2 z, 0.3 z): different on each axis, and they
  /// vary along the track, so that the pitch correction is not trivially zero.
  class SpaceChargeStub : public spacecharge::SpaceCharge {
  public:
    bool enabled = false;
    mutable std::vector<int> calTPCs; ///< TPC argument of each GetCalPosOffsets()

    bool EnableSimSpatialSCE() const override { return false; }
    bool EnableSimEfieldSCE() const override { return false; }
    bool EnableCorrSCE() const override { return false; }
    bool EnableCalSpatialSCE() const override { return enabled; }
    bool EnableCalEfieldSCE() const override { return false; }
    geo::Vector_t GetPosOffsets(geo::Point_t const&) const override { return {}; }
    geo::Vector_t GetEfieldOffsets(geo::Point_t const&) const override { return {}; }
    geo::Vector_t GetCalPosOffsets(geo::Point_t const& point, int const& tpc) const override
    {
      calTPCs.push_back(tpc);
      return {0.1 * point.Z(), 0.2 * point.Z(), 0.3 * point.Z()};
    }
    geo::Vector_t GetCalEfieldOffsets(geo::Point_t const&, int const&) const override
    {
      return {};
    }
  };

  struct Conditions {
    calo::TrackPlaneCalorimetryConfig cfg{true, false, false, std::nullopt};
    SpaceChargeStub sce;
    ChannelStatusStub channels;
    double ticksOffset = 0.;
    // Stand-ins for CalorimetryAlg that give dE/dx = charge / 10.
    calo::HitDEdx dEdx{
      [](recob::Hit const& hit, double, double) { return hit.Integral() / 10.; },
      [](recob::Hit const& hit, double, double) { return hit.PeakAmplitude() / 10.; }};
  };

  //----------------------------------------------------------------------------
  // Data products

  struct Node {
    recob::Track::Point_t position;
    recob::Track::Vector_t direction;
    bool valid = true;
  };

  Node node(double x,
            double y,
            double z,
            double dx = 0.,
            double dy = 0.,
            double dz = 1.,
            bool valid = true)
  {
    return {{x, y, z}, {dx, dy, dz}, valid};
  }

  /// Points at x = 100, y = 0 and the given z, all heading along +z.
  std::vector<Node> alongZ(std::vector<double> const& zs)
  {
    std::vector<Node> nodes;
    for (double const z : zs)
      nodes.push_back(node(100., 0., z));
    return nodes;
  }

  recob::Track makeTrack(std::vector<Node> const& nodes)
  {
    using Flags = recob::TrajectoryPointFlags;
    recob::Track::Positions_t positions;
    recob::Track::Momenta_t momenta;
    recob::Track::Flags_t flags;
    for (auto const& n : nodes) {
      positions.push_back(n.position);
      momenta.push_back(n.direction);
      if (n.valid)
        flags.push_back(Flags{});
      else
        flags.push_back(Flags{Flags::InvalidHitIndex, Flags::flag::NoPoint});
    }
    return recob::Track(
      recob::TrackTrajectory(std::move(positions), std::move(momenta), std::move(flags), false),
      13,
      1.f,
      1,
      recob::Track::SMatrixSym55{},
      recob::Track::SMatrixSym55{},
      0);
  }

  /// The algorithm reads WireID, PeakTime, PeakAmplitude, Integral, View, Channel
  /// and, without using the result downstream, RMS. The rest is fixed.
  recob::Hit makeHit(geo::WireID const& wireID, float peakTime, float integral, float amplitude)
  {
    auto const& wires = *detector().wires;
    return recob::Hit(wires.PlaneWireToChannel(wireID),
                      0,   // start tick
                      1,   // end tick
                      peakTime,
                      1.f, // sigma peak time
                      1.f, // RMS
                      amplitude,
                      1.f, // sigma amplitude
                      integral,
                      integral,
                      integral,
                      1.f, // sigma integral
                      1,   // multiplicity
                      0,   // local index
                      1.f, // goodness of fit
                      0,   // degrees of freedom
                      wires.Plane(wireID).View(),
                      geo::kCollection,
                      wireID);
  }

  /// One track with its hits and associations. Hit number i has the key 10 + i.
  class TrackData {
  public:
    explicit TrackData(std::vector<Node> const& nodes) : fTrack(makeTrack(nodes)) {}

    std::size_t addHit(unsigned int wire,
                       float integral = 10.f,
                       unsigned int plane = 2,
                       float peakTime = 200.f,
                       float amplitude = 5.f)
    {
      fHits.push_back(makeHit(geo::WireID{0, 0, plane, wire}, peakTime, integral, amplitude));
      fSpacePoints.emplace_back();
      return fHits.size() - 1;
    }

    /// Adds an entry of the association with `recob::TrackHitMeta`, in call order.
    void addMeta(std::size_t hit, unsigned int trajectoryIndex)
    {
      fMetas.emplace_back(trajectoryIndex);
      fTrajectoryHits.push_back({10 + hit, &fHits.at(hit), &fMetas.back()});
    }

    void addSpacePoint(std::size_t hit, double x, double y, double z)
    {
      double const xyz[3] = {x, y, z};
      double const err[6] = {};
      fPoints.emplace_back(xyz, err, 0.);
      fSpacePoints.at(hit).push_back(&fPoints.back());
    }

    calo::TrackCalorimetryInput input(bool withTrajectoryHits = true, double T0 = 0.) const
    {
      std::vector<recob::Hit const*> hits;
      std::vector<std::size_t> keys;
      for (std::size_t i = 0; i < fHits.size(); ++i) {
        hits.push_back(&fHits[i]);
        keys.push_back(10 + i);
      }
      std::optional<std::vector<calo::TrackHitPoint>> trajectoryHits;
      if (withTrajectoryHits) trajectoryHits = fTrajectoryHits;
      return {7, // position of the track in its collection
              fTrack,
              hits,
              keys,
              calo::groupHitsByPlane(hits, 3),
              fSpacePoints,
              trajectoryHits,
              T0};
    }

  private:
    recob::Track fTrack;
    std::deque<recob::Hit> fHits; // deques: the addresses must not change
    std::deque<recob::TrackHitMeta> fMetas;
    std::deque<recob::SpacePoint> fPoints;
    std::vector<std::vector<recob::SpacePoint const*>> fSpacePoints;
    std::vector<calo::TrackHitPoint> fTrajectoryHits;
  };

  /// Hit number i (wire 100 + i, integral 10 (i+1), amplitude 5 + i) sits at
  /// trajectory point `indices[i]`.
  TrackData trackWithHits(std::vector<Node> const& nodes, std::vector<unsigned int> const& indices)
  {
    TrackData data{nodes};
    for (std::size_t i = 0; i < indices.size(); ++i) {
      auto const hit = data.addHit(100 + i, 10.f * (i + 1), 2, 200.f, 5.f + i);
      data.addMeta(hit, indices[i]);
    }
    return data;
  }

  anab::Calorimetry run(Conditions const& c,
                        calo::TrackCalorimetryInput const& input,
                        unsigned int plane = 2)
  {
    auto const det_prop = makeDetProp(c.ticksOffset);
    return calo::calorimetryForPlane(c.cfg,
                                     input,
                                     plane,
                                     makeClocks(),
                                     det_prop,
                                     *detector().geom,
                                     *detector().wires,
                                     c.channels,
                                     c.sce,
                                     c.dEdx);
  }

  //----------------------------------------------------------------------------
  // Checks

  void checkExact(std::vector<float> const& got, std::vector<float> const& want)
  {
    BOOST_CHECK_EQUAL_COLLECTIONS(got.begin(), got.end(), want.begin(), want.end());
  }

  void checkKeys(std::vector<std::size_t> const& got, std::vector<std::size_t> const& want)
  {
    BOOST_CHECK_EQUAL_COLLECTIONS(got.begin(), got.end(), want.begin(), want.end());
  }

  /// For computed values, stored as float by the product.
  void checkClose(std::vector<float> const& got, std::vector<double> const& want)
  {
    BOOST_TEST_REQUIRE(got.size() == want.size());
    for (std::size_t i = 0; i < got.size(); ++i) {
      BOOST_TEST_CONTEXT("element " << i)
      {
        BOOST_TEST(static_cast<double>(got[i]) == want[i], btt::tolerance(1e-5));
      }
    }
  }

  void checkPoint(anab::Point_t const& got, double x, double y, double z)
  {
    BOOST_TEST(got.X() == x, btt::tolerance(1e-8));
    BOOST_TEST(got.Y() == y, btt::tolerance(1e-8));
    BOOST_TEST(got.Z() == z, btt::tolerance(1e-8));
  }

  /// The result for a plane with fewer than two hits or two usable points.
  void checkBogus(anab::Calorimetry const& c)
  {
    BOOST_TEST(c.KineticEnergy() == static_cast<float>(util::kBogusD));
    BOOST_TEST(c.Range() == static_cast<float>(util::kBogusD));
    BOOST_TEST(c.dEdx().empty());
    BOOST_TEST(c.dQdx().empty());
    BOOST_TEST(c.ResidualRange().empty());
    BOOST_TEST(c.DeadWireResRC().empty());
    BOOST_TEST(c.TrkPitchVec().empty());
    BOOST_TEST(c.XYZ().empty());
    BOOST_TEST(c.TpIndices().empty());
  }

  //----------------------------------------------------------------------------
  // Space-point fit

  struct FitPoint {
    double x, y, z; ///< space point
    double wire;    ///< wire of its hit
    double x0;      ///< x from the time of its hit
  };

  struct FitResult {
    double xyz[3] = {0., 0., 0.};
    double pitch = 12345.;
  };

  /// The hit is on wire 100 of `plane` at tick 200: its x0 is 100 cm when TickT0 is 0.
  FitResult fit(Conditions const& c,
                std::vector<FitPoint> const& points,
                double tickT0 = 0.,
                unsigned int plane = 2)
  {
    std::vector<double> trkx, trky, trkz, trkw, trkx0;
    for (auto const& p : points) {
      trkx.push_back(p.x);
      trky.push_back(p.y);
      trkz.push_back(p.z);
      trkw.push_back(p.wire);
      trkx0.push_back(p.x0);
    }
    auto const hit = makeHit(geo::WireID{0, 0, plane, 100}, 200.f, 10.f, 5.f);
    auto const det_prop = makeDetProp(c.ticksOffset);
    FitResult result;
    calo::pitchFromSpacePoints(c.cfg,
                               det_prop,
                               *detector().wires,
                               c.sce,
                               hit,
                               trkx,
                               trky,
                               trkz,
                               trkw,
                               trkx0,
                               result.xyz,
                               result.pitch,
                               tickT0);
    return result;
  }

  /// A point at distance d (same wire, so signed distance -d) on the line through
  /// (50, 5, 200) with direction (0, 0.6, 0.8).
  FitPoint onLine(double d)
  {
    return {50., 5. - 0.6 * d, 200. - 0.8 * d, 100., 100. + d};
  }

  /// Same, on a curve with value (50, 5, 200) and slope (2, 3, 6) at s = 0.
  FitPoint onParabola(double d)
  {
    double const s = -d;
    return {50. + 2. * s + 3. * s * s,
            5. + 3. * s + 0.5 * s * s,
            200. + 6. * s + 0.25 * s * s,
            100.,
            100. + d};
  }

  void checkFit(FitResult const& r, double x, double y, double z)
  {
    BOOST_TEST(r.xyz[0] == x, btt::tolerance(1e-8));
    BOOST_TEST(r.xyz[1] == y, btt::tolerance(1e-8));
    BOOST_TEST(r.xyz[2] == z, btt::tolerance(1e-8));
  }

  void checkNotFound(FitResult const& r)
  {
    BOOST_TEST(r.xyz[0] == lowest);
    BOOST_TEST(r.xyz[1] == lowest);
    BOOST_TEST(r.xyz[2] == lowest);
    BOOST_TEST(r.pitch == -1.);
  }

  bool isIndexError(cet::exception const& e)
  {
    std::string const text = e.explain_self();
    return e.category() == "Calorimetry_module.cc" &&
           text.find("trajectory index 4") != std::string::npos &&
           text.find("for track index 7") != std::string::npos;
  }

} // namespace

//==============================================================================
// Fixture

BOOST_AUTO_TEST_CASE(fixture_geometry_is_as_traced)
{
  auto const& wires = *detector().wires;
  geo::PlaneID const planeID{0, 0, 2}; // not a temporary: GCC 13 -Wdangling-reference
  auto const& plane = wires.Plane(planeID);

  BOOST_TEST(wires.Nplanes() == 3u);
  BOOST_TEST(plane.View() == geo::kZ);
  BOOST_TEST(plane.WirePitch() == 0.3, btt::tolerance(1e-6));
  BOOST_TEST(plane.ThetaZ() == std::acos(0.), btt::tolerance(1e-6));
  BOOST_TEST(plane.Nwires() > 210u);
  BOOST_TEST(detector().geom->FindTPCAtPosition(geo::Point_t{100., 0., 100.}).isValid);
  BOOST_TEST(!detector().geom->FindTPCAtPosition(geo::Point_t{100., 5000., 100.}).isValid);
}

//==============================================================================
// Grouping of the hits, and planes without enough hits

BOOST_AUTO_TEST_CASE(group_hits_by_plane_keeps_input_order)
{
  // orig L217-219: the position of each hit is appended to the list of its plane.
  TrackData data{alongZ({100., 101.})};
  data.addHit(100, 10.f, 2);
  data.addHit(100, 10.f, 0);
  data.addHit(101, 10.f, 2);
  data.addHit(100, 10.f, 1);
  data.addHit(101, 10.f, 0);

  auto const hits = data.input().hitsByPlane;

  std::vector<std::vector<unsigned int>> const expected{{1, 4}, {3}, {0, 2}};
  BOOST_TEST_REQUIRE(hits.size() == 3u);
  for (std::size_t ipl = 0; ipl < 3; ++ipl) {
    BOOST_CHECK_EQUAL_COLLECTIONS(
      hits[ipl].begin(), hits[ipl].end(), expected[ipl].begin(), expected[ipl].end());
  }
}

BOOST_AUTO_TEST_CASE(group_hits_by_plane_without_hits_gives_empty_planes)
{
  // orig L214: one empty list per plane.
  auto const hits = calo::groupHitsByPlane({}, 3);

  BOOST_TEST_REQUIRE(hits.size() == 3u);
  BOOST_TEST(hits[0].empty());
  BOOST_TEST(hits[1].empty());
  BOOST_TEST(hits[2].empty());
}

BOOST_AUTO_TEST_CASE(plane_without_hits_gives_bogus_values_and_invalid_plane_id)
{
  // orig L246-261: size 0 < 2; planeID is still default constructed.
  Conditions const c;
  TrackData const data{alongZ({100., 101.})};

  auto const result = run(c, data.input());

  checkBogus(result);
  BOOST_TEST(!result.PlaneID().isValid);
}

BOOST_AUTO_TEST_CASE(plane_with_one_hit_gives_bogus_values_and_invalid_plane_id)
{
  // orig L246-261: size 1 (a warning is logged). The hit is never examined, so its
  // trajectory index, past the end of the track, does not throw (L388 not reached).
  Conditions const c;
  auto const data = trackWithHits(alongZ({100., 101.}), {4});

  auto const result = run(c, data.input());

  checkBogus(result);
  BOOST_TEST(!result.PlaneID().isValid);
}

BOOST_AUTO_TEST_CASE(track_result_has_one_element_per_plane_in_plane_order)
{
  // orig L221: planes 0, 1, 2 in turn, each appending one object.
  // Plane 0: two hits, both without a point (L384) -> fewer than two points
  //   (L505-519), planeID taken from the first hit (L356-363).
  // Plane 1: one hit -> L246-261, planeID invalid.
  // Plane 2: two good hits, keys 10 and 13.
  Conditions const c;
  TrackData data{alongZ({100., 101.})};
  data.addMeta(data.addHit(100, 10.f, 2), 0);
  data.addMeta(data.addHit(10, 10.f, 1), 0);
  data.addMeta(data.addHit(10, 10.f, 0), noTrajectoryIndex);
  data.addMeta(data.addHit(101, 20.f, 2), 1);
  data.addMeta(data.addHit(11, 10.f, 0), noTrajectoryIndex);
  auto const det_prop = makeDetProp(0.);

  auto const result = calo::calorimetryForTrack(c.cfg,
                                                data.input(),
                                                makeClocks(),
                                                det_prop,
                                                *detector().geom,
                                                *detector().wires,
                                                c.channels,
                                                c.sce,
                                                c.dEdx);

  BOOST_TEST_REQUIRE(result.size() == 3u);
  checkBogus(result[0]);
  BOOST_TEST(result[0].PlaneID().isValid);
  BOOST_TEST(result[0].PlaneID().Plane == 0u);
  checkBogus(result[1]);
  BOOST_TEST(!result[1].PlaneID().isValid);
  BOOST_TEST(result[2].PlaneID().isValid);
  BOOST_TEST(result[2].PlaneID().Plane == 2u);
  checkKeys(result[2].TpIndices(), {10, 13});
}

//==============================================================================
// Trajectory path: values, direction and residual range

BOOST_AUTO_TEST_CASE(forward_hits_count_residual_range_from_last_hit)
{
  // Hits at z = 100, 101, 103, 106 in that order.
  // orig L402-408: position = trajectory point. L410-421, L434: angle to the
  //   vertical 0 and direction (0,0,1), so pitch = wire pitch.
  // L457-472: spdelta = 0, 1, 2, 3; length 6.
  // L478, L481, L485: dQ/dx = charge/pitch, dE/dx = charge/10, KE = sum dE/dx*pitch.
  // L548-550: the first hit is at the track start -> GoingDS.
  // L564-568: 1.5, then +3, +2, +1 towards the first hit.
  // L370, L502: TpIndices holds the hit keys, not the trajectory indices.
  Conditions const c;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {0, 1, 2, 3});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {7.5f, 6.5f, 4.5f, 1.5f});
  checkExact(result.dEdx(), {1.f, 2.f, 3.f, 4.f});
  checkClose(result.dQdx(), {10. / p, 20. / p, 30. / p, 40. / p});
  checkClose(result.TrkPitchVec(), {p, p, p, p});
  BOOST_TEST(result.Range() == 6.f);
  BOOST_TEST(static_cast<double>(result.KineticEnergy()) == 10. * p, btt::tolerance(1e-5));
  BOOST_TEST_REQUIRE(result.XYZ().size() == 4u);
  checkPoint(result.XYZ()[0], 100., 0., 100.);
  checkPoint(result.XYZ()[1], 100., 0., 101.);
  checkPoint(result.XYZ()[2], 100., 0., 103.);
  checkPoint(result.XYZ()[3], 100., 0., 106.);
  checkKeys(result.TpIndices(), {10, 11, 12, 13});
  BOOST_TEST(result.DeadWireResRC().empty());
  BOOST_TEST(result.PlaneID().isValid);
  BOOST_TEST(result.PlaneID().Cryostat == 0u);
  BOOST_TEST(result.PlaneID().TPC == 0u);
  BOOST_TEST(result.PlaneID().Plane == 2u);
}

BOOST_AUTO_TEST_CASE(reversed_hits_count_residual_range_from_first_hit)
{
  // Same points, hits from z = 106 down to 100: the output keeps the hit order.
  // orig L548-553: the first hit is at the track end -> not GoingDS.
  // L571-573: spdelta = 0, 3, 2, 1; 1.5, then +3, +2, +1.
  Conditions const c;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {3, 2, 1, 0});

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {1.5f, 4.5f, 6.5f, 7.5f});
  checkExact(result.dEdx(), {1.f, 2.f, 3.f, 4.f});
  BOOST_TEST_REQUIRE(result.XYZ().size() == 4u);
  checkPoint(result.XYZ()[0], 100., 0., 106.);
  checkPoint(result.XYZ()[3], 100., 0., 100.);
}

BOOST_AUTO_TEST_CASE(equal_end_distances_count_residual_range_from_first_hit)
{
  // Hits at z = 101, 103, 101 on a track from 100 to 106.
  // orig L548-549: 1 + 5 is not < 5 + 1, so GoingDS is false.
  // L571-573: spdelta = 0, 2, 2 -> 1, 3, 5.
  Conditions const c;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {1, 2, 1});

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {1.f, 3.f, 5.f});
  BOOST_TEST(result.Range() == 4.f);
}

BOOST_AUTO_TEST_CASE(flip_on_follows_charge_rising_towards_last_hit)
{
  // Hits from z = 110 down to 100 with charge 10..50. By track ends (flip off) this
  // would not be GoingDS. orig L523-536: first four 100 < last four 140 -> GoingDS.
  // L564-568: spdelta = 0, 4, 3, 2, 1 -> 0.5, 1.5, 3.5, 6.5, 10.5 from the back.
  Conditions c;
  c.cfg.flipTrack_dQdx = true;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106., 110.}), {4, 3, 2, 1, 0});

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {10.5f, 6.5f, 3.5f, 1.5f, 0.5f});
}

BOOST_AUTO_TEST_CASE(flip_on_follows_charge_falling_towards_last_hit)
{
  // Hits from z = 100 to 110, charge 50 down to 10. By track ends this would be
  // GoingDS. orig L536: last four 100 > first four 140 is false.
  // L571-573: spdelta = 0, 1, 2, 3, 4 -> 0.5, 1.5, 3.5, 6.5, 10.5 from the front.
  Conditions c;
  c.cfg.flipTrack_dQdx = true;
  TrackData data{alongZ({100., 101., 103., 106., 110.})};
  for (unsigned int i = 0; i < 5; ++i)
    data.addMeta(data.addHit(100 + i, 50.f - 10.f * i), i);

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {0.5f, 1.5f, 3.5f, 6.5f, 10.5f});
}

BOOST_AUTO_TEST_CASE(flip_on_with_four_hits_is_never_downstream_issue12)
{
  // Charge rises to the last hit, but with four hits the first four and the last
  // four are the same hits (orig L523-533): 100 > 100 is false (L536).
  Conditions c;
  c.cfg.flipTrack_dQdx = true;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {0, 1, 2, 3});

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {0.5f, 1.5f, 3.5f, 6.5f});
}

BOOST_AUTO_TEST_CASE(flip_on_compares_four_hits_at_each_end_when_the_last_are_lower)
{
  // Charges 30, 10, 10, 20, 20 from z = 100 to 110. orig L523-533: first four 70,
  // last four 60 -> not GoingDS (L536). L571-573: 0.5, 1.5, 3.5, 6.5, 10.5.
  // Three first hits (50) or five last hits (90 against 70) would give GoingDS.
  Conditions c;
  c.cfg.flipTrack_dQdx = true;
  TrackData data{alongZ({100., 101., 103., 106., 110.})};
  std::vector<float> const charges{30.f, 10.f, 10.f, 20.f, 20.f};
  for (unsigned int i = 0; i < 5; ++i)
    data.addMeta(data.addHit(100 + i, charges[i]), i);

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {0.5f, 1.5f, 3.5f, 6.5f, 10.5f});
}

BOOST_AUTO_TEST_CASE(flip_on_compares_four_hits_at_each_end_when_the_last_are_higher)
{
  // Charges 20, 20, 10, 10, 30 from z = 100 to 110. First four 60, last four 70 ->
  // GoingDS. L564-568: spdelta = 0, 1, 2, 3, 4 -> 2, 6, 9, 11, 12 from the back.
  // Five first hits (90) or three last hits (50 against 60) would not be GoingDS.
  Conditions c;
  c.cfg.flipTrack_dQdx = true;
  TrackData data{alongZ({100., 101., 103., 106., 110.})};
  std::vector<float> const charges{20.f, 20.f, 10.f, 10.f, 30.f};
  for (unsigned int i = 0; i < 5; ++i)
    data.addMeta(data.addHit(100 + i, charges[i]), i);

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {12.f, 11.f, 9.f, 6.f, 2.f});
}

//==============================================================================
// Charge and conversion

BOOST_AUTO_TEST_CASE(use_area_off_takes_amplitude_and_amplitude_conversion)
{
  // Amplitudes 5, 6, 7, 8. orig L372-373: charge = PeakAmplitude.
  // L482-483: the amplitude conversion (dEdx_AMP in the module).
  Conditions c;
  c.cfg.useArea = false;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {0, 1, 2, 3});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkExact(result.dEdx(), {0.5f, 0.6f, 0.7f, 0.8f});
  checkClose(result.dQdx(), {5. / p, 6. / p, 7. / p, 8. / p});
  BOOST_TEST(static_cast<double>(result.KineticEnergy()) == 2.6 * p, btt::tolerance(1e-5));
}

BOOST_AUTO_TEST_CASE(conversion_gets_hit_pitch_and_t0_in_hit_order)
{
  // orig L206-212 reads T0; L481 passes (hit, pitch, T0) for each accepted hit.
  // With the trajectory association, T0 does not move the positions (L402-408).
  Conditions c;
  std::vector<float> integrals;
  std::vector<double> pitches;
  std::vector<double> times;
  c.dEdx.area = [&](recob::Hit const& hit, double pitch, double T0) {
    integrals.push_back(hit.Integral());
    pitches.push_back(pitch);
    times.push_back(T0);
    return 1.;
  };
  auto const data = trackWithHits(alongZ({100., 101.}), {0, 1});
  double const p = wirePitch(2);

  auto const result = run(c, data.input(true, 10000.));

  checkExact(integrals, {10.f, 20.f});
  BOOST_TEST_REQUIRE(pitches.size() == 2u);
  BOOST_TEST(pitches[0] == p, btt::tolerance(1e-9));
  BOOST_TEST(pitches[1] == p, btt::tolerance(1e-9));
  BOOST_TEST_REQUIRE(times.size() == 2u);
  BOOST_TEST(times[0] == 10000.);
  BOOST_TEST(times[1] == 10000.);
  BOOST_TEST_REQUIRE(result.XYZ().size() == 2u);
  checkPoint(result.XYZ()[0], 100., 0., 100.);
}

//==============================================================================
// Cuts and lost hits

BOOST_AUTO_TEST_CASE(z_cut_drops_points_strictly_below_it)
{
  // Cut at 101: orig L453 drops z = 100 and keeps z = 101.
  // Survivors 101, 103, 106: spdelta 0, 2, 3; downstream -> 6.5, 4.5, 1.5.
  Conditions c;
  c.cfg.notOnTrackZcut = 101.;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {0, 1, 2, 3});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {6.5f, 4.5f, 1.5f});
  checkExact(result.dEdx(), {2.f, 3.f, 4.f});
  checkKeys(result.TpIndices(), {11, 12, 13});
  BOOST_TEST(result.Range() == 5.f);
  BOOST_TEST(static_cast<double>(result.KineticEnergy()) == 9. * p, btt::tolerance(1e-5));
}

BOOST_AUTO_TEST_CASE(z_cut_leaving_one_point_gives_bogus_values_with_valid_plane_id)
{
  // Only z = 106 survives. orig L505-519. planeID was set at L356-363 by the first
  // hit, although that hit is then dropped.
  Conditions c;
  c.cfg.notOnTrackZcut = 104.;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {0, 1, 2, 3});

  auto const result = run(c, data.input());

  checkBogus(result);
  BOOST_TEST(result.PlaneID().isValid);
  BOOST_TEST(result.PlaneID().Plane == 2u);
}

BOOST_AUTO_TEST_CASE(int_max_index_and_invalid_point_drop_the_hit)
{
  // Point 2 is invalid. Hit 1 has no point (orig L384-386), hit 2 the invalid one
  // (L396-398); both leave at L452. Survivors at z = 100 and 106: length 6, 9 and 3.
  Conditions const c;
  auto nodes = alongZ({100., 101., 103., 106.});
  nodes[2].valid = false;
  auto const data = trackWithHits(nodes, {0, noTrajectoryIndex, 2, 3});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkKeys(result.TpIndices(), {10, 13});
  checkExact(result.ResidualRange(), {9.f, 3.f});
  checkExact(result.dEdx(), {1.f, 4.f});
  BOOST_TEST(result.Range() == 6.f);
  BOOST_TEST(static_cast<double>(result.KineticEnergy()) == 5. * p, btt::tolerance(1e-5));
}

BOOST_AUTO_TEST_CASE(bad_entry_before_a_good_one_still_drops_the_hit_issue6)
{
  // Point 4 is invalid. Entries are scanned in order (orig L382-438):
  //   hit 0: no point, then 0   -> fBadhit stays set (L385-386) -> dropped
  //   hit 1: 1, then no point   -> break at L436 before the bad one -> kept
  //   hit 2: 2                  -> kept
  //   hit 3: invalid 4, then 3  -> fBadhit stays set (L397-398) -> dropped
  // Survivors at z = 101, 103; downstream -> 3, 1.
  Conditions const c;
  auto nodes = alongZ({100., 101., 103., 106., 108.});
  nodes[4].valid = false;
  TrackData data{nodes};
  for (unsigned int i = 0; i < 4; ++i)
    data.addHit(100 + i, 10.f * (i + 1));
  data.addMeta(0, noTrajectoryIndex);
  data.addMeta(0, 0);
  data.addMeta(1, 1);
  data.addMeta(1, noTrajectoryIndex);
  data.addMeta(2, 2);
  data.addMeta(3, 4);
  data.addMeta(3, 3);

  auto const result = run(c, data.input());

  checkKeys(result.TpIndices(), {11, 12});
  checkExact(result.ResidualRange(), {3.f, 1.f});
}

BOOST_AUTO_TEST_CASE(trajectory_index_past_the_end_throws_with_module_category)
{
  // orig L388-394: index 4 >= 4 points.
  Conditions const c;
  auto const data = trackWithHits(alongZ({100., 101., 103., 106.}), {0, 4});
  auto const input = data.input();

  BOOST_CHECK_EXCEPTION(run(c, input), cet::exception, isIndexError);
}

//==============================================================================
// Fallback pitch (the track pitch at the first point inside a TPC)

BOOST_AUTO_TEST_CASE(fallback_pitch_comes_from_first_point_inside_a_tpc)
{
  // Points 2 and 3 head along x: cosgamma = 0, pitch 0 (orig L416-421), replaced by
  // fTrkPitch (L454). Point 0 is outside the TPC and skipped (L288-289); point 1
  // heads (0, 0.6, 0.8), giving wire pitch / 0.8 (L292).
  Conditions const c;
  std::vector<Node> const nodes{node(100., 5000., 100.),
                                node(100., 0., 101., 0., 0.6, 0.8),
                                node(100., 0., 103., 1., 0., 0.),
                                node(100., 0., 106., 1., 0., 0.)};
  auto const data = trackWithHits(nodes, {2, 3});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkClose(result.TrkPitchVec(), {p / 0.8, p / 0.8});
  checkClose(result.dQdx(), {10. * 0.8 / p, 20. * 0.8 / p});
}

BOOST_AUTO_TEST_CASE(fallback_pitch_ignores_the_drift_component_quirk)
{
  // Direction (0.6, 0, 0.8). A hit at such a point gets wire pitch / |dz| (orig
  // L414-417). The fallback (L292) projects the direction on the wire plane first,
  // which drops dx, and gives just the wire pitch for the same direction.
  Conditions const c;
  std::vector<Node> const nodes{node(100., 0., 100., 0.6, 0., 0.8),
                                node(100., 0., 101., 0.6, 0., 0.8),
                                node(100., 0., 103., 1., 0., 0.)};
  auto const data = trackWithHits(nodes, {1, 2});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkClose(result.TrkPitchVec(), {p / 0.8, p});
}

BOOST_AUTO_TEST_CASE(first_point_parallel_to_wires_leaves_no_fallback_pitch)
{
  // Point 0 heads along x: no projection on the wire coordinate, TrackPitchInView
  // throws, is caught, and fTrkPitch = 0 (orig L308-312). Its hit gets pitch 0 and
  // is dropped (L454-455). The other two keep their own pitch.
  Conditions const c;
  auto nodes = alongZ({100., 101., 103.});
  nodes[0] = node(100., 0., 100., 1., 0., 0.);
  auto const data = trackWithHits(nodes, {0, 1, 2});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkKeys(result.TpIndices(), {11, 12});
  checkClose(result.TrkPitchVec(), {p, p});
}

BOOST_AUTO_TEST_CASE(fallback_pitch_uses_an_invalid_first_point_quirk)
{
  // Point 0 is invalid but lies in the TPC. orig L283-292 does not ask for validity,
  // so its direction (0, 0.6, 0.8) sets fTrkPitch = wire pitch / 0.8. The two hits
  // head along x and take it.
  Conditions const c;
  std::vector<Node> const nodes{node(100., 0., 100., 0., 0.6, 0.8, false),
                                node(100., 0., 103., 1., 0., 0.),
                                node(100., 0., 106., 1., 0., 0.)};
  auto const data = trackWithHits(nodes, {1, 2});
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkClose(result.TrkPitchVec(), {p / 0.8, p / 0.8});
}

//==============================================================================
// Induction plane: the wire angle enters the pitch

BOOST_AUTO_TEST_CASE(pitch_on_an_induction_plane_uses_its_wire_angle)
{
  // Direction k = (0, 0.6, 0.8) on plane 0, whose wires are inclined.
  // Trajectory path, orig L410-417: a = WireAngleToVertical - pi/2,
  //   pitch = wire pitch / |sin(a) ky + cos(a) kz|.
  // Space-point path, orig L827-831: the same expression with ThetaZ of wire 0.
  Conditions const c;
  double const angle =
    detector().wires->Plane(geo::PlaneID{0, 0, 0}).ThetaZ() - std::acos(0.);
  BOOST_TEST_REQUIRE(std::abs(std::sin(angle)) > 0.1); // inclined wires
  double const expected =
    wirePitch(0) / std::abs(std::sin(angle) * 0.6 + std::cos(angle) * 0.8);
  TrackData data{{node(100., 0., 100., 0., 0.6, 0.8), node(100., 0., 101., 0., 0.6, 0.8)}};
  data.addMeta(data.addHit(10, 10.f, 0), 0);
  data.addMeta(data.addHit(11, 20.f, 0), 1);

  auto const result = run(c, data.input(), 0);
  auto const fitted = fit(c, {onLine(1.), onLine(2.)}, 0., 0);

  BOOST_TEST(result.PlaneID().Plane == 0u);
  checkClose(result.TrkPitchVec(), {expected, expected});
  BOOST_TEST(fitted.pitch == expected, btt::tolerance(1e-8));
}

//==============================================================================
// Space charge, trajectory path

namespace {
  // Points 0 and 1 head (0.36, 0.48, 0.8); point 2 heads along x.
  std::vector<Node> const slantedNodes{node(100., 0., 100., 0.36, 0.48, 0.8),
                                       node(100., 0., 101., 0.36, 0.48, 0.8),
                                       node(100., 0., 103., 1., 0., 0.)};
}

BOOST_AUTO_TEST_CASE(space_charge_offsets_move_points_and_scale_pitch)
{
  // Offsets (0.1, 0.2, 0.3) z.
  // orig L406-408: x - off.x, y + off.y, z + off.z.
  // L425-434: offsets at point + pitch*dir differ by pitch*0.8*(0.1, 0.2, 0.3), so
  //   dir_corr = pitch * (0.36 - 0.08, 0.48 + 0.16, 0.8 + 0.24).
  // L298-306 does the same to the fallback pitch, whose uncorrected value is the
  // projection on the wire plane: wire pitch * sqrt(0.48^2 + 0.8^2) / 0.8. Hit 2
  // gets pitch 0 (same offsets at both points, L430-434) and takes the fallback.
  Conditions c;
  c.cfg.correctSCE = true;
  c.sce.enabled = true;
  auto const data = trackWithHits(slantedNodes, {0, 1, 2});
  double const k = std::sqrt(0.28 * 0.28 + 0.64 * 0.64 + 1.04 * 1.04);
  double const hitPitch = wirePitch(2) / 0.8 * k;
  double const fallback = wirePitch(2) * std::sqrt(0.48 * 0.48 + 0.8 * 0.8) / 0.8 * k;

  auto const result = run(c, data.input());

  checkClose(result.TrkPitchVec(), {hitPitch, hitPitch, fallback});
  BOOST_TEST_REQUIRE(result.XYZ().size() == 3u);
  checkPoint(result.XYZ()[0], 90., 20., 130.);
  checkPoint(result.XYZ()[1], 89.9, 20.2, 131.3);
  checkPoint(result.XYZ()[2], 89.7, 20.6, 133.9);
  BOOST_TEST_REQUIRE(!c.sce.calTPCs.empty());
  for (int const tpc : c.sce.calTPCs)
    BOOST_TEST(tpc == 0);
}

BOOST_AUTO_TEST_CASE(z_cut_applies_to_the_space_charge_corrected_z)
{
  // Corrected z = 130, 131.3, 133.9 (orig L408), all raw z below the cut at 131.
  // L453 therefore drops only the first hit.
  Conditions c;
  c.cfg.correctSCE = true;
  c.cfg.notOnTrackZcut = 131.;
  c.sce.enabled = true;
  auto const data = trackWithHits(slantedNodes, {0, 1, 2});

  auto const result = run(c, data.input());

  checkKeys(result.TpIndices(), {11, 12});
}

BOOST_AUTO_TEST_CASE(space_charge_needs_both_the_provider_and_the_setting)
{
  // orig L298, L404, L425: EnableCalSpatialSCE() && CorrectSCE.
  auto const data = trackWithHits(slantedNodes, {0, 1});

  Conditions providerOnly;
  providerOnly.sce.enabled = true;
  Conditions settingOnly;
  settingOnly.cfg.correctSCE = true;

  for (Conditions const* c : {&providerOnly, &settingOnly}) {
    auto const result = run(*c, data.input());

    BOOST_TEST(c->sce.calTPCs.empty());
    BOOST_TEST_REQUIRE(result.XYZ().size() == 2u);
    checkPoint(result.XYZ()[0], 100., 0., 100.);
    checkClose(result.TrkPitchVec(), {wirePitch(2) / 0.8, wirePitch(2) / 0.8});
  }
}

//==============================================================================
// Dead wires
//
// Track from z = 100 to 106. A space point's distance to the track end is what
// the module uses as the residual range of its hit. p is the wire pitch.

namespace {
  /// Hit `i` on `wire`, at trajectory point `index`, with a space point at `z`.
  void addDeadWireHit(TrackData& data, unsigned int wire, unsigned int index, double z)
  {
    auto const hit = data.addHit(wire);
    data.addMeta(hit, index);
    data.addSpacePoint(hit, 100., 0., z);
  }

  std::vector<Node> const deadWireNodes = alongZ({100., 101., 103., 106.});
}

BOOST_AUTO_TEST_CASE(dead_wire_closest_hit_test_uses_last_hit_wire_issue1)
{
  // Hits on wires 100, 104, 110 at 6, 4, 1 cm from the end; wire 103 dead.
  // orig L641: `wire` is that of the last hit, 110, so |110 - 103| = 7 is compared
  // with dwire. Hit 0 is taken (7 < 100000, dwire = 3); for hit 1, 7 < 3 is false,
  // although wire 104 is closer. L649: 6 + (100 - 103) p.
  // (Using each hit's own wire would give 4 + p.)
  Conditions c;
  c.channels.bad = {channelOfWire(103)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 100.);
  addDeadWireHit(data, 104, 1, 102.);
  addDeadWireHit(data, 110, 2, 105.);

  auto const result = run(c, data.input());

  checkClose(result.DeadWireResRC(), {6. - 3. * wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wire_beyond_end_wire_adds_the_wire_distance)
{
  // As above with the distances reversed (1, 4, 6): endwire = 100 (orig L637-639),
  // wire 103 is not below it, L652: 1 + (103 - 100) p.
  Conditions c;
  c.channels.bad = {channelOfWire(103)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 105.);
  addDeadWireHit(data, 104, 1, 102.);
  addDeadWireHit(data, 110, 2, 100.);

  auto const result = run(c, data.input());

  checkClose(result.DeadWireResRC(), {1. + 3. * wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wires_are_listed_in_wire_order_within_the_hit_range)
{
  // Hits on wires 100, 104, 110; dead: 99, 100, 103, 111.
  // orig L613: only wires 100..110 are looked at.
  // Wire 100: hit 0 is on a dead channel and skipped (L627); hit 1 is taken (4),
  //   endwire = 110 from hit 2 -> 4 + 4 p. The dead hit still has its dQ/dx.
  // Wire 103: hit 1 again -> 4 + p.
  Conditions c;
  c.channels.bad = {channelOfWire(111), channelOfWire(103), channelOfWire(100), channelOfWire(99)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 100.);
  addDeadWireHit(data, 104, 1, 102.);
  addDeadWireHit(data, 110, 2, 105.);
  double const p = wirePitch(2);

  auto const result = run(c, data.input());

  checkClose(result.DeadWireResRC(), {4. + 4. * p, 4. + p});
  BOOST_TEST(result.dQdx().size() == 3u);
}

BOOST_AUTO_TEST_CASE(dead_wire_search_uses_only_the_first_space_point_of_a_hit)
{
  // Hit 0 has no space point and is skipped (orig L630). Hit 1 has two, at 4 and
  // 0 cm from the end; only the first counts (L633-634) -> 4 + p.
  Conditions c;
  c.channels.bad = {channelOfWire(103)};
  TrackData data{deadWireNodes};
  data.addMeta(data.addHit(100), 0);
  addDeadWireHit(data, 104, 1, 102.);
  data.addSpacePoint(1, 100., 0., 106.);
  addDeadWireHit(data, 110, 2, 105.);

  auto const result = run(c, data.input());

  checkClose(result.DeadWireResRC(), {4. + wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wire_search_includes_hits_dropped_from_calorimetry_quirk)
{
  // Hit 2 (wire 106, last) has no trajectory point and is dropped, but its wire is
  // the leftover `wire` (orig L366) and it takes part in L625-646:
  // |106 - 105| = 1; hit 0: dwire 5; hit 1: 1 < 5, dwire 5; hit 2: 1 < 5, dwire 1,
  // 1 cm, endwire 106. L649: 1 + (106 - 105) p.
  Conditions c;
  c.channels.bad = {channelOfWire(105)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 100.);
  addDeadWireHit(data, 110, 1, 102.);
  addDeadWireHit(data, 106, noTrajectoryIndex, 105.);

  auto const result = run(c, data.input());

  checkKeys(result.TpIndices(), {10, 11});
  checkClose(result.DeadWireResRC(), {1. + wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wire_search_includes_the_highest_kept_wire)
{
  // Hits on wires 100, 104, 110 at 6, 4, 1 cm from the end; wire 110 dead.
  // orig L613: iw goes up to wire1 = 110 itself. Hit 2 is on the dead channel and
  // skipped (L627). The leftover `wire` is 110, so |110 - 110| = 0: hit 0 is taken
  // (dwire 10), then hit 1 (0 < 10, dwire 6, 4 cm), endwire 104. L652: 4 + 6 p.
  Conditions c;
  c.channels.bad = {channelOfWire(110)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 100.);
  addDeadWireHit(data, 104, 1, 102.);
  addDeadWireHit(data, 110, 2, 105.);

  auto const result = run(c, data.input());

  checkClose(result.DeadWireResRC(), {4. + 6. * wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wire_range_is_set_by_the_kept_hits_only)
{
  // Kept hits on wires 100 and 104. Hits on wires 110 and 96 (last) have no
  // trajectory point and are dropped before wire0 and wire1 are updated (orig L452,
  // L487-490), so of the dead wires 98, 103, 107 only 103 is looked at (L613).
  // Wire 103, leftover `wire` 96: hit 0 is taken (7 < 100000, dwire 3, 6 cm); 7 < 3
  // is false from then on. endwire = 110, from the dropped hit at 1 cm; the hit on
  // wire 96 has no space point (L630). L649: 6 + (100 - 103) p.
  Conditions c;
  c.channels.bad = {channelOfWire(98), channelOfWire(103), channelOfWire(107)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 100.);
  addDeadWireHit(data, 104, 1, 102.);
  addDeadWireHit(data, 110, noTrajectoryIndex, 105.);
  data.addMeta(data.addHit(96), noTrajectoryIndex);

  auto const result = run(c, data.input());

  checkKeys(result.TpIndices(), {10, 11});
  checkClose(result.DeadWireResRC(), {6. - 3. * wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wire_is_dropped_when_the_chosen_hit_is_on_wire_0_issue2)
{
  // Hits on wires 0 and 10; wire 1 dead. Hit 0 is chosen (|10 - 1| < 1 is false for
  // hit 1), closestwire = 0, so orig L647 adds nothing.
  Conditions c;
  c.channels.bad = {channelOfWire(1)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 0, 0, 100.);
  addDeadWireHit(data, 10, 1, 102.);

  auto const result = run(c, data.input());

  BOOST_TEST(result.dEdx().size() == 2u);
  BOOST_TEST(result.DeadWireResRC().empty());
}

BOOST_AUTO_TEST_CASE(dead_wire_is_kept_for_the_same_layout_away_from_wire_0)
{
  // Control for the case above, shifted to wires 200 and 210: closestwire = 200,
  // endwire = 210, orig L649: 6 + (200 - 201) p.
  Conditions c;
  c.channels.bad = {channelOfWire(201)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 200, 0, 100.);
  addDeadWireHit(data, 210, 1, 102.);

  auto const result = run(c, data.input());

  checkClose(result.DeadWireResRC(), {6. - wirePitch(2)});
}

BOOST_AUTO_TEST_CASE(dead_wire_range_is_from_track_end_even_when_hits_count_from_start_issue5)
{
  // Three hits with flip on are never downstream (orig L523-536), so the hits count
  // from the first one, at the track start: spdelta 0, 3, 3 -> 1.5, 4.5, 7.5.
  // The dead wire is still measured from the track end (L635): 6 - 3 p.
  Conditions c;
  c.cfg.flipTrack_dQdx = true;
  c.channels.bad = {channelOfWire(103)};
  TrackData data{deadWireNodes};
  addDeadWireHit(data, 100, 0, 100.);
  addDeadWireHit(data, 104, 2, 103.);
  addDeadWireHit(data, 110, 3, 105.);

  auto const result = run(c, data.input());

  checkExact(result.ResidualRange(), {1.5f, 4.5f, 7.5f});
  checkClose(result.DeadWireResRC(), {6. - 3. * wirePitch(2)});
}

//==============================================================================
// pitchFromSpacePoints()

BOOST_AUTO_TEST_CASE(fit_without_space_points_finds_nothing)
{
  // orig L813-818: np = 0.
  Conditions const c;

  checkNotFound(fit(c, {}));
}

BOOST_AUTO_TEST_CASE(fit_rejects_a_nearest_point_beyond_30_cm)
{
  // orig L731-736: 30.5 > 30.
  Conditions const c;

  checkNotFound(fit(c, {{50., 5., 200., 100., 130.5}}));
}

BOOST_AUTO_TEST_CASE(fit_accepts_a_nearest_point_at_30_cm_and_gives_no_pitch)
{
  // Distance exactly 30: not > 30 (orig L731). np = 1: the point itself (L808-811),
  // k = 0 so pitch stays -1 (L820-821).
  Conditions const c;

  auto const r = fit(c, {{50., 5., 200., 100., 130.}});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == -1.);
}

BOOST_AUTO_TEST_CASE(fit_applies_the_30_cm_cut_to_the_nearest_point_only)
{
  // Points at 1 and 100 cm: L731 tests only np == 0, both are used (pol1).
  Conditions const c;

  auto const r = fit(c, {onLine(100.), onLine(1.)});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) / 0.8, btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_with_two_points_uses_a_straight_line)
{
  // orig L752-755: np = 2, pol1. Value at s = 0 (50, 5, 200), slope (0, 0.6, 0.8).
  // L827-831: cosgamma = 0.8 on the plane of the hit.
  Conditions const c;

  auto const r = fit(c, {onLine(1.), onLine(2.)});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) / 0.8, btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_signs_distances_by_the_side_of_the_wire)
{
  // Line y = 5 + 0.75 s, z = 200 + s. orig L709-712: s > 0 for a lower wire, s < 0
  // for a higher or the same wire. Distances use the wire pitch of plane 0 (L699).
  Conditions const c;
  double const p0 = wirePitch(0);
  FitPoint const sameWire{50., 5. - 0.75, 199., 100., 101.};
  FitPoint const lowerWire{50., 5. + 7.5 * p0, 200. + 10. * p0, 90., 100.};
  FitPoint const higherWire{50., 5. - 3.75 * p0, 200. - 5. * p0, 105., 100.};

  auto const r = fit(c, {sameWire, lowerWire, higherWire});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) / 0.8, btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_with_three_points_uses_a_parabola)
{
  // orig L752, L771, L790: np > 2, pol2. Exact quadratic data: value (50, 5, 200)
  // and slope (2, 3, 6) at s = 0, so kz = 6/7 and pitch = wire pitch * 7/6.
  Conditions const c;

  auto const r = fit(c, {onParabola(4.), onParabola(1.), onParabola(2.)});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) * 7. / 6., btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_uses_only_the_five_nearest_points)
{
  // Six points, shuffled. orig L708 orders them by distance, L738-746 stops after
  // five: the point at 6 cm, far off the curve, is not used.
  Conditions const c;
  FitPoint const farOff{999., 999., 999., 100., 106.};

  auto const r = fit(
    c,
    {onParabola(4.), onParabola(1.), farOff, onParabola(3.), onParabola(5.), onParabola(2.)});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) * 7. / 6., btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_takes_the_fifth_nearest_point_and_no_sixth)
{
  // Six points on the parabola, except that z of the fifth nearest is 0.35 too high.
  // orig L738-746 fits the five at s = -1 .. -5. Least squares (TESTS.md): the 0.35
  // moves z(0) by 3/5 of it and the slope by 23/35: z = 200.21, kz = 6.23.
  // Four points would give z = 200, kz = 6; six would give z = 199.895.
  Conditions const c;
  FitPoint fifth = onParabola(5.);
  fifth.z += 0.35;

  auto const r = fit(
    c, {onParabola(4.), onParabola(1.), onParabola(6.), onParabola(3.), fifth, onParabola(2.)});

  checkFit(r, 50., 5., 200.21);
  BOOST_TEST(r.pitch == wirePitch(2) * std::sqrt(2. * 2. + 3. * 3. + 6.23 * 6.23) / 6.23,
             btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_keeps_the_first_of_two_points_at_equal_distance_issue11)
{
  // The second point is at 1 cm like the first; std::map::insert (orig L708) keeps
  // the first one. The fit is the line through the points at 1 and 2 cm.
  Conditions const c;
  FitPoint const sameDistance{999., 999., 999., 100., 99.};

  auto const r = fit(c, {onLine(1.), sameDistance, onLine(2.)});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) / 0.8, btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_with_all_points_at_equal_distance_is_a_single_point_issue11)
{
  // Both at 1 cm: the map has one entry, np = 1 (orig L808-811), pitch -1.
  Conditions const c;
  FitPoint const sameDistance{999., 999., 999., 100., 99.};

  auto const r = fit(c, {onLine(1.), sameDistance});

  checkFit(r, 50., 4.4, 199.2);
  BOOST_TEST(r.pitch == -1.);
}

BOOST_AUTO_TEST_CASE(fit_subtracts_tick_t0_from_the_hit_time)
{
  // TickT0 = 20: the hit's x0 is (200 - 20) / 2 = 90 (orig L701-702), so points with
  // x0 = 62 and 61 are 28 and 29 cm away (same wire: s = -28, -29).
  // With TickT0 = 0 the hit is at 100, the points 38 cm away or more: rejected.
  Conditions const c;
  FitPoint at28 = onLine(28.);
  at28.x0 = 90. - 28.;
  FitPoint at29 = onLine(29.);
  at29.x0 = 90. - 29.;
  std::vector<FitPoint> const points{at28, at29};

  auto const r = fit(c, points, 20.);

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(r.pitch == wirePitch(2) / 0.8, btt::tolerance(1e-8));
  checkNotFound(fit(c, points, 0.));
}

BOOST_AUTO_TEST_CASE(fit_applies_space_charge_offsets_to_position_and_pitch)
{
  // Line through (50, 5, 200) along (0.36, 0.48, 0.8); uncorrected pitch p / 0.8.
  // orig L836-846: offsets at the fitted point (20, 40, 60) -> (30, 45, 260).
  // L839-852: offsets at point + pitch*k differ by pitch*0.8*(0.1, 0.2, 0.3), so the
  // corrected vector is pitch * (0.28, 0.64, 1.04).
  Conditions c;
  c.cfg.correctSCE = true;
  c.sce.enabled = true;
  std::vector<FitPoint> const points{{50. - 0.36, 5. - 0.48, 200. - 0.8, 100., 101.},
                                     {50. - 0.72, 5. - 0.96, 200. - 1.6, 100., 102.}};

  auto const r = fit(c, points);

  checkFit(r, 30., 45., 260.);
  BOOST_TEST(r.pitch ==
               wirePitch(2) / 0.8 * std::sqrt(0.28 * 0.28 + 0.64 * 0.64 + 1.04 * 1.04),
             btt::tolerance(1e-8));
}

BOOST_AUTO_TEST_CASE(fit_without_the_setting_ignores_space_charge)
{
  // orig L836, L839: CorrectSCE false.
  Conditions c;
  c.sce.enabled = true;

  auto const r = fit(c, {onLine(1.), onLine(2.)});

  checkFit(r, 50., 5., 200.);
  BOOST_TEST(c.sce.calTPCs.empty());
}

//==============================================================================
// Space-point path through calorimetryForPlane()
//
// Track from (50, 5, 200) to (50, 5, 206) along z, no trajectory association.

namespace {
  std::vector<Node> const spacePointNodes{node(50., 5., 200.), node(50., 5., 206.)};

  /// Hit on `wire` with a space point where a track along z would cross it.
  void addHitOnLine(TrackData& data, unsigned int wire, float integral)
  {
    auto const hit = data.addHit(wire, integral);
    data.addSpacePoint(hit, 50., 5., 200. + (wire - 100.) * wirePitch(0));
  }
}

BOOST_AUTO_TEST_CASE(space_point_path_fits_position_and_pitch_of_each_hit)
{
  // orig L325-352 collects the points of the plane; L440-450 fits for each hit.
  // The points are exactly linear, so each hit gets its own point and pitch p.
  // spdelta = 0, p0, 2 p0; downstream -> 4 p0, 3 p0, p0.
  Conditions const c;
  TrackData data{spacePointNodes};
  addHitOnLine(data, 100, 10.f);
  addHitOnLine(data, 101, 20.f);
  addHitOnLine(data, 103, 30.f);
  double const p0 = wirePitch(0);
  double const p = wirePitch(2);

  auto const result = run(c, data.input(false));

  BOOST_TEST_REQUIRE(result.XYZ().size() == 3u);
  checkPoint(result.XYZ()[0], 50., 5., 200.);
  checkPoint(result.XYZ()[1], 50., 5., 200. + p0);
  checkPoint(result.XYZ()[2], 50., 5., 200. + 3. * p0);
  checkClose(result.TrkPitchVec(), {p, p, p});
  checkClose(result.dQdx(), {10. / p, 20. / p, 30. / p});
  checkClose(result.ResidualRange(), {4. * p0, 3. * p0, p0});
  BOOST_TEST(static_cast<double>(result.Range()) == 3. * p0, btt::tolerance(1e-5));
  BOOST_TEST(static_cast<double>(result.KineticEnergy()) == 6. * p, btt::tolerance(1e-5));
  checkKeys(result.TpIndices(), {10, 11, 12});
}

BOOST_AUTO_TEST_CASE(space_point_path_shifts_x_for_t0)
{
  // T0 = 10000 ns at 500 ns per tick: TickT0 = 20 (orig L211). With no tick offset,
  // L337-342 moves each space point by -20 / 2 = -10 cm in x.
  Conditions const c;
  TrackData data{spacePointNodes};
  addHitOnLine(data, 100, 10.f);
  addHitOnLine(data, 101, 20.f);

  auto const result = run(c, data.input(false, 10000.));

  BOOST_TEST_REQUIRE(result.XYZ().size() == 2u);
  checkPoint(result.XYZ()[0], 40., 5., 200.);
  checkPoint(result.XYZ()[1], 40., 5., 200. + wirePitch(0));
}

BOOST_AUTO_TEST_CASE(space_point_path_t0_shift_includes_the_tick_offset_quirk)
{
  // Same, with x = (ticks - 100) / 2. orig L338-342 subtracts ConvertTicksToX(20),
  // the x of tick 20 = -40 cm, not the drift in 20 ticks (10 cm): x = 50 + 40.
  Conditions c;
  c.ticksOffset = 100.;
  TrackData data{spacePointNodes};
  addHitOnLine(data, 100, 10.f);
  addHitOnLine(data, 101, 20.f);

  auto const result = run(c, data.input(false, 10000.));

  BOOST_TEST_REQUIRE(result.XYZ().size() == 2u);
  checkPoint(result.XYZ()[0], 90., 5., 200.);
  checkPoint(result.XYZ()[1], 90., 5., 200. + wirePitch(0));
}

BOOST_AUTO_TEST_CASE(space_point_path_z_cut_removes_a_hit_far_from_all_points)
{
  // Hit 2 is at tick 400, 100 cm in x from the only two points: the fit returns
  // lowest() (orig L731-736), which is below any cut (L453).
  Conditions c;
  c.cfg.notOnTrackZcut = -100.;
  TrackData data{spacePointNodes};
  addHitOnLine(data, 100, 10.f);
  addHitOnLine(data, 101, 20.f);
  data.addHit(102, 30.f, 2, 400.f);
  double const p0 = wirePitch(0);

  auto const result = run(c, data.input(false));

  checkKeys(result.TpIndices(), {10, 11});
  checkClose(result.ResidualRange(), {1.5 * p0, 0.5 * p0});
}

BOOST_AUTO_TEST_CASE(space_point_path_keeps_a_far_hit_at_lowest_position_quirk)
{
  // Same without a cut. pitch = -1 is replaced by fTrkPitch (orig L454) and the hit
  // stays, at (lowest, lowest, lowest). Its distance to the previous point is
  // infinite (L464-468), so is the length. L548-549: inf < inf is false, the range
  // counts from the first hit: p0/2, 3 p0/2, inf.
  Conditions const c;
  TrackData data{spacePointNodes};
  addHitOnLine(data, 100, 10.f);
  addHitOnLine(data, 101, 20.f);
  data.addHit(102, 30.f, 2, 400.f);
  double const p0 = wirePitch(0);
  double const p = wirePitch(2);

  auto const result = run(c, data.input(false));

  checkKeys(result.TpIndices(), {10, 11, 12});
  checkClose(result.TrkPitchVec(), {p, p, p});
  BOOST_TEST_REQUIRE(result.XYZ().size() == 3u);
  BOOST_TEST(result.XYZ()[2].X() == lowest);
  BOOST_TEST(result.XYZ()[2].Y() == lowest);
  BOOST_TEST(result.XYZ()[2].Z() == lowest);
  BOOST_TEST_REQUIRE(result.ResidualRange().size() == 3u);
  BOOST_TEST(static_cast<double>(result.ResidualRange()[0]) == 0.5 * p0, btt::tolerance(1e-5));
  BOOST_TEST(static_cast<double>(result.ResidualRange()[1]) == 1.5 * p0, btt::tolerance(1e-5));
  BOOST_TEST(std::isinf(result.ResidualRange()[2]));
  BOOST_TEST(std::isinf(result.Range()));
}

BOOST_AUTO_TEST_CASE(space_point_path_with_one_point_takes_the_fallback_pitch)
{
  // One space point on the plane: both hits get its position and pitch -1
  // (orig L808-821), replaced by fTrkPitch (L454). The points coincide: range 0.
  Conditions const c;
  TrackData data{spacePointNodes};
  addHitOnLine(data, 100, 10.f);
  data.addHit(101, 20.f);
  double const p = wirePitch(2);

  auto const result = run(c, data.input(false));

  BOOST_TEST_REQUIRE(result.XYZ().size() == 2u);
  checkPoint(result.XYZ()[0], 50., 5., 200.);
  checkPoint(result.XYZ()[1], 50., 5., 200.);
  checkClose(result.TrkPitchVec(), {p, p});
  checkExact(result.ResidualRange(), {0.f, 0.f});
  BOOST_TEST(result.Range() == 0.f);
}
