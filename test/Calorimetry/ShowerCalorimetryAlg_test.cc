////////////////////////////////////////////////////////////////////////
// \file ShowerCalorimetryAlg_test.cc
//
// \brief Characterization tests of calo::computeShowerCalorimetry().
//
// Expected values are traced from the original module, ShowerCalorimetry_module.cc of
// larreco v11_00_03 (e72c2dcd). "L123" means line 123 of that file. The tests record what
// the code does, including behaviour that looks wrong ("issueN" is item SN of the migration
// notes).
//
// Geometry: the "standard" LArTPC detector of larcorealg (LArTPCdetector.gdml), built
// without art. One cryostat, one TPC, planes 0, 1, 2 with views U, V, Z, wire pitch 0.3 cm,
// Z wires vertical, U and V wires at 60 degrees from vertical.
////////////////////////////////////////////////////////////////////////

#define BOOST_TEST_MODULE (ShowerCalorimetryAlg_test)
#include "boost/test/unit_test.hpp"

#include "larreco/Calorimetry/ShowerCalorimetryAlg.h"

#include "larcorealg/Geometry/PlaneGeo.h"
#include "larcorealg/Geometry/StandaloneGeometrySetup.h"
#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "larcoreobj/SimpleTypesAndConstants/PhysicalConstants.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_vectors.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Shower.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "larevt/SpaceCharge/SpaceCharge.h"

#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"

#include <TVector3.h>

#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <optional>
#include <string>
#include <vector>

// Relative tolerance of 1e-5, in the percent units of BOOST_CHECK_CLOSE. Used only for values
// the algorithm computes: it works partly in float, so they differ from the double value.
#define CHECK_NEAR(got, want)                                                                      \
  BOOST_CHECK_CLOSE(static_cast<double>(got), static_cast<double>(want), 1e-3)

namespace {

  //--------------------------------------------------------------------------
  geo::WireReadoutGeom const& wireReadout()
  {
    static auto const geometry = [] {
      fhicl::ParameterSet pset;
      pset.put("GDML", std::string{"LArTPCdetector.gdml"}); // found through FW_SEARCH_PATH
      pset.put("SurfaceY", 690.);
      return lar::standalone::SetupGeometry(pset);
    }();
    static auto const readout = lar::standalone::SetupReadout({}, geometry.get());
    return *readout;
  }

  //--------------------------------------------------------------------------
  struct Pos {
    double x;
    double y;
    double z;
  };

  // The algorithm reads Integral(), View() and WireID() of a hit; the rest is filler.
  recob::Hit makeHit(geo::WireID const& wire, geo::View_t view, float integral)
  {
    return recob::Hit(0,   // channel
                      0,   // start tick
                      10,  // end tick
                      5.f, // peak time
                      1.f, // sigma peak time
                      1.f, // RMS
                      10.f,
                      1.f,
                      0.f, // ROI summed ADC
                      0.f, // hit summed ADC
                      integral,
                      1.f,
                      1, // multiplicity
                      0, // local index
                      1.f,
                      1,
                      view,
                      geo::kCollection,
                      wire);
  }

  // The algorithm reads Direction(), ShowerStart() and Length() of a shower.
  recob::Shower makeShower(TVector3 const& direction,
                           TVector3 const& start = TVector3(0., 0., 0.),
                           double length = 50.)
  {
    return recob::Shower(
      direction, TVector3(), start, TVector3(), {}, {}, {}, {}, 0, 0, length, 0.1);
  }

  //--------------------------------------------------------------------------
  // The three parallel inputs of the algorithm, one entry per hit.
  struct Input {
    std::vector<recob::Hit> hits;
    std::vector<std::size_t> keys;
    std::vector<recob::SpacePoint> points;
    std::vector<bool> hasPoint;

    // By default the hit's view number equals its plane number, as in this geometry.
    void add(unsigned int plane,
             std::size_t key,
             std::optional<Pos> const& pos,
             float integral = 100.f,
             unsigned int tpc = 0u,
             std::optional<geo::View_t> view = std::nullopt)
    {
      auto const wire = static_cast<unsigned int>(hits.size());
      hits.push_back(makeHit(geo::WireID(0, tpc, plane, wire),
                             view.value_or(static_cast<geo::View_t>(plane)),
                             integral));
      keys.push_back(key);

      Pos const p = pos.value_or(Pos{0., 0., 0.});
      double const xyz[3] = {p.x, p.y, p.z};
      double const err[6] = {0., 0., 0., 0., 0., 0.};
      points.emplace_back(xyz, err, 1., static_cast<int>(wire));
      hasPoint.push_back(pos.has_value());
    }

    std::vector<recob::Hit const*> hitPointers() const
    {
      std::vector<recob::Hit const*> result;
      for (auto const& hit : hits)
        result.push_back(&hit);
      return result;
    }

    std::vector<recob::SpacePoint const*> pointPointers() const
    {
      std::vector<recob::SpacePoint const*> result;
      for (std::size_t i = 0; i < points.size(); ++i)
        result.push_back(hasPoint[i] ? &points[i] : nullptr);
      return result;
    }
  };

  //--------------------------------------------------------------------------
  // Space charge provider with chosen offsets. The algorithm asks for two calibration
  // position offsets per hit (L185 then L188): odd calls return `posOffset`, even calls
  // return `dirOffset`. Every switch except the spatial calibration one is always on.
  class FakeSpaceCharge : public spacecharge::SpaceCharge {
  public:
    bool calSpatial{false};
    geo::Vector_t posOffset{0., 0., 0.};
    geo::Vector_t dirOffset{0., 0., 0.};
    mutable std::vector<geo::Point_t> points;
    mutable std::vector<int> tpcs;

    bool EnableSimSpatialSCE() const override { return true; }
    bool EnableSimEfieldSCE() const override { return true; }
    bool EnableCorrSCE() const override { return true; }
    bool EnableCalSpatialSCE() const override { return calSpatial; }
    bool EnableCalEfieldSCE() const override { return true; }

    geo::Vector_t GetPosOffsets(geo::Point_t const&) const override { return {0., 0., 0.}; }
    geo::Vector_t GetEfieldOffsets(geo::Point_t const&) const override { return {0., 0., 0.}; }
    geo::Vector_t GetCalPosOffsets(geo::Point_t const& point, int const& tpc) const override
    {
      points.push_back(point);
      tpcs.push_back(tpc);
      return (points.size() % 2 == 1) ? posOffset : dirOffset;
    }
    geo::Vector_t GetCalEfieldOffsets(geo::Point_t const&, int const&) const override
    {
      return {0., 0., 0.};
    }
  };

  //--------------------------------------------------------------------------
  // Stand-in for CalorimetryAlg::dEdx_AREA that records its arguments.
  struct DedxRecorder {
    std::function<double(recob::Hit const&, double)> value = [](recob::Hit const&, double) {
      return 1.;
    };
    std::vector<recob::Hit const*> hits;
    std::vector<double> pitches;

    calo::HitdEdxFunction function()
    {
      return [this](recob::Hit const& hit, double pitch) -> double {
        hits.push_back(&hit);
        pitches.push_back(pitch);
        return value(hit, pitch);
      };
    }
  };

  //--------------------------------------------------------------------------
  std::vector<anab::Calorimetry> run(Input const& input,
                                     recob::Shower const& shower,
                                     FakeSpaceCharge const& sce,
                                     DedxRecorder& dedx,
                                     bool correctSCE = false)
  {
    return calo::computeShowerCalorimetry({correctSCE},
                                          shower,
                                          input.hitPointers(),
                                          input.keys,
                                          input.pointPointers(),
                                          wireReadout(),
                                          sce,
                                          dedx.function());
  }

  void checkKeys(anab::Calorimetry const& object, std::vector<std::size_t> const& expected)
  {
    auto const& keys = object.TpIndices();
    BOOST_CHECK_EQUAL_COLLECTIONS(keys.begin(), keys.end(), expected.begin(), expected.end());
  }

  void checkPlane(anab::Calorimetry const& object, unsigned int tpc, unsigned int plane)
  {
    BOOST_REQUIRE(object.PlaneID().isValid);
    BOOST_CHECK_EQUAL(object.PlaneID().Cryostat, 0u);
    BOOST_CHECK_EQUAL(object.PlaneID().TPC, tpc);
    BOOST_CHECK_EQUAL(object.PlaneID().Plane, plane);
  }

  // Position of a stored point; exact, because the algorithm only copies the value.
  void checkPosition(anab::Calorimetry const& object, std::size_t i, float x, float y, float z)
  {
    BOOST_CHECK_EQUAL(object.XYZ().at(i).X(), static_cast<double>(x));
    BOOST_CHECK_EQUAL(object.XYZ().at(i).Y(), static_cast<double>(y));
    BOOST_CHECK_EQUAL(object.XYZ().at(i).Z(), static_cast<double>(z));
  }

  // Common input of the space charge tests: one Z-plane hit and a unit direction with all
  // three components non-zero. L173-175: cosgamma = |0*0.6 + 1*0.64| = 0.64, so the
  // uncorrected pitch is 0.3/0.64 = 0.46875 and pitch*direction = (0.225, 0.28125, 0.3).
  Input oneCollectionHit()
  {
    Input input;
    input.add(2, 5, Pos{10., 20., 30.});
    return input;
  }
  TVector3 const kSkewDirection{0.48, 0.6, 0.64};
  geo::Vector_t const kPosOffset{0.01, 0.02, 0.04};
  geo::Vector_t const kDirOffset{0.003, 0.007, 0.009};
}

//----------------------------------------------------------------------------
// The hand traces below rely on these properties. A failure here is a fixture problem.
BOOST_AUTO_TEST_CASE(geometry_fixture_matches_trace)
{
  auto const& geom = wireReadout();
  geo::TPCID const tpc{0, 0};

  BOOST_REQUIRE_EQUAL(geom.Nplanes(), 3u);
  BOOST_CHECK_EQUAL(geom.Plane(geo::PlaneID{0, 0, 0}).View(), geo::kU);
  BOOST_CHECK_EQUAL(geom.Plane(geo::PlaneID{0, 0, 1}).View(), geo::kV);
  BOOST_CHECK_EQUAL(geom.Plane(geo::PlaneID{0, 0, 2}).View(), geo::kZ);
  for (unsigned int plane = 0; plane < 3; ++plane)
    CHECK_NEAR(geom.Plane(geo::PlaneID{0, 0, plane}).WirePitch(), 0.3);

  double const half_pi = 0.5 * ::util::pi<>();
  CHECK_NEAR(geom.WireAngleToVertical(geo::kZ, tpc), half_pi);
  for (auto const view : {geo::kU, geo::kV}) {
    double const angle = geom.WireAngleToVertical(view, tpc) - half_pi;
    CHECK_NEAR(std::cos(angle), 0.5);
    CHECK_NEAR(std::abs(std::sin(angle)), std::sqrt(3.) / 2.);
  }
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(no_hits_gives_one_empty_object_per_plane)
{
  // L123: the plane loop runs over all planes whatever the hits; L128-140: empty vectors,
  // invalid plane ID, zero energy; L142: the hit loop does not run; L220: object made anyway.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  DedxRecorder dedx;
  auto const result =
    run(Input{}, makeShower({0., 0., 1.}, {0., 0., 0.}, 123.456), sce, dedx, true);

  BOOST_REQUIRE_EQUAL(result.size(), 3u);
  for (auto const& object : result) {
    BOOST_CHECK(object.dEdx().empty());
    BOOST_CHECK(object.dQdx().empty());
    BOOST_CHECK(object.TrkPitchVec().empty());
    BOOST_CHECK(object.ResidualRange().empty());
    BOOST_CHECK(object.DeadWireResRC().empty());
    BOOST_CHECK(object.XYZ().empty());
    BOOST_CHECK(object.TpIndices().empty());
    BOOST_CHECK_EQUAL(object.KineticEnergy(), 0.f);
    // L109: the length is narrowed to float and copied
    BOOST_CHECK_EQUAL(object.Range(), static_cast<float>(123.456));
    BOOST_CHECK(!object.PlaneID().isValid);
  }
  BOOST_CHECK(dedx.hits.empty());
  BOOST_CHECK(sce.points.empty());
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(empty_planes_keep_their_slot_and_have_invalid_plane_id)
{
  // L117-120: only list 1 is filled; L123-233: objects 0 and 2 are still made, at their index.
  Input input;
  input.add(1, 9, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  BOOST_REQUIRE_EQUAL(result.size(), 3u);
  BOOST_CHECK(result[0].dEdx().empty());
  BOOST_CHECK(!result[0].PlaneID().isValid);
  BOOST_CHECK_EQUAL(result[1].dEdx().size(), 1u);
  checkPlane(result[1], 0u, 1u);
  BOOST_CHECK(result[2].dEdx().empty());
  BOOST_CHECK(!result[2].PlaneID().isValid);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(planes_in_plane_order_hits_in_input_order_keys_from_hit_keys)
{
  // L117-120: hit positions are appended to their plane's list in input order, giving
  // plane 0: {1, 4}, plane 1: {3}, plane 2: {0, 2}. L123, L142-147: objects in plane order,
  // entries in list order; the stored index is the hit's key (L147), not its position.
  Input input;
  input.add(2, 40, Pos{40., 0., 0.}, 40.f);
  input.add(0, 7, Pos{7., 0., 0.}, 7.f);
  input.add(2, 3, Pos{3., 0., 0.}, 3.f);
  input.add(1, 100, Pos{100., 0., 0.}, 100.f);
  input.add(0, 2, Pos{2., 0., 0.}, 2.f);
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  dedx.value = [](recob::Hit const& hit, double) -> double { return hit.Integral(); };
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  BOOST_REQUIRE_EQUAL(result.size(), 3u);
  checkPlane(result[0], 0u, 0u);
  checkPlane(result[1], 0u, 1u);
  checkPlane(result[2], 0u, 2u);
  checkKeys(result[0], {7, 2});
  checkKeys(result[1], {100});
  checkKeys(result[2], {40, 3});

  // the other per-hit vectors follow the same order
  BOOST_CHECK_EQUAL(result[0].dEdx()[0], 7.f);
  BOOST_CHECK_EQUAL(result[0].dEdx()[1], 2.f);
  BOOST_CHECK_EQUAL(result[2].dEdx()[0], 40.f);
  BOOST_CHECK_EQUAL(result[2].dEdx()[1], 3.f);
  checkPosition(result[0], 1, 2.f, 0.f, 0.f);
  checkPosition(result[2], 0, 40.f, 0.f, 0.f);

  // L214 is called plane by plane
  std::vector<recob::Hit const*> const order{
    &input.hits[1], &input.hits[4], &input.hits[3], &input.hits[0], &input.hits[2]};
  BOOST_CHECK_EQUAL_COLLECTIONS(dedx.hits.begin(), dedx.hits.end(), order.begin(), order.end());
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(plane_id_comes_from_first_hit_even_when_it_is_skipped)
{
  // L146 sets the plane ID before the space point test at L155-164. The first hit (TPC 1,
  // no space point) sets it; the second (TPC 0) finds it valid and leaves it. The skipped
  // hit needs no geometry of its TPC: L148 always looks in TPC 0.
  Input input;
  input.add(2, 11, std::nullopt, 100.f, 1u);
  input.add(2, 12, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  BOOST_REQUIRE_EQUAL(result.size(), 3u);
  checkPlane(result[2], 1u, 2u);
  checkKeys(result[2], {11, 12});
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(hit_without_space_point_keeps_slot_and_key_with_zeros_issue7)
{
  // L147 stores the key, L164 then leaves the loop pass, so every other element keeps its
  // initial value: 0 from L128-135, (0, 0, 0) for the position (L134).
  Input input;
  input.add(2, 11, Pos{1., 2., 3.});
  input.add(2, 22, std::nullopt);
  input.add(2, 33, Pos{4., 5., 6.});
  FakeSpaceCharge sce;
  sce.calSpatial = true; // zero offsets
  DedxRecorder dedx;
  dedx.value = [](recob::Hit const&, double) { return 2.5; };
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx, true);

  auto const& object = result.at(2);
  checkKeys(object, {11, 22, 33});
  BOOST_REQUIRE_EQUAL(object.dEdx().size(), 3u);
  BOOST_CHECK_EQUAL(object.dEdx()[1], 0.f);
  BOOST_CHECK_EQUAL(object.dQdx().at(1), 0.f);
  BOOST_CHECK_EQUAL(object.TrkPitchVec().at(1), 0.f);
  BOOST_CHECK_EQUAL(object.ResidualRange().at(1), 0.f);
  BOOST_CHECK_EQUAL(object.DeadWireResRC().at(1), 0.f);
  checkPosition(object, 1, 0.f, 0.f, 0.f);

  BOOST_CHECK_EQUAL(object.dEdx()[0], 2.5f);
  BOOST_CHECK_EQUAL(object.dEdx()[2], 2.5f);
  checkPosition(object, 2, 4.f, 5.f, 6.f);
  BOOST_CHECK_EQUAL(object.KineticEnergy(), 5.f); // L216 is not reached for the skipped hit

  // neither dE/dx (L214) nor the space charge provider (L185, L188) sees the skipped hit
  BOOST_CHECK_EQUAL(dedx.hits.size(), 2u);
  BOOST_CHECK_EQUAL(sce.points.size(), 4u);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(pitch_and_dqdx_on_vertical_wires)
{
  // L170-175: angleToVert = 0 (to float precision), cosgamma = |0*0 + 1*0.6| = 0.6,
  // pitch = 0.3/0.6 = 0.5. L210: dQ/dx = 100/0.5. L134-135: dead wire entries stay 0.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.}, 100.f);
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0.8, 0., 0.6}), sce, dedx);

  auto const& object = result.at(2);
  CHECK_NEAR(object.TrkPitchVec().at(0), 0.5);
  CHECK_NEAR(object.dQdx().at(0), 200.);
  BOOST_CHECK_EQUAL(object.DeadWireResRC().at(0), 0.f);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(pitch_on_inclined_wires_uses_sin_with_y_and_cos_with_z)
{
  // L170-175 with angleToVert = +-60 degrees. Direction along z: cosgamma = cos 60 = 0.5,
  // pitch 0.6. Direction along y: cosgamma = sin 60, pitch 0.3/(sqrt(3)/2). Both planes.
  Input input;
  input.add(0, 0, Pos{1., 2., 3.});
  input.add(1, 1, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;

  auto const alongZ = run(input, makeShower({0., 0., 1.}), sce, dedx);
  CHECK_NEAR(alongZ.at(0).TrkPitchVec().at(0), 0.6);
  CHECK_NEAR(alongZ.at(1).TrkPitchVec().at(0), 0.6);

  auto const alongY = run(input, makeShower({0., 1., 0.}), sce, dedx);
  CHECK_NEAR(alongY.at(0).TrkPitchVec().at(0), 0.6 / std::sqrt(3.));
  CHECK_NEAR(alongY.at(1).TrkPitchVec().at(0), 0.6 / std::sqrt(3.));
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(pitch_is_raised_to_wire_pitch)
{
  // A direction of length 2 gives cosgamma = 2 (L173-174), so L175 halves the pitch and
  // L176 puts it back to the wire pitch (an exact copy of the float wire pitch).
  Input input;
  input.add(2, 0, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 2.}), sce, dedx);

  float const wire_pitch = wireReadout().Plane(geo::PlaneID{0, 0, 2}).WirePitch();
  BOOST_CHECK_EQUAL(result.at(2).TrkPitchVec().at(0), wire_pitch);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(zero_direction_gives_wire_pitch_without_correction)
{
  // cosgamma = 0 at L173, the test at L175 fails, the pitch stays the wire pitch.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 0.}), sce, dedx);

  float const wire_pitch = wireReadout().Plane(geo::PlaneID{0, 0, 2}).WirePitch();
  BOOST_CHECK_EQUAL(result.at(2).TrkPitchVec().at(0), wire_pitch);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(nan_direction_gives_wire_pitch_without_correction)
{
  // cosgamma = NaN at L173; "NaN > 0" (L175) and "wire_pitch < wire_pitch" (L176) are false.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result =
    run(input, makeShower({0., std::numeric_limits<double>::quiet_NaN(), 1.}), sce, dedx);

  float const wire_pitch = wireReadout().Plane(geo::PlaneID{0, 0, 2}).WirePitch();
  BOOST_CHECK_EQUAL(result.at(2).TrkPitchVec().at(0), wire_pitch);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(dedx_function_gets_the_hit_and_the_stored_pitch)
{
  // L214: the arguments are the hit itself and pitch[k], the float of L177 widened to
  // double. The result is stored as float.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  dedx.value = [](recob::Hit const&, double) { return 0.1; };
  auto const result = run(input, makeShower({0.8, 0., 0.6}), sce, dedx);

  auto const& object = result.at(2);
  BOOST_REQUIRE_EQUAL(dedx.hits.size(), 1u);
  BOOST_CHECK_EQUAL(dedx.hits[0], &input.hits[0]);
  BOOST_CHECK_EQUAL(dedx.pitches[0], static_cast<double>(object.TrkPitchVec().at(0)));
  BOOST_CHECK_EQUAL(object.dEdx().at(0), static_cast<float>(0.1));
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(positions_are_stored_with_float_precision)
{
  // L150-159 copy the space point into floats; L205 stores those.
  Input input;
  input.add(2, 0, Pos{10.1, 20.2, 30.3});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  checkPosition(result.at(2),
                0,
                static_cast<float>(10.1),
                static_cast<float>(20.2),
                static_cast<float>(30.3));
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(residual_range_is_distance_to_shower_start)
{
  // L206-208: from start (1, 2, 3) to (4, 6, 15) is (3, 4, 12), length 13.
  Input input;
  input.add(2, 0, Pos{4., 6., 15.});
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 1.}, {1., 2., 3.}), sce, dedx);

  BOOST_CHECK_EQUAL(result.at(2).ResidualRange().at(0), 13.f);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(no_correction_when_config_is_off)
{
  // L180: fSCE false, so the offsets are never asked for, whatever the provider says.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset = kPosOffset;
  sce.dirOffset = kDirOffset;
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(), makeShower(kSkewDirection), sce, dedx, false);

  CHECK_NEAR(result.at(2).TrkPitchVec().at(0), 0.46875);
  checkPosition(result.at(2), 0, 10.f, 20.f, 30.f);
  BOOST_CHECK(sce.points.empty());
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(no_correction_when_provider_spatial_switch_is_off)
{
  // L180: fSCE true but EnableCalSpatialSCE() false; the other switches (on) do not matter.
  FakeSpaceCharge sce;
  sce.calSpatial = false;
  sce.posOffset = kPosOffset;
  sce.dirOffset = kDirOffset;
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(), makeShower(kSkewDirection), sce, dedx, true);

  CHECK_NEAR(result.at(2).TrkPitchVec().at(0), 0.46875);
  checkPosition(result.at(2), 0, 10.f, 20.f, 30.f);
  BOOST_CHECK(sce.points.empty());
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(correction_changes_pitch_and_position_with_these_signs)
{
  // L185: offsets P at the space point. L188-192: offsets D at point + pitch*direction.
  // L194-199: pitch = |(u.x - D.x + P.x, u.y + D.y - P.y, u.z + D.z - P.z)| with
  // u = pitch*direction = (0.225, 0.28125, 0.3). L201-203: X - P.x, Y + P.y, Z + P.z.
  // L210 and L214 use the corrected pitch.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset = kPosOffset;
  sce.dirOffset = kDirOffset;
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(), makeShower(kSkewDirection), sce, dedx, true);

  double const x = 0.225 - 0.003 + 0.01;   // 0.232
  double const y = 0.28125 + 0.007 - 0.02; // 0.26825
  double const z = 0.3 + 0.009 - 0.04;     // 0.269
  double const pitch = std::sqrt(x * x + y * y + z * z);

  auto const& object = result.at(2);
  CHECK_NEAR(object.TrkPitchVec().at(0), pitch);
  CHECK_NEAR(object.dQdx().at(0), 100. / pitch);
  checkPosition(object,
                0,
                static_cast<float>(10. - 0.01),
                static_cast<float>(20. + 0.02),
                static_cast<float>(30. + 0.04));
  BOOST_REQUIRE_EQUAL(dedx.pitches.size(), 1u);
  BOOST_CHECK_EQUAL(dedx.pitches[0], static_cast<double>(object.TrkPitchVec().at(0)));

  // the two requests: the space point, then one pitch along the shower, both for TPC 0
  BOOST_REQUIRE_EQUAL(sce.points.size(), 2u);
  BOOST_CHECK_EQUAL(sce.points[0].X(), 10.);
  BOOST_CHECK_EQUAL(sce.points[0].Y(), 20.);
  BOOST_CHECK_EQUAL(sce.points[0].Z(), 30.);
  CHECK_NEAR(sce.points[1].X(), 10.225);
  CHECK_NEAR(sce.points[1].Y(), 20.28125);
  CHECK_NEAR(sce.points[1].Z(), 30.3);
  BOOST_CHECK_EQUAL(sce.tpcs[0], 0);
  BOOST_CHECK_EQUAL(sce.tpcs[1], 0);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(residual_range_uses_the_corrected_position)
{
  // L201-208: corrected point is (9.99, 20.02, 30.04); the start is (3, 4, 0) below it.
  // From the uncorrected point the distance would be 4.990.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset = kPosOffset;
  sce.dirOffset = kDirOffset;
  DedxRecorder dedx;
  auto const result =
    run(oneCollectionHit(), makeShower(kSkewDirection, {6.99, 16.02, 30.04}), sce, dedx, true);

  CHECK_NEAR(result.at(2).ResidualRange().at(0), 5.);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(correction_with_zero_offsets_keeps_unit_direction_values)
{
  // L194-199 with P = D = 0: pitch = |pitch*direction| = pitch for a unit direction.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(), makeShower(kSkewDirection), sce, dedx, true);

  CHECK_NEAR(result.at(2).TrkPitchVec().at(0), 0.46875);
  checkPosition(result.at(2), 0, 10.f, 20.f, 30.f);
  BOOST_CHECK_EQUAL(sce.points.size(), 2u);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(corrected_pitch_has_no_lower_limit_issue5)
{
  // Direction along z: pitch 0.3 (L173-177). L197: z = 0.3 + D.z - P.z
  // = 0.3 - 0.2 - 0.05 = 0.05, below the wire pitch; nothing raises it after L199.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.posOffset = geo::Vector_t{0., 0., 0.05};
  sce.dirOffset = geo::Vector_t{0., 0., -0.2};
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(), makeShower({0., 0., 1.}), sce, dedx, true);

  CHECK_NEAR(result.at(2).TrkPitchVec().at(0), 0.05);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(zero_corrected_pitch_gives_infinite_dqdx_issue5)
{
  // Zero direction: pitch = wire pitch at L177, then dir_corr = 0 (L194-199) with zero
  // offsets, so pitch = 0. L210: 100/0 = +infinity. L214 is called with pitch 0.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(), makeShower({0., 0., 0.}), sce, dedx, true);

  auto const& object = result.at(2);
  BOOST_CHECK_EQUAL(object.TrkPitchVec().at(0), 0.f);
  BOOST_CHECK(std::isinf(object.dQdx().at(0)));
  BOOST_CHECK_GT(object.dQdx().at(0), 0.f);
  BOOST_REQUIRE_EQUAL(dedx.pitches.size(), 1u);
  BOOST_CHECK_EQUAL(dedx.pitches[0], 0.);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(nan_direction_with_correction_gives_nan_pitch_quirk)
{
  // Without correction the pitch falls back to the wire pitch (L175-176). With it, L196
  // multiplies the NaN component into dir_corr, so L199 stores NaN; L210 and L214 get it.
  // The position (L201-203) does not depend on the direction.
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  DedxRecorder dedx;
  auto const result = run(oneCollectionHit(),
                          makeShower({0., std::numeric_limits<double>::quiet_NaN(), 1.}),
                          sce,
                          dedx,
                          true);

  auto const& object = result.at(2);
  BOOST_CHECK(std::isnan(object.TrkPitchVec().at(0)));
  BOOST_CHECK(std::isnan(object.dQdx().at(0)));
  BOOST_REQUIRE_EQUAL(dedx.pitches.size(), 1u);
  BOOST_CHECK(std::isnan(dedx.pitches[0]));
  checkPosition(object, 0, 10.f, 20.f, 30.f);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(kinetic_energy_is_sum_of_dedx_without_pitch_issue1)
{
  // L216 adds dE/dx [MeV/cm] per hit, for each plane separately (L140). The pitches are
  // 0.3 cm on plane 2 and 0.6 cm on plane 0, so a sum of dE/dx*pitch would give 1.65 and 2.4.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.}, 2.f);
  input.add(2, 1, Pos{1., 2., 4.}, 3.5f);
  input.add(0, 2, Pos{1., 2., 5.}, 4.f);
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  dedx.value = [](recob::Hit const& hit, double) -> double { return hit.Integral(); };
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  BOOST_CHECK_EQUAL(result.at(2).KineticEnergy(), 5.5f);
  BOOST_CHECK_EQUAL(result.at(0).KineticEnergy(), 4.f);
  BOOST_CHECK_EQUAL(result.at(1).KineticEnergy(), 0.f);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(one_infinite_dedx_makes_plane_energy_infinite_issue6)
{
  // L214-216: no check on the value before it is added.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.}, 1.f);
  input.add(2, 1, Pos{1., 2., 4.}, 2.f);
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  dedx.value = [](recob::Hit const& hit, double) -> double {
    return hit.Integral() == 1.f ? std::numeric_limits<double>::infinity() : 2.;
  };
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  BOOST_CHECK(std::isinf(result.at(2).dEdx().at(0)));
  BOOST_CHECK_EQUAL(result.at(2).dEdx().at(1), 2.f);
  BOOST_CHECK(std::isinf(result.at(2).KineticEnergy()));
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(wire_angle_is_looked_up_by_hit_view_not_plane_issue4)
{
  // A plane 2 hit that says view U. L119 files it under plane 2 (WireID), L148 and L170
  // use the view: the U wire angle gives pitch 0.6 where the Z wires would give 0.3.
  Input input;
  input.add(2, 0, Pos{1., 2., 3.}, 100.f, 0u, geo::kU);
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const result = run(input, makeShower({0., 0., 1.}), sce, dedx);

  BOOST_CHECK(result.at(0).dEdx().empty());
  checkPlane(result.at(2), 0u, 2u);
  CHECK_NEAR(result.at(2).TrkPitchVec().at(0), 0.6);
}

//----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(view_number_beyond_planes_throws_even_for_skipped_hit_issue4)
{
  // L148 asks for plane number View() = kY = 3 of a three-plane TPC, which throws. It runs
  // before the space point test, so a hit that would be skipped throws too.
  Input input;
  input.add(2, 0, std::nullopt, 100.f, 0u, geo::kY);
  FakeSpaceCharge sce;
  DedxRecorder dedx;
  auto const shower = makeShower({0., 0., 1.});

  BOOST_CHECK_THROW(run(input, shower, sce, dedx), cet::exception);
}
