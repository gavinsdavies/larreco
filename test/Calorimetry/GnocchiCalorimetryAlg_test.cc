/**
 * @file   test/Calorimetry/GnocchiCalorimetryAlg_test.cc
 * @brief  Characterization tests of the calo::gnocchi functions that need no geometry.
 *
 * Expected values are traced from GnocchiCalorimetry_module.cc at larreco v11_00_03;
 * "L123" in a comment is a line of that file. Tests whose names end in `_issueN` pin
 * suspected pre-existing issue N of the migration notes.
 */

#define BOOST_TEST_MODULE (GnocchiCalorimetryAlg_test)
#include "boost/test/unit_test.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <vector>

#include "GnocchiCalorimetryTestHelpers.h"

using calo::gnocchi::OrganizedHits;
using namespace gnocchitest;

namespace {

  void checkClose(double actual, double expected)
  {
    // computed values only: relative to the size of the expected value, absolute near zero
    BOOST_CHECK_SMALL(actual - expected, 1e-9 * std::max(1., std::abs(expected)));
  }

  void checkPoint(geo::Point_t const& actual, geo::Point_t const& expected)
  {
    checkClose(actual.X(), expected.X());
    checkClose(actual.Y(), expected.Y());
    checkClose(actual.Z(), expected.Z());
  }

  void checkEntry(OrganizedHits const& entry, unsigned first, std::vector<unsigned> const& shared)
  {
    BOOST_TEST(entry.first == first);
    BOOST_TEST_REQUIRE(entry.second.size() == shared.size());
    for (std::size_t i = 0; i < shared.size(); ++i)
      BOOST_TEST(entry.second[i] == shared[i]);
  }

  /// Three valid points along z, for tests that care only about which hits are used.
  recob::Track straightTrack()
  {
    return makeTrack({{0., 0., 0.}, {0., 0., 1.}, {0., 0., 2.}}, {0., 0., 1.});
  }

  std::vector<std::vector<OrganizedHits>> organize(unsigned method,
                                                   TrackHits const& input,
                                                   unsigned nplanes)
  {
    return calo::gnocchi::OrganizeHits(
      makeConfig(method), input.hits(), input.thms(), straightTrack(), nplanes);
  }

} // namespace

//------------------------------------------------------------------------------
// HitIsValid

BOOST_AUTO_TEST_CASE(hit_with_valid_point_is_valid)
{
  // L527 does not apply; L528 HasValidPoint() is true for the first and last point.
  auto const track = straightTrack();
  recob::TrackHitMeta const first(0u);
  recob::TrackHitMeta const last(2u);
  BOOST_TEST(calo::gnocchi::HitIsValid(&first, track));
  BOOST_TEST(calo::gnocchi::HitIsValid(&last, track));
}

BOOST_AUTO_TEST_CASE(hit_with_int_max_index_is_invalid)
{
  // L59 and L527: index INT_MAX returns false. (L528 would also return false here, as no
  // test track can have that many points, so this cannot tell the two lines apart.)
  auto const track = straightTrack();
  recob::TrackHitMeta const sentinel(static_cast<unsigned>(INT_MAX));
  BOOST_TEST(!calo::gnocchi::HitIsValid(&sentinel, track));
}

BOOST_AUTO_TEST_CASE(hit_with_index_past_the_track_is_invalid)
{
  // L528: HasValidPoint() is false beyond the last point.
  auto const track = straightTrack();
  recob::TrackHitMeta const onePast(3u);
  recob::TrackHitMeta const unsignedMax(UINT_MAX);
  BOOST_TEST(!calo::gnocchi::HitIsValid(&onePast, track));
  BOOST_TEST(!calo::gnocchi::HitIsValid(&unsignedMax, track));
}

BOOST_AUTO_TEST_CASE(hit_on_point_flagged_no_point_is_invalid)
{
  // L528: the point exists but carries the NoPoint flag.
  auto const track =
    makeTrack({{0., 0., 0.}, {0., 0., 1.}, {0., 0., 2.}}, {0., 0., 1.}, {1});
  recob::TrackHitMeta const flagged(1u);
  recob::TrackHitMeta const neighbour(2u);
  BOOST_TEST(!calo::gnocchi::HitIsValid(&flagged, track));
  BOOST_TEST(calo::gnocchi::HitIsValid(&neighbour, track));
}

//------------------------------------------------------------------------------
// OrganizeHits

BOOST_AUTO_TEST_CASE(per_hit_methods_keep_one_entry_per_hit_sorted_by_plane)
{
  // L434-436 selects the individual grouping for methods 0 and 1; L451-453 appends
  // {i, {}} to the hit's plane in input order. Hits 1 and 3 share a snippet and are
  // nevertheless both kept.
  TrackHits input;
  input.add(onPlane(2, 4, 10.f), 0); // 0
  input.add(onPlane(0, 7, 20.f), 0); // 1
  input.add(onPlane(1, 5, 30.f), 1); // 2
  input.add(onPlane(0, 7, 40.f), 1); // 3

  for (unsigned const method : {0u, 1u}) {
    BOOST_TEST_CONTEXT("ChargeMethod " << method)
    {
      auto const result = organize(method, input, 3);
      BOOST_TEST_REQUIRE(result.size() == 3u);
      BOOST_TEST_REQUIRE(result[0].size() == 2u);
      BOOST_TEST_REQUIRE(result[1].size() == 1u);
      BOOST_TEST_REQUIRE(result[2].size() == 1u);
      checkEntry(result[0][0], 1, {});
      checkEntry(result[0][1], 3, {});
      checkEntry(result[1][0], 2, {});
      checkEntry(result[2][0], 0, {});
    }
  }
}

BOOST_AUTO_TEST_CASE(snippet_methods_sort_snippets_by_plane_in_first_seen_order)
{
  // L439-440 selects snippets for methods 2 and 3; L501 picks the plane and L516-519
  // appends a new snippet, so snippets keep the order in which they were first seen.
  TrackHits input;
  input.add(onPlane(2, 9, 10.f), 0); // 0
  input.add(onPlane(0, 8, 20.f), 0); // 1
  input.add(onPlane(2, 4, 30.f), 1); // 2
  input.add(onPlane(1, 5, 40.f), 1); // 3

  for (unsigned const method : {2u, 3u}) {
    BOOST_TEST_CONTEXT("ChargeMethod " << method)
    {
      auto const result = organize(method, input, 3);
      BOOST_TEST_REQUIRE(result.size() == 3u);
      BOOST_TEST_REQUIRE(result[0].size() == 1u);
      BOOST_TEST_REQUIRE(result[1].size() == 1u);
      BOOST_TEST_REQUIRE(result[2].size() == 2u);
      checkEntry(result[0][0], 1, {});
      checkEntry(result[1][0], 3, {});
      checkEntry(result[2][0], 0, {});
      checkEntry(result[2][1], 2, {});
    }
  }
}

BOOST_AUTO_TEST_CASE(invalid_hits_are_dropped_and_not_read)
{
  // L452 and L496 test HitIsValid() before reading the hit, so a null hit pointer for an
  // invalid entry is never dereferenced.
  TrackHits input;
  input.add(onPlane(0, 1, 10.f), static_cast<unsigned>(INT_MAX)); // 0: invalid
  input.add(onPlane(0, 2, 20.f), 0);                              // 1
  input.add(onPlane(1, 3, 30.f), 99);                             // 2: past the track
  input.add(onPlane(1, 4, 40.f), 1);                              // 3
  auto hits = input.hits();
  hits[0] = nullptr;
  hits[2] = nullptr;

  for (unsigned const method : {0u, 1u, 2u, 3u}) {
    BOOST_TEST_CONTEXT("ChargeMethod " << method)
    {
      auto const result = calo::gnocchi::OrganizeHits(
        makeConfig(method), hits, input.thms(), straightTrack(), 2);
      BOOST_TEST_REQUIRE(result.size() == 2u);
      BOOST_TEST_REQUIRE(result[0].size() == 1u);
      BOOST_TEST_REQUIRE(result[1].size() == 1u);
      checkEntry(result[0][0], 1, {});
      checkEntry(result[1][0], 3, {});
    }
  }
}

BOOST_AUTO_TEST_CASE(equal_integrals_on_a_snippet_keep_the_first_hit)
{
  // L490 compares integrals with a strict ">"; with equal values L505 is false and L511
  // appends the later hit to the shared list.
  TrackHits input;
  input.add(onPlane(0, 7, 25.f), 0);
  input.add(onPlane(0, 7, 25.f), 1);
  input.add(onPlane(0, 7, 25.f), 2);

  for (unsigned const method : {2u, 3u}) {
    BOOST_TEST_CONTEXT("ChargeMethod " << method)
    {
      auto const result = organize(method, input, 1);
      BOOST_TEST_REQUIRE(result[0].size() == 1u);
      checkEntry(result[0][0], 0, {1, 2});
    }
  }
}

BOOST_AUTO_TEST_CASE(larger_later_hit_takes_over_the_snippet)
{
  // L495-513, integrals 5, 3, 10, 8:
  //   i=0 new snippet, first=0
  //   i=1 3 > 5 false: shared {1}
  //   i=2 10 > 5: L506 moves 0 to shared {1, 0}, first=2, and L508 stores integral 10
  //   i=3 8 > 10 false (against the stored 10, not the original 5): shared {1, 0, 3}
  TrackHits input;
  input.add(onPlane(0, 7, 5.f), 0);
  input.add(onPlane(0, 7, 3.f), 0);
  input.add(onPlane(0, 7, 10.f), 1);
  input.add(onPlane(0, 7, 8.f), 2);

  for (unsigned const method : {2u, 3u}) {
    BOOST_TEST_CONTEXT("ChargeMethod " << method)
    {
      auto const result = organize(method, input, 1);
      BOOST_TEST_REQUIRE(result[0].size() == 1u);
      checkEntry(result[0][0], 2, {1, 0, 3});
    }
  }
}

BOOST_AUTO_TEST_CASE(a_snippet_needs_the_same_start_end_and_wire)
{
  // L486: all of start tick, end tick and wire number must match. Each later hit differs
  // from hit 0 in exactly one of them. PeakTime is not part of the match.
  TrackHits input;
  HitSpec const base = onPlane(0, 7, 10.f);
  input.add(base, 0);
  HitSpec otherStart = base;
  otherStart.startTick = 101;
  input.add(otherStart, 0);
  HitSpec otherEnd = base;
  otherEnd.endTick = 121;
  input.add(otherEnd, 0);
  HitSpec otherWire = base;
  otherWire.wire = 8;
  input.add(otherWire, 0);
  HitSpec otherPeak = base;
  otherPeak.peakTime = 115.f;
  input.add(otherPeak, 0);

  auto const result = organize(2, input, 1);
  BOOST_TEST_REQUIRE(result[0].size() == 4u);
  checkEntry(result[0][0], 0, {4});
  checkEntry(result[0][1], 1, {});
  checkEntry(result[0][2], 2, {});
  checkEntry(result[0][3], 3, {});
}

BOOST_AUTO_TEST_CASE(a_hit_joins_any_earlier_snippet_not_only_the_last)
{
  // L502-503 searches every snippet already on the plane.
  TrackHits input;
  input.add(onPlane(0, 7, 10.f), 0);
  input.add(onPlane(0, 8, 10.f), 1);
  input.add(onPlane(0, 7, 5.f), 2);

  auto const result = organize(2, input, 1);
  BOOST_TEST_REQUIRE(result[0].size() == 2u);
  checkEntry(result[0][0], 0, {2});
  checkEntry(result[0][1], 1, {});
}

BOOST_AUTO_TEST_CASE(same_wire_on_another_tpc_merges_issue3)
{
  // L484-487: the identifier has no TPC, so wire 7 in TPC 0 and wire 7 in TPC 1 with the
  // same ticks are one snippet. The per-hit methods keep both.
  TrackHits input;
  input.add(onPlane(0, 7, 10.f), 0);
  HitSpec otherTPC = onPlane(0, 7, 20.f);
  otherTPC.tpc = 1;
  input.add(otherTPC, 1);

  auto const snippets = organize(2, input, 1);
  BOOST_TEST_REQUIRE(snippets[0].size() == 1u);
  checkEntry(snippets[0][0], 1, {0});

  auto const individual = organize(1, input, 1);
  BOOST_TEST(individual[0].size() == 2u);
}

BOOST_AUTO_TEST_CASE(same_wire_and_ticks_on_another_plane_stay_separate)
{
  // L501-503: only snippets of the hit's own plane are searched.
  TrackHits input;
  input.add(onPlane(0, 7, 10.f), 0);
  input.add(onPlane(1, 7, 20.f), 1);

  auto const result = organize(2, input, 2);
  BOOST_TEST_REQUIRE(result[0].size() == 1u);
  BOOST_TEST_REQUIRE(result[1].size() == 1u);
  checkEntry(result[0][0], 0, {});
  checkEntry(result[1][0], 1, {});
}

BOOST_AUTO_TEST_CASE(unknown_method_groups_hits_by_snippet_issue6)
{
  // L434-441: anything other than methods 0 and 1 takes the snippet branch.
  TrackHits input;
  input.add(onPlane(0, 7, 10.f), 0);
  input.add(onPlane(0, 7, 5.f), 1);

  auto const result = organize(4, input, 1);
  BOOST_TEST_REQUIRE(result[0].size() == 1u);
  checkEntry(result[0][0], 0, {1});
}

BOOST_AUTO_TEST_CASE(no_hits_give_one_empty_list_per_plane)
{
  // L450 and L493: the result is sized by nplanes before the loop.
  TrackHits const input;
  for (unsigned const method : {0u, 1u, 2u, 3u}) {
    BOOST_TEST_CONTEXT("ChargeMethod " << method)
    {
      auto const result = organize(method, input, 3);
      BOOST_TEST_REQUIRE(result.size() == 3u);
      BOOST_TEST(result[0].empty());
      BOOST_TEST(result[1].empty());
      BOOST_TEST(result[2].empty());
    }
  }
}

//------------------------------------------------------------------------------
// GetCharge

namespace {
  HitSpec chargeSpec()
  {
    HitSpec spec;
    spec.amplitude = 11.5f;
    spec.integral = 22.25f;
    spec.roiSummedADC = 33.75f;
    return spec;
  }

  double chargeOf(unsigned method, std::vector<recob::Hit const*> const& shared)
  {
    auto const hit = makeHit(chargeSpec());
    return calo::gnocchi::GetCharge(makeConfig(method), hit, shared);
  }
}

BOOST_AUTO_TEST_CASE(amplitude_method_returns_peak_amplitude_only)
{
  // L647: copied value; shared hits are not used.
  auto const other = makeHit(onPlane(0, 0, 100.f));
  BOOST_TEST(chargeOf(0, {&other}) == 11.5);
}

BOOST_AUTO_TEST_CASE(integral_method_returns_integral_only)
{
  // L646.
  auto const other = makeHit(onPlane(0, 0, 100.f));
  BOOST_TEST(chargeOf(1, {&other}) == 22.25);
}

BOOST_AUTO_TEST_CASE(summed_adc_method_returns_roi_summed_adc_only)
{
  // L648: ROISummedADC (33.75), not HitSummedADC (9999 in every test hit).
  auto const other = makeHit(onPlane(0, 0, 100.f));
  BOOST_TEST(chargeOf(2, {&other}) == 33.75);
}

BOOST_AUTO_TEST_CASE(summed_integral_method_adds_the_shared_hits)
{
  // L649-654: 22.25 + 100 + 0.5, all exact in float. With no shared hits it is 22.25.
  auto const a = makeHit(onPlane(0, 0, 100.f));
  auto const b = makeHit(onPlane(0, 0, 0.5f));
  BOOST_TEST(chargeOf(3, {&a, &b}) == 122.75);
  BOOST_TEST(chargeOf(3, {}) == 22.25);
}

BOOST_AUTO_TEST_CASE(summed_integral_method_rounds_the_running_sum_to_float)
{
  // L653 starts std::accumulate from hit.Integral(), a float, so each double sum at L654
  // is rounded back to float. 2^24 + 1 rounds to 2^24 both times; a double running sum
  // would give 16777218.
  auto const big = makeHit(onPlane(0, 0, 16777216.f));
  auto const one = makeHit(onPlane(0, 0, 1.f));
  BOOST_TEST(calo::gnocchi::GetCharge(makeConfig(3), big, {&one, &one}) == 16777216.);
}

BOOST_AUTO_TEST_CASE(unknown_method_gives_zero_charge_issue6)
{
  // L655: no error, just zero.
  BOOST_TEST(chargeOf(4, {}) == 0.);
}

//------------------------------------------------------------------------------
// WireToTrajectoryPosition

BOOST_AUTO_TEST_CASE(wire_to_trajectory_does_nothing_when_spatial_sce_is_off)
{
  // L547: the service switch is off, so the input comes back and no offset is asked for.
  auto cfg = makeConfig(1);
  cfg.FieldDistortion = true;
  FakeSpaceCharge sce;
  sce.calPosOffset.constant = {1., 2., 3.};

  auto const out =
    calo::gnocchi::WireToTrajectoryPosition(cfg, {10., 20., 30.}, geo::TPCID{0, 0}, &sce);
  checkPoint(out, {10., 20., 30.});
  BOOST_TEST(sce.calPosQueries.empty());
}

BOOST_AUTO_TEST_CASE(wire_to_trajectory_does_nothing_when_field_distortion_is_off)
{
  // L547: the configuration switch is off.
  auto const cfg = makeConfig(1);
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.calPosOffset.constant = {1., 2., 3.};

  auto const out =
    calo::gnocchi::WireToTrajectoryPosition(cfg, {10., 20., 30.}, geo::TPCID{0, 0}, &sce);
  checkPoint(out, {10., 20., 30.});
  BOOST_TEST(sce.calPosQueries.empty());
}

BOOST_AUTO_TEST_CASE(wire_to_trajectory_adds_calibration_offsets_for_the_tpc)
{
  // L548: GetCalPosOffsets at the input point with the TPC number (not the cryostat);
  // L550-552 add the offsets, with X sign +1.
  auto cfg = makeConfig(1);
  cfg.FieldDistortion = true;
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.calPosOffset.constant = {1., 2., 3.};

  auto const out =
    calo::gnocchi::WireToTrajectoryPosition(cfg, {10., 20., 30.}, geo::TPCID{2, 5}, &sce);
  checkPoint(out, {11., 22., 33.});
  BOOST_TEST_REQUIRE(sce.calPosQueries.size() == 1u);
  checkPoint(sce.calPosQueries[0], {10., 20., 30.});
  BOOST_TEST(sce.calPosTPCs[0] == 5);
  BOOST_TEST(sce.posQueries.empty());
}

BOOST_AUTO_TEST_CASE(wire_to_trajectory_x_sign_flips_only_x)
{
  // L550: X sign -1 applies to X; L551-552 are unaffected.
  auto cfg = makeConfig(1);
  cfg.FieldDistortion = true;
  cfg.FieldDistortionCorrectionXSign = -1.f;
  FakeSpaceCharge sce;
  sce.calSpatial = true;
  sce.calPosOffset.constant = {1., 2., 3.};

  auto const out =
    calo::gnocchi::WireToTrajectoryPosition(cfg, {10., 20., 30.}, geo::TPCID{0, 0}, &sce);
  checkPoint(out, {9., 22., 33.});
}

//------------------------------------------------------------------------------
// GetEfield

namespace {
  /// GetEfield() for a hit on point 1, at (10, 20, 30). Nominal field 0.5 kV/cm.
  double efieldAtPoint1(calo::gnocchi::Config const& cfg, FakeSpaceCharge const& sce)
  {
    FakeDetectorProperties const properties(0.5);
    auto const data = properties.data();
    auto const track = makeTrack({{0., 0., 0.}, {10., 20., 30.}}, {0., 0., 1.});
    auto const hit = makeHit(onPlane(0, 0, 1.f));
    recob::TrackHitMeta const meta(1u);
    return calo::gnocchi::GetEfield(cfg, data, track, hit, &meta, &sce);
  }

  calo::gnocchi::Config distortedConfig()
  {
    auto cfg = makeConfig(1);
    cfg.FieldDistortion = true;
    cfg.FieldDistortionEfield = true;
    cfg.FieldDistortionCorrectionXSign = -1.f;
    return cfg;
  }

  /// Spatial and E field switches on. Relative E offsets (2, 4, 0) give
  /// 0.5 * |(1 + 2, 4, 0)| = 2.5 (L687-691).
  void switchOn(FakeSpaceCharge& sce)
  {
    sce.calSpatial = true;
    sce.simEfield = true;
    sce.calPosOffset.constant = {1., 2., 3.};
    sce.efieldOffset = {2., 4., 0.};
  }
}

BOOST_AUTO_TEST_CASE(efield_is_nominal_when_the_sim_efield_switch_is_off)
{
  // L682-683.
  FakeSpaceCharge sce;
  switchOn(sce);
  sce.simEfield = false;
  BOOST_TEST(efieldAtPoint1(distortedConfig(), sce) == 0.5);
  BOOST_TEST(sce.efieldQueries.empty());
}

BOOST_AUTO_TEST_CASE(efield_is_nominal_when_efield_distortion_is_not_configured)
{
  // L683: FieldDistortionEfield off, everything else on.
  FakeSpaceCharge sce;
  switchOn(sce);
  auto cfg = distortedConfig();
  cfg.FieldDistortionEfield = false;
  BOOST_TEST(efieldAtPoint1(cfg, sce) == 0.5);
  BOOST_TEST(sce.efieldQueries.empty());
}

BOOST_AUTO_TEST_CASE(distorted_efield_of_uncorrected_track_is_looked_up_at_corrected_point)
{
  // L685 calls GetLocation(); L536 corrects an uncorrected track with
  // WireToTrajectoryPosition, so the lookup is at (10 - 1, 20 + 2, 30 + 3).
  FakeSpaceCharge sce;
  switchOn(sce);
  checkClose(efieldAtPoint1(distortedConfig(), sce), 2.5);
  BOOST_TEST_REQUIRE(sce.efieldQueries.size() == 1u);
  checkPoint(sce.efieldQueries[0], {9., 22., 33.});
}

BOOST_AUTO_TEST_CASE(distorted_efield_of_corrected_track_is_looked_up_at_track_point)
{
  // L536-537: a corrected track point is used as it is.
  FakeSpaceCharge sce;
  switchOn(sce);
  auto cfg = distortedConfig();
  cfg.TrackIsFieldDistortionCorrected = true;
  checkClose(efieldAtPoint1(cfg, sce), 2.5);
  BOOST_TEST_REQUIRE(sce.efieldQueries.size() == 1u);
  checkPoint(sce.efieldQueries[0], {10., 20., 30.});
  BOOST_TEST(sce.calPosQueries.empty());
}

BOOST_AUTO_TEST_CASE(efield_uses_sim_switch_and_offsets_not_calibration_ones_issue4)
{
  // L683 and L685 read EnableSimEfieldSCE and GetEfieldOffsets. The calibration switch
  // and offsets have no effect.
  FakeSpaceCharge calOnly;
  calOnly.calEfield = true;
  calOnly.calEfieldOffset = {2., 4., 0.};
  BOOST_TEST(efieldAtPoint1(distortedConfig(), calOnly) == 0.5);

  FakeSpaceCharge simOnly;
  simOnly.simEfield = true;
  simOnly.efieldOffset = {2., 4., 0.};
  simOnly.calEfieldOffset = {9., 9., 9.};
  checkClose(efieldAtPoint1(distortedConfig(), simOnly), 2.5);
}
