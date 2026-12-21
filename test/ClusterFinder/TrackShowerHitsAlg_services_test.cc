/**
 * @file   TrackShowerHitsAlg_services_test.cc
 * @brief  Characterization tests for tss::sortHits() and tss::findEMClusters() that need a
 *         geometry and, for all but one case, the hidden art service geo::WireReadout.
 *
 * *** NOT REGISTERED IN CMAKE. NEEDS FIXTURE. ***
 *
 * Why: the tss::Hit2D constructor calls pma::WireDriftToCm() (larreco/RecoAlg/PMAlg/
 * Utilities.cxx L286-296), which does `art::ServiceHandle<geo::WireReadout>`. Any case that
 * builds a Hit2D therefore needs an art service registry that holds a WireReadout service, a
 * geo::GeometryCore, and a detinfo::DetectorPropertiesData with x-ticks offsets for the TPCs
 * of that geometry (Hit2D calls detProp.ConvertTicksToX()). Nothing in the LArSoft checkout
 * provides that (geometry_unit_test_base.h gives a GeometryCore but registers no art
 * service; the `ArtServiceHelper` pattern is in dunecore, which larreco must not depend on).
 * The two functions in namespace `fixture` below are declared and deliberately NOT defined:
 * define them (or replace them) once a fixture exists, or after pma::WireDriftToCm() has an
 * overload that takes a geo::WireReadoutGeom (MIGRATION_NOTES.md section 6), then register the
 * file (see test/ClusterFinder/CMakeLists.txt). Until then this file is not compiled.
 *
 * Case 1 needs the geometry and detector properties only (no Hit2D is built, so no
 * WireReadout service). All others need the full fixture. Each case says which.
 *
 * Assumptions about the fixture geometry, stated so that the traces stay independent of it:
 *  - the geometry has at least one TPC with at least two planes; cases 2 and 11 need two TPCs;
 *  - wire pitch p <= 1 cm and drift scale c <= 0.1 cm per tick in the planes used, so that
 *    two hits at most 3 wires and 25 ticks apart are less than 5 cm apart:
 *    (3p)^2 + (25c)^2 <= 15.25 cm^2 < 25 cm^2 (DUNE FD: p ~ 0.47 cm, c ~ 0.08 cm/tick);
 *  - nothing else about positions is asserted, so no case depends on the exact p or c.
 * Cases whose result depends on the exact positions (FindMoreShowers on a multi-hit
 * cluster) are not written; see TESTS.md.
 *
 * Expected values are traced from the ORIGINAL module at v10_06_07
 * (larreco/ClusterFinder/TrackShowerSplitter/TrackShowerHits_module.cc, "module Lnnn") and
 * the unchanged helpers Segmentation2D/SimpleClustering.cxx ("SC Lnnn") and
 * Segmentation2D/Segmentation2D.cxx ("S2D Lnnn"); line numbers from
 * `git show v10_06_07:<path> | cat -n`.
 *
 * Hit pattern used throughout (the hit fields the algorithm reads are WireID, PeakTime,
 * StartTick and EndTick; the rest is fixed):
 *  - blob(n): hit i = 0..n-1 on wire 101 + i%4, peak tick 200 + i/4, ROI [peak-2, peak+2].
 *    SC hitsTouching L180-193 (h1 = hit already in a cluster, h2 = new hit): the same wire
 *    with the same peak is "not touching" (L182), otherwise the wires must be within 1
 *    (L185) and the ROIs must overlap as in L186-188. Hit i (i%4 != 0) touches hit i-1: same
 *    peak, next wire, equal ROIs, first alternative of L186 holds. Hit i (i%4 == 0, i >= 4)
 *    touches hit i-4: same wire, peak one tick apart, second alternative of L187 holds
 *    (h2.start <= h1.end+1 and h1.end <= h2.end). So SC run L240-259 puts every hit into
 *    result[0] in input order, and SC merge L214-237 has one cluster: `i < size-1` is 0,
 *    nothing happens. The blob is one cluster with hits in input order.
 *  - line(m): hit j = 0..m-1 on wire 300 + j, peak tick 200: each hit touches hit j-1 for
 *    the same reason, so one cluster in input order; wires 300+ are >1 wire from the blob.
 *  - single hits: wires 100, 200, 300, 400, 500, peak 200: no two touch (wire distance > 1),
 *    so five one-hit clusters.
 */

#define BOOST_TEST_MODULE (TrackShowerHitsAlg_services_test)
#include "boost/test/unit_test.hpp"

#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/Segmentation2D.h"
#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/SimpleClustering.h"
#include "larreco/ClusterFinder/TrackShowerSplitter/TrackShowerHitsAlg.h"

#include "larcorealg/Geometry/GeometryCore.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataalg/DetectorInfo/DetectorPropertiesData.h"
#include "lardataobj/RecoBase/Cluster.h"
#include "lardataobj/RecoBase/Hit.h"

// FHiCL is needed only because tss::Segmentation2D is constructed from a ParameterSet
// (PHLEX-TRANSITIONAL in the helper; MIGRATION_NOTES.md section 6).
#include "fhiclcpp/ParameterSet.h"

#include <cstddef>
#include <numeric>
#include <vector>

namespace fixture {
  // NEEDS FIXTURE. Not defined on purpose: see the file comment.
  // The geometry that sortHits() / findEMClusters() iterate over.
  geo::GeometryCore const& geometry();
  // Detector properties for that geometry, with x-ticks offsets for every TPC of it.
  detinfo::DetectorPropertiesData const& detectorProperties();
}

namespace {

  constexpr int kEmTagId = 0x10000; // module L103: emTag; cluster ID = cidx + emTag (L177)

  // Same seven values as `standard_segmentation2d` in trackshowerhits.fcl. All seven keys are
  // required by Segmentation2D::reconfigure (S2D L17-25).
  tss::Segmentation2D makeSegmentation2D()
  {
    return tss::Segmentation2D{fhicl::ParameterSet::make(R"(
      RadiusMin:       0.5
      RadiusMax:       1.0
      MaxLineDist:     0.2
      DenseVtxRadius:  1.0
      DenseMinNVtx:    5
      DenseHitRadius:  5.0
      DenseMinNHits:   100
    )")};
  }

  // Hit fields read by the algorithm: WireID (cryostat, TPC, plane, wire), PeakTime,
  // StartTick, EndTick. View is read only by the module's cluster (not by Hit2D); it is a
  // parameter so that case 13 can make it differ from the plane number.
  recob::Hit makeHit(unsigned int cryo,
                     unsigned int tpc,
                     unsigned int plane,
                     unsigned int wire,
                     int peak,
                     geo::View_t view = geo::kUnknown)
  {
    return recob::Hit(0u,          // channel
                      peak - 2,    // start tick
                      peak + 2,    // end tick
                      float(peak), // peak time
                      1.f,         // sigma peak time
                      1.f,         // rms
                      10.f,        // peak amplitude
                      1.f,         // sigma peak amplitude
                      100.f,       // ROI summed ADC
                      100.f,       // hit summed ADC
                      100.f,       // integral
                      1.f,         // sigma integral
                      1,           // multiplicity
                      0,           // local index
                      1.f,         // goodness of fit
                      1,           // dof
                      view,
                      geo::kCollection,
                      geo::WireID{cryo, tpc, plane, wire});
  }

  void appendBlob(std::vector<recob::Hit>& hits,
                  geo::TPCID const& tpc,
                  unsigned int plane,
                  unsigned int n,
                  geo::View_t view = geo::kUnknown)
  {
    for (unsigned int i = 0; i < n; ++i)
      hits.push_back(makeHit(tpc.Cryostat, tpc.TPC, plane, 101 + i % 4, 200 + int(i / 4), view));
  }

  void appendLine(std::vector<recob::Hit>& hits,
                  geo::TPCID const& tpc,
                  unsigned int plane,
                  unsigned int m)
  {
    for (unsigned int j = 0; j < m; ++j)
      hits.push_back(makeHit(tpc.Cryostat, tpc.TPC, plane, 300 + j, 200));
  }

  void appendSingleHits(std::vector<recob::Hit>& hits, geo::TPCID const& tpc, unsigned int plane)
  {
    for (unsigned int k = 1; k <= 5; ++k)
      hits.push_back(makeHit(tpc.Cryostat, tpc.TPC, plane, 100 * k, 200));
  }

  std::vector<std::size_t> indices(std::size_t first, std::size_t n)
  {
    std::vector<std::size_t> v(n);
    std::iota(v.begin(), v.end(), first);
    return v;
  }

  std::vector<geo::TPCID> tpcIds()
  {
    std::vector<geo::TPCID> ids;
    for (auto const& id : fixture::geometry().Iterate<geo::TPCID>())
      ids.push_back(id);
    return ids;
  }

  tss::TrackShowerHitsResult run(bool hugeShowers,
                                 bool showersBySeg2D,
                                 std::vector<recob::Hit> const& hits)
  {
    tss::TrackShowerHitsConfig const cfg{hugeShowers, showersBySeg2D};
    return tss::findEMClusters(cfg,
                               hits,
                               fixture::geometry(),
                               fixture::detectorProperties(),
                               tss::SimpleClustering{},
                               makeSegmentation2D());
  }

}

// Case 1. NEEDS FIXTURE: geometry and detector properties only (no Hit2D, so no WireReadout).
BOOST_AUTO_TEST_CASE(no_hits_gives_empty_result)
{
  // Module L78: getByLabel succeeds with an empty product; L81-88 nothing is sorted. L105-106:
  // every TPC of the geometry is visited, fHitMap[c][t] is created empty and has no plane to
  // loop over. No cluster (L155) and no association (L187) is made. Extracted code:
  // TrackShowerHitsAlg.cxx L104-155, same flow.
  std::vector<recob::Hit> const hits;
  auto const result = run(true, true, hits);

  BOOST_TEST(result.clusters.empty());
  BOOST_TEST(result.hitIndices.empty());
}

// Case 2. NEEDS FIXTURE: geometry, detector properties and the hidden WireReadout service.
BOOST_AUTO_TEST_CASE(sort_hits_groups_by_cryostat_tpc_plane_and_keeps_input_order)
{
  // Module L81-88: fHitMap[cryo][tpc][plane] gets each hit appended in product order (L87).
  // Input (A = first TPC of the geometry, B = second): 0:(A,pl1) 1:(A,pl0) 2:(B,pl0)
  // 3:(A,pl1) 4:(A,pl0). So A -> {pl0: [1,4], pl1: [0,3]} and B -> {pl0: [2]}. The planes of a
  // TPC are std::map keys, so they iterate 0 then 1 whatever the hit order. In the original
  // the entries hold art::Ptr copies of hitlist[k]; Key() is that k (canvas Ptr.h:306-311,
  // MIGRATION_NOTES.md section 3). Extracted code: TrackShowerHitsAlg.cxx L28-36, same loop.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(tpcs.size() >= 2u);
  auto const& A = tpcs[0];
  auto const& B = tpcs[1];

  std::vector<recob::Hit> hits;
  hits.push_back(makeHit(A.Cryostat, A.TPC, 1, 10, 100));
  hits.push_back(makeHit(A.Cryostat, A.TPC, 0, 11, 100));
  hits.push_back(makeHit(B.Cryostat, B.TPC, 0, 12, 100));
  hits.push_back(makeHit(A.Cryostat, A.TPC, 1, 13, 100));
  hits.push_back(makeHit(A.Cryostat, A.TPC, 0, 14, 100));

  auto const hitMap = tss::sortHits(hits, fixture::detectorProperties());

  auto const& planesA = hitMap.at(A.Cryostat).at(A.TPC);
  std::vector<unsigned int> planeKeys;
  for (auto const& kv : planesA)
    planeKeys.push_back(kv.first);
  BOOST_TEST((planeKeys == std::vector<unsigned int>{0, 1}));

  auto keysOf = [](std::vector<tss::Hit2D> const& v) {
    std::vector<std::size_t> keys;
    for (auto const& h : v)
      keys.push_back(h.Key());
    return keys;
  };
  BOOST_TEST((keysOf(planesA.at(0)) == std::vector<std::size_t>{1, 4}));
  BOOST_TEST((keysOf(planesA.at(1)) == std::vector<std::size_t>{0, 3}));

  auto const& planesB = hitMap.at(B.Cryostat).at(B.TPC);
  BOOST_TEST(planesB.size() == 1u);
  BOOST_TEST((keysOf(planesB.at(0)) == std::vector<std::size_t>{2}));

  // Each Hit2D points at the hit it was made from (original: Hit2DPtr() is hitlist[k]).
  BOOST_TEST(planesA.at(1).front().Hit2DPtr() == &hits[0]);
  BOOST_TEST(planesB.at(0).front().Hit2DPtr() == &hits[2]);
}

// Case 3. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(both_switches_off_gives_no_clusters)
{
  // Config FindHugeShowers: false, FindMoreShowers: false (module L109 and L130 skipped).
  // SC run (L240-259) makes one cluster of the blob; Cluster2D::fIsEM is false by default
  // (SimpleClustering.h L39), nothing tags it, so L153 `if (!c.isEM()) continue` skips it.
  // Result: no cluster, no association. (Validation combination 4.)
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 0, 104);

  auto const result = run(false, false, hits);

  BOOST_TEST(result.clusters.empty());
  BOOST_TEST(result.hitIndices.empty());
}

// Case 4. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(huge_showers_dense_blob_becomes_one_em_cluster)
{
  // FindHugeShowers: true, FindMoreShowers: false. One cluster of 104 hits (see header).
  // L112-127: c = 0, clsSize = 1; size 104 >= 2 so L114 does not skip. splitHitsNaive
  // (S2D L359-381): for each hit n = 103 other hits within 5 cm (assumed, see header);
  // L376 `n > fDenseMinH` is 103 > 100, so all 104 go to emHits in input order, trks is empty.
  // L121-126: cls = [] then [Cluster2D(trks) (empty), Cluster2D(ems) tagged EM]; clsSize = 0,
  // the loop ends. L150-153: the empty cluster is skipped by L151, the EM cluster is kept.
  // L155-179: one Cluster with NHits 104, ID = 0 + 0x10000 (L177), plane (cryo,tpc,0) (L179);
  // L184-185: hits in cluster order = input order 0..103.
  // Extracted code: TrackShowerHitsAlg.cxx L48-67 and L113-152, same flow.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 0, 104);

  auto const result = run(true, false, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 1u);
  BOOST_REQUIRE_EQUAL(result.hitIndices.size(), 1u);
  BOOST_TEST(result.clusters[0].NHits() == 104u);
  BOOST_TEST(result.clusters[0].ID() == kEmTagId);
  BOOST_TEST(result.clusters[0].Plane().Cryostat == tpcs[0].Cryostat);
  BOOST_TEST(result.clusters[0].Plane().TPC == tpcs[0].TPC);
  BOOST_TEST(result.clusters[0].Plane().Plane == 0u);
  BOOST_TEST(result.hitIndices[0] == indices(0, 104), boost::test_tools::per_element());
}

// Case 5. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(huge_showers_101_hit_blob_is_not_em)
{
  // 101 hits in one cluster. S2D L376: each hit has n = 100 neighbours within 5 cm (assumed),
  // `100 > fDenseMinH (100)` is false, so every hit goes to trackHits and emHits is empty.
  // Module L124-126: cls gets the track cluster (non-EM) and an empty EM-tagged cluster.
  // L151 skips the empty one, L153 skips the track one. No cluster. (Boundary of L376.)
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 0, 101);

  auto const result = run(true, false, hits);

  BOOST_TEST(result.clusters.empty());
  BOOST_TEST(result.hitIndices.empty());
}

// Case 6. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(huge_showers_102_hit_blob_is_em)
{
  // 102 hits. S2D L376: n = 101, `101 > 100` is true, so all 102 are EM, in input order.
  // Same flow as case 4: one cluster, NHits 102, ID 0x10000, hits 0..101.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 0, 102);

  auto const result = run(true, false, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 1u);
  BOOST_TEST(result.clusters[0].NHits() == 102u);
  BOOST_TEST(result.clusters[0].ID() == kEmTagId);
  BOOST_TEST(result.hitIndices[0] == indices(0, 102), boost::test_tools::per_element());
}

// Case 7. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(huge_showers_keeps_blob_and_drops_track_line)
{
  // Input: hits 0..9 are a 10-hit line, hits 10..113 are the 104-hit blob, same plane.
  // SC run: cls = [line, blob]; SC merge: the two do not touch (wire distance > 1), so the
  // order stays [line, blob]. Module L112: clsSize = 2.
  //  c = 0: line (10 hits >= 2). splitHitsNaive: each line hit has at most 9 neighbours,
  //    `9 > 100` false, so trks = line, ems = empty. L121: erase cls[0] -> [blob]; L122:
  //    clsSize = 1; L124-126: cls = [blob, lineTrk, emptyEM].
  //  c = 0 (the loop does not advance after an erase): blob is now cls[0], 0 < 1. All 104 hits
  //    are EM (n = 103). erase -> [lineTrk, emptyEM]; clsSize = 0; cls = [lineTrk, emptyEM,
  //    emptyTrk, blobEM]. The loop ends.
  // L150-153: lineTrk is not EM, the two empty ones have no hits; only blobEM is kept.
  // Result: one cluster, NHits 104, ID 0x10000, hits 10..113 in order.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendLine(hits, tpcs[0], 0, 10);
  appendBlob(hits, tpcs[0], 0, 104);

  auto const result = run(true, false, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 1u);
  BOOST_TEST(result.clusters[0].NHits() == 104u);
  BOOST_TEST(result.clusters[0].ID() == kEmTagId);
  BOOST_TEST(result.hitIndices[0] == indices(10, 104), boost::test_tools::per_element());
}

// Case 8. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(both_switches_on_em_cluster_is_not_resegmented)
{
  // FindHugeShowers: true, FindMoreShowers: true, input: the 104-hit blob.
  // After L109-128 (as in case 4): cls = [emptyTrk, blobEM]. L133: clsSize is set again to
  // cls.size() = 2. c = 0: emptyTrk is not EM but `hits().size() < 2` (L135), c++ (L137).
  // c = 1: blobEM is EM (L135), c++. Segmentation2D::run (L140) is never called.
  // Result: the same as case 4 (one cluster, ID 0x10000, hits 0..103). (Combination 3.)
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 0, 104);

  auto const result = run(true, true, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 1u);
  BOOST_TEST(result.clusters[0].NHits() == 104u);
  BOOST_TEST(result.clusters[0].ID() == kEmTagId);
  BOOST_TEST(result.hitIndices[0] == indices(0, 104), boost::test_tools::per_element());
}

// Case 9. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(huge_showers_skips_single_hit_clusters)
{
  // Five isolated hits -> five one-hit clusters (see header). FindHugeShowers: true.
  // L114: `cls[c].hits().size() < 2` is true for each, c++ and continue (L115-116), no split.
  // They stay non-EM, so L153 skips them. Result: empty.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendSingleHits(hits, tpcs[0], 0);

  auto const result = run(true, false, hits);

  BOOST_TEST(result.clusters.empty());
  BOOST_TEST(result.hitIndices.empty());
}

// Case 10. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(find_more_showers_skips_single_hit_clusters)
{
  // Same five one-hit clusters, FindMoreShowers: true only. L135: `cls[c].isEM() ||
  // hits().size() < 2` is true for each, c++ and continue (L136-137); Segmentation2D::run (L140) is not
  // called. Non-EM, so L153 skips them. Result: empty.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendSingleHits(hits, tpcs[0], 0);

  auto const result = run(false, true, hits);

  BOOST_TEST(result.clusters.empty());
  BOOST_TEST(result.hitIndices.empty());
}

// Case 11. NEEDS FIXTURE: full, and a geometry with at least two TPCs.
BOOST_AUTO_TEST_CASE(tpcs_are_visited_in_geometry_order_and_ids_run_across_them)
{
  // Input: blob in the SECOND geometry TPC first (hits 0..103), blob in the FIRST TPC second
  // (hits 104..207), both plane 0. Module L105: the outer loop is fGeom->Iterate<TPCID>(), so
  // the first TPC is visited first whatever the hit order. Its blob gets cidx 0 -> ID 0x10000
  // and hits 104..207; the second TPC's blob gets cidx 1 (L189 `++cidx` is never reset) ->
  // ID 0x10001 and hits 0..103.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(tpcs.size() >= 2u);
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[1], 0, 104);
  appendBlob(hits, tpcs[0], 0, 104);

  auto const result = run(true, false, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 2u);
  BOOST_TEST(result.clusters[0].ID() == kEmTagId);
  BOOST_TEST(result.clusters[0].Plane().Cryostat == tpcs[0].Cryostat);
  BOOST_TEST(result.clusters[0].Plane().TPC == tpcs[0].TPC);
  BOOST_TEST(result.hitIndices[0] == indices(104, 104), boost::test_tools::per_element());
  BOOST_TEST(result.clusters[1].ID() == kEmTagId + 1);
  BOOST_TEST(result.clusters[1].Plane().Cryostat == tpcs[1].Cryostat);
  BOOST_TEST(result.clusters[1].Plane().TPC == tpcs[1].TPC);
  BOOST_TEST(result.hitIndices[1] == indices(0, 104), boost::test_tools::per_element());
}

// Case 12. NEEDS FIXTURE: full, and a TPC with at least two planes.
BOOST_AUTO_TEST_CASE(planes_are_visited_in_plane_number_order)
{
  // Input: blob in plane 1 first (hits 0..103), blob in plane 0 second (hits 104..207), same
  // TPC. Module L106: `for (v : fHitMap[cryo][tpc])` iterates a std::map keyed by plane
  // number, so plane 0 comes first: cluster 0 = plane 0, ID 0x10000, hits 104..207; cluster 1
  // = plane 1, ID 0x10001, hits 0..103.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 1, 104);
  appendBlob(hits, tpcs[0], 0, 104);

  auto const result = run(true, false, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 2u);
  BOOST_TEST(result.clusters[0].ID() == kEmTagId);
  BOOST_TEST(result.clusters[0].Plane().Plane == 0u);
  BOOST_TEST(result.hitIndices[0] == indices(104, 104), boost::test_tools::per_element());
  BOOST_TEST(result.clusters[1].ID() == kEmTagId + 1);
  BOOST_TEST(result.clusters[1].Plane().Plane == 1u);
  BOOST_TEST(result.hitIndices[1] == indices(0, 104), boost::test_tools::per_element());
}

// Case 13. NEEDS FIXTURE: full.
BOOST_AUTO_TEST_CASE(cluster_view_is_plane_number_issue1)
{
  // MIGRATION_NOTES.md section 4, suspected issue 1. Blob in plane 0 whose hits say they are
  // in view geo::kZ (= 2). Module L178: the view is `(geo::View_t)c.hits().front()->View()`;
  // Hit2D::View() returns fPlane (TssHit2D.h L35 at the base), the plane NUMBER 0, not
  // recob::Hit::View(). So the cluster view is (geo::View_t)0 == geo::kU, not geo::kZ.
  // Pinned as it is; do not "fix" this here.
  auto const tpcs = tpcIds();
  BOOST_REQUIRE(!tpcs.empty());
  std::vector<recob::Hit> hits;
  appendBlob(hits, tpcs[0], 0, 104, geo::kZ);

  auto const result = run(true, false, hits);

  BOOST_REQUIRE_EQUAL(result.clusters.size(), 1u);
  BOOST_TEST(result.clusters[0].View() == geo::kU);
  BOOST_TEST(result.clusters[0].View() != geo::kZ);
}
