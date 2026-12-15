// Characterization tests for the algorithm extracted from SpacePointSolver_module.cc
// (art-to-Phlex pass 1). Expected values are traced from the ORIGINAL module at larreco
// v10_06_07 (git show v10_06_07:larreco/SpacePointSolver/SpacePointSolver_module.cc,
// line numbers "L..." below refer to that file) and Solver.cxx / QuadExpr.cxx, which are
// unchanged. No geometry or detector fixture is needed: the algorithm reads only
// recob::Hit::Channel() and recob::Hit::Integral(); ClassifyBadChannels (which needs a
// geo::WireReadoutGeom) is not tested here, see TESTS.md.
//
// Design notes common to all cases:
//  * All hits of a test live in ONE std::vector<recob::Hit> that is fully built before any
//    pointer is taken. BuildSystem keeps hits in std::set<const recob::Hit*> (L242-243), which
//    orders by address; for pointers into one vector that is index order.
//  * Solver::Metric() sums induction terms over a std::set<InductionWireHit*> ordered by heap
//    address (suspected issue 1). Every fit case below uses small integer charges and
//    alpha == 0, so each sum is exact in double and the result does not depend on the order.
//  * The code writes progress to std::cout; that is not checked.

#define BOOST_TEST_MODULE (SpacePointSolverAlg_test)
#include "boost/test/unit_test.hpp"

#include "larcoreobj/SimpleTypesAndConstants/RawTypes.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/PointCharge.h"
#include "lardataobj/RecoBase/SpacePoint.h"

#include "larreco/SpacePointSolver/HitTriplet.h"
#include "larreco/SpacePointSolver/Solver.h"
#include "larreco/SpacePointSolver/SpacePointSolverAlg.h"

#include <cmath>
#include <cstddef>
#include <vector>

namespace tt = boost::test_tools;

namespace {

  using reco3d::ChargedSpacePoints;
  using reco3d::HitTriplet;
  using reco3d::SpacePointSolverCfg;
  using HitPtrs = std::vector<const recob::Hit*>;

  // Only Channel() and Integral() are read by the algorithm; the rest is filler.
  // Constructor argument order is the 18-argument recob::Hit constructor
  // 19-argument recob::Hit constructor (lardataobj RecoBase/Hit.h:103-121):
  // (channel, start, end, peak_time, sigma_peak_time, rms, peak_amplitude,
  //  sigma_peak_amplitude, ROIsummedADC, HitsummedADC, hit_integral, hit_sigma_integral,
  //  multiplicity, local_index, goodness_of_fit, dof, view, signal_type, wireID).
  recob::Hit makeHit(raw::ChannelID_t channel, float integral, bool collection)
  {
    return recob::Hit(channel,
                      0,
                      10,
                      5.f,
                      1.f,
                      1.f,
                      1.f,
                      1.f,
                      1.f,
                      1.f,
                      integral,
                      1.f,
                      1,
                      0,
                      1.f,
                      1,
                      collection ? geo::kZ : geo::kU,
                      collection ? geo::kCollection : geo::kInduction,
                      geo::WireID());
  }

  HitTriplet makeTriplet(const recob::Hit* x,
                         const recob::Hit* u,
                         const recob::Hit* v,
                         double px,
                         double py,
                         double pz)
  {
    return HitTriplet{x, u, v, {px, py, pz}};
  }

  void checkPoint(const ChargedSpacePoints& pts,
                  std::size_t i,
                  int id,
                  double x,
                  double y,
                  double z,
                  float charge)
  {
    BOOST_REQUIRE(i < pts.spacePoints.size());
    BOOST_REQUIRE_EQUAL(pts.spacePoints.size(), pts.charges.size());
    // Position and charge are copied from SpaceCharge, so compare exactly.
    BOOST_TEST(pts.spacePoints[i].ID() == id);
    BOOST_TEST(pts.spacePoints[i].XYZ()[0] == x);
    BOOST_TEST(pts.spacePoints[i].XYZ()[1] == y);
    BOOST_TEST(pts.spacePoints[i].XYZ()[2] == z);
    BOOST_TEST(pts.charges[i].charge() == charge);
  }

  // Frees what BuildSystem creates, in the order the module's cleanup uses (induction wires,
  // collection wires, which delete their own crossings, then orphans). Holds references to
  // the caller's vectors so it works whatever BuildSystem has filled when a check throws.
  struct SystemOwner {
    std::vector<CollectionWireHit*>& cwires;
    std::vector<InductionWireHit*>& iwires;
    std::vector<SpaceCharge*>& orphans;
    ~SystemOwner()
    {
      for (InductionWireHit* i : iwires)
        delete i;
      for (CollectionWireHit* c : cwires)
        delete c;
      for (SpaceCharge* s : orphans)
        delete s;
    }
  };

  const SpacePointSolverCfg kNoFit{false, 0., 0, 0};
  const SpacePointSolverCfg kFitNoAlpha{true, 0., 3, 3};

} // namespace

// ===========================================================================
// Empty input
// ===========================================================================

BOOST_AUTO_TEST_CASE(empty_triplets_no_fit_gives_empty_result)
{
  // L244-248: no triplets, so ihits and chits are empty; L282 loop and L307 loop do nothing.
  // L346-354: nothing to add. L517: fit false, so noreg and the main collection stay empty.
  // Extracted: SolveSpacePoints L327-L359, same path.
  const auto res = reco3d::SolveSpacePoints(kNoFit, {});
  BOOST_TEST(res.pre.spacePoints.empty());
  BOOST_TEST(res.pre.charges.empty());
  BOOST_TEST(res.noreg.spacePoints.empty());
  BOOST_TEST(res.fit.points.spacePoints.empty());
  BOOST_TEST(res.fit.hits.empty());
}

BOOST_AUTO_TEST_CASE(empty_triplets_with_fit_gives_empty_result)
{
  // L517-525: Minimize runs on empty cwires: Metric(empty) = 0 (Solver.cxx L82-L104), the
  // Iterate loops do nothing (Solver.cxx L317), 0 > 0 false, fabs(0) < 0 false, so it runs
  // all maxiterations and ends. No points are created.
  // Extracted: Minimize L303-L321, identical.
  for (double alpha : {0., 0.05}) {
    const auto res = reco3d::SolveSpacePoints({true, alpha, 3, 3}, {});
    BOOST_TEST(res.pre.spacePoints.empty());
    BOOST_TEST(res.noreg.spacePoints.empty());
    BOOST_TEST(res.fit.points.spacePoints.empty());
    BOOST_TEST(res.fit.hits.empty());
  }
}

// ===========================================================================
// "pre" collection (fit == false)
// ===========================================================================

BOOST_AUTO_TEST_CASE(single_full_triplet_pre_only)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),   // 0: collection, integral 10
                               makeHit(200, 4.f, false),   // 1: induction U
                               makeHit(300, 6.f, false)};  // 2: induction V
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 2, 3)};

  // L245-247 fill chits={x}, ihits={u,v}. L265-266 make one SpaceCharge at (1,2,3).
  // L268 u&&v true -> collectionMap[x]={sc} (L269). L284-295 scs={sc}, no bad ones.
  // L297 CollectionWireHit(100, 10, {sc}): p = 10/1 (Solver.cxx L53), AddCharge(10) so
  // sc.fPred = 10. L307: collectionMap[0] empty, no orphans.
  // L346-349 (pre): cwire crossing gets id 0, charge 10. L517: fit false, nothing else.
  // Extracted: same, SolveSpacePoints L336-L338.
  const auto res = reco3d::SolveSpacePoints(kNoFit, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 0, 1, 2, 3, 10.f);
  // The error matrix is the static zero array (L329) and chisq is 0.0 (L335).
  BOOST_TEST(res.pre.spacePoints[0].Chisq() == 0.0);
  BOOST_TEST(res.noreg.spacePoints.empty());
  BOOST_TEST(res.noreg.charges.empty());
  BOOST_TEST(res.fit.points.spacePoints.empty());
  BOOST_TEST(res.fit.hits.empty());
}

BOOST_AUTO_TEST_CASE(collection_charge_split_equally_over_crossings_in_triplet_order)
{
  std::vector<recob::Hit> hits{makeHit(100, 12.f, true),
                               makeHit(200, 1.f, false),
                               makeHit(300, 1.f, false),
                               makeHit(201, 1.f, false),
                               makeHit(301, 1.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 1, 1),
                                      makeTriplet(&hits[0], &hits[3], &hits[4], 2, 2, 2)};

  // L269: both full triplets are appended to collectionMap[x] in triplet order, so
  // scs = {sc(1,1,1), sc(2,2,2)}. L297: CollectionWireHit p = 12/2 = 6 (Solver.cxx L53),
  // each AddCharge(6). L346-349: crossings visited in fCrossings order, ids 0 and 1.
  // Extracted: same.
  const auto res = reco3d::SolveSpacePoints(kNoFit, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 2u);
  checkPoint(res.pre, 0, 0, 1, 1, 1, 6.f);
  checkPoint(res.pre, 1, 1, 2, 2, 2, 6.f);
}

BOOST_AUTO_TEST_CASE(collection_wires_ordered_by_hit_address_not_triplet_order)
{
  std::vector<recob::Hit> hits{makeHit(100, 3.f, true), // 0: lower address
                               makeHit(101, 7.f, true), // 1: higher address
                               makeHit(200, 1.f, false),
                               makeHit(300, 1.f, false),
                               makeHit(201, 1.f, false),
                               makeHit(301, 1.f, false)};
  // Triplet order is hits[1] first, hits[0] second.
  const std::vector<HitTriplet> trips{makeTriplet(&hits[1], &hits[2], &hits[3], 1, 0, 0),
                                      makeTriplet(&hits[0], &hits[4], &hits[5], 2, 0, 0)};

  // L243/L245: chits is std::set<const recob::Hit*>, ordered by address; for pointers into
  // one vector that is index order, so L282 visits hits[0] before hits[1]. L297-L299 pushes
  // cwires in that order. L346-349 (pre) then lists cwire(hits[0]) -> (2,0,0) charge 3 as id 0,
  // cwire(hits[1]) -> (1,0,0) charge 7 as id 1.
  // Extracted: BuildSystem L153-L154, L193; same container types.
  const auto res = reco3d::SolveSpacePoints(kNoFit, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 2u);
  checkPoint(res.pre, 0, 0, 2, 0, 0, 3.f);
  checkPoint(res.pre, 1, 1, 1, 0, 0, 7.f);
}

BOOST_AUTO_TEST_CASE(zero_charge_point_is_dropped_but_consumes_id_issue6)
{
  std::vector<recob::Hit> hits{makeHit(100, 0.f, true), // 0: zero-integral collection hit
                               makeHit(101, 5.f, true), // 1
                               makeHit(200, 1.f, false),
                               makeHit(300, 1.f, false),
                               makeHit(201, 1.f, false),
                               makeHit(301, 1.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[2], &hits[3], 1, 0, 0),
                                      makeTriplet(&hits[1], &hits[4], &hits[5], 2, 0, 0)};

  // cwire(hits[0]) comes first (address order, L282). Its q = 0 passes the q < 0 check
  // (Solver.cxx L47), p = 0, so sc.fPred = 0. L331-332: charge == 0 -> AddSpacePoint returns
  // false, but L349 `iPoint++` was already evaluated, so id 0 is consumed. The next point gets
  // id 1 with charge 5. Result: one point, ID 1.
  // Extracted: AddSpacePoint L238-L250 and FillSystemToSpacePoints L259-L262, same.
  const auto res = reco3d::SolveSpacePoints(kNoFit, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 1, 2, 0, 0, 5.f);
}

// ===========================================================================
// Triplets with a missing induction hit (collectionMapBad)
// ===========================================================================

BOOST_AUTO_TEST_CASE(triplet_with_missing_induction_hit_used_when_no_full_triplet)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true), makeHit(200, 4.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], nullptr, 1, 2, 3)};

  // L268: v is null, so the else branch L276 puts the sc in collectionMapBad[x].
  // L284-287: collectionMap[x] is empty -> scs = collectionMapBad[x]. L295 not taken.
  // L297: cwire(100, 10, {sc}) gives sc.fPred = 10. Pre has one point, charge 10.
  // Extracted: same.
  const auto res = reco3d::SolveSpacePoints(kNoFit, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 0, 1, 2, 3, 10.f);
}

BOOST_AUTO_TEST_CASE(triplet_with_missing_induction_hit_dropped_when_full_triplet_exists)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 1.f, false),
                               makeHit(300, 1.f, false),
                               makeHit(201, 1.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 0, 0),
                                      makeTriplet(&hits[0], &hits[3], nullptr, 2, 0, 0)};

  // The first triplet is full -> collectionMap[x]={sc(1,0,0)} (L269). The second goes to
  // collectionMapBad[x] (L276). L284: scs not empty, so L289-293 deletes the bad sc. The cwire
  // gets only the full sc: p = 10/1 = 10 (not 5). Pre: one point at (1,0,0), charge 10.
  // Extracted: same.
  const auto res = reco3d::SolveSpacePoints(kNoFit, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 0, 1, 0, 0, 10.f);
}

BOOST_AUTO_TEST_CASE(triplet_without_collection_and_induction_hit_is_ignored_issue3)
{
  std::vector<recob::Hit> hits{makeHit(200, 4.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(nullptr, &hits[0], nullptr, 1, 2, 3)};

  // x == null and v == null: L268 false -> collectionMapBad[nullptr] (L276). chits is empty
  // (L245 skips null x), so L282 never visits that key; L307 loops over collectionMap[0],
  // which is empty. The sc is never used and never deleted (suspected issue 3). The sc is a
  // local of BuildSystem that no output exposes, so the test cannot free it; a leak checker
  // (ASan/LSan, valgrind) reports it for this case (see TESTS.md). No point comes out.
  // Extracted: same.
  for (const auto& cfg : {kNoFit, kFitNoAlpha}) {
    const auto res = reco3d::SolveSpacePoints(cfg, trips);
    BOOST_TEST(res.pre.spacePoints.empty());
    BOOST_TEST(res.noreg.spacePoints.empty());
    BOOST_TEST(res.fit.points.spacePoints.empty());
  }
}

// ===========================================================================
// Orphans (bad collection wire) and the point order of "pre" / noreg / main
// ===========================================================================

BOOST_AUTO_TEST_CASE(orphan_listed_after_cwires_in_pre_and_first_in_main_issue5)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),  // 0: x
                               makeHit(200, 10.f, false), // 1: u1
                               makeHit(300, 10.f, false), // 2: v1
                               makeHit(201, 4.f, false),  // 3: u2
                               makeHit(301, 4.f, false)}; // 4: v2
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 1, 1),
                                      makeTriplet(nullptr, &hits[3], &hits[4], 2, 2, 2)};

  // Build: T1 -> collectionMap[x]={sc1}, satisfiedInduction={u1,v1} (L269-273). T2 is full
  // (u&&v) with x null -> collectionMap[nullptr]={sc2} (L269); the `if (trip.x)` at L270
  // skips satisfiedInduction. cwire(x): sc1.fPred = 10, u1.pred = v1.pred = 10.
  // L307-311: sc2.fWire1=u2 and fWire2=v2 are not satisfied -> orphanSCs={sc2}, fPred = 0.
  //
  // pre (L346-354): cwires first: sc1 id 0, charge 10. Then orphans: sc2 gets id 1 but its
  // charge is 0 so it is dropped (L331-332). pre = {(id0,(1,1,1),10)}.
  //
  // noreg (L519): Minimize alpha=0. Metric(cwires)= (10-10)^2*2 = 0 (Solver.cxx L99-L101; the
  // orphan is not in the cwire list). Iterate(cwire) has N=1 so does nothing (Solver.cxx
  // L265). Iterate(sc2): chisq = (4-x)^2 + (4-x)^2 = 2x^2 - 16x + 32 (Solver.cxx L208-L209,
  // QuadExpr product), x = 16/4 = 4; xmin = -0; Eval(4) = 0 < Eval(-0) = 32, so
  // AddCharge(4) and sc2.fPred = 4. Metric stays 0 (0 > 0 false, 0 < 0 false) so all
  // iterations run; later ones add +-0. noreg = {(id0,(1,1,1),10), (id1,(2,2,2),4)}.
  //
  // main fit (L527, FillSystemToSpacePointsAndAssns L370-L375): orphans first. sc2 id 0 with
  // hits {u2, v2} (fCWire null, L383 skipped; L384 wire1, L385 wire2), then sc1 id 1 with
  // hits {x, u1, v1}. This is the order difference of suspected issue 5.
  // Extracted: FillSystemToSpacePointsAndHits L281-L297, same order.
  const auto res = reco3d::SolveSpacePoints(kFitNoAlpha, trips);

  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 0, 1, 1, 1, 10.f);

  BOOST_REQUIRE_EQUAL(res.noreg.spacePoints.size(), 2u);
  checkPoint(res.noreg, 0, 0, 1, 1, 1, 10.f);
  checkPoint(res.noreg, 1, 1, 2, 2, 2, 4.f);

  BOOST_REQUIRE_EQUAL(res.fit.points.spacePoints.size(), 2u);
  checkPoint(res.fit.points, 0, 0, 2, 2, 2, 4.f);
  checkPoint(res.fit.points, 1, 1, 1, 1, 1, 10.f);
  BOOST_REQUIRE_EQUAL(res.fit.hits.size(), 2u);
  BOOST_CHECK((res.fit.hits[0] == HitPtrs{&hits[3], &hits[4]}));
  BOOST_CHECK((res.fit.hits[1] == HitPtrs{&hits[0], &hits[1], &hits[2]}));
}

BOOST_AUTO_TEST_CASE(orphan_suppressed_when_both_induction_hits_explained_elsewhere)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 10.f, false),
                               makeHit(300, 10.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 1, 1),
                                      makeTriplet(nullptr, &hits[1], &hits[2], 2, 2, 2)};

  // T1 satisfies {u,v} (L270-273). T2 is an x-null full triplet (L269) on the same u, v.
  // L309: both count(...) are 1, so neither `== 0` holds -> L313 deletes sc2, no orphan.
  // pre = {sc1: id 0, charge 10}. Fit: Metric = (10-10)^2*2 = 0 (Solver.cxx L99-L101), no
  // pair/orphan moves; noreg and main each = {(id0,(1,1,1),10)}, main hits {x,u,v}.
  // Extracted: same.
  const auto res = reco3d::SolveSpacePoints(kFitNoAlpha, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 0, 1, 1, 1, 10.f);
  BOOST_REQUIRE_EQUAL(res.noreg.spacePoints.size(), 1u);
  checkPoint(res.noreg, 0, 0, 1, 1, 1, 10.f);
  BOOST_REQUIRE_EQUAL(res.fit.points.spacePoints.size(), 1u);
  checkPoint(res.fit.points, 0, 0, 1, 1, 1, 10.f);
  BOOST_REQUIRE_EQUAL(res.fit.hits.size(), 1u);
  BOOST_CHECK((res.fit.hits[0] == HitPtrs{&hits[0], &hits[1], &hits[2]}));
}

BOOST_AUTO_TEST_CASE(orphan_kept_when_only_one_induction_hit_is_explained)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true), // 0: x
                               makeHit(200, 10.f, false), // 1: u1
                               makeHit(300, 10.f, false), // 2: v1
                               makeHit(301, 4.f, false)}; // 3: v2
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 1, 1),
                                      makeTriplet(nullptr, &hits[1], &hits[3], 2, 2, 2)};

  // T1: sc1 on cwire(x), satisfied={u1,v1}, sc1.fPred = 10, u1.pred = v1.pred = 10.
  // T2: x null, full -> collectionMap[nullptr]={sc2} with wires (u1, v2). L309: count(v2) == 0
  // so the `||` is true -> orphan kept (this differs from the previous case only by v2).
  // pre (L346-354): sc1 id 0 charge 10; sc2 id 1, fPred 0, dropped. pre = {id0,(1,1,1),10}.
  //
  // noreg: prevMetric = Metric({sc1}) = (10-10)^2 [u1] + (10-10)^2 [v1] = 0. Iterate:
  // cwire N=1 nothing. Iterate(sc2): wire1 = u1 (q10, pred10), wire2 = v2 (q4, pred0):
  //   chisq = (10-(10+x))^2 + (4-(0+x))^2 = x^2 + (x^2 - 8x + 16) = 2x^2 - 8x + 16,
  //   x = 8/4 = 2, xmin = -0, Eval(2) = 8 < Eval(-0) = 16 -> AddCharge(2):
  //   sc2.fPred = 2, u1.pred = 12, v2.pred = 2.
  // New Metric({sc1}) = (10-12)^2 + 0 = 4 > 0, so "metric increased", Minimize returns
  // (original module L401-404). The two terms are 4 and 0, so their sum is exact in either
  // set order. noreg = {(id0,(1,1,1),10), (id1,(2,2,2),2)}.
  //
  // reg (alpha 0): prevMetric = 4. Iterate(sc2): chisq = (10-(12+x))^2 + (4-(2+x))^2
  //   = (x+2)^2 + (2-x)^2 = 2x^2 + 8, Linear = 4 - 4 = 0 exactly, x = -0; max(-2,-0) = -0;
  //   Eval(-2) = 16 > Eval(-0) = 8, so AddCharge(-0), no change. Metric 4: not > 4,
  //   |4-4| < 1e-3*4 -> return. sc2.fPred stays 2.
  // main (orphans first): {(id0,(2,2,2),2) hits {u1, v2}, (id1,(1,1,1),10) hits {x,u1,v1}}.
  // Extracted: same.
  const auto res = reco3d::SolveSpacePoints(kFitNoAlpha, trips);

  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 1u);
  checkPoint(res.pre, 0, 0, 1, 1, 1, 10.f);

  BOOST_REQUIRE_EQUAL(res.noreg.spacePoints.size(), 2u);
  checkPoint(res.noreg, 0, 0, 1, 1, 1, 10.f);
  checkPoint(res.noreg, 1, 1, 2, 2, 2, 2.f);

  BOOST_REQUIRE_EQUAL(res.fit.points.spacePoints.size(), 2u);
  checkPoint(res.fit.points, 0, 0, 2, 2, 2, 2.f);
  checkPoint(res.fit.points, 1, 1, 1, 1, 1, 10.f);
  BOOST_REQUIRE_EQUAL(res.fit.hits.size(), 2u);
  BOOST_CHECK((res.fit.hits[0] == HitPtrs{&hits[1], &hits[3]}));
  BOOST_CHECK((res.fit.hits[1] == HitPtrs{&hits[0], &hits[1], &hits[2]}));
}

// ===========================================================================
// The fit
// ===========================================================================

BOOST_AUTO_TEST_CASE(fit_moves_collection_charge_to_match_induction_hits)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true), // 0: x
                               makeHit(200, 8.f, false), // 1: u1
                               makeHit(300, 8.f, false), // 2: v1
                               makeHit(201, 2.f, false), // 3: u2
                               makeHit(301, 2.f, false)}; // 4: v2
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 0, 0),
                                      makeTriplet(&hits[0], &hits[3], &hits[4], 2, 0, 0)};

  // Build: one cwire (q 10) with crossings sc1, sc2 -> p = 5 each (Solver.cxx L53). Induction
  // preds: u1 = v1 = 5, u2 = v2 = 5. pre = {(id0,(1,0,0),5), (id1,(2,0,0),5)}.
  //
  // noreg (alpha 0): prevMetric = 2*(8-5)^2 + 2*(2-5)^2 = 36 (integers, exact in any order).
  // Iterate(cwire) N=2, pair (sc1, sc2): Metric(sci,scj,0) (Solver.cxx L150-L183), wires
  // differ for both views: 2 * [(8-(5+x))^2 + (2-(5-x))^2] = 4x^2 - 24x + 36.
  // x = 24/8 = 3, within [xmin=-5, xmax=5]; Eval(3)=0, Eval(5)=16, Eval(-5)=256; no bound
  // is better, so SolvePair returns 3. sc1.AddCharge(+3) -> 8, sc2.AddCharge(-3) -> 2, wire
  // preds become 8,8,2,2. Metric = 0. Next iterations: chisq = 4x^2, x = +-0, returns 0, no
  // move. noreg = {(id0,(1,0,0),8), (id1,(2,0,0),2)}. reg with alpha 0 is the same fixed point.
  // main: no orphans, cwire order -> same order and values, hits {x,u1,v1} and {x,u2,v2}.
  // Extracted: same Minimize and Fill paths.
  const auto res = reco3d::SolveSpacePoints(kFitNoAlpha, trips);

  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 2u);
  checkPoint(res.pre, 0, 0, 1, 0, 0, 5.f);
  checkPoint(res.pre, 1, 1, 2, 0, 0, 5.f);

  BOOST_REQUIRE_EQUAL(res.noreg.spacePoints.size(), 2u);
  checkPoint(res.noreg, 0, 0, 1, 0, 0, 8.f);
  checkPoint(res.noreg, 1, 1, 2, 0, 0, 2.f);

  BOOST_REQUIRE_EQUAL(res.fit.points.spacePoints.size(), 2u);
  checkPoint(res.fit.points, 0, 0, 1, 0, 0, 8.f);
  checkPoint(res.fit.points, 1, 1, 2, 0, 0, 2.f);
  BOOST_REQUIRE_EQUAL(res.fit.hits.size(), 2u);
  BOOST_CHECK((res.fit.hits[0] == HitPtrs{&hits[0], &hits[1], &hits[2]}));
  BOOST_CHECK((res.fit.hits[1] == HitPtrs{&hits[0], &hits[3], &hits[4]}));
}

BOOST_AUTO_TEST_CASE(zero_max_iterations_leaves_initial_charges)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 8.f, false),
                               makeHit(300, 8.f, false),
                               makeHit(201, 2.f, false),
                               makeHit(301, 2.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 0, 0),
                                      makeTriplet(&hits[0], &hits[3], &hits[4], 2, 0, 0)};

  // Minimize with maxiterations = 0 (L397): prints "Begin" and the for loop body never runs, so
  // charges stay at the initial 5 and 5. noreg and main therefore equal pre; fit is still
  // true so noreg and main are filled (L521, L527). Main has hits for both points.
  // Extracted: Minimize L303-L321, same.
  const auto res = reco3d::SolveSpacePoints({true, 0., 0, 0}, trips);

  BOOST_REQUIRE_EQUAL(res.noreg.spacePoints.size(), 2u);
  checkPoint(res.noreg, 0, 0, 1, 0, 0, 5.f);
  checkPoint(res.noreg, 1, 1, 2, 0, 0, 5.f);
  BOOST_REQUIRE_EQUAL(res.fit.points.spacePoints.size(), 2u);
  checkPoint(res.fit.points, 0, 0, 1, 0, 0, 5.f);
  checkPoint(res.fit.points, 1, 1, 2, 0, 0, 5.f);
  BOOST_TEST(res.fit.hits.size() == 2u);
}

BOOST_AUTO_TEST_CASE(triplet_with_one_induction_hit_lists_only_existing_hits)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true), makeHit(200, 4.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], nullptr, 1, 2, 3)};

  // Two-view style triplet (v null). Build as in the bad-triplet case: sc.fWire1 = iwire(u),
  // sc.fWire2 = inductionMap[nullptr] = nullptr (L266 with operator[]). sc.fPred = 10.
  // Metric({sc}) (Solver.cxx L87-L101, L88-89 skip null wires): iwires={u}: (4-10)^2 = 36.
  // Iterate(cwire) N=1 does nothing; metric 36: not > 36; |0| < 0.036 -> return, so charges
  // stay at 10 in noreg and main. Main hits (L383-L385): cwire x, wire1 u; wire2 is null and
  // skipped. hits = {x, u}.
  // Extracted: FillSystemToSpacePointsAndHits L294-L296, same.
  const auto res = reco3d::SolveSpacePoints(kFitNoAlpha, trips);
  BOOST_REQUIRE_EQUAL(res.noreg.spacePoints.size(), 1u);
  checkPoint(res.noreg, 0, 0, 1, 2, 3, 10.f);
  BOOST_REQUIRE_EQUAL(res.fit.points.spacePoints.size(), 1u);
  checkPoint(res.fit.points, 0, 0, 1, 2, 3, 10.f);
  BOOST_REQUIRE_EQUAL(res.fit.hits.size(), 1u);
  BOOST_CHECK((res.fit.hits[0] == HitPtrs{&hits[0], &hits[1]}));
}

BOOST_AUTO_TEST_CASE(nonzero_alpha_does_not_change_pre)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 8.f, false),
                               makeHit(300, 8.f, false),
                               makeHit(201, 2.f, false),
                               makeHit(301, 2.f, false)};
  // Points 1 unit apart. This case checks only "pre"; that the neighbour search runs and
  // finds the pair is checked by build_system_with_incnei_finds_neighbours.
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 0, 0, 0),
                                      makeTriplet(&hits[0], &hits[3], &hits[4], 1, 0, 0)};

  // L511: incNei = (alpha != 0) is true, independent of fit. AddNeighbours only fills
  // fNeighbours / fNeiPotential; it does not touch fPred. Pre is built before any
  // minimisation (L514), so it equals the alpha = 0 result: p = 10/2 = 5 each.
  // Extracted: SolveSpacePoints L336 `cfg.alpha != 0`, same.
  const auto res = reco3d::SolveSpacePoints({false, 0.05, 3, 3}, trips);
  BOOST_REQUIRE_EQUAL(res.pre.spacePoints.size(), 2u);
  checkPoint(res.pre, 0, 0, 0, 0, 0, 5.f);
  checkPoint(res.pre, 1, 1, 1, 0, 0, 5.f);
}

// ===========================================================================
// Stage functions
// ===========================================================================

BOOST_AUTO_TEST_CASE(build_system_counts_and_hitmap)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 10.f, false),
                               makeHit(300, 10.f, false),
                               makeHit(201, 4.f, false),
                               makeHit(301, 4.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 1, 1, 1),
                                      makeTriplet(nullptr, &hits[3], &hits[4], 2, 2, 2)};

  // Same input as the orphan/main-order case. L252-256: one InductionWireHit per distinct
  // induction hit (4) and hitmap[iwire] = hit. L297-299: one CollectionWireHit (x) and
  // hitmap[cwire] = x. L307-311: one orphan (sc2). hitmap size = 4 + 1 = 5.
  // The iwires vector order is the std::set order of the induction hits (address order):
  // u1, v1, u2, v2 = hits 1..4 (L251 loop, L254 emplace_back).
  std::vector<CollectionWireHit*> cwires;
  std::vector<InductionWireHit*> iwires;
  std::vector<SpaceCharge*> orphans;
  reco3d::HitMap_t hitmap;
  SystemOwner owner{cwires, iwires, orphans}; // frees everything, also if an assert throws
  reco3d::BuildSystem(trips, cwires, iwires, orphans, false, hitmap);

  BOOST_REQUIRE_EQUAL(cwires.size(), 1u);
  BOOST_REQUIRE_EQUAL(iwires.size(), 4u);
  BOOST_REQUIRE_EQUAL(orphans.size(), 1u);
  BOOST_TEST(hitmap.size() == 5u);
  BOOST_CHECK(hitmap.at(cwires[0]) == &hits[0]);
  BOOST_TEST(cwires[0]->fChannel == 100);
  BOOST_TEST(cwires[0]->fCharge == 10.0);
  BOOST_TEST(cwires[0]->fCrossings.size() == 1u);
  for (std::size_t i = 0; i < 4; ++i) {
    BOOST_CHECK(hitmap.at(iwires[i]) == &hits[i + 1]);
    BOOST_TEST(static_cast<raw::ChannelID_t>(iwires[i]->fChannel) == hits[i + 1].Channel());
    BOOST_TEST(iwires[i]->fCharge == hits[i + 1].Integral());
  }
  // The orphan has no collection wire (L265 passes 0) and the two induction wires u2, v2.
  BOOST_CHECK(orphans[0]->fCWire == nullptr);
  BOOST_CHECK(orphans[0]->fWire1 == iwires[2]);
  BOOST_CHECK(orphans[0]->fWire2 == iwires[3]);
}

BOOST_AUTO_TEST_CASE(build_system_with_incnei_finds_neighbours)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 8.f, false),
                               makeHit(300, 8.f, false),
                               makeHit(201, 2.f, false),
                               makeHit(301, 2.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 0, 0, 0),
                                      makeTriplet(&hits[0], &hits[3], &hits[4], 1, 0, 0)};

  // Original L511 passes incNei = (alpha != 0); L321 then calls AddNeighbours(spaceCharges)
  // after the cwire has set sc1.fPred = sc2.fPred = 5 (10 / 2, Solver.cxx L53-56). The points
  // are 1 apart (<= 5), so each has the other as its only neighbour (L195, L207-211) with
  // coupling exp(-1/2) = 0.6065306597126334, and fNeiPotential = coupling * 5 (L225-229).
  // Extracted: BuildSystem L232, same.
  std::vector<CollectionWireHit*> cwires;
  std::vector<InductionWireHit*> iwires;
  std::vector<SpaceCharge*> orphans;
  reco3d::HitMap_t hitmap;
  SystemOwner owner{cwires, iwires, orphans};
  reco3d::BuildSystem(trips, cwires, iwires, orphans, true, hitmap);

  BOOST_REQUIRE_EQUAL(cwires.size(), 1u);
  const auto& crossings = cwires[0]->fCrossings;
  BOOST_REQUIRE_EQUAL(crossings.size(), 2u);
  const double c = 0.6065306597126334;
  BOOST_REQUIRE_EQUAL(crossings[0]->fNeighbours.size(), 1u);
  BOOST_REQUIRE_EQUAL(crossings[1]->fNeighbours.size(), 1u);
  BOOST_CHECK(crossings[0]->fNeighbours[0].fSC == crossings[1]);
  BOOST_CHECK(crossings[1]->fNeighbours[0].fSC == crossings[0]);
  BOOST_TEST(crossings[0]->fNeighbours[0].fCoupling == c, tt::tolerance(1e-9));
  BOOST_TEST(crossings[1]->fNeighbours[0].fCoupling == c, tt::tolerance(1e-9));
  BOOST_TEST(crossings[0]->fNeiPotential == c * 5, tt::tolerance(1e-9));
  BOOST_TEST(crossings[1]->fNeiPotential == c * 5, tt::tolerance(1e-9));
}

BOOST_AUTO_TEST_CASE(build_system_without_incnei_leaves_neighbours_empty)
{
  std::vector<recob::Hit> hits{makeHit(100, 10.f, true),
                               makeHit(200, 8.f, false),
                               makeHit(300, 8.f, false),
                               makeHit(201, 2.f, false),
                               makeHit(301, 2.f, false)};
  const std::vector<HitTriplet> trips{makeTriplet(&hits[0], &hits[1], &hits[2], 0, 0, 0),
                                      makeTriplet(&hits[0], &hits[3], &hits[4], 1, 0, 0)};

  // L321 `if (incNei)`: false, so AddNeighbours is not called; fNeighbours and fNeiPotential
  // keep their constructor values (empty, 0; Solver.cxx L28).
  std::vector<CollectionWireHit*> cwires;
  std::vector<InductionWireHit*> iwires;
  std::vector<SpaceCharge*> orphans;
  reco3d::HitMap_t hitmap;
  SystemOwner owner{cwires, iwires, orphans};
  reco3d::BuildSystem(trips, cwires, iwires, orphans, false, hitmap);

  BOOST_REQUIRE_EQUAL(cwires.size(), 1u);
  BOOST_REQUIRE_EQUAL(cwires[0]->fCrossings.size(), 2u);
  for (const SpaceCharge* sc : cwires[0]->fCrossings) {
    BOOST_TEST(sc->fNeighbours.empty());
    BOOST_TEST(sc->fNeiPotential == 0.0);
  }
}

BOOST_AUTO_TEST_CASE(add_neighbours_links_points_within_critical_distance)
{
  // kCritDist = 5 (L140). Distances: sc1-sc2 = 3 (neighbours), sc1-sc3 = 6 and sc2-sc3 =
  // sqrt(9+36) = 6.7 (too far, L195 `dist2 > 25`).
  SpaceCharge sc1(0, 0, 0, nullptr, nullptr, nullptr);
  SpaceCharge sc2(3, 0, 0, nullptr, nullptr, nullptr);
  SpaceCharge sc3(0, 0, 6, nullptr, nullptr, nullptr);
  sc1.fPred = 2;
  sc2.fPred = 3;
  sc3.fPred = 1;
  const std::vector<SpaceCharge*> scs{&sc1, &sc2, &sc3};

  // Coupling (L210) = exp(-sqrt(9)/2) = exp(-1.5) = 0.22313016014842982. It is computed, so
  // compare with a relative tolerance. L225-229: fNeiPotential(sc) = sum coupling * neighbour
  // fPred: sc1 = c * 3, sc2 = c * 2, sc3 = 0 (no neighbours).
  reco3d::AddNeighbours(scs);

  const double c = 0.22313016014842982;
  BOOST_REQUIRE_EQUAL(sc1.fNeighbours.size(), 1u);
  BOOST_CHECK(sc1.fNeighbours[0].fSC == &sc2);
  BOOST_TEST(sc1.fNeighbours[0].fCoupling == c, tt::tolerance(1e-9));
  BOOST_REQUIRE_EQUAL(sc2.fNeighbours.size(), 1u);
  BOOST_CHECK(sc2.fNeighbours[0].fSC == &sc1);
  BOOST_TEST(sc2.fNeighbours[0].fCoupling == c, tt::tolerance(1e-9));
  BOOST_TEST(sc3.fNeighbours.empty());
  BOOST_TEST(sc1.fNeiPotential == c * 3, tt::tolerance(1e-9));
  BOOST_TEST(sc2.fNeiPotential == c * 2, tt::tolerance(1e-9));
  BOOST_TEST(sc3.fNeiPotential == 0.0);
}

BOOST_AUTO_TEST_CASE(add_neighbours_includes_points_exactly_at_critical_distance)
{
  // dist2 = 25 and the test is `dist2 > cet::square(5)` = `25 > 25` = false (L195), so the
  // pair is kept. Coupling = exp(-5/2) = exp(-2.5) = 0.0820849986238988.
  SpaceCharge sc1(0, 0, 0, nullptr, nullptr, nullptr);
  SpaceCharge sc2(5, 0, 0, nullptr, nullptr, nullptr);
  const std::vector<SpaceCharge*> scs{&sc1, &sc2};
  reco3d::AddNeighbours(scs);

  BOOST_REQUIRE_EQUAL(sc1.fNeighbours.size(), 1u);
  BOOST_REQUIRE_EQUAL(sc2.fNeighbours.size(), 1u);
  BOOST_TEST(sc1.fNeighbours[0].fCoupling == 0.0820849986238988, tt::tolerance(1e-9));
  BOOST_TEST(sc2.fNeighbours[0].fCoupling == 0.0820849986238988, tt::tolerance(1e-9));
}

BOOST_AUTO_TEST_CASE(add_neighbours_coincident_points_are_not_neighbours_issue2)
{
  // Two points at the same position: dist2 == 0 -> L197-203 prints "ZERO DISTANCE SOMEHOW?"
  // and `continue`s; the line after (L204) is unreachable. So coincident points do not become
  // neighbours (suspected issue 2). The ++Nnei and coupling code (L207-L211) is not reached.
  SpaceCharge sc1(1, 2, 3, nullptr, nullptr, nullptr);
  SpaceCharge sc2(1, 2, 3, nullptr, nullptr, nullptr);
  sc1.fPred = 2;
  sc2.fPred = 3;
  const std::vector<SpaceCharge*> scs{&sc1, &sc2};
  reco3d::AddNeighbours(scs);

  BOOST_TEST(sc1.fNeighbours.empty());
  BOOST_TEST(sc2.fNeighbours.empty());
  BOOST_TEST(sc1.fNeiPotential == 0.0);
  BOOST_TEST(sc2.fNeiPotential == 0.0);
}
