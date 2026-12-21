/**
 * @file   TrackShowerHitsAlg_test.cc
 * @brief  Characterization tests for tss::sortHits() that need no service and no geometry.
 *
 * Every other case for the TrackShowerHits algorithm builds a tss::Hit2D. The Hit2D
 * constructor calls pma::WireDriftToCm(), which does
 * `art::ServiceHandle<geo::WireReadout>` (a hidden service), so those cases live in
 * TrackShowerHitsAlg_services_test.cc, which is NOT registered (see TESTS.md).
 *
 * Expected values are traced from the ORIGINAL module at v10_06_07
 * (larreco/ClusterFinder/TrackShowerSplitter/TrackShowerHits_module.cc, line numbers from
 * `git show v10_06_07:<path> | cat -n`), not from the extracted code.
 */

#define BOOST_TEST_MODULE (TrackShowerHitsAlg_test)
#include "boost/test/unit_test.hpp"

#include "larreco/ClusterFinder/TrackShowerSplitter/TrackShowerHitsAlg.h"

#include "lardataalg/DetectorInfo/DetectorProperties.h"
#include "lardataalg/DetectorInfo/DetectorPropertiesData.h"
#include "lardataobj/RecoBase/Hit.h"

#include <vector>

namespace {

  // A detinfo::DetectorProperties that is never asked for anything. sortHits() only passes the
  // DetectorPropertiesData on to tss::Hit2D, and Hit2D is built once per input hit; with no
  // input hit nothing is read. Every pure virtual method of DetectorProperties
  // (lardataalg v10_02_03) is implemented, returning 0, so that the class can be instantiated.
  // None of these values matters for the case below.
  class UnusedDetectorProperties : public detinfo::DetectorProperties {
  public:
    double Efield(unsigned int = 0) const override { return 0.; }
    double DriftVelocity(double = 0., double = 0.) const override { return 0.; }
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
    bool SimpleBoundary() const override { return false; }
    detinfo::DetectorPropertiesData DataFor(detinfo::DetectorClocksData const&) const override
    {
      return makeData();
    }

    detinfo::DetectorPropertiesData makeData() const
    {
      return detinfo::DetectorPropertiesData{*this,
                                             0.,
                                             std::vector<std::vector<std::vector<double>>>{},
                                             std::vector<std::vector<double>>{}};
    }
  };

}

// needs no fixture
BOOST_AUTO_TEST_CASE(sort_hits_empty_input_gives_empty_map)
{
  // Original module L76-79: getByLabel() succeeds on a product that holds no hit, so hitlist is
  // empty. L81-88: the loop body never runs, fHitMap (cleared at L74) stays empty, and L89
  // returns true. The extracted sortHits() (TrackShowerHitsAlg.cxx L28) loops over hits.size()
  // == 0 and returns the empty local map: same value, no difference found.
  // The Hit2D constructor, the only user of the hidden WireReadout service, is never reached.
  UnusedDetectorProperties const props{};
  auto const detProp = props.makeData();

  std::vector<recob::Hit> const hits;
  tss::cryo_tpc_view_hitmap const hitMap = tss::sortHits(hits, detProp);

  BOOST_TEST(hitMap.empty());
}
