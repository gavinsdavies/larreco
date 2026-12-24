// Characterization tests of larreco/HitFinder/GausHitFinderAlg.
//
// The expected values are traced by hand from GausHitFinder_module.cc at v11_00_03
// (e72c2dcd). "L123" in a comment is a line of that file. The tests record what the code
// does, not what it should do. "issueN" in a test name is the number of the suspected
// pre-existing issue in the migration notes; "_quirk" marks an oddity found while testing.
//
// The candidate finder and the peak fitter are stubs, so that each test chooses the
// candidates and the peaks. The wire readout is the LArSoft standard one, on the standard
// LArTPC detector, with its channel mapping and signal type replaced (see StubReadout).

#define BOOST_TEST_MODULE (GausHitFinderAlg_test)
#include "boost/test/unit_test.hpp"

#include "larreco/HitFinder/GausHitFinderAlg.h"
#include "larreco/HitFinder/HitFilterAlg.h"

#include "larcorealg/Geometry/StandaloneGeometrySetup.h"

#include "fhiclcpp/ParameterSet.h"

#include <atomic>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <utility>
#include <vector>

namespace {

  using Candidate = reco_tool::ICandidateHitFinder::HitCandidate;
  using Group = reco_tool::ICandidateHitFinder::HitCandidateVec;
  using Groups = reco_tool::ICandidateHitFinder::MergeHitCandidateVec;
  using Peak = reco_tool::IPeakFitter::PeakFitParams_t;
  using Peaks = reco_tool::IPeakFitter::PeakParamsVec;
  using Tools = std::vector<std::unique_ptr<reco_tool::ICandidateHitFinder>>;
  using ROIData = recob::Wire::RegionsOfInterest_t::datarange_t;

  //----------------------------------------------------------------------------
  // Geometry

  // Channel c is wire c % 100 of plane c / 100, in TPC 1 of cryostat 0. A second, different
  // wire is also returned, so that a test can tell that the first one is used. Plane 2 is
  // collection, the others are induction.
  class StubReadout : public geo::WireReadoutStandardGeom {
  public:
    explicit StubReadout(geo::GeometryCore const* geom)
      : geo::WireReadoutStandardGeom{fhicl::ParameterSet{},
                                     geom,
                                     std::make_unique<geo::WireReadoutSorterStandard>()}
    {}

    std::vector<geo::WireID> ChannelToWire(raw::ChannelID_t channel) const override
    {
      unsigned int const plane = channel / 100u;
      unsigned int const wire = channel % 100u;
      return {geo::WireID{0u, 1u, plane, wire},
              geo::WireID{0u, 0u, (plane + 1u) % 3u, wire + 50u}};
    }

  private:
    geo::SigType_t SignalTypeForChannelImpl(raw::ChannelID_t const channel) const override
    {
      return channel / 100u == 2u ? geo::kCollection : geo::kInduction;
    }
  };

  std::unique_ptr<geo::GeometryCore> makeGeometry()
  {
    fhicl::ParameterSet pset;
    pset.put("GDML", std::string{"LArTPCdetector.gdml"});
    pset.put("SurfaceY", 690.0);
    return lar::standalone::GeometryFor(pset, std::make_unique<geo::GeoObjectSorterStandard>());
  }

  geo::WireReadoutGeom const& testReadout()
  {
    static std::unique_ptr<geo::GeometryCore> const geometry = makeGeometry();
    static StubReadout const readout{geometry.get()};
    return readout;
  }

  //----------------------------------------------------------------------------
  // Tool stubs

  // Gives the groups chosen by the test for the region that starts at a given tick.
  class StubFinder : public reco_tool::ICandidateHitFinder {
  public:
    explicit StubFinder(std::function<Groups(std::size_t)> groupsFor)
      : fGroupsFor{std::move(groupsFor)}
    {}

    void findHitCandidates(ROIData const& range,
                           std::size_t const startTick,
                           std::size_t const channel,
                           std::size_t const eventCount,
                           HitCandidateVec& candidates) const override
    {
      lastStartTick = startTick;
      lastChannel = channel;
      lastEventCount = eventCount;
      for (auto const& group : fGroupsFor(range.begin_index()))
        candidates.insert(candidates.end(), group.begin(), group.end());
    }

    void MergeHitCandidates(ROIData const& range,
                            HitCandidateVec const& candidates,
                            MergeHitCandidateVec& merged) const override
    {
      lastMergeInputSize = candidates.size();
      merged = fGroupsFor(range.begin_index());
    }

    mutable std::atomic<std::size_t> lastStartTick{999};
    mutable std::atomic<std::size_t> lastChannel{999};
    mutable std::atomic<std::size_t> lastEventCount{999};
    mutable std::atomic<std::size_t> lastMergeInputSize{999};

  private:
    std::function<Groups(std::size_t)> fGroupsFor;
  };

  // The same groups from the finder of every plane.
  Tools allPlanes(Groups const& groups)
  {
    Tools tools;
    for (int plane = 0; plane < 3; ++plane)
      tools.push_back(std::make_unique<StubFinder>([groups](std::size_t) { return groups; }));
    return tools;
  }

  // Groups looked up by the first tick of the region; none for other regions.
  std::unique_ptr<StubFinder> tableFinder(std::map<std::size_t, Groups> const& table)
  {
    return std::make_unique<StubFinder>([table](std::size_t begin) {
      auto const found = table.find(begin);
      return found == table.end() ? Groups{} : found->second;
    });
  }

  using FitFunction = std::function<
    void(std::vector<float> const&, Group const&, Peaks&, double&, int&)>;

  class StubFitter : public reco_tool::IPeakFitter {
  public:
    explicit StubFitter(FitFunction fit) : fFit{std::move(fit)} {}

    void findPeakParameters(std::vector<float> const& waveform,
                            Group const& candidates,
                            Peaks& peaks,
                            double& chi2,
                            int& ndf) const override
    {
      ++calls;
      fFit(waveform, candidates, peaks, chi2, ndf);
    }

    mutable std::atomic<unsigned int> calls{0};

  private:
    FitFunction fFit;
  };

  Peak peak(float center, float sigma, float amplitude)
  {
    return {center, 0.5f, sigma, 0.25f, amplitude, 0.125f};
  }

  // One peak per candidate, copied from the candidate. The group chi2 is carried in the
  // maxDerivative of its first candidate. The result depends only on the input, so it can
  // be used from the parallel loops.
  StubFitter echoFit()
  {
    return StubFitter{[](auto const&, auto const& candidates, auto& peaks, auto& chi2, auto& ndf) {
      for (auto const& c : candidates)
        peaks.push_back(peak(c.hitCenter, c.hitSigma, c.hitHeight));
      chi2 = candidates.front().maxDerivative;
      ndf = 4;
    }};
  }

  // The given peaks, whatever the candidates are.
  StubFitter fixedFit(Peaks const& result, double chi2Value = 1., int ndfValue = 4)
  {
    return StubFitter{
      [result, chi2Value, ndfValue](auto const&, auto const&, auto& peaks, auto& chi2, auto& ndf) {
        peaks = result;
        chi2 = chi2Value;
        ndf = ndfValue;
      }};
  }

  //----------------------------------------------------------------------------
  // Inputs

  // Ticks are relative to the region. center, sigma, height and chi2 are used by echoFit().
  Candidate cand(std::size_t start,
                 std::size_t stop,
                 float center = 5.f,
                 float sigma = 1.f,
                 float height = 10.f,
                 float chi2 = 1.f)
  {
    return {start, stop, start, stop, chi2, 0.f, center, sigma, height};
  }

  // Sample i has the value i + 1, so the sum of ticks [a, b) is (a + 1) + ... + b.
  std::vector<float> ramp(std::size_t size)
  {
    std::vector<float> samples(size);
    std::iota(samples.begin(), samples.end(), 1.f);
    return samples;
  }

  recob::Wire makeWire(raw::ChannelID_t channel,
                       std::vector<std::pair<std::size_t, std::vector<float>>> const& regions,
                       geo::View_t view = geo::kV)
  {
    recob::Wire::RegionsOfInterest_t signal;
    for (auto const& [offset, samples] : regions)
      signal.add_range(offset, samples.begin(), samples.end());
    return recob::Wire{signal, channel, view};
  }

  hit::GausHitFinderConfig defaultConfig()
  {
    hit::GausHitFinderConfig cfg{};
    cfg.filterHits = false;
    cfg.longMaxHitsVec = {25, 25, 25};
    cfg.longPulseWidthVec = {16, 16, 16};
    cfg.maxMultiHit = 4;
    cfg.areaMethod = 1;
    cfg.areaNormsVec = {1., 1., 1.};
    cfg.chi2NDF = 100.;
    cfg.pulseHeightCuts = {3.f, 3.f, 3.f};
    cfg.pulseWidthCuts = {0.5f, 0.5f, 0.5f};
    cfg.pulseRatioCuts = {0.35f, 0.35f, 0.35f};
    return cfg;
  }

  hit::HitFilterAlg makeFilter(std::vector<float> const& minHeight,
                               std::vector<float> const& minSigma)
  {
    fhicl::ParameterSet pset;
    pset.put("MinPulseHeight", minHeight);
    pset.put("MinPulseSigma", minSigma);
    return hit::HitFilterAlg{pset};
  }

  // The first region of the wire, as a wire of plane 1, event count 42.
  hit::GausHitROIResult runROI(hit::GausHitFinderConfig const& cfg,
                               recob::Wire const& wire,
                               Tools const& tools,
                               reco_tool::IPeakFitter const& fitter,
                               hit::HitFilterAlg const* filter = nullptr)
  {
    geo::WireID const wid{1u, 2u, 1u, 33u};
    return hit::findHitsInROI(
      cfg, wire, wid, wire.SignalROI().range(0), testReadout(), 42u, filter, tools, fitter);
  }

  //----------------------------------------------------------------------------
  // Checks

  // Collects what goes to std::cout, and restores it even if the code under test throws.
  class CoutCapture {
  public:
    CoutCapture() : fPrevious{std::cout.rdbuf(fCaptured.rdbuf())} {}
    ~CoutCapture() { std::cout.rdbuf(fPrevious); }
    CoutCapture(CoutCapture const&) = delete;
    CoutCapture& operator=(CoutCapture const&) = delete;

    std::string str() const { return fCaptured.str(); }

  private:
    std::ostringstream fCaptured; // declared first: fPrevious is initialised from it
    std::streambuf* fPrevious;
  };

  std::vector<float> peakTimes(std::vector<recob::Hit> const& hits)
  {
    std::vector<float> values;
    for (auto const& h : hits)
      values.push_back(h.PeakTime());
    return values;
  }

  std::vector<float> amplitudes(std::vector<recob::Hit> const& hits)
  {
    std::vector<float> values;
    for (auto const& h : hits)
      values.push_back(h.PeakAmplitude());
    return values;
  }

  std::vector<float> hitSums(std::vector<recob::Hit> const& hits)
  {
    std::vector<float> values;
    for (auto const& h : hits)
      values.push_back(h.HitSummedADC());
    return values;
  }

  std::vector<int> localIndices(std::vector<recob::Hit> const& hits)
  {
    std::vector<int> values;
    for (auto const& h : hits)
      values.push_back(h.LocalIndex());
    return values;
  }

  template <typename T>
  void checkSequence(std::vector<T> const& actual, std::vector<T> const& expected)
  {
    BOOST_CHECK_EQUAL_COLLECTIONS(actual.begin(), actual.end(), expected.begin(), expected.end());
  }

  // For computed values, which pass through float. The tolerance is in percent.
  void checkClose(double actual, double expected)
  {
    BOOST_CHECK_CLOSE(actual, expected, 1e-3);
  }

} // local namespace

//==============================================================================
// Content of a hit, charge, and the window of the hit sum

BOOST_AUTO_TEST_CASE(single_hit_fields_and_charge_error_issue2)
{
  // Region of 20 ticks starting at tick 100; one candidate spanning ticks [2, 15).
  auto const wire = makeWire(207u, {{100, ramp(20)}}, geo::kV);
  auto cfg = defaultConfig();
  cfg.areaNormsVec = {2., 4., 8.};

  // Only the finder of plane 1 gives a group: the plane comes from wid (L335).
  Tools tools;
  tools.push_back(tableFinder({}));
  tools.push_back(tableFinder({{100, Groups{Group{cand(2, 15)}}}}));
  tools.push_back(tableFinder({}));

  std::atomic<std::size_t> waveformSize{0};
  std::atomic<std::size_t> nCandidates{0};
  StubFitter const fitter{
    [&](auto const& waveform, auto const& candidates, auto& peaks, auto& chi2, auto& ndf) {
      waveformSize = waveform.size();
      nCandidates = candidates.size();
      peaks.push_back(Peak{8.75f, 0.5f, 2.25f, 0.125f, 10.f, 0.25f});
      chi2 = 1.5;
      ndf = 7;
    }};

  auto const result = runROI(cfg, wire, tools, fitter);

  // L335-338: the finder gets start tick 0, the channel and the event count.
  auto const& finder = static_cast<StubFinder const&>(*tools[1]);
  BOOST_CHECK_EQUAL(finder.lastStartTick.load(), 0u);
  BOOST_CHECK_EQUAL(finder.lastChannel.load(), 207u);
  BOOST_CHECK_EQUAL(finder.lastEventCount.load(), 42u);
  BOOST_CHECK_EQUAL(finder.lastMergeInputSize.load(), 1u);
  // L374-375: the fitter gets the whole region and the merged group.
  BOOST_CHECK_EQUAL(waveformSize.load(), 20u);
  BOOST_CHECK_EQUAL(nCandidates.load(), 1u);

  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  auto const& h = result.allHits[0];

  // L545-563 and HitCreator.cxx L105-123. The extracted code calls the recob::Hit
  // constructor instead of HitCreator, with the arguments in the constructor's order.
  BOOST_CHECK_EQUAL(h.Channel(), 207u);
  BOOST_CHECK_EQUAL(h.StartTick(), 102); // startT 2 + region start 100
  BOOST_CHECK_EQUAL(h.EndTick(), 115);
  BOOST_CHECK_EQUAL(h.PeakTime(), 108.75f);
  BOOST_CHECK_EQUAL(h.SigmaPeakTime(), 0.5f);
  BOOST_CHECK_EQUAL(h.RMS(), 2.25f);
  BOOST_CHECK_EQUAL(h.PeakAmplitude(), 10.f);
  BOOST_CHECK_EQUAL(h.SigmaPeakAmplitude(), 0.25f);
  // L541: the whole group, 3 + 4 + ... + 15.
  BOOST_CHECK_EQUAL(h.ROISummedADC(), 117.f);
  // L505-508, L542: the iterator steps are trunc(8.75) = 8 and trunc(2 * 2.25) = 4, so
  // ticks [4, 12): 5 + ... + 12.
  BOOST_CHECK_EQUAL(h.HitSummedADC(), 68.f);
  // L263-269: sqrt(2 pi) * amplitude * width / areaNorm of plane 1.
  checkClose(h.Integral(), std::sqrt(2 * std::numbers::pi) * 10. * 2.25 / 4.);
  // L497-498: sqrt(pi) * (ampErr * widthErr + widthErr * ampErr) = sqrt(pi) * 0.0625.
  checkClose(h.SigmaIntegral(), std::sqrt(std::numbers::pi) * 0.0625);
  BOOST_CHECK_EQUAL(h.Multiplicity(), 1);
  BOOST_CHECK_EQUAL(h.LocalIndex(), 0);
  BOOST_CHECK_EQUAL(h.GoodnessOfFit(), 1.5f);
  BOOST_CHECK_EQUAL(h.DegreesOfFreedom(), 7);
  // HitCreator.cxx L121-123: view of the wire, signal type of the channel, the given ID.
  BOOST_CHECK_EQUAL(h.View(), geo::kV);
  BOOST_CHECK_EQUAL(h.SignalType(), geo::kCollection);
  BOOST_CHECK_EQUAL(h.WireID().Cryostat, 1u);
  BOOST_CHECK_EQUAL(h.WireID().TPC, 2u);
  BOOST_CHECK_EQUAL(h.WireID().Plane, 1u);
  BOOST_CHECK_EQUAL(h.WireID().Wire, 33u);

  // L383 is reached; L632 is not, because nothing is filtered (L565, L577). The extracted
  // code returns the values instead of filling the histograms.
  BOOST_CHECK(result.filteredHits.empty());
  checkSequence(result.firstChi2, {1.5});
  checkSequence(result.chi2, {});
}

BOOST_AUTO_TEST_CASE(area_method_0_sums_the_gaussian_over_the_group_ticks)
{
  auto const wire = makeWire(105u, {{0, ramp(12)}});
  auto cfg = defaultConfig();
  cfg.areaMethod = 0;
  cfg.areaNormsVec = {5., 5., 5.}; // not used by this method
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter = fixedFit(Peaks{peak(4.f, 2.f, 10.f)});

  auto const result = runROI(cfg, wire, tools, fitter);

  // L274-284: ticks 2 to 7 (the end tick 8 is excluded), TMath::Gaus about 4, sigma 2.
  double const expected = 10. * (2. * std::exp(-0.5) + 2. * std::exp(-0.125) + 1. +
                                 std::exp(-1.125));
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  checkClose(result.allHits[0].Integral(), expected);
  // L501, L534: the window [0, 8) is clamped to the group start 2: 3 + ... + 8.
  BOOST_CHECK_EQUAL(result.allHits[0].HitSummedADC(), 33.f);
  BOOST_CHECK_EQUAL(result.allHits[0].ROISummedADC(), 33.f);
}

BOOST_AUTO_TEST_CASE(area_method_2_uses_the_normalised_area)
{
  auto const wire = makeWire(105u, {{0, ramp(12)}});
  auto cfg = defaultConfig();
  cfg.areaMethod = 2;
  cfg.areaNormsVec = {2., 4., 8.};
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter = fixedFit(Peaks{peak(4.f, 2.f, 10.f)});

  auto const result = runROI(cfg, wire, tools, fitter);

  // L274: only the value 0 selects the sum; every other value keeps L263-269.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  checkClose(result.allHits[0].Integral(), std::sqrt(2 * std::numbers::pi) * 10. * 2. / 4.);
}

BOOST_AUTO_TEST_CASE(hit_window_truncates_each_float_step_issue8)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto const tools = allPlanes(Groups{Group{cand(2, 18)}});
  auto const fitter = fixedFit(Peaks{peak(10.75f, 1.75f, 10.f)});

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L505-508: begin + 10.75 - 3.5 moves 10 then back 3, and + 3.5 moves 3 more: ticks
  // [7, 13), 8 + ... + 13. Truncating 10.75 +- 3.5 once would give [7, 14).
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  BOOST_CHECK_EQUAL(result.allHits[0].HitSummedADC(), 63.f);
  BOOST_CHECK_EQUAL(result.allHits[0].ROISummedADC(), 168.f); // 3 + ... + 18
  BOOST_CHECK_EQUAL(result.allHits[0].PeakTime(), 10.75f);
}

BOOST_AUTO_TEST_CASE(hit_window_is_clamped_to_the_group_end)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto const tools = allPlanes(Groups{Group{cand(2, 15)}});
  auto const fitter = fixedFit(Peaks{peak(12.f, 3.f, 10.f)});

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L536: the window [6, 18) is cut at the group end 15: 7 + ... + 15.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  BOOST_CHECK_EQUAL(result.allHits[0].HitSummedADC(), 99.f);
  BOOST_CHECK_EQUAL(result.allHits[0].ROISummedADC(), 117.f); // 3 + ... + 15
}

BOOST_AUTO_TEST_CASE(hit_window_outside_the_group_gives_no_hit_and_no_chi2)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const tools = allPlanes(Groups{Group{cand(10, 18)}});
  auto const fitter = fixedFit(Peaks{peak(4.f, 1.f, 10.f)});

  auto const result = runROI(cfg, wire, tools, fitter);

  // L534-538: the window [2, 6) becomes [10, 6), so the peak is skipped. With no hit,
  // L577 is false and L632 is not reached; L383 was.
  BOOST_CHECK(result.allHits.empty());
  BOOST_CHECK(result.filteredHits.empty());
  checkSequence(result.firstChi2, {1.});
  checkSequence(result.chi2, {});
}

//==============================================================================
// Groups

BOOST_AUTO_TEST_CASE(groups_shorter_than_5_ticks_are_skipped_and_indices_restart_per_group)
{
  auto const wire = makeWire(105u, {{10, ramp(40)}});
  auto const tools =
    allPlanes(Groups{Group{cand(0, 4, 2.f, 1.f, 10.f, 9.f)}, // 4 ticks
                     Group{cand(8, 13, 10.f, 1.f, 10.f, 1.f)}, // 5 ticks
                     Group{cand(20, 26, 22.f, 1.f, 20.f, 2.f), cand(26, 30, 28.f, 1.f, 30.f)}});
  auto const fitter = echoFit();

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L351: endT - startT < 5 skips the first group before the fit.
  BOOST_CHECK_EQUAL(fitter.calls.load(), 2u);
  checkSequence(result.firstChi2, {1., 2.});
  // L345-346: the third group spans its first start to its last stop, [20, 30).
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 3u);
  checkSequence(peakTimes(result.allHits), {20.f, 32.f, 38.f});
  checkSequence(localIndices(result.allHits), {0, 0, 1}); // L441
  BOOST_CHECK_EQUAL(result.allHits[0].Multiplicity(), 1);
  BOOST_CHECK_EQUAL(result.allHits[1].Multiplicity(), 2);
  BOOST_CHECK_EQUAL(result.allHits[2].Multiplicity(), 2);
  BOOST_CHECK_EQUAL(result.allHits[0].StartTick(), 18);
  BOOST_CHECK_EQUAL(result.allHits[0].EndTick(), 23);
  BOOST_CHECK_EQUAL(result.allHits[2].StartTick(), 30);
  BOOST_CHECK_EQUAL(result.allHits[2].EndTick(), 40);
  checkSequence(hitSums(result.allHits), {42.f, 90.f, 114.f});
  BOOST_CHECK_EQUAL(result.allHits[0].ROISummedADC(), 55.f);  // 9 + ... + 13
  BOOST_CHECK_EQUAL(result.allHits[1].ROISummedADC(), 255.f); // 21 + ... + 30
}

BOOST_AUTO_TEST_CASE(group_at_max_multi_hit_is_fitted)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.maxMultiHit = 2;
  auto const tools =
    allPlanes(Groups{Group{cand(0, 10, 5.f, 1.f, 20.f), cand(10, 20, 15.f, 1.f, 30.f)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L373 is <=, and L392 is false for two candidates and chi2 1.
  BOOST_CHECK_EQUAL(fitter.calls.load(), 1u);
  checkSequence(amplitudes(result.allHits), {20.f, 30.f});
  checkSequence(result.firstChi2, {1.});
}

//==============================================================================
// Long pulses

BOOST_AUTO_TEST_CASE(group_above_max_multi_hit_is_split_without_a_fit_issue7)
{
  auto const wire = makeWire(105u, {{100, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.maxMultiHit = 1;
  cfg.longPulseWidthVec = {100, 6, 100}; // plane 1 is used
  cfg.longMaxHitsVec = {1, 25, 1};
  auto const tools = allPlanes(Groups{Group{cand(2, 8), cand(8, 14)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L373, L392: two candidates > 1, so no fit and no first chi2.
  BOOST_CHECK_EQUAL(fitter.calls.load(), 0u);
  checkSequence(result.firstChi2, {});
  // L394-433: 12 ticks / 6 = 2 slices, [2, 8) and [8, 14), with no remainder.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 2u);
  checkSequence(peakTimes(result.allHits), {105.f, 111.f});
  checkSequence(localIndices(result.allHits), {0, 1});
  checkSequence(hitSums(result.allHits), {33.f, 69.f});

  // L415-427: sigma = 6 / 3, amplitude = 0.3989 * slice sum / sigma.
  std::vector<double> const amp{0.3989 * 33. / 2., 0.3989 * 69. / 2.};
  // L423: 10% of the position in the region (5 and 11), not of the peak time.
  std::vector<double> const timeError{0.5, 1.1};
  for (std::size_t i = 0; i < 2; ++i) {
    auto const& h = result.allHits[i];
    BOOST_CHECK_EQUAL(h.StartTick(), 102);
    BOOST_CHECK_EQUAL(h.EndTick(), 114);
    BOOST_CHECK_EQUAL(h.RMS(), 2.f);
    checkClose(h.SigmaPeakTime(), timeError[i]);
    checkClose(h.PeakAmplitude(), amp[i]);
    checkClose(h.SigmaPeakAmplitude(), 0.1 * amp[i]);
    checkClose(h.Integral(), std::sqrt(2 * std::numbers::pi) * amp[i] * 2.);
    checkClose(h.SigmaIntegral(), std::sqrt(std::numbers::pi) * 2. * (0.1 * amp[i]) * 0.2);
    BOOST_CHECK_EQUAL(h.ROISummedADC(), 102.f); // 3 + ... + 14
    BOOST_CHECK_EQUAL(h.Multiplicity(), 2);
    BOOST_CHECK_EQUAL(h.GoodnessOfFit(), -1.f); // L409
    BOOST_CHECK_EQUAL(h.DegreesOfFreedom(), 1); // L408
  }
}

BOOST_AUTO_TEST_CASE(long_split_adds_a_remainder_hit)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.maxMultiHit = 0;
  cfg.longPulseWidthVec = {100, 6, 100};
  auto const tools = allPlanes(Groups{Group{cand(2, 17)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L394, L401: 15 / 6 = 2 slices leave 3 ticks, so a third slice [14, 17).
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 3u);
  checkSequence(peakTimes(result.allHits), {5.f, 11.f, 15.5f});
  checkSequence(localIndices(result.allHits), {0, 1, 2});
  // L510-528: the windows are [2, 8), [8, 14) and [14, 17).
  checkSequence(hitSums(result.allHits), {33.f, 69.f, 48.f});
  checkClose(result.allHits[0].PeakAmplitude(), 0.3989 * 33. / 2.);
  checkClose(result.allHits[1].PeakAmplitude(), 0.3989 * 69. / 2.);
  checkClose(result.allHits[2].PeakAmplitude(), 0.3989 * 48. / 1.);
  BOOST_CHECK_EQUAL(result.allHits[2].RMS(), 1.f);
  for (auto const& h : result.allHits) {
    BOOST_CHECK_EQUAL(h.Multiplicity(), 3);
    BOOST_CHECK_EQUAL(h.ROISummedADC(), 150.f); // 3 + ... + 17
  }
}

BOOST_AUTO_TEST_CASE(long_pulse_slice_count_equal_to_the_cap_keeps_the_width)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.maxMultiHit = 0;
  cfg.longPulseWidthVec = {100, 6, 100};
  cfg.longMaxHitsVec = {100, 2, 100};
  auto const tools = allPlanes(Groups{Group{cand(2, 17)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L394-401: 15 / 6 = 2 slices, equal to LongMaxHits. L396 is >, so the width stays 6 and
  // the slices are [2, 8), [8, 14) and [14, 17). With >= the width would be 15 / 2 = 7 and
  // the slices [2, 9), [9, 16) and [16, 17).
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 3u);
  checkSequence(peakTimes(result.allHits), {5.f, 11.f, 15.5f});
  checkSequence(hitSums(result.allHits), {33.f, 69.f, 48.f});
  checkClose(result.allHits[0].PeakAmplitude(), 0.3989 * 33. / 2.);
  checkClose(result.allHits[1].PeakAmplitude(), 0.3989 * 69. / 2.);
  checkClose(result.allHits[2].PeakAmplitude(), 0.3989 * 48. / 1.);
  BOOST_CHECK_EQUAL(result.allHits[0].RMS(), 2.f);
  BOOST_CHECK_EQUAL(result.allHits[0].Multiplicity(), 3);
}

BOOST_AUTO_TEST_CASE(long_pulse_cap_is_exceeded_by_the_remainder_hit_quirk)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.maxMultiHit = 0;
  cfg.longPulseWidthVec = {100, 2, 100};
  cfg.longMaxHitsVec = {100, 4, 100};
  auto const tools = allPlanes(Groups{Group{cand(2, 17)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L394-401: 15 / 2 = 7 > 4, so 4 slices of 15 / 4 = 3; 12 < 15 adds a fifth.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 5u);
  BOOST_CHECK_EQUAL(result.allHits[0].Multiplicity(), 5);
  checkSequence(peakTimes(result.allHits), {3.5f, 6.5f, 9.5f, 12.5f, 15.5f});
  // L515, L524: the separate truncations give windows [2, 4), [4, 7), [7, 10), [10, 13)
  // and [13, 17).
  checkSequence(hitSums(result.allHits), {7.f, 18.f, 27.f, 36.f, 62.f});
  std::vector<double> const sliceSum{12., 21., 30., 39., 48.};
  for (std::size_t i = 0; i < 5; ++i)
    checkClose(result.allHits[i].PeakAmplitude(), 0.3989 * sliceSum[i]);
}

BOOST_AUTO_TEST_CASE(long_pulse_cap_can_leave_ticks_in_no_slice_quirk)
{
  auto const wire = makeWire(105u, {{0, ramp(22)}});
  auto cfg = defaultConfig();
  cfg.maxMultiHit = 0;
  cfg.longPulseWidthVec = {100, 2, 100};
  cfg.longMaxHitsVec = {100, 5, 100};
  auto const tools = allPlanes(Groups{Group{cand(1, 20)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L394-401: 19 / 2 = 9 > 5, so 5 slices of 19 / 5 = 3; 15 < 19 adds only one more.
  // Six slices reach tick 19, so tick 19 of the group [1, 20) is in no slice.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 6u);
  BOOST_CHECK_EQUAL(result.allHits[0].Multiplicity(), 6);
  checkSequence(peakTimes(result.allHits), {2.5f, 5.5f, 8.5f, 11.5f, 14.5f, 17.5f});
  checkSequence(hitSums(result.allHits), {5.f, 15.f, 24.f, 33.f, 42.f, 70.f});
  std::vector<double> const sliceSum{9., 18., 27., 36., 45., 54.};
  for (std::size_t i = 0; i < 6; ++i) {
    checkClose(result.allHits[i].PeakAmplitude(), 0.3989 * sliceSum[i]);
    BOOST_CHECK_EQUAL(result.allHits[i].EndTick(), 20);
    BOOST_CHECK_EQUAL(result.allHits[i].ROISummedADC(), 209.f); // 2 + ... + 20
  }
}

//==============================================================================
// Chi2

BOOST_AUTO_TEST_CASE(poor_chi2_splits_and_keeps_the_chi2)
{
  auto const wire = makeWire(105u, {{100, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.chi2NDF = 10.;
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter = fixedFit(Peaks{peak(7.f, 1.f, 999.f)}, 50., 7);

  auto const result = runROI(cfg, wire, tools, fitter);

  // L392: 1 * 50 > 10. L394, L401: 6 / 16 = 0 slices, then 1. L406 drops the fitted peak,
  // L408 drops the fitter's NDF and L409 keeps the chi2.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  auto const& h = result.allHits[0];
  BOOST_CHECK_EQUAL(h.PeakTime(), 105.f);
  BOOST_CHECK_EQUAL(h.RMS(), 2.f);
  checkClose(h.PeakAmplitude(), 0.3989 * 33. / 2.);
  BOOST_CHECK_EQUAL(h.HitSummedADC(), 33.f);
  BOOST_CHECK_EQUAL(h.Multiplicity(), 1);
  BOOST_CHECK_EQUAL(h.GoodnessOfFit(), 50.f);
  BOOST_CHECK_EQUAL(h.DegreesOfFreedom(), 1);
  checkSequence(result.firstChi2, {50.});
}

BOOST_AUTO_TEST_CASE(chi2_times_ngaus_equal_to_the_limit_is_not_split)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.chi2NDF = 10.;
  auto const tools = allPlanes(
    Groups{Group{cand(0, 10, 5.f, 1.f, 20.f, 5.f), cand(10, 20, 15.f, 1.f, 30.f)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L392: 2 * 5 > 10 is false.
  checkSequence(amplitudes(result.allHits), {20.f, 30.f});
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 2u);
  BOOST_CHECK_EQUAL(result.allHits[0].GoodnessOfFit(), 5.f);
  BOOST_CHECK_EQUAL(result.allHits[0].DegreesOfFreedom(), 4);
}

BOOST_AUTO_TEST_CASE(multi_peak_chi2_above_limit_only_after_scaling_is_lost_issue6)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.chi2NDF = 10.;
  auto const tools =
    allPlanes(Groups{Group{cand(2, 8, 5.f, 1.f, 20.f, 6.f), cand(8, 14, 11.f, 1.f, 30.f)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L392: 2 * 6 > 10 splits. L409: 6 > 10 is false, so the stored value is -1.
  // L394-401: 12 / 16 gives one slice for the two candidates.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  auto const& h = result.allHits[0];
  BOOST_CHECK_EQUAL(h.PeakTime(), 8.f);
  BOOST_CHECK_EQUAL(h.RMS(), 4.f);
  checkClose(h.PeakAmplitude(), 0.3989 * 102. / 4.);
  BOOST_CHECK_EQUAL(h.HitSummedADC(), 102.f);
  BOOST_CHECK_EQUAL(h.Multiplicity(), 1);
  BOOST_CHECK_EQUAL(h.GoodnessOfFit(), -1.f);
  BOOST_CHECK_EQUAL(h.DegreesOfFreedom(), 1);
  checkSequence(result.firstChi2, {6.});
}

BOOST_AUTO_TEST_CASE(infinite_or_nan_chi2_is_replaced_by_twice_the_limit)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.chi2NDF = 10.;
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});

  for (double const bad : {std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::quiet_NaN()}) {
    auto const fitter = fixedFit(Peaks{peak(5.f, 1.f, 10.f)}, bad, 7);

    auto const result = runROI(cfg, wire, tools, fitter);

    // L378-380: !(chi2 < inf) holds for both, so chi2 = 20; L392 then splits and L408
    // overwrites the NDF of 2.
    checkSequence(result.firstChi2, {20.});
    BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
    BOOST_CHECK_EQUAL(result.allHits[0].GoodnessOfFit(), 20.f);
    BOOST_CHECK_EQUAL(result.allHits[0].DegreesOfFreedom(), 1);
  }
}

BOOST_AUTO_TEST_CASE(replaced_ndf_is_visible_when_the_limit_is_zero)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.chi2NDF = 0.;
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter =
    fixedFit(Peaks{peak(5.f, 1.f, 10.f)}, std::numeric_limits<double>::infinity(), 7);

  auto const result = runROI(cfg, wire, tools, fitter);

  // L378-380: chi2 = 0 and NDF = 2. L392: 1 * 0 > 0 is false, so the fitted peak is kept.
  checkSequence(result.firstChi2, {0.});
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 1u);
  BOOST_CHECK_EQUAL(result.allHits[0].PeakAmplitude(), 10.f);
  BOOST_CHECK_EQUAL(result.allHits[0].GoodnessOfFit(), 0.f);
  BOOST_CHECK_EQUAL(result.allHits[0].DegreesOfFreedom(), 2);
}

BOOST_AUTO_TEST_CASE(fit_values_are_reset_for_every_group)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto const tools = allPlanes(
    Groups{Group{cand(0, 10, 5.f, 1.f, 20.f)}, Group{cand(10, 20, 15.f, 1.f, 30.f)}});
  // Sets chi2 and NDF for the first group only, and appends to the peaks it is given.
  StubFitter const fitter{
    [](auto const&, auto const& candidates, auto& peaks, auto& chi2, auto& ndf) {
      auto const& c = candidates.front();
      peaks.push_back(peak(c.hitCenter, c.hitSigma, c.hitHeight));
      if (c.startTick == 0) {
        chi2 = 3.;
        ndf = 9;
      }
    }};

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L363-368: chi2 0, NDF 1 and an empty peak list for each group.
  checkSequence(result.firstChi2, {3., 0.});
  checkSequence(amplitudes(result.allHits), {20.f, 30.f});
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 2u);
  BOOST_CHECK_EQUAL(result.allHits[1].GoodnessOfFit(), 0.f);
  BOOST_CHECK_EQUAL(result.allHits[1].DegreesOfFreedom(), 1);
}

BOOST_AUTO_TEST_CASE(fitter_returning_no_peaks_records_only_first_chi2)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter = fixedFit(Peaks{});

  auto const result = runROI(cfg, wire, tools, fitter);

  // L453: the loop does not run; L577 is false.
  BOOST_CHECK(result.allHits.empty());
  BOOST_CHECK(result.filteredHits.empty());
  checkSequence(result.firstChi2, {1.});
  checkSequence(result.chi2, {});
}

//==============================================================================
// Neighbouring peaks

BOOST_AUTO_TEST_CASE(nan_amplitude_is_skipped_and_shifts_neighbours_issue4)
{
  auto const wire = makeWire(207u, {{100, ramp(30)}});
  auto const tools = allPlanes(Groups{Group{cand(1, 30), cand(1, 30), cand(1, 30)}});
  auto const fitter = fixedFit(Peaks{peak(6.f, 2.f, std::numeric_limits<float>::quiet_NaN()),
                                     peak(12.f, 2.f, 20.f),
                                     peak(18.f, 2.f, 30.f)});

  testReadout(); // build the geometry before std::cout is captured
  hit::GausHitROIResult result;
  std::string message;
  {
    CoutCapture const capture;
    result = runROI(defaultConfig(), wire, tools, fitter);
    message = capture.str();
  }

  // L482-486: the message has the start tick relative to the region.
  BOOST_CHECK_EQUAL(message, "**** hit peak amplitude is a nan! Channel: 207, start tick: 1\n");

  // L470-485: numHits stays 0 after the skip. For the peak at 12, "next" is at(1), the
  // peak itself, so its window is [8, 12) (with the peak at 18 as next: [8, 15)). For the
  // peak at 18, "next" is itself and "previous" is the NaN peak: [14, 18).
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 2u);
  checkSequence(peakTimes(result.allHits), {112.f, 118.f});
  checkSequence(localIndices(result.allHits), {0, 1});
  checkSequence(hitSums(result.allHits), {42.f, 66.f});
  BOOST_CHECK_EQUAL(result.allHits[0].Multiplicity(), 3);
  BOOST_CHECK_EQUAL(result.allHits[1].Multiplicity(), 3);
  BOOST_CHECK_EQUAL(result.allHits[0].ROISummedADC(), 464.f); // 2 + ... + 30
}

BOOST_AUTO_TEST_CASE(overlapping_peaks_share_the_window_by_width)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto const tools = allPlanes(Groups{Group{cand(0, 40), cand(0, 40), cand(0, 40)}});
  auto const fitter =
    fixedFit(Peaks{peak(8.f, 1.f, 50.f), peak(14.f, 3.f, 40.f), peak(22.f, 2.f, 30.f)});

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L510-528. First peak: end = 8 + trunc(6 * 1/4) = 9, window [6, 9). Second: start =
  // 8 + trunc(6 * 1/4) = 9, end = 14 + trunc(8 * 3/5) = 18. Third: start = 18, end 26.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 3u);
  checkSequence(localIndices(result.allHits), {0, 1, 2});
  checkSequence(hitSums(result.allHits), {24.f, 126.f, 180.f});
  for (auto const& h : result.allHits) {
    BOOST_CHECK_EQUAL(h.Multiplicity(), 3);
    BOOST_CHECK_EQUAL(h.ROISummedADC(), 820.f); // 1 + ... + 40
  }
}

BOOST_AUTO_TEST_CASE(extra_peak_after_an_overlap_is_dropped_by_stale_limit_issue5)
{
  auto const wire = makeWire(105u, {{0, ramp(30)}});
  auto const tools = allPlanes(Groups{Group{cand(0, 30), cand(0, 30)}});
  auto const fitter =
    fixedFit(Peaks{peak(6.f, 2.f, 50.f), peak(12.f, 2.f, 40.f), peak(16.f, 2.f, 30.f)});

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // The first two peaks meet at 9. For the third (numHits 2, two candidates) newleft
  // becomes 14 while newright is still 9, so L531 skips it although its window [14, 20)
  // lies in the group.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 2u);
  checkSequence(peakTimes(result.allHits), {6.f, 12.f});
  checkSequence(hitSums(result.allHits), {42.f, 91.f});
}

BOOST_AUTO_TEST_CASE(extra_peak_without_overlap_gets_local_index_equal_to_multiplicity_issue3)
{
  auto const wire = makeWire(105u, {{0, ramp(30)}});
  auto const tools = allPlanes(Groups{Group{cand(0, 30), cand(0, 30)}});
  auto const fitter =
    fixedFit(Peaks{peak(6.f, 1.f, 50.f), peak(12.f, 1.f, 40.f), peak(20.f, 1.f, 30.f)});

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L358 counts the two candidates, L453 loops over three peaks.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 3u);
  checkSequence(localIndices(result.allHits), {0, 1, 2});
  checkSequence(hitSums(result.allHits), {26.f, 50.f, 82.f});
  BOOST_CHECK_EQUAL(result.allHits[2].Multiplicity(), 2);
}

BOOST_AUTO_TEST_CASE(single_candidate_fitted_as_two_peaks_is_not_trimmed_issue3)
{
  auto const wire = makeWire(105u, {{0, ramp(30)}});
  auto const tools = allPlanes(Groups{Group{cand(0, 30)}});
  auto const fitter = fixedFit(Peaks{peak(8.f, 2.f, 50.f), peak(12.f, 2.f, 40.f)});

  auto const result = runROI(defaultConfig(), wire, tools, fitter);

  // L510: nGausForFit is 1, so the windows [4, 12) and [8, 16) stay overlapped.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 2u);
  checkSequence(localIndices(result.allHits), {0, 1});
  checkSequence(hitSums(result.allHits), {68.f, 100.f});
  BOOST_CHECK_EQUAL(result.allHits[1].Multiplicity(), 1);
}

//==============================================================================
// Filtered hits

BOOST_AUTO_TEST_CASE(ratio_cut_needs_both_conditions_and_filtered_hits_are_in_time_order)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseHeightCuts = {200.f, 3.f, 200.f}; // plane 1 is used
  cfg.pulseWidthCuts = {200.f, 0.5f, 200.f};
  cfg.pulseRatioCuts = {0.99f, 0.35f, 0.99f};
  auto const tools =
    allPlanes(Groups{Group{cand(0, 40), cand(0, 40), cand(0, 40), cand(0, 40)}});
  auto const fitter = fixedFit(Peaks{peak(5.f, 1.f, 9.f),
                                     peak(15.f, 1.f, 100.f),
                                     peak(25.f, 1.f, 7.f),
                                     peak(35.f, 1.f, 50.f)},
                               2.);

  auto const result = runROI(cfg, wire, tools, fitter);

  checkSequence(peakTimes(result.allHits), {5.f, 15.f, 25.f, 35.f});
  // L586-623: by height 100, 50, 9, 7. 9 has a low ratio but is not below 8; 7 fails both
  // and is cut off. The rest go back into time order.
  checkSequence(peakTimes(result.filteredHits), {5.f, 15.f, 35.f});
  checkSequence(amplitudes(result.filteredHits), {9.f, 100.f, 50.f});
  checkSequence(localIndices(result.filteredHits), {0, 1, 3});
  BOOST_REQUIRE_EQUAL(result.filteredHits.size(), 3u);
  BOOST_CHECK_EQUAL(result.filteredHits[0].HitSummedADC(), 22.f); // ticks [3, 7)
  BOOST_CHECK_EQUAL(result.filteredHits[0].Multiplicity(), 4);
  checkSequence(result.firstChi2, {2.});
  checkSequence(result.chi2, {2.});
}

BOOST_AUTO_TEST_CASE(ratio_cut_limits_are_strict)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const tools = allPlanes(Groups{Group{cand(0, 40), cand(0, 40), cand(0, 40)}});

  // L610: a ratio equal to the cut (4 / 16 = 0.25) is kept.
  cfg.pulseRatioCuts = {0.25f, 0.25f, 0.25f};
  auto const equalRatio =
    fixedFit(Peaks{peak(5.f, 1.f, 16.f), peak(15.f, 1.f, 4.f), peak(25.f, 1.f, 7.f)});
  auto const first = runROI(cfg, wire, tools, equalRatio);
  checkSequence(peakTimes(first.filteredHits), {5.f, 15.f, 25.f});

  // L609: an amplitude of exactly 8 is kept, 7.5 is not.
  cfg.pulseRatioCuts = {0.35f, 0.35f, 0.35f};
  auto const atEight =
    fixedFit(Peaks{peak(5.f, 1.f, 8.f), peak(15.f, 1.f, 100.f), peak(25.f, 1.f, 7.5f)});
  auto const second = runROI(cfg, wire, tools, atEight);
  checkSequence(peakTimes(second.filteredHits), {5.f, 15.f});
}

BOOST_AUTO_TEST_CASE(height_cut_on_largest_hit_removes_group_but_chi2_is_recorded)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const tools = allPlanes(Groups{Group{cand(0, 40), cand(0, 40)}});
  auto const fitter = fixedFit(Peaks{peak(10.f, 3.f, 2.5f), peak(25.f, 3.f, 2.f)}, 2.);

  auto const result = runROI(cfg, wire, tools, fitter);

  // L593-595 clears the list; L632 is inside the block that L577 already entered.
  BOOST_CHECK_EQUAL(result.allHits.size(), 2u);
  BOOST_CHECK(result.filteredHits.empty());
  checkSequence(result.chi2, {2.});
}

BOOST_AUTO_TEST_CASE(width_cut_on_largest_hit_removes_group)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseWidthCuts = {2.f, 2.f, 2.f};
  auto const tools = allPlanes(Groups{Group{cand(0, 40), cand(0, 40)}});
  auto const fitter = fixedFit(Peaks{peak(10.f, 1.f, 20.f), peak(25.f, 3.f, 10.f)}, 2.);

  auto const result = runROI(cfg, wire, tools, fitter);

  // L594: the largest hit is too narrow; the wider, smaller one goes with it.
  BOOST_CHECK_EQUAL(result.allHits.size(), 2u);
  BOOST_CHECK(result.filteredHits.empty());
  checkSequence(result.chi2, {2.});
}

BOOST_AUTO_TEST_CASE(smaller_hits_are_not_subject_to_height_and_width_cuts)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseWidthCuts = {1.f, 1.f, 1.f};
  cfg.pulseRatioCuts = {0.05f, 0.05f, 0.05f};
  auto const tools = allPlanes(Groups{Group{cand(0, 40), cand(0, 40)}});
  auto const fitter = fixedFit(Peaks{peak(10.f, 2.f, 20.f), peak(25.f, 0.25f, 2.f)});

  auto const result = runROI(cfg, wire, tools, fitter);

  // L593-594 look at the front hit only; the second passes the ratio cut (0.1 >= 0.05).
  checkSequence(peakTimes(result.filteredHits), {10.f, 25.f});
}

BOOST_AUTO_TEST_CASE(cuts_keep_a_hit_exactly_on_the_limits)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseHeightCuts = {3.f, 3.f, 3.f};
  cfg.pulseWidthCuts = {1.f, 1.f, 1.f};
  auto const tools = allPlanes(Groups{Group{cand(0, 20)}});
  auto const fitter = fixedFit(Peaks{peak(10.f, 1.f, 3.f)});

  auto const result = runROI(cfg, wire, tools, fitter);

  // L593-594 both use <.
  checkSequence(peakTimes(result.filteredHits), {10.f});
}

BOOST_AUTO_TEST_CASE(hit_filter_alg_cuts_follow_the_group_cuts)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const tools =
    allPlanes(Groups{Group{cand(0, 40), cand(0, 40), cand(0, 40), cand(0, 40)}});
  auto const fitter = fixedFit(Peaks{peak(5.f, 1.f, 9.f),
                                     peak(15.f, 0.5f, 100.f),
                                     peak(25.f, 1.f, 50.f),
                                     peak(35.f, 1.f, 9.5f)},
                               2.);
  auto const filter = makeFilter({100.f, 9.f, 100.f}, {100.f, 0.5f, 100.f});

  auto const result = runROI(cfg, wire, tools, fitter, &filter);

  // L626-630: IsGoodHit wants height > 9 and width > 0.5 on plane 1. The first hit fails
  // on height and the largest on width; the group cuts keep all four.
  BOOST_CHECK_EQUAL(result.allHits.size(), 4u);
  checkSequence(peakTimes(result.filteredHits), {25.f, 35.f});
  checkSequence(result.chi2, {2.});
}

BOOST_AUTO_TEST_CASE(hit_filter_alg_rejecting_all_still_records_chi2)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const tools = allPlanes(Groups{Group{cand(0, 20)}});
  auto const fitter = fixedFit(Peaks{peak(10.f, 1.f, 50.f)}, 2.);
  auto const filter = makeFilter({1000.f, 1000.f, 1000.f}, {0.f, 0.f, 0.f});

  auto const result = runROI(cfg, wire, tools, fitter, &filter);

  // L626-632.
  BOOST_CHECK_EQUAL(result.allHits.size(), 1u);
  BOOST_CHECK(result.filteredHits.empty());
  checkSequence(result.chi2, {2.});
}

BOOST_AUTO_TEST_CASE(split_group_without_a_fit_records_chi2_minus_1)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.maxMultiHit = 0;
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter = echoFit();

  auto const result = runROI(cfg, wire, tools, fitter);

  // L409, L632: chi2 was never fitted, so -1 is recorded; L383 was not reached.
  BOOST_CHECK_EQUAL(result.filteredHits.size(), 1u);
  checkSequence(result.firstChi2, {});
  checkSequence(result.chi2, {-1.});
}

//==============================================================================
// Exceptions

BOOST_AUTO_TEST_CASE(short_tool_vector_throws)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  Tools tools;
  tools.push_back(tableFinder({}));
  auto const fitter = echoFit();

  // L335: at(plane) with plane 1 and one finder.
  BOOST_CHECK_THROW(runROI(defaultConfig(), wire, tools, fitter), std::out_of_range);
}

BOOST_AUTO_TEST_CASE(short_long_pulse_settings_throw_only_when_splitting)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto const tools = allPlanes(Groups{Group{cand(2, 8)}});
  auto const fitter = echoFit();

  auto shortWidth = defaultConfig();
  shortWidth.longPulseWidthVec = {16};
  BOOST_CHECK_NO_THROW(runROI(shortWidth, wire, tools, fitter));
  shortWidth.maxMultiHit = 0;
  BOOST_CHECK_THROW(runROI(shortWidth, wire, tools, fitter), std::out_of_range); // L393

  auto shortMax = defaultConfig();
  shortMax.longMaxHitsVec = {25};
  BOOST_CHECK_NO_THROW(runROI(shortMax, wire, tools, fitter));
  shortMax.maxMultiHit = 0;
  BOOST_CHECK_THROW(runROI(shortMax, wire, tools, fitter), std::out_of_range); // L396
}

BOOST_AUTO_TEST_CASE(short_filter_cut_vectors_throw_only_when_read)
{
  auto const wire = makeWire(105u, {{0, ramp(40)}});
  auto const oneHit = allPlanes(Groups{Group{cand(0, 40, 10.f)}});
  auto const twoHits = allPlanes(Groups{Group{cand(0, 40, 10.f), cand(0, 40, 25.f)}});
  auto const fitter = echoFit();

  auto cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseHeightCuts = {3.f};
  BOOST_CHECK_THROW(runROI(cfg, wire, oneHit, fitter), std::out_of_range); // L593

  cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseWidthCuts = {0.5f};
  BOOST_CHECK_THROW(runROI(cfg, wire, oneHit, fitter), std::out_of_range); // L594

  cfg = defaultConfig();
  cfg.filterHits = true;
  cfg.pulseRatioCuts = {};
  BOOST_CHECK_NO_THROW(runROI(cfg, wire, oneHit, fitter));
  BOOST_CHECK_THROW(runROI(cfg, wire, twoHits, fitter), std::out_of_range); // L603
}

BOOST_AUTO_TEST_CASE(fitter_returning_too_few_peaks_throws)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  auto const tools = allPlanes(Groups{Group{cand(0, 20), cand(0, 20)}});
  auto const fitter = fixedFit(Peaks{peak(10.f, 1.f, 10.f)});

  // L470-471: numHits 0 < 2 - 1, so at(1) of a list of one.
  BOOST_CHECK_THROW(runROI(defaultConfig(), wire, tools, fitter), std::out_of_range);
}

//==============================================================================
// Several wires

namespace {

  // Four wires, not in channel order; the second has no region. The finder of each plane
  // knows only the regions of the wires on that plane.
  struct SeveralWires {
    std::vector<recob::Wire> wires;
    std::vector<recob::Wire const*> pointers;
    Tools tools;

    SeveralWires()
    {
      wires.push_back(makeWire(105u, {{10, ramp(20)}, {100, ramp(20)}}, geo::kV));
      wires.push_back(makeWire(210u, {}, geo::kW));
      wires.push_back(makeWire(3u, {{200, ramp(20)}, {300, ramp(20)}}, geo::kU));
      wires.push_back(makeWire(4u, {{400, ramp(20)}}, geo::kU));
      for (auto const& wire : wires)
        pointers.push_back(&wire);

      tools.push_back(tableFinder(
        {{200, Groups{Group{cand(0, 10, 5.f, 1.f, 30.f, 3.f)}}},
         {300, Groups{Group{cand(0, 10, 5.f, 1.f, 9.f, 4.f), cand(10, 20, 15.f, 1.f, 40.f)}}},
         {400, Groups{Group{cand(0, 10, 5.f, 1.f, 1.f, 5.f)}}}}));
      tools.push_back(tableFinder(
        {{10, Groups{Group{cand(0, 10, 5.f, 1.f, 20.f, 1.f), cand(10, 20, 15.f, 1.f, 5.f)}}},
         {100, Groups{Group{cand(0, 10, 5.f, 1.f, 2.f, 2.f)}}}}));
      tools.push_back(tableFinder({}));
    }
  };

}

BOOST_AUTO_TEST_CASE(empty_input_gives_empty_result)
{
  auto const tools = allPlanes(Groups{Group{cand(0, 10)}});
  auto const fitter = echoFit();

  // L290-293: no iteration.
  auto const result = hit::findHitsWithGaussians(
    defaultConfig(), {}, testReadout(), 0u, nullptr, tools, fitter);

  BOOST_CHECK(result.allHits.empty());
  BOOST_CHECK(result.allHitWires.empty());
  BOOST_CHECK(result.filteredHits.empty());
  BOOST_CHECK(result.filteredHitWires.empty());
  BOOST_CHECK(result.firstChi2.empty());
  BOOST_CHECK(result.chi2.empty());
  BOOST_CHECK_EQUAL(fitter.calls.load(), 0u);
}

BOOST_AUTO_TEST_CASE(hits_and_wire_indices_follow_wire_then_roi_order)
{
  SeveralWires const input;
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const fitter = echoFit();

  auto const result = hit::findHitsWithGaussians(
    cfg, input.pointers, testReadout(), 7u, nullptr, input.tools, fitter);

  // L290-322 with one thread: wires in input order, then regions in order. The base pushed
  // into concurrent vectors (L245-246), so with more threads its order could differ; the
  // extracted code gives this order always. L640-646: hit i belongs to wire i of the list.
  checkSequence(peakTimes(result.allHits), {15.f, 25.f, 105.f, 205.f, 305.f, 315.f, 405.f});
  checkSequence(result.allHitWires, {0, 0, 0, 2, 2, 2, 3});
  // L598-623: region 10 loses its small hit; regions 100 and 400 fail the height cut.
  checkSequence(peakTimes(result.filteredHits), {15.f, 205.f, 305.f, 315.f});
  checkSequence(result.filteredHitWires, {0, 2, 2, 2});
  checkSequence(result.firstChi2, {1., 2., 3., 4., 5.});
  checkSequence(result.chi2, {1., 2., 3., 4., 5.});

  // L301-308: channel of the wire, first ID from ChannelToWire, and its plane picks the
  // finder (no hit would appear with the wrong one).
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 7u);
  auto const& onPlane1 = result.allHits[0];
  BOOST_CHECK_EQUAL(onPlane1.Channel(), 105u);
  BOOST_CHECK_EQUAL(onPlane1.WireID().Cryostat, 0u);
  BOOST_CHECK_EQUAL(onPlane1.WireID().TPC, 1u);
  BOOST_CHECK_EQUAL(onPlane1.WireID().Plane, 1u);
  BOOST_CHECK_EQUAL(onPlane1.WireID().Wire, 5u);
  BOOST_CHECK_EQUAL(onPlane1.View(), geo::kV);
  BOOST_CHECK_EQUAL(onPlane1.SignalType(), geo::kInduction);
  auto const& onPlane0 = result.allHits[6];
  BOOST_CHECK_EQUAL(onPlane0.Channel(), 4u);
  BOOST_CHECK_EQUAL(onPlane0.WireID().Plane, 0u);
  BOOST_CHECK_EQUAL(onPlane0.WireID().Wire, 4u);
  BOOST_CHECK_EQUAL(onPlane0.View(), geo::kU);
}

BOOST_AUTO_TEST_CASE(without_filtering_only_all_hits_and_first_chi2_are_filled)
{
  SeveralWires const input;
  auto const fitter = echoFit();

  auto const result = hit::findHitsWithGaussians(
    defaultConfig(), input.pointers, testReadout(), 7u, nullptr, input.tools, fitter);

  // L235-237, L565, L577.
  checkSequence(result.allHitWires, {0, 0, 0, 2, 2, 2, 3});
  checkSequence(result.firstChi2, {1., 2., 3., 4., 5.});
  BOOST_CHECK(result.filteredHits.empty());
  BOOST_CHECK(result.filteredHitWires.empty());
  BOOST_CHECK(result.chi2.empty());
}

BOOST_AUTO_TEST_CASE(driver_passes_on_the_hit_filter_and_the_event_count)
{
  SeveralWires const input;
  auto cfg = defaultConfig();
  cfg.filterHits = true;
  auto const filter = makeFilter({35.f, 10.f, 100.f}, {0.5f, 0.5f, 100.f});
  auto const fitter = echoFit();

  auto const result = hit::findHitsWithGaussians(
    cfg, input.pointers, testReadout(), 7u, &filter, input.tools, fitter);

  // L219, L335-336: the finders of the planes with regions get the event count.
  for (std::size_t plane = 0; plane < 2; ++plane) {
    auto const& finder = static_cast<StubFinder const&>(*input.tools[plane]);
    BOOST_CHECK_EQUAL(finder.lastEventCount.load(), 7u);
  }

  // L626-630: the group cuts keep the hits at 15, 205, 305 and 315. IsGoodHit then wants a
  // height above 35 on plane 0 (30 at 205 and 9 at 305 fail, 40 at 315 passes) and above 10
  // on plane 1 (20 at 15 passes). The all-hits list and the chi2 values are not affected.
  checkSequence(peakTimes(result.filteredHits), {15.f, 315.f});
  checkSequence(result.filteredHitWires, {0, 2});
  checkSequence(result.allHitWires, {0, 0, 0, 2, 2, 2, 3});
  checkSequence(result.chi2, {1., 2., 3., 4., 5.});
}

BOOST_AUTO_TEST_CASE(order_holds_for_many_wires)
{
  std::vector<recob::Wire> wires;
  for (raw::ChannelID_t channel = 0; channel < 64; ++channel)
    wires.push_back(makeWire(channel, {{0, ramp(20)}, {50, ramp(20)}}));
  std::vector<recob::Wire const*> pointers;
  for (auto const& wire : wires)
    pointers.push_back(&wire);
  auto const tools = allPlanes(Groups{Group{cand(0, 10)}});
  auto const fitter = echoFit();

  auto const result = hit::findHitsWithGaussians(
    defaultConfig(), pointers, testReadout(), 0u, nullptr, tools, fitter);

  // The one-thread order of L290-322.
  BOOST_REQUIRE_EQUAL(result.allHits.size(), 128u);
  BOOST_REQUIRE_EQUAL(result.allHitWires.size(), 128u);
  for (std::size_t i = 0; i < 128; ++i) {
    BOOST_CHECK_EQUAL(result.allHitWires[i], i / 2);
    BOOST_CHECK_EQUAL(result.allHits[i].Channel(), i / 2);
    // Computed first: the Boost macros do not put parentheses around their arguments.
    float const expectedTime = i % 2 == 0 ? 5.f : 55.f;
    BOOST_CHECK_EQUAL(result.allHits[i].PeakTime(), expectedTime);
  }
}

BOOST_AUTO_TEST_CASE(exception_inside_the_parallel_loops_reaches_the_caller)
{
  auto const wire = makeWire(105u, {{0, ramp(20)}});
  std::vector<recob::Wire const*> const pointers{&wire};
  Tools tools;
  tools.push_back(tableFinder({}));
  auto const fitter = echoFit();

  // L335 inside the two loops of L290 and L320.
  BOOST_CHECK_THROW(hit::findHitsWithGaussians(
                      defaultConfig(), pointers, testReadout(), 0u, nullptr, tools, fitter),
                    std::out_of_range);
}
