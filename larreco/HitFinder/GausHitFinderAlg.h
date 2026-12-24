////////////////////////////////////////////////////////////////////////
//
// GausHitFinderAlg
//
// The hit finding of the GausHitFinder module (jaasaadi@syr.edu), as plain
// functions: configuration, wires, geometry and helpers go in as arguments,
// hits come out as return values.
//
// The algorithm walks along the wire and looks for pulses above threshold
// The algorithm then attempts to fit n-gaussians to these pulses where n
// is set by the number of peaks found in the pulse
// If the Chi2/NDF returned is "bad" it splits the pulse in equally spaced
// hits instead of using the fit
//
////////////////////////////////////////////////////////////////////////

#ifndef GAUSHITFINDERALG_H
#define GAUSHITFINDERALG_H

// C/C++ standard library
#include <cstddef>
#include <memory>
#include <vector>

// LArSoft includes
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Wire.h"

// PHLEX-TRANSITIONAL: interface of an art tool (the header itself is framework-free)
#include "larreco/HitFinder/HitFinderTools/ICandidateHitFinder.h"
// PHLEX-TRANSITIONAL: interface of an art tool (the header itself is framework-free)
#include "larreco/HitFinder/HitFinderTools/IPeakFitter.h"

namespace geo {
  class WireReadoutGeom;
}

namespace hit {

  class HitFilterAlg;

  /// Configuration of the hit finding. The defaults are in the module's FHiCL lookup.
  struct GausHitFinderConfig {
    bool filterHits; ///<Also return the hits that pass the pulse train cuts and HitFilterAlg

    std::vector<int> longMaxHitsVec;    ///<Maximum number hits on a really long pulse train
    std::vector<int> longPulseWidthVec; ///<Sets width of hits used to describe long pulses

    std::size_t maxMultiHit; ///<maximum hits for multi fit
    int areaMethod;          ///<Type of area calculation
    std::vector<double>
      areaNormsVec; ///<factors for converting area to same units as peak height, one per plane
    double chi2NDF; ///<maximum Chisquared / NDF allowed for a hit to be saved

    std::vector<float> pulseHeightCuts;
    std::vector<float> pulseWidthCuts;
    std::vector<float> pulseRatioCuts;
  };

  /// What one region of interest gives.
  struct GausHitROIResult {
    std::vector<recob::Hit> allHits;
    std::vector<recob::Hit> filteredHits; ///<Empty unless GausHitFinderConfig::filterHits

    std::vector<double> firstChi2; ///<Chi2/NDF of every fitted group of candidates
    std::vector<double> chi2; ///<Chi2/NDF of every group that had hits before the filter cuts
  };

  /// What a collection of wires gives, in the order of the wires and of the regions on each wire.
  struct GausHitFinderResult {
    std::vector<recob::Hit> allHits;
    std::vector<std::size_t> allHitWires; ///<For each of allHits, index of its wire in the input

    std::vector<recob::Hit> filteredHits; ///<Empty unless GausHitFinderConfig::filterHits
    std::vector<std::size_t>
      filteredHitWires; ///<For each of filteredHits, index of its wire in the input

    std::vector<double> firstChi2; ///<See GausHitROIResult
    std::vector<double> chi2;      ///<See GausHitROIResult
  };

  /**
   * @brief Finds the hits in one region of interest.
   * @param cfg configuration
   * @param wire the wire the region belongs to
   * @param wid ID of the wire; its plane selects the per-plane settings and the candidate finder
   * @param range the region of interest, one of `wire.SignalROI()`
   * @param wireReadoutGeom gives the signal type of the channel
   * @param eventCount passed to the candidate finders, which use it to name histograms
   * @param hitFilterAlg cuts on single hits for the filtered hits; may be null (no such cuts)
   * @param hitFinderToolVec candidate finders, indexed by plane
   * @param peakFitterTool peak fitter
   *
   * It can run concurrently if the candidate finders and the peak fitter can: PeakFitterGaussian,
   * for example, can not.
   */
  GausHitROIResult findHitsInROI(
    GausHitFinderConfig const& cfg,
    recob::Wire const& wire,
    geo::WireID const& wid,
    recob::Wire::RegionsOfInterest_t::datarange_t const& range,
    geo::WireReadoutGeom const& wireReadoutGeom,
    unsigned int eventCount,
    HitFilterAlg const* hitFilterAlg,
    std::vector<std::unique_ptr<reco_tool::ICandidateHitFinder>> const& hitFinderToolVec,
    reco_tool::IPeakFitter const& peakFitterTool);

  /**
   * @brief Finds the hits in a collection of wires.
   * @param wires the wires; none of the pointers may be null
   *
   * The other parameters are those of `findHitsInROI()`.
   *
   * Wires, and the regions of interest on each wire, are processed in parallel with TBB. The
   * results are put together afterwards, so their order does not depend on the scheduling.
   */
  GausHitFinderResult findHitsWithGaussians(
    GausHitFinderConfig const& cfg,
    std::vector<recob::Wire const*> const& wires,
    geo::WireReadoutGeom const& wireReadoutGeom,
    unsigned int eventCount,
    HitFilterAlg const* hitFilterAlg,
    std::vector<std::unique_ptr<reco_tool::ICandidateHitFinder>> const& hitFinderToolVec,
    reco_tool::IPeakFitter const& peakFitterTool);

} // end of hit namespace

#endif
