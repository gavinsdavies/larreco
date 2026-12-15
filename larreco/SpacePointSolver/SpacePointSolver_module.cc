// Christopher Backhouse - bckhouse@fnal.gov

// Test file at Caltech: /nfs/raid11/dunesam/prodgenie_nu_dune10kt_1x2x6_mcc7.0/prodgenie_nu_dune10kt_1x2x6_63_20160811T171439_merged.root

// C/C++ standard libraries
#include <iostream>
#include <map>
#include <string>

// framework libraries
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art/Utilities/make_tool.h"
#include "canvas/Persistency/Common/Assns.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "fhiclcpp/ParameterSet.h"

// LArSoft libraries
#include "larcore/Geometry/WireReadout.h"
#include "larcoreobj/SimpleTypesAndConstants/RawTypes.h" // raw::ChannelID_t
#include "lardata/ArtDataHelper/ChargedSpacePointCreator.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"
#include "lardataobj/RecoBase/SpacePoint.h"

#include "larevt/CalibrationDBI/Interface/ChannelStatusProvider.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusService.h"

#include "larreco/SpacePointSolver/HitReaders/IHitReader.h"

#include "larreco/SpacePointSolver/Solver.h"
#include "larreco/SpacePointSolver/SpacePointSolverAlg.h"
#include "larreco/SpacePointSolver/TripletFinder.h"

namespace reco3d {

  /// The position in the drift direction that an induction wire's time implies
  /// depends on which TPC we assume the hit originated in.
  struct InductionWireWithXPos {
    InductionWireWithXPos(InductionWireHit* w, double x) : iwire(w), xpos(x) {}

    bool operator<(const InductionWireWithXPos& w) const { return xpos < w.xpos; }

    InductionWireHit* iwire;
    double xpos;
  };

  class SpacePointSolver : public art::EDProducer {
  public:
    explicit SpacePointSolver(const fhicl::ParameterSet& pset);

  private:
    void produce(art::Event& evt) override;

    std::string fHitLabel;

    bool fFit;
    bool fAllowBadInductionHit, fAllowBadCollectionHit;

    double fAlpha;

    double fDistThresh;
    double fDistThreshDrift;

    int fMaxIterationsNoReg;
    int fMaxIterationsReg;

    double fXHitOffset;

    std::unique_ptr<reco3d::IHitReader> fHitReader; ///<  Expt specific tool for reading hits

    unsigned int fMinNHits;
    unsigned int fMaxNTriplets;

    // Plain configuration for the extracted algorithm, built once from the members above
    // (declared after them so that the FHiCL lookups keep their original order).
    const BadChannelCfg fBadChanCfg;
    const SpacePointSolverCfg fSolverCfg;
  };

  DEFINE_ART_MODULE(SpacePointSolver)

  // ---------------------------------------------------------------------------
  SpacePointSolver::SpacePointSolver(const fhicl::ParameterSet& pset)
    : EDProducer{pset}
    , fHitLabel(pset.get<std::string>("HitLabel"))
    , fFit(pset.get<bool>("Fit"))
    , fAllowBadInductionHit(pset.get<bool>("AllowBadInductionHit"))
    , fAllowBadCollectionHit(pset.get<bool>("AllowBadCollectionHit"))
    , fAlpha(pset.get<double>("Alpha"))
    , fDistThresh(pset.get<double>("WireIntersectThreshold"))
    , fDistThreshDrift(pset.get<double>("WireIntersectThresholdDriftDir"))
    , fMaxIterationsNoReg(pset.get<int>("MaxIterationsNoReg"))
    , fMaxIterationsReg(pset.get<int>("MaxIterationsReg"))
    , fXHitOffset(pset.get<double>("XHitOffset"))
    , fMinNHits(pset.get<unsigned int>("MinNHits"))
    , fMaxNTriplets(pset.get<unsigned int>("MaxNTriplets"))
    , fBadChanCfg{fAllowBadInductionHit, fAllowBadCollectionHit}
    , fSolverCfg{fFit, fAlpha, fMaxIterationsNoReg, fMaxIterationsReg}
  {
    recob::ChargedSpacePointCollectionCreator::produces(producesCollector(), "pre");
    if (fFit) {
      recob::ChargedSpacePointCollectionCreator::produces(producesCollector());
      produces<art::Assns<recob::SpacePoint, recob::Hit>>();
      recob::ChargedSpacePointCollectionCreator::produces(producesCollector(), "noreg");
    }

    fHitReader = art::make_tool<reco3d::IHitReader>(pset.get<fhicl::ParameterSet>("HitReaderTool"));
  }

  // ---------------------------------------------------------------------------
  void SpacePointSolver::produce(art::Event& evt)
  {
    auto const hits = evt.getValidHandle<std::vector<recob::Hit>>(fHitLabel);
    std::vector<art::Ptr<recob::Hit>> hitlist;
    art::fill_ptr_vector(hitlist, hits);

    auto spcol_pre = recob::ChargedSpacePointCollectionCreator::forPtrs(evt, "pre");
    auto spcol_noreg = recob::ChargedSpacePointCollectionCreator::forPtrs(evt, "noreg");
    auto spcol = recob::ChargedSpacePointCollectionCreator::forPtrs(evt);
    auto assns = std::make_unique<art::Assns<recob::SpacePoint, recob::Hit>>();

    auto putemptycols = [&]() {
      spcol_pre.put();
      if (fFit) {
        spcol.put();
        evt.put(std::move(assns));
        spcol_noreg.put();
      }
    };

    // Skip very small events
    if (hits->size() < fMinNHits) {
      putemptycols();
      return;
    }

    std::vector<art::Ptr<recob::Hit>> xhits, uhits, vhits;
    // PHLEX-TRANSITIONAL: art tool with an art::Ptr interface (IHitReader), stays at the boundary
    bool is2view = fHitReader->readHits(hitlist, xhits, uhits, vhits);

    BadChannelsByView badchans;
    auto const& wireReadoutGeom = art::ServiceHandle<geo::WireReadout const>()->Get();
    if (fAllowBadInductionHit || fAllowBadCollectionHit) {
      badchans = ClassifyBadChannels(
        fBadChanCfg,
        art::ServiceHandle<lariov::ChannelStatusService const>()->GetProvider().BadChannels(),
        wireReadoutGeom);
    }
    std::vector<raw::ChannelID_t> const& xbadchans = badchans.x;
    std::vector<raw::ChannelID_t> const& ubadchans = badchans.u;
    std::vector<raw::ChannelID_t> const& vbadchans = badchans.v;
    std::cout << xbadchans.size() << " X, " << ubadchans.size() << " U, " << vbadchans.size()
              << " V bad channels" << std::endl;

    auto const detProp =
      art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(evt);

    SpacePointSolverResult result;
    if (is2view) {
      std::cout << "Finding 2-view coincidences..." << std::endl;
      // PHLEX-TRANSITIONAL: TripletFinder takes art::Ptr hits and looks up geo::WireReadout itself
      TripletFinder tf(detProp,
                       xhits,
                       uhits,
                       {},
                       xbadchans,
                       ubadchans,
                       {},
                       fDistThresh,
                       fDistThreshDrift,
                       fXHitOffset,
                       fMaxNTriplets);
      auto triplets = tf.TripletsTwoView();
      if (fMaxNTriplets > 0 && triplets.size() > fMaxNTriplets) {
        std::cout << "Huge Triplet Size, bailing out" << std::endl;
        putemptycols();
        return;
      }
      result = SolveSpacePoints(fSolverCfg, triplets);
    }
    else {
      std::cout << "Finding XUV coincidences..." << std::endl;
      // PHLEX-TRANSITIONAL: TripletFinder takes art::Ptr hits and looks up geo::WireReadout itself
      TripletFinder tf(detProp,
                       xhits,
                       uhits,
                       vhits,
                       xbadchans,
                       ubadchans,
                       vbadchans,
                       fDistThresh,
                       fDistThreshDrift,
                       fXHitOffset,
                       fMaxNTriplets);
      auto triplets = tf.Triplets();
      if (fMaxNTriplets > 0 && triplets.size() > fMaxNTriplets) {
        std::cout << "Huge Triplet Size, bailing out" << std::endl;
        putemptycols();
        return;
      }
      result = SolveSpacePoints(fSolverCfg, triplets);
    }

    spcol_pre.addAll(std::move(result.pre.spacePoints), std::move(result.pre.charges));
    spcol_pre.put();

    if (fFit) {
      spcol_noreg.addAll(std::move(result.noreg.spacePoints), std::move(result.noreg.charges));
      spcol_noreg.put();

      std::map<const recob::Hit*, art::Ptr<recob::Hit>> ptrmap;
      for (art::Ptr<recob::Hit> hit : hitlist)
        ptrmap[hit.get()] = hit;

      spcol.addAll(std::move(result.fit.points.spacePoints),
                   std::move(result.fit.points.charges));
      for (std::size_t iPoint = 0; iPoint < result.fit.hits.size(); ++iPoint) {
        const auto spsPtr = spcol.spacePointPtr(iPoint);
        for (const recob::Hit* hit : result.fit.hits[iPoint])
          assns->addSingle(spsPtr, ptrmap[hit]);
      }
      spcol.put();
      evt.put(std::move(assns));
    } // end if fFit
  }

} // end namespace reco3d
