////////////////////////////////////////////////////////////////////////
// Class:       TrackShowerHits
// Module Type: producer
// File:        TrackShowerHits_module.cc
// Authors: dorota.stefan@cern.ch robert.sulej@cern.ch
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "larcore/Geometry/Geometry.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"
#include "lardata/Utilities/AssociationUtil.h"
#include "lardataobj/RecoBase/Cluster.h"
#include "lardataobj/RecoBase/Hit.h"

#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/Segmentation2D.h"
#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/SimpleClustering.h"
#include "larreco/ClusterFinder/TrackShowerSplitter/TrackShowerHitsAlg.h"

#include <cstddef>
#include <memory>
#include <utility>

namespace tss {

  class TrackShowerHits : public art::EDProducer {
  public:
    explicit TrackShowerHits(fhicl::ParameterSet const& p);

    TrackShowerHits(TrackShowerHits const&) = delete;
    TrackShowerHits(TrackShowerHits&&) = delete;
    TrackShowerHits& operator=(TrackShowerHits const&) = delete;
    TrackShowerHits& operator=(TrackShowerHits&&) = delete;

  private:
    void produce(art::Event& e) override;

    art::ServiceHandle<geo::Geometry const> fGeom;

    tss::SimpleClustering fSimpleClustering;
    tss::Segmentation2D fSegmentation2D;

    std::string fHitModuleLabel;

    const TrackShowerHitsConfig fCfg;
  };
  // ------------------------------------------------------

  // FHiCL lookup order kept: Segmentation2DAlg, HitModuleLabel, FindHugeShowers, FindMoreShowers
  TrackShowerHits::TrackShowerHits(fhicl::ParameterSet const& p)
    : EDProducer{p}
    , fSegmentation2D(p.get<fhicl::ParameterSet>("Segmentation2DAlg"))
    , fHitModuleLabel(p.get<std::string>("HitModuleLabel"))
    , fCfg{p.get<bool>("FindHugeShowers"), p.get<bool>("FindMoreShowers")}
  {
    produces<std::vector<recob::Cluster>>();
    produces<art::Assns<recob::Cluster, recob::Hit>>();
  }
  // ------------------------------------------------------

  void TrackShowerHits::produce(art::Event& evt)
  {
    std::unique_ptr<std::vector<recob::Cluster>> clusters(new std::vector<recob::Cluster>);
    std::unique_ptr<art::Assns<recob::Cluster, recob::Hit>> clu2hit(
      new art::Assns<recob::Cluster, recob::Hit>);

    // fetched before the hit lookup, as in the original sortHits()
    auto const detProp =
      art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(evt);

    auto const hitListHandle = evt.getHandle<std::vector<recob::Hit>>(fHitModuleLabel);
    if (hitListHandle) {
      auto result = findEMClusters(
        fCfg, *hitListHandle, *fGeom->provider(), detProp, fSimpleClustering, fSegmentation2D);

      *clusters = std::move(result.clusters);

      // same pairs, same order as the original per-cluster util::CreateAssn calls
      for (std::size_t i = 0; i < clusters->size(); ++i) {
        std::vector<art::Ptr<recob::Hit>> hits2d;
        hits2d.reserve(result.hitIndices[i].size());

        for (auto const key : result.hitIndices[i])
          hits2d.emplace_back(hitListHandle, key);

        if (hits2d.size()) util::CreateAssn(evt, *clusters, hits2d, *clu2hit, i);
      }
    }
    else
      mf::LogWarning("TrackShowerHits") << "Hits not found in the event.";

    evt.put(std::move(clusters));
    evt.put(std::move(clu2hit));
  }
  // ------------------------------------------------------

  DEFINE_ART_MODULE(TrackShowerHits)

}
