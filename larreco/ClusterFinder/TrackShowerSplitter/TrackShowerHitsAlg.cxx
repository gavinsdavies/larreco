/**
 *  @file   TrackShowerHitsAlg.cxx
 *
 *  @author D.Stefan and R.Sulej (algorithm); extracted from TrackShowerHits_module.cc
 *
 *  @brief  Framework-free part of TrackShowerHits, moved from the module unchanged.
 */

#include "larreco/ClusterFinder/TrackShowerSplitter/TrackShowerHitsAlg.h"

#include "larcorealg/Geometry/GeometryCore.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataalg/DetectorInfo/DetectorPropertiesData.h"

// PHLEX-TRANSITIONAL: logging; keeps message order relative to Segmentation2D's messages
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <utility>

namespace tss {

  cryo_tpc_view_hitmap sortHits(std::vector<recob::Hit> const& hits,
                                detinfo::DetectorPropertiesData const& detProp)
  {
    cryo_tpc_view_hitmap hitMap;

    unsigned int cryo, tpc, view;
    for (std::size_t i = 0; i < hits.size(); ++i) {
      auto const& h = hits[i];
      cryo = h.WireID().Cryostat;
      tpc = h.WireID().TPC;
      view = h.WireID().Plane;

      // PHLEX-TRANSITIONAL: Hit2D calls pma::WireDriftToCm, which looks up geo::WireReadout via art::ServiceHandle
      hitMap[cryo][tpc][view].emplace_back(detProp, h, i);
    }
    return hitMap;
  }
  // ------------------------------------------------------

  std::vector<tss::Cluster2D> splitView(TrackShowerHitsConfig const& cfg,
                                        std::vector<tss::Hit2D> const& viewHits,
                                        tss::SimpleClustering const& simpleClustering,
                                        tss::Segmentation2D const& segmentation2D)
  {
    auto cls = simpleClustering.run(viewHits);

    if (cfg.fHugeShowers) {
      // PHLEX-TRANSITIONAL: logging
      mf::LogVerbatim("TrackShowerHits") << "Find huge EM showers (cores).";

      int c = 0, clsSize = cls.size();
      while (c < clsSize) {
        if (cls[c].hits().size() < 2) {
          c++;
          continue;
        }

        std::vector<const tss::Hit2D*> trks, ems;
        segmentation2D.splitHitsNaive(cls[c], trks, ems);
        cls.erase(cls.begin() + c);
        clsSize--;

        cls.emplace_back(Cluster2D(trks));
        cls.emplace_back(Cluster2D(ems));
        cls.back().tagEM(true);
      }
    }

    if (cfg.fShowersBySeg2D) {
      // PHLEX-TRANSITIONAL: logging
      mf::LogVerbatim("TrackShowerHits") << "Find EM showers by density of vtxs.";

      int c = 0, clsSize = cls.size();
      while (c < clsSize) {
        if (cls[c].isEM() || (cls[c].hits().size() < 2)) {
          c++;
          continue;
        }

        auto segs = segmentation2D.run(cls[c]);

        for (const auto& s : segs)
          cls.emplace_back(Cluster2D(s));

        cls.erase(cls.begin() + c);
        clsSize--;
      }
    }

    return cls;
  }
  // ------------------------------------------------------

  TrackShowerHitsResult findEMClusters(TrackShowerHitsConfig const& cfg,
                                       std::vector<recob::Hit> const& hits,
                                       geo::GeometryCore const& geom,
                                       detinfo::DetectorPropertiesData const& detProp,
                                       tss::SimpleClustering const& simpleClustering,
                                       tss::Segmentation2D const& segmentation2D)
  {
    TrackShowerHitsResult result;

    cryo_tpc_view_hitmap hitMap = sortHits(hits, detProp);

    unsigned int cidx = 0;
    const unsigned int emTag = 0x10000;

    for (auto const& tpcid : geom.Iterate<geo::TPCID>()) {
      for (const auto& v : hitMap[tpcid.Cryostat][tpcid.TPC]) {
        auto cls = splitView(cfg, v.second, simpleClustering, segmentation2D);

        for (auto& c : cls) {
          if (!c.hits().size()) continue; // skip 0-size clusters

          if (!c.isEM()) continue; // create clusters only for em parts now

          result.clusters.emplace_back(
            recob::Cluster(0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           0.0F,
                           c.hits().size(),
                           0.0F,
                           0.0F,
                           cidx + emTag,
                           (geo::View_t)c.hits().front()->View(),
                           c.hits().front()->Hit2DPtr()->WireID().planeID()));

          std::vector<std::size_t> hits2d;
          hits2d.reserve(c.hits().size());

          for (auto h2d : c.hits())
            hits2d.push_back(h2d->Key());

          result.hitIndices.push_back(std::move(hits2d));

          ++cidx;
        }
      }
    }

    return result;
  }
  // ------------------------------------------------------

}
