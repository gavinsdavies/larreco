/**
 *  @file   TrackShowerHitsAlg.h
 *
 *  @author D.Stefan and R.Sulej (algorithm); extracted from TrackShowerHits_module.cc
 *
 *  @brief  Framework-free part of TrackShowerHits: group 2D hits per cryostat, TPC
 *          and plane, split them into track-like and EM-like clusters, and return
 *          the EM-like clusters with the indices of their hits.
 */

#ifndef TrackShowerHitsAlg_h
#define TrackShowerHitsAlg_h

#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/Segmentation2D.h"
#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/SimpleClustering.h"
#include "larreco/ClusterFinder/TrackShowerSplitter/Segmentation2D/TssHit2D.h"

#include "lardataobj/RecoBase/Cluster.h"
#include "lardataobj/RecoBase/Hit.h"

#include <cstddef>
#include <map>
#include <vector>

namespace detinfo {
  class DetectorPropertiesData;
}
namespace geo {
  class GeometryCore;
}

namespace tss {

  typedef std::map<unsigned int, std::vector<tss::Hit2D>> view_hitmap;
  typedef std::map<unsigned int, view_hitmap> tpc_view_hitmap;
  typedef std::map<unsigned int, tpc_view_hitmap> cryo_tpc_view_hitmap;

  /// Configuration read by the module from FHiCL (no defaults here: FHiCL is the only source).
  struct TrackShowerHitsConfig {
    bool fHugeShowers;    ///< FindHugeShowers
    bool fShowersBySeg2D; ///< FindMoreShowers
  };

  /// Output: EM clusters, and for each cluster the indices of its hits in the
  /// input hit collection, in association order.
  struct TrackShowerHitsResult {
    std::vector<recob::Cluster> clusters;
    std::vector<std::vector<std::size_t>> hitIndices; ///< parallel to clusters
  };

  /// Group hits by cryostat, TPC and plane (input order kept inside each plane).
  /// The returned Hit2D objects point into hits, which must outlive the map.
  cryo_tpc_view_hitmap sortHits(std::vector<recob::Hit> const& hits,
                                detinfo::DetectorPropertiesData const& detProp);

  /// Per-plane step: simple clustering, then the optional huge-shower split and
  /// the optional split by Segmentation2D. Clusters point into viewHits.
  std::vector<tss::Cluster2D> splitView(TrackShowerHitsConfig const& cfg,
                                        std::vector<tss::Hit2D> const& viewHits,
                                        tss::SimpleClustering const& simpleClustering,
                                        tss::Segmentation2D const& segmentation2D);

  /// Whole event: planes visited in geometry TPC order, then plane number order.
  TrackShowerHitsResult findEMClusters(TrackShowerHitsConfig const& cfg,
                                       std::vector<recob::Hit> const& hits,
                                       geo::GeometryCore const& geom,
                                       detinfo::DetectorPropertiesData const& detProp,
                                       tss::SimpleClustering const& simpleClustering,
                                       tss::Segmentation2D const& segmentation2D);

}

#endif
