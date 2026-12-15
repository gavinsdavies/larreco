// Christopher Backhouse - bckhouse@fnal.gov
//
// Framework-free algorithm extracted from SpacePointSolver_module.cc (art-to-Phlex pass 1).
// The art module reads the configuration, retrieves the hits, gathers the bad-channel list,
// the geometry and the detector properties, runs the TripletFinder, calls these functions
// and publishes the results.

#ifndef RECO3D_SPACEPOINTSOLVERALG_H
#define RECO3D_SPACEPOINTSOLVERALG_H

#include "larcorealg/Geometry/fwd.h"
#include "larcoreobj/SimpleTypesAndConstants/RawTypes.h" // raw::ChannelID_t
#include "lardataobj/RecoBase/PointCharge.h"
#include "lardataobj/RecoBase/SpacePoint.h"

#include "larreco/SpacePointSolver/HitTriplet.h"
#include "larreco/SpacePointSolver/Solver.h"

#include <map>
#include <set>
#include <vector>

namespace recob {
  class Hit;
}

namespace reco3d {

  // -------------------------------------------------------------------------
  // Bad-channel classification

  /// Configuration read by ClassifyBadChannels (FHiCL names in the module).
  struct BadChannelCfg {
    bool allowBadInductionHit;  ///< AllowBadInductionHit
    bool allowBadCollectionHit; ///< AllowBadCollectionHit
  };

  /// Bad channels split by the view the TripletFinder uses them in.
  struct BadChannelsByView {
    std::vector<raw::ChannelID_t> x, u, v;
  };

  /// Sort the bad channels into collection (X), U and V lists.
  /// The module calls this only when at least one of the two flags is set.
  BadChannelsByView ClassifyBadChannels(const BadChannelCfg& cfg,
                                        const std::set<raw::ChannelID_t>& badChannels,
                                        const geo::WireReadoutGeom& wireReadoutGeom);

  // -------------------------------------------------------------------------
  // Charge solving

  /// Configuration read by SolveSpacePoints (FHiCL names in the module).
  struct SpacePointSolverCfg {
    bool fit;               ///< Fit
    double alpha;           ///< Alpha
    int maxIterationsNoReg; ///< MaxIterationsNoReg
    int maxIterationsReg;   ///< MaxIterationsReg
  };

  /// One space-point collection and its parallel charge collection.
  struct ChargedSpacePoints {
    std::vector<recob::SpacePoint> spacePoints;
    std::vector<recob::PointCharge> charges;
  };

  /// Space points plus, for each point, the hits to associate with it, in the
  /// order the associations are written (collection, induction 1, induction 2).
  struct ChargedSpacePointsWithHits {
    ChargedSpacePoints points;
    std::vector<std::vector<const recob::Hit*>> hits; ///< parallel to points.spacePoints
  };

  /// All outputs of one event.
  struct SpacePointSolverResult {
    ChargedSpacePoints pre;         ///< before any fit ("pre" instance)
    ChargedSpacePoints noreg;       ///< after the fit without regularization; empty if !fit
    ChargedSpacePointsWithHits fit; ///< after the regularized fit; empty if !fit
  };

  /// Build the charge system from the triplets, fill the "pre" points and, if
  /// cfg.fit, minimise without and then with regularization. The hit pointers
  /// in the triplets must stay valid for the duration of the call; the result
  /// holds copies of them in fit.hits.
  SpacePointSolverResult SolveSpacePoints(const SpacePointSolverCfg& cfg,
                                          const std::vector<HitTriplet>& triplets);

  // -------------------------------------------------------------------------
  // Stages of SolveSpacePoints, exposed for testing. They work on the raw-pointer
  // system of Solver.h; the caller owns (and must delete) what BuildSystem creates.

  typedef std::map<const WireHit*, const recob::Hit*> HitMap_t;

  void AddNeighbours(const std::vector<SpaceCharge*>& spaceCharges);

  void BuildSystem(const std::vector<HitTriplet>& triplets,
                   std::vector<CollectionWireHit*>& cwires,
                   std::vector<InductionWireHit*>& iwires,
                   std::vector<SpaceCharge*>& orphanSCs,
                   bool incNei,
                   HitMap_t& hitmap);

  void Minimize(const std::vector<CollectionWireHit*>& cwires,
                const std::vector<SpaceCharge*>& orphanSCs,
                double alpha,
                int maxiterations);

  ChargedSpacePoints FillSystemToSpacePoints(const std::vector<CollectionWireHit*>& cwires,
                                             const std::vector<SpaceCharge*>& orphanSCs);

  ChargedSpacePointsWithHits FillSystemToSpacePointsAndHits(
    const std::vector<CollectionWireHit*>& cwires,
    const std::vector<SpaceCharge*>& orphanSCs,
    const HitMap_t& hitmap);

} // end namespace reco3d

#endif
