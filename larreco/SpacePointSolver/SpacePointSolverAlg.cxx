// Christopher Backhouse - bckhouse@fnal.gov
//
// Code moved from SpacePointSolver_module.cc (art-to-Phlex pass 1). The bodies are
// unchanged apart from the output containers: points are appended to plain vectors
// instead of a recob::ChargedSpacePointCollectionCreator, and the hits to associate
// are returned instead of being added to an art::Assns.

#include "larreco/SpacePointSolver/SpacePointSolverAlg.h"

#include "cetlib/pow.h"

#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataobj/RecoBase/Hit.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <vector>

namespace reco3d {

  // ---------------------------------------------------------------------------
  BadChannelsByView ClassifyBadChannels(const BadChannelCfg& cfg,
                                        const std::set<raw::ChannelID_t>& badChannels,
                                        const geo::WireReadoutGeom& wireReadoutGeom)
  {
    BadChannelsByView ret;
    for (raw::ChannelID_t cid : badChannels) {
      if (wireReadoutGeom.SignalType(cid) == geo::kCollection) {
        if (cfg.allowBadCollectionHit && wireReadoutGeom.View(cid) == geo::kZ) {
          ret.x.push_back(cid);
        }
      }
      else {
        if (cfg.allowBadInductionHit) {
          if (wireReadoutGeom.View(cid) == geo::kU) ret.u.push_back(cid);
          if (wireReadoutGeom.View(cid) == geo::kV) ret.v.push_back(cid);
        }
      }
    }
    return ret;
  }

  // ---------------------------------------------------------------------------
  void AddNeighbours(const std::vector<SpaceCharge*>& spaceCharges)
  {
    static const double kCritDist = 5;

    // Could use a QuadTree or VPTree etc, but seems like overkill
    class IntCoord {
    public:
      IntCoord(const SpaceCharge& sc)
        : fX(sc.fX / kCritDist), fY(sc.fY / kCritDist), fZ(sc.fZ / kCritDist)
      {}

      bool operator<(const IntCoord& i) const
      {
        return std::make_tuple(fX, fY, fZ) < std::make_tuple(i.fX, i.fY, i.fZ);
      }

      std::vector<IntCoord> Neighbours() const
      {
        std::vector<IntCoord> ret;
        for (int dx = -1; dx <= +1; ++dx) {
          for (int dy = -1; dy <= +1; ++dy) {
            for (int dz = -1; dz <= +1; ++dz) {
              ret.push_back(IntCoord(fX + dx, fY + dy, fZ + dz));
            }
          }
        }
        return ret;
      }

    protected:
      IntCoord(int x, int y, int z) : fX(x), fY(y), fZ(z) {}

      int fX, fY, fZ;
    };

    std::map<IntCoord, std::vector<SpaceCharge*>> scMap;
    for (SpaceCharge* sc : spaceCharges) {
      scMap[IntCoord(*sc)].push_back(sc);
    }

    std::cout << "Neighbour search..." << std::endl;

    // Now that we know all the space charges, can go through and assign neighbours

    int Ntests = 0;
    int Nnei = 0;
    for (SpaceCharge* sc1 : spaceCharges) {
      IntCoord ic(*sc1);
      for (IntCoord icn : ic.Neighbours()) {
        for (SpaceCharge* sc2 : scMap[icn]) {

          ++Ntests;

          if (sc1 == sc2) continue;
          double dist2 =
            cet::sum_of_squares(sc1->fX - sc2->fX, sc1->fY - sc2->fY, sc1->fZ - sc2->fZ);

          if (dist2 > cet::square(kCritDist)) continue;

          if (dist2 == 0) {
            std::cout << "ZERO DISTANCE SOMEHOW?" << std::endl;
            std::cout << sc1->fCWire << " " << sc1->fWire1 << " " << sc1->fWire2 << std::endl;
            std::cout << sc2->fCWire << " " << sc2->fWire1 << " " << sc2->fWire2 << std::endl;
            std::cout << dist2 << " " << sc1->fX << " " << sc2->fX << " " << sc1->fY << " "
                      << sc2->fY << " " << sc1->fZ << " " << sc2->fZ << std::endl;
            continue;
            dist2 = cet::square(kCritDist);
          }

          ++Nnei;

          // This is a pretty random guess
          const double coupling = exp(-sqrt(dist2) / 2);
          sc1->fNeighbours.emplace_back(sc2, coupling);

          if (std::isnan(1 / sqrt(dist2)) || std::isinf(1 / sqrt(dist2))) {
            std::cout << dist2 << " " << sc1->fX << " " << sc2->fX << " " << sc1->fY << " "
                      << sc2->fY << " " << sc1->fZ << " " << sc2->fZ << std::endl;
            abort();
          }
        } // end for sc2
      }   // end for icn

      // The neighbours lists use the most memory, so be careful to trim
      sc1->fNeighbours.shrink_to_fit();
    } // end for sc1

    for (SpaceCharge* sc : spaceCharges) {
      for (Neighbour& nei : sc->fNeighbours) {
        sc->fNeiPotential += nei.fCoupling * nei.fSC->fPred;
      }
    }

    std::cout << Ntests << " tests to find " << Nnei << " neighbours" << std::endl;
  }

  // ---------------------------------------------------------------------------
  void BuildSystem(const std::vector<HitTriplet>& triplets,
                   std::vector<CollectionWireHit*>& cwires,
                   std::vector<InductionWireHit*>& iwires,
                   std::vector<SpaceCharge*>& orphanSCs,
                   bool incNei,
                   HitMap_t& hitmap)
  {
    std::set<const recob::Hit*> ihits;
    std::set<const recob::Hit*> chits;
    for (const HitTriplet& trip : triplets) {
      if (trip.x) chits.insert(trip.x);
      if (trip.u) ihits.insert(trip.u);
      if (trip.v) ihits.insert(trip.v);
    }

    std::map<const recob::Hit*, InductionWireHit*> inductionMap;
    for (const recob::Hit* hit : ihits) {
      InductionWireHit* iwire = new InductionWireHit(hit->Channel(), hit->Integral());
      inductionMap[hit] = iwire;
      iwires.emplace_back(iwire);
      hitmap[iwire] = hit;
    }

    std::map<const recob::Hit*, std::vector<SpaceCharge*>> collectionMap;
    std::map<const recob::Hit*, std::vector<SpaceCharge*>> collectionMapBad;

    std::set<InductionWireHit*> satisfiedInduction;

    for (const HitTriplet& trip : triplets) {
      // Don't have a cwire object yet, set it later
      SpaceCharge* sc = new SpaceCharge(
        trip.pt.x, trip.pt.y, trip.pt.z, 0, inductionMap[trip.u], inductionMap[trip.v]);

      if (trip.u && trip.v) {
        collectionMap[trip.x].push_back(sc);
        if (trip.x) {
          satisfiedInduction.insert(inductionMap[trip.u]);
          satisfiedInduction.insert(inductionMap[trip.v]);
        }
      }
      else {
        collectionMapBad[trip.x].push_back(sc);
      }
    }

    std::vector<SpaceCharge*> spaceCharges;

    for (const recob::Hit* hit : chits) {
      // Find the space charges associated with this hit
      std::vector<SpaceCharge*>& scs = collectionMap[hit];
      if (scs.empty()) {
        // If there are no full triplets try the triplets with one bad channel
        scs = collectionMapBad[hit];
      }
      else {
        // If there were good triplets, delete the bad hit ones
        for (SpaceCharge* sc : collectionMapBad[hit])
          delete sc;
      }
      // Still no space points, don't bother making a wire
      if (scs.empty()) continue;

      CollectionWireHit* cwire = new CollectionWireHit(hit->Channel(), hit->Integral(), scs);
      hitmap[cwire] = hit;
      cwires.push_back(cwire);
      spaceCharges.insert(spaceCharges.end(), scs.begin(), scs.end());
      for (SpaceCharge* sc : scs)
        sc->fCWire = cwire;
    } // end for hit

    // Space charges whose collection wire is bad, which we have no other way of
    // addressing.
    for (SpaceCharge* sc : collectionMap[0]) {
      // Only count orphans where an induction wire has no other explanation
      if (satisfiedInduction.count(sc->fWire1) == 0 || satisfiedInduction.count(sc->fWire2) == 0) {
        orphanSCs.push_back(sc);
      }
      else {
        delete sc;
      }
    }
    spaceCharges.insert(spaceCharges.end(), orphanSCs.begin(), orphanSCs.end());

    std::cout << cwires.size() << " collection wire objects" << std::endl;
    std::cout << spaceCharges.size() << " potential space points" << std::endl;

    if (incNei) AddNeighbours(spaceCharges);
  }

  namespace {
    // -------------------------------------------------------------------------
    /// return whether the point was inserted (only happens when it has charge)
    bool AddSpacePoint(const SpaceCharge& sc, int id, ChargedSpacePoints& points)
    {
      static const double err[6] = {0};

      const float charge = sc.fPred;
      if (charge == 0) return false;

      const double xyz[3] = {sc.fX, sc.fY, sc.fZ};
      points.spacePoints.push_back({xyz, err, 0.0, id});
      points.charges.push_back(charge);

      return true;
    }
  } // end anonymous namespace

  // ---------------------------------------------------------------------------
  ChargedSpacePoints FillSystemToSpacePoints(const std::vector<CollectionWireHit*>& cwires,
                                             const std::vector<SpaceCharge*>& orphanSCs)
  {
    ChargedSpacePoints points;

    int iPoint = 0;
    for (const CollectionWireHit* cwire : cwires) {
      for (const SpaceCharge* sc : cwire->fCrossings) {
        AddSpacePoint(*sc, iPoint++, points);
      } // for sc
    }   // for cwire

    for (const SpaceCharge* sc : orphanSCs)
      AddSpacePoint(*sc, iPoint++, points);

    return points;
  }

  // ---------------------------------------------------------------------------
  ChargedSpacePointsWithHits FillSystemToSpacePointsAndHits(
    const std::vector<CollectionWireHit*>& cwires,
    const std::vector<SpaceCharge*>& orphanSCs,
    const HitMap_t& hitmap)
  {
    ChargedSpacePointsWithHits ret;
    ChargedSpacePoints& points = ret.points;

    std::vector<const SpaceCharge*> scs;
    for (const SpaceCharge* sc : orphanSCs)
      scs.push_back(sc);
    for (const CollectionWireHit* cwire : cwires)
      for (const SpaceCharge* sc : cwire->fCrossings)
        scs.push_back(sc);

    int iPoint = 0;

    for (const SpaceCharge* sc : scs) {
      if (!AddSpacePoint(*sc, iPoint++, points)) continue;
      std::vector<const recob::Hit*>& spsHits = ret.hits.emplace_back();

      if (sc->fCWire) { spsHits.push_back(hitmap.at(sc->fCWire)); }
      if (sc->fWire1) { spsHits.push_back(hitmap.at(sc->fWire1)); }
      if (sc->fWire2) { spsHits.push_back(hitmap.at(sc->fWire2)); }
    }

    return ret;
  }

  // ---------------------------------------------------------------------------
  void Minimize(const std::vector<CollectionWireHit*>& cwires,
                const std::vector<SpaceCharge*>& orphanSCs,
                double alpha,
                int maxiterations)
  {
    double prevMetric = Metric(cwires, alpha);
    std::cout << "Begin: " << prevMetric << std::endl;
    for (int i = 0; i < maxiterations; ++i) {
      Iterate(cwires, orphanSCs, alpha);
      const double metric = Metric(cwires, alpha);
      std::cout << i << " " << metric << std::endl;
      if (metric > prevMetric) {
        std::cout << "Warning: metric increased" << std::endl;
        return;
      }
      if (fabs(metric - prevMetric) < 1e-3 * fabs(prevMetric)) return;
      prevMetric = metric;
    }
  }

  // ---------------------------------------------------------------------------
  SpacePointSolverResult SolveSpacePoints(const SpacePointSolverCfg& cfg,
                                          const std::vector<HitTriplet>& triplets)
  {
    SpacePointSolverResult result;

    std::vector<CollectionWireHit*> cwires;
    // So we can find them all to free the memory
    std::vector<InductionWireHit*> iwires;
    // Nodes with a bad collection wire that we otherwise can't address
    std::vector<SpaceCharge*> orphanSCs;

    HitMap_t hitmap;
    BuildSystem(triplets, cwires, iwires, orphanSCs, cfg.alpha != 0, hitmap);

    result.pre = FillSystemToSpacePoints(cwires, orphanSCs);

    if (cfg.fit) {
      std::cout << "Iterating with no regularization..." << std::endl;
      Minimize(cwires, orphanSCs, 0, cfg.maxIterationsNoReg);

      result.noreg = FillSystemToSpacePoints(cwires, orphanSCs);

      std::cout << "Now with regularization..." << std::endl;
      Minimize(cwires, orphanSCs, cfg.alpha, cfg.maxIterationsReg);

      result.fit = FillSystemToSpacePointsAndHits(cwires, orphanSCs, hitmap);
    } // end if fit

    for (InductionWireHit* i : iwires)
      delete i;
    for (CollectionWireHit* c : cwires)
      delete c;
    for (SpaceCharge* s : orphanSCs)
      delete s;

    return result;
  }

} // end namespace reco3d
