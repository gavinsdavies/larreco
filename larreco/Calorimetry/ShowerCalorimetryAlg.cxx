////////////////////////////////////////////////////////////////////////
// \file ShowerCalorimetryAlg.cxx
//
// \brief Calorimetry of one reconstructed shower, plane by plane.
//        Extracted from ShowerCalorimetry_module.cc; no framework dependency.
//
////////////////////////////////////////////////////////////////////////

#include "larreco/Calorimetry/ShowerCalorimetryAlg.h"

#include "larcorealg/Geometry/PlaneGeo.h"
#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "larcoreobj/SimpleTypesAndConstants/PhysicalConstants.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_vectors.h"
#include "lardataalg/Utilities/TrackingTypeUtils.h" // tracking::convertCollToXxx()
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Shower.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "larevt/SpaceCharge/SpaceCharge.h"

#include <TVector3.h>

#include <cmath>

std::vector<anab::Calorimetry> calo::computeShowerCalorimetry(
  ShowerCalorimetryConfig const& cfg,
  recob::Shower const& shower,
  std::vector<recob::Hit const*> const& hits,
  std::vector<std::size_t> const& hitKeys,
  std::vector<recob::SpacePoint const*> const& spacePoints,
  geo::WireReadoutGeom const& wireReadoutGeom,
  spacecharge::SpaceCharge const& sce,
  HitdEdxFunction const& hitdEdx)
{
  std::vector<anab::Calorimetry> caloVector;

  //This wil be used in the calorimetry object later
  float shower_length = shower.Length();

  //Sort the hits by their plane
  //This vector stores the index of each hit on each plane
  std::vector<std::vector<size_t>> hit_indices_per_plane(wireReadoutGeom.Nplanes());
  for (size_t j = 0; j < hits.size(); ++j) {
    hit_indices_per_plane[hits[j]->WireID().Plane].push_back(j);
  }

  //Go through each plane and make calorimetry objects
  for (size_t j = 0; j < wireReadoutGeom.Nplanes(); ++j) {

    size_t hits_in_plane = hit_indices_per_plane[j].size();

    //Reserve vectors for each part of the calorimetry object
    std::vector<float> dEdx(hits_in_plane);
    std::vector<float> dQdx(hits_in_plane);
    std::vector<float> pitch(hits_in_plane);

    //residual range, xyz, and deadwire default for now
    std::vector<float> resRange(hits_in_plane, 0.);
    std::vector<TVector3> xyz(hits_in_plane, TVector3(0., 0., 0.));
    std::vector<float> deadwires(hits_in_plane, 0.);
    std::vector<size_t> hitIndex(hits_in_plane);

    geo::PlaneID planeID;

    float kineticEnergy = 0.;

    for (size_t k = 0; k < hits_in_plane; ++k) {

      size_t hit_index = hit_indices_per_plane[j][k];
      auto& theHit = hits[hit_index];
      if (!planeID.isValid) { planeID = theHit->WireID(); }
      hitIndex[k] = hitKeys[hit_index];
      float wire_pitch = wireReadoutGeom.Plane({0, 0, theHit->View()}).WirePitch();

      float theHit_Xpos = -999.;
      float theHit_Ypos = -999.;
      float theHit_Zpos = -999.;

      auto const* sp = spacePoints[hit_index];
      if (sp) {
        theHit_Xpos = sp->XYZ()[0];
        theHit_Ypos = sp->XYZ()[1];
        theHit_Zpos = sp->XYZ()[2];
      }
      else {
        //no space point associated with this hit: skip it
        continue;
      }

      TVector3 pos(theHit_Xpos, theHit_Ypos, theHit_Zpos);
      //correct pitch for hit direction
      float this_pitch = wire_pitch;
      float angleToVert = wireReadoutGeom.WireAngleToVertical(theHit->View(), theHit->WireID());
      angleToVert -= 0.5 * ::util::pi<>();

      //std:: selects the float overloads of sin and cos, whatever headers are included
      float cosgamma = std::abs(std::sin(angleToVert) * shower.Direction().Y() +
                                std::cos(angleToVert) * shower.Direction().Z());
      if (cosgamma > 0) this_pitch /= cosgamma;
      if (this_pitch < wire_pitch) this_pitch = wire_pitch;
      pitch[k] = this_pitch;

      //Correct for SCE
      if (cfg.correctSCE && sce.EnableCalSpatialSCE()) {

        geo::Vector_t posOffsets = {0., 0., 0.};
        geo::Vector_t dirOffsets = {0., 0., 0.};

        posOffsets = sce.GetCalPosOffsets(geo::Point_t(pos), theHit->WireID().TPC);

        //For now, use the shower direction from Pandora...a better idea?
        dirOffsets =
          sce.GetCalPosOffsets(geo::Point_t{pos.X() + this_pitch * shower.Direction().X(),
                                            pos.Y() + this_pitch * shower.Direction().Y(),
                                            pos.Z() + this_pitch * shower.Direction().Z()},
                               theHit->WireID().TPC);

        TVector3 dir_corr = {
          this_pitch * shower.Direction().X() - dirOffsets.X() + posOffsets.X(),
          this_pitch * shower.Direction().Y() + dirOffsets.Y() - posOffsets.Y(),
          this_pitch * shower.Direction().Z() + dirOffsets.Z() - posOffsets.Z()};

        pitch[k] = dir_corr.Mag();
        //correct position for SCE
        theHit_Xpos -= posOffsets.X();
        theHit_Ypos += posOffsets.Y();
        theHit_Zpos += posOffsets.Z();
      }
      xyz[k].SetXYZ(theHit_Xpos, theHit_Ypos, theHit_Zpos);
      resRange[k] = std::hypot(theHit_Xpos - shower.ShowerStart().X(),
                               theHit_Ypos - shower.ShowerStart().Y(),
                               theHit_Zpos - shower.ShowerStart().Z());

      dQdx[k] = theHit->Integral() / pitch[k];

      // Just for now, use dQdx for dEdx
      // dEdx[k] = theHit->Integral() / this_pitch;
      dEdx[k] = hitdEdx(*theHit, pitch[k]),

      kineticEnergy += dEdx[k];
    }

    //Make a calo object in the vector
    caloVector.emplace_back(kineticEnergy,
                            dEdx,
                            dQdx,
                            resRange,
                            deadwires,
                            shower_length,
                            pitch,
                            recob::tracking::convertCollToPoint(xyz),
                            hitIndex,
                            planeID);
  }

  return caloVector;
}
