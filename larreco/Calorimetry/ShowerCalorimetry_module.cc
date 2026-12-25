////////////////////////////////////////////////////////////////////////
// Class:       ShowerCalorimetry
// Plugin Type: producer (art v3_02_06)
// File:        ShowerCalorimetry_module.cc
// Authors:     calcuttj@msu.edu
//              ahiguera@Central.UH.EDU
//              tjyang@fnal.gov
// Generated at Fri Jul 12 14:14:46 2019 by Jacob Calcutt using cetskelgen
// from cetlib version v3_07_02.
//
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/SubRun.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcore/Geometry/WireReadout.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"
#include "lardata/DetectorInfoServices/LArPropertiesService.h"
#include "lardata/Utilities/AssociationUtil.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Shower.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "larevt/SpaceCharge/SpaceCharge.h"
#include "larevt/SpaceChargeServices/SpaceChargeService.h"
#include "larreco/Calorimetry/CalorimetryAlg.h"
#include "larreco/Calorimetry/ShowerCalorimetryAlg.h"

#include <limits>
#include <memory>
#include <utility>
#include <vector>

namespace calo {
  class ShowerCalorimetry;
}

class calo::ShowerCalorimetry : public art::EDProducer {
public:
  explicit ShowerCalorimetry(fhicl::ParameterSet const& p);

private:
  void produce(art::Event& e) override;

  art::InputTag fShowerTag;
  art::InputTag fSpacePointTag;
  ShowerCalorimetryConfig const fCfg;
  CalorimetryAlg caloAlg;
};

calo::ShowerCalorimetry::ShowerCalorimetry(fhicl::ParameterSet const& p)
  : EDProducer{p}
  , fShowerTag(p.get<art::InputTag>("ShowerTag"))
  , fSpacePointTag(p.get<art::InputTag>("SpacePointTag"))
  , fCfg{p.get<bool>("CorrectSCE")}
  , caloAlg(p.get<fhicl::ParameterSet>("CalorimetryAlg"))
{
  produces<std::vector<anab::Calorimetry>>();
  produces<art::Assns<recob::Shower, anab::Calorimetry>>();
}

void calo::ShowerCalorimetry::produce(art::Event& e)
{
  auto const& wireReadoutGeom = art::ServiceHandle<geo::WireReadout>()->Get();

  auto const clockData = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(e);
  auto const detProp =
    art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(e, clockData);
  auto const* sce = lar::providerFrom<spacecharge::SpaceChargeService>(); // never null

  //CalorimetryAlg holds an art service handle, so the algorithm gets only the function it needs
  auto const hitdEdx = [this, &clockData, &detProp](recob::Hit const& hit, double const pitch) {
    return caloAlg.dEdx_AREA(clockData, detProp, hit, pitch);
  };

  //Make the container for the calo product to put onto the event.
  auto caloPtr = std::make_unique<std::vector<anab::Calorimetry>>();
  auto& caloVector = *caloPtr;

  //Make a container for the track<-->calo associations.
  //One entry per track, with entry equal to index in calorimetry collection of associated object.
  std::vector<size_t> assnShowerCaloVector;
  auto associationPtr = std::make_unique<art::Assns<recob::Shower, anab::Calorimetry>>();

  auto showerHandle = e.getValidHandle<std::vector<recob::Shower>>(fShowerTag);

  //Also get the hits from all the showers
  art::FindManyP<recob::Hit> findHitsFromShowers(showerHandle, e, fShowerTag);

  //Go through all of the reconstructed showers in the event
  for (size_t i = 0; i < showerHandle->size(); ++i) {
    auto const& shower = (*showerHandle)[i];

    int shower_index = i;
    MF_LOG_INFO("ShowerCalorimetry") << "Getting Calorimetry info for " << shower_index << "\n";

    //Get the hits from this shower
    auto const& hits = findHitsFromShowers.at(shower_index);

    art::FindManyP<recob::SpacePoint> spFromShowerHits(hits, e, fSpacePointTag);

    //Resolve the pointers with operator->, which throws if the product is not available
    std::vector<recob::Hit const*> showerHits;
    std::vector<size_t> hitKeys;
    showerHits.reserve(hits.size());
    hitKeys.reserve(hits.size());
    for (auto const& hit : hits) {
      showerHits.push_back(hit.operator->());
      hitKeys.push_back(hit.key());
    }

    std::vector<recob::SpacePoint const*> spacePoints(hits.size(), nullptr);
    for (size_t j = 0; j < hits.size(); ++j) {
      auto const& sp = spFromShowerHits.at(j);
      if (!sp.empty()) {
        //only use first space point
        spacePoints[j] = sp[0].operator->();
      }
      else {
        MF_LOG_INFO("ShowerCalorimetry")
          << "no sp associated w/this hit ... we will skip this hit";
      }
    }

    //One calo object per plane
    auto planeCalos = computeShowerCalorimetry(
      fCfg, shower, showerHits, hitKeys, spacePoints, wireReadoutGeom, *sce, hitdEdx);

    for (auto& planeCalo : planeCalos) {
      caloVector.push_back(std::move(planeCalo));

      //Place the shower index in the association object
      assnShowerCaloVector.emplace_back(shower_index);
    }
  }

  //Make the associations for ART
  for (size_t i = 0; i < assnShowerCaloVector.size(); i++) {
    if (assnShowerCaloVector[i] == std::numeric_limits<size_t>::max()) continue;

    art::Ptr<recob::Shower> shower_ptr(showerHandle, assnShowerCaloVector[i]);
    util::CreateAssn(e, caloVector, shower_ptr, *associationPtr, i);
  }

  //Finish up: Put the objects into the event
  e.put(std::move(caloPtr));
  e.put(std::move(associationPtr));
}

DEFINE_ART_MODULE(calo::ShowerCalorimetry)
