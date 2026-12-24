//////////////////////////////////////////////////
//
// Calorimetry class
//
// maddalena.antonello@lngs.infn.it
// ornella.palamara@lngs.infn.it
// ART port echurch@fnal.gov
//  This algorithm is designed to perform the calorimetric reconstruction
//  of the 3D reconstructed tracks
//
//  The computation is in TrackPlaneCalorimetry.h; this module reads the
//  configuration, the products and the services, and writes the results.
////////////////////////////////////////////////////////////////////////

#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcore/Geometry/Geometry.h"
#include "larcore/Geometry/WireReadout.h"
#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"
#include "lardata/Utilities/AssociationUtil.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"
#include "lardataobj/AnalysisBase/T0.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/SpacePoint.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/RecoBase/TrackHitMeta.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusProvider.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusService.h"
#include "larevt/SpaceCharge/SpaceCharge.h"
#include "larevt/SpaceChargeServices/SpaceChargeService.h"
#include "larreco/Calorimetry/CalorimetryAlg.h"
#include "larreco/Calorimetry/TrackPlaneCalorimetry.h"

// Framework includes
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "canvas/Persistency/Common/Assns.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "fhiclcpp/ParameterSet.h"

///calorimetry
namespace calo {

  /**
   * @brief Estimates the energy deposited by reconstructed tracks.
   *
   * Output
   * =======
   *
   * * `std::vector<anab::Calorimetry>`: collection of calorimetry information,
   *      per reconstructed track and per wire plane
   * * `art::Assns<recob::Track, anab::Calorimetry>` association of each track
   *      with its calorimetry information
   *
   *
   * Configuration
   * ==============
   *
   * @note This documentation is grossly incomplete.
   *
   * * **NotOnTrackZcut** (real, optional): if specified, hits associated to all
   *     trajectory points whose _z_ coordinate is below `NotOnTrackZcut` value
   *     (including electric field distortion correction if enabled)
   *     are excluded from the calorimetry. The value is specified as absolute
   *     _z_ coordinate in world reference frame, in centimeters.
   *     The legacy value of this cut was hard coded to `-100.0` cm.
   *
   *
   */
  class Calorimetry : public art::EDProducer {

  public:
    explicit Calorimetry(fhicl::ParameterSet const& pset);

  private:
    void produce(art::Event& evt) override;

    std::string fTrackModuleLabel;
    std::string fSpacePointModuleLabel;
    std::string fT0ModuleLabel;
    TrackPlaneCalorimetryConfig fConfig;
    CalorimetryAlg caloAlg;

  }; // class Calorimetry

}

//-------------------------------------------------
calo::Calorimetry::Calorimetry(fhicl::ParameterSet const& pset)
  : EDProducer{pset}
  , fTrackModuleLabel(pset.get<std::string>("TrackModuleLabel"))
  , fSpacePointModuleLabel(pset.get<std::string>("SpacePointModuleLabel"))
  , fT0ModuleLabel(pset.get<std::string>("T0ModuleLabel"))
  , fConfig{pset.get<bool>("UseArea"),
            pset.get<bool>("CorrectSCE"),
            pset.get<bool>("FlipTrack_dQdx", true),
            std::nullopt}
  , caloAlg(pset.get<fhicl::ParameterSet>("CaloAlg"))
{

  if (pset.has_key("NotOnTrackZcut")) fConfig.notOnTrackZcut = pset.get<double>("NotOnTrackZcut");

  produces<std::vector<anab::Calorimetry>>();
  produces<art::Assns<recob::Track, anab::Calorimetry>>();
}

//------------------------------------------------------------------------------------//
void calo::Calorimetry::produce(art::Event& evt)
{
  auto const clock_data = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(evt);
  auto const det_prop =
    art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(evt, clock_data);
  auto const* sce = lar::providerFrom<spacecharge::SpaceChargeService>();

  // Get Geometry
  art::ServiceHandle<geo::Geometry const> geom;

  // channel quality
  lariov::ChannelStatusProvider const& channelStatus =
    art::ServiceHandle<lariov::ChannelStatusService const>()->GetProvider();

  auto const& wireReadoutGeom = art::ServiceHandle<geo::WireReadout const>()->Get();
  size_t nplanes = wireReadoutGeom.Nplanes();

  HitDEdx const hitDEdx{
    [this, &clock_data, &det_prop](recob::Hit const& hit, double pitch, double T0) {
      return caloAlg.dEdx_AREA(clock_data, det_prop, hit, pitch, T0);
    },
    [this, &clock_data, &det_prop](recob::Hit const& hit, double pitch, double T0) {
      return caloAlg.dEdx_AMP(clock_data, det_prop, hit, pitch, T0);
    }};

  // The art::Ptr are needed for the output association and to follow the input ones
  auto trackListHandle = evt.getHandle<std::vector<recob::Track>>(fTrackModuleLabel);
  std::vector<art::Ptr<recob::Track>> tracklist;
  if (trackListHandle) art::fill_ptr_vector(tracklist, trackListHandle);

  //create anab::Calorimetry objects and make association with recob::Track
  auto calorimetrycol = std::make_unique<std::vector<anab::Calorimetry>>();
  auto assn = std::make_unique<art::Assns<recob::Track, anab::Calorimetry>>();

  art::FindManyP<recob::Hit> fmht(trackListHandle, evt, fTrackModuleLabel);
  art::FindManyP<recob::Hit, recob::TrackHitMeta> fmthm(
    trackListHandle,
    evt,
    fTrackModuleLabel); //this has more information about hit-track association, only available in PMA for now
  art::FindManyP<anab::T0> fmt0(trackListHandle, evt, fT0ModuleLabel);

  for (size_t trkIter = 0; trkIter < tracklist.size(); ++trkIter) {

    TrackCalorimetryInput input{trkIter, *tracklist[trkIter], {}, {}, {}, {}, std::nullopt, 0.};

    std::vector<art::Ptr<recob::Hit>> allHits = fmht.at(trkIter);
    if (fmt0.isValid()) {
      std::vector<art::Ptr<anab::T0>> allT0 = fmt0.at(trkIter);
      if (allT0.size()) input.T0 = allT0[0]->Time();
    }

    art::FindManyP<recob::SpacePoint> fmspts(allHits, evt, fSpacePointModuleLabel);
    for (art::Ptr<recob::Hit> const& hit : allHits) {
      input.hits.push_back(hit.operator->()); // unlike get(), this throws if the hit is missing
      input.hitKeys.push_back(hit.key());
    }
    input.hitsByPlane = groupHitsByPlane(input.hits, nplanes);

    // Space points are needed only on planes with at least two hits. Asking for them
    // throws if the association is missing, so do not ask for them on other planes.
    input.spacePoints.resize(allHits.size());
    for (std::vector<unsigned int> const& planeHits : input.hitsByPlane) {
      if (planeHits.size() < 2) continue;
      for (unsigned int const iHit : planeHits) {
        for (art::Ptr<recob::SpacePoint> const& spacePoint : fmspts.at(iHit))
          input.spacePoints[iHit].push_back(spacePoint.operator->());
      }
    }

    if (fmthm.isValid()) {
      auto const& vhit = fmthm.at(trkIter);
      auto const& vmeta = fmthm.data(trkIter);
      std::vector<TrackHitPoint>& trajectoryHits = input.trajectoryHits.emplace();
      for (size_t ii = 0; ii < vhit.size(); ++ii)
        trajectoryHits.push_back({vhit[ii].key(), vhit[ii].operator->(), vmeta[ii]});
    }

    for (anab::Calorimetry& calorimetry : calorimetryForTrack(fConfig,
                                                              input,
                                                              clock_data,
                                                              det_prop,
                                                              *geom,
                                                              wireReadoutGeom,
                                                              channelStatus,
                                                              *sce,
                                                              hitDEdx)) {
      calorimetrycol->push_back(std::move(calorimetry));
      util::CreateAssn(evt, *calorimetrycol, tracklist[trkIter], *assn);
    }
  } //end looping over tracks

  evt.put(std::move(calorimetrycol));
  evt.put(std::move(assn));
}

DEFINE_ART_MODULE(calo::Calorimetry)
