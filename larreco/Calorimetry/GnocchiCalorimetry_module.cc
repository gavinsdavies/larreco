// A gnew Calorimetry module
//
// Re-write of the Calorimetry module ported into art by E. Chruch
// from the original (ArgoNeuT) calorimetry module by Ornella Palamara and Maddalena Antonello.
//
// Gray Putnam
// grayputnam@uchicago.edu

#include <optional>
#include <string>

#include "lardata/DetectorInfoServices/DetectorClocksService.h"
#include "lardata/DetectorInfoServices/DetectorPropertiesService.h"
#include "larreco/Calorimetry/CalorimetryAlg.h"
#include "larreco/Calorimetry/GnocchiCalorimetryAlg.h"
#include "larreco/Calorimetry/INormalizeCharge.h"

#include "larcore/CoreUtils/ServiceUtil.h" // lar::providerFrom()
#include "larcore/Geometry/Geometry.h"
#include "larcore/Geometry/WireReadout.h"
#include "larcorealg/CoreUtils/NumericUtils.h" // util::absDiff()
#include "larcorealg/Geometry/WireGeo.h"
#include "lardata/ArtDataHelper/TrackUtils.h" // lar::util::TrackPitchInView()
#include "lardata/Utilities/AssociationUtil.h"
#include "lardataobj/AnalysisBase/Calorimetry.h"
#include "lardataobj/AnalysisBase/T0.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/PFParticle.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/RecoBase/TrackHitMeta.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusProvider.h"
#include "larevt/CalibrationDBI/Interface/ChannelStatusService.h"

#include "larevt/SpaceCharge/SpaceCharge.h"
#include "larevt/SpaceChargeServices/SpaceChargeService.h"

// ROOT includes
#include <TF1.h>
#include <TGraph.h>
#include <TMath.h>
#include <vector>

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art/Utilities/make_tool.h"
#include "canvas/Persistency/Common/FindManyP.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "cetlib/pow.h" // cet::sum_of_squares()
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/types/DelegatedParameter.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

namespace calo {

  class GnocchiCalorimetry : public art::EDProducer {
  public:
    struct Config {
      using Comment = fhicl::Comment;
      using Name = fhicl::Name;

      fhicl::Atom<std::string> TrackModuleLabel{Name("TrackModuleLabel"),
                                                Comment("Module label for track producer.")};

      fhicl::Atom<std::string> T0ModuleLabel{Name("T0ModuleLabel"),
                                             Comment("Module label for T0 time producer."),
                                             ""};

      fhicl::Atom<std::string> PFPModuleLabel{
        Name("PFPModuleLabel"),
        Comment("Module label for PFP producer. To be used to associate T0 with tracks."),
        ""};

      fhicl::Atom<std::string> AssocHitModuleLabel{
        Name("AssocHitModuleLabel"),
        Comment("Module label for association between tracks and hits. If not set, defaults to "
                "TrackModuleLabel."),
        ""};

      fhicl::Atom<unsigned> ChargeMethod{
        Name("ChargeMethod"),
        Comment("Method used to extract charge from a hit. Options: 0==Amplitude(), 1==Integral(), "
                "2==SummedADC(), 3==SummedIntegral(). See the ChargeMethod enum.")};

      fhicl::Atom<bool> FieldDistortion{
        Name("FieldDistortion"),
        Comment("True if field distortion (i.e. from space charge) is included in the input.")};

      fhicl::Atom<bool> FieldDistortionEfield{
        Name("FieldDistortionEfield"),
        Comment("True if field distortion (i.e. from space charge) is included in the input.")};

      fhicl::Atom<bool> TrackIsFieldDistortionCorrected{
        Name("TrackIsFieldDistortionCorrected"),
        Comment("Whether the space-points on the input tracks have their points corrected for the "
                "field distortions. "
                "I.e. whether the track trajectory points represent charge as seen by wires or the "
                "3D particle trajectory.")};

      fhicl::Atom<unsigned> Cryostat{Name("Cryostat"),
                                     Comment("Which cryostat number the input tracks occupy.")};

      fhicl::Atom<float> FieldDistortionCorrectionXSign{
        Name("FieldDistortionCorrectionXSign"),
        Comment("Sign of the field distortion correction to be applied in the X direction. "
                "Positive by default."),
        1.f};

      fhicl::Table<calo::CalorimetryAlg::Config> CalorimetryAlgConfig{
        Name("CaloAlg"),
        Comment("Configuration for the calo::CalorimetryAlg")};

      fhicl::DelegatedParameter NormTools{
        Name("NormTools"),
        Comment("List of INormalizeCharge tool configurations to use.")};
    };

    using Parameters = art::EDProducer::Table<Config>;

    explicit GnocchiCalorimetry(Parameters const& config);

    void produce(art::Event& evt) override;

  private:
    Config fConfig;
    gnocchi::Config const fAlgConfig;
    CalorimetryAlg fCaloAlg;
    std::vector<std::unique_ptr<INormalizeCharge>> fNormTools;

    // helper functions
    static gnocchi::Config MakeAlgConfig(Config const& config);
    double Normalize(double dQdx,
                     const art::Event& e,
                     const recob::Hit& h,
                     const geo::Point_t& location,
                     const geo::Vector_t& direction,
                     double t0);
  };

} // end namespace calo

calo::GnocchiCalorimetry::GnocchiCalorimetry(Parameters const& param)
  : EDProducer{param}
  , fConfig(param())
  , fAlgConfig(MakeAlgConfig(fConfig))
  , fCaloAlg(fConfig.CalorimetryAlgConfig())
{
  produces<std::vector<anab::Calorimetry>>();
  produces<art::Assns<recob::Track, anab::Calorimetry>>();
  std::vector<fhicl::ParameterSet> norm_tool_configs =
    fConfig.NormTools.get<std::vector<fhicl::ParameterSet>>();
  for (const fhicl::ParameterSet& p : norm_tool_configs) {
    fNormTools.push_back(art::make_tool<INormalizeCharge>(p));
  }
}

calo::gnocchi::Config calo::GnocchiCalorimetry::MakeAlgConfig(Config const& config)
{
  gnocchi::Config cfg;
  cfg.ChargeMethod = config.ChargeMethod();
  cfg.FieldDistortion = config.FieldDistortion();
  cfg.FieldDistortionEfield = config.FieldDistortionEfield();
  cfg.TrackIsFieldDistortionCorrected = config.TrackIsFieldDistortionCorrected();
  cfg.Cryostat = config.Cryostat();
  cfg.FieldDistortionCorrectionXSign = config.FieldDistortionCorrectionXSign();
  return cfg;
}

void calo::GnocchiCalorimetry::produce(art::Event& evt)
{
  // Get services
  auto const clock_data = art::ServiceHandle<detinfo::DetectorClocksService const>()->DataFor(evt);
  auto const det_prop =
    art::ServiceHandle<detinfo::DetectorPropertiesService const>()->DataFor(evt, clock_data);

  auto const& wireReadoutGeom = art::ServiceHandle<geo::WireReadout>()->Get();
  size_t nplanes = wireReadoutGeom.Nplanes();
  geo::GeometryCore const& geom = *lar::providerFrom<geo::Geometry>();

  // Define output collections
  std::unique_ptr<std::vector<anab::Calorimetry>> outputCalo(new std::vector<anab::Calorimetry>);
  std::unique_ptr<art::Assns<recob::Track, anab::Calorimetry>> outputCaloAssn(
    new art::Assns<recob::Track, anab::Calorimetry>);

  // collect input
  auto const trackListHandle =
    evt.getHandle<std::vector<recob::Track>>(fConfig.TrackModuleLabel());
  std::vector<art::Ptr<recob::Track>> tracklist;
  if (trackListHandle) { art::fill_ptr_vector(tracklist, trackListHandle); }

  // get the label to collect this hits
  const std::string& hitLabel = (fConfig.AssocHitModuleLabel() == "") ?
                                  fConfig.TrackModuleLabel() :
                                  fConfig.AssocHitModuleLabel();
  art::FindManyP<recob::Hit, recob::TrackHitMeta> fmHits(trackListHandle, evt, hitLabel);

  // must be valid if the T0 module label is non-empty
  art::FindManyP<anab::T0> fmT0s(trackListHandle, evt, fConfig.T0ModuleLabel());
  art::FindManyP<recob::PFParticle> fmPFPs(trackListHandle, evt, fConfig.TrackModuleLabel());
  std::vector<art::Ptr<recob::PFParticle>> pfpList;
  if (fConfig.PFPModuleLabel().size()) {
    for (std::size_t itrk = 0, sz = fmPFPs.size(); itrk < sz; ++itrk) {
      // assuming every recob::Track has exactly one associated recob::PFParticle
      pfpList.push_back(fmPFPs.at(itrk).at(0));
    }
  }
  art::FindManyP<anab::T0> fmPFPT0s(pfpList, evt, fConfig.T0ModuleLabel());

  for (auto const& nt : fNormTools)
    nt->setup(evt);

  // requested below, at the first track with a usable hit
  spacecharge::SpaceCharge const* sce = nullptr;

  // PHLEX-TRANSITIONAL: INormalizeCharge::Normalize takes an art::Event
  gnocchi::NormalizeFunction const normalize = [&](double dQdx,
                                                   recob::Hit const& hit,
                                                   geo::Point_t const& location,
                                                   geo::Vector_t const& direction,
                                                   double t0) {
    return Normalize(dQdx, evt, hit, location, direction, t0);
  };

  // PHLEX-TRANSITIONAL: calo::CalorimetryAlg uses art services internally
  gnocchi::DEdxFunction const calc_dEdx = [&](double dQdx,
                                              double time,
                                              unsigned int plane,
                                              double t0,
                                              double EField,
                                              double phi) {
    return (fAlgConfig.ChargeMethod == gnocchi::cmAmplitude) ?
             fCaloAlg.dEdx_AMP(clock_data, det_prop, dQdx, time, plane, t0, EField, phi) :
             fCaloAlg.dEdx_AREA(clock_data, det_prop, dQdx, time, plane, t0, EField, phi);
  };

  // iterate over all the tracks
  for (unsigned trk_i = 0; trk_i < tracklist.size(); trk_i++) {
    const recob::Track& track = *tracklist[trk_i];

    // collect input for this track
    const std::vector<art::Ptr<recob::Hit>>& hits = fmHits.at(trk_i);
    const std::vector<const recob::TrackHitMeta*>& thms = fmHits.data(trk_i);

    double T0 = 0;
    if (fConfig.T0ModuleLabel().size()) {
      if (fConfig.PFPModuleLabel().size()) {
        const std::vector<art::Ptr<anab::T0>>& this_t0s = fmPFPT0s.at(trk_i);
        if (this_t0s.size()) T0 = this_t0s.at(0)->Time();
      }
      else {
        const std::vector<art::Ptr<anab::T0>>& this_t0s = fmT0s.at(trk_i);
        if (this_t0s.size()) T0 = this_t0s.at(0)->Time();
      }
    }

    // Only the hits that the algorithm reads are dereferenced, which throws if one is missing.
    std::vector<recob::Hit const*> hit_ptrs(hits.size(), nullptr);
    std::vector<std::size_t> hit_keys(hits.size());
    bool has_valid_hit = false;
    for (std::size_t i = 0; i < hits.size(); i++) {
      hit_keys[i] = hits[i].key();
      if (gnocchi::HitIsValid(thms[i], track)) {
        hit_ptrs[i] = hits[i].operator->();
        has_valid_hit = true;
      }
    }

    if (has_valid_hit && !sce) sce = lar::providerFrom<spacecharge::SpaceChargeService>();

    std::vector<anab::Calorimetry> track_calos = gnocchi::MakeTrackCalorimetry(fAlgConfig,
                                                                               track,
                                                                               hit_ptrs,
                                                                               hit_keys,
                                                                               thms,
                                                                               T0,
                                                                               nplanes,
                                                                               det_prop,
                                                                               geom,
                                                                               wireReadoutGeom,
                                                                               sce,
                                                                               normalize,
                                                                               calc_dEdx);

    // save the Calorimetry output, one object per plane
    for (anab::Calorimetry& plane_calo : track_calos) {
      outputCalo->push_back(std::move(plane_calo));
      util::CreateAssn(evt, *outputCalo, tracklist[trk_i], *outputCaloAssn);
    }

  } // end iterate over tracks

  evt.put(std::move(outputCalo));
  evt.put(std::move(outputCaloAssn));

  return;
}

double calo::GnocchiCalorimetry::Normalize(double dQdx,
                                           const art::Event& e,
                                           const recob::Hit& h,
                                           const geo::Point_t& location,
                                           const geo::Vector_t& direction,
                                           double t0)
{
  double ret = dQdx;
  for (auto const& nt : fNormTools) {
    ret = nt->Normalize(ret, e, h, location, direction, t0);
  }

  return ret;
}

DEFINE_ART_MODULE(calo::GnocchiCalorimetry)
