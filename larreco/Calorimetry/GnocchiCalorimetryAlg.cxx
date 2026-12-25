/**
 * @file   larreco/Calorimetry/GnocchiCalorimetryAlg.cxx
 * @brief  Calorimetry of one track from its hits, without framework dependencies.
 * @see    larreco/Calorimetry/GnocchiCalorimetryAlg.h
 */

#include "larreco/Calorimetry/GnocchiCalorimetryAlg.h"

#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/PlaneGeo.h"
#include "larcorealg/Geometry/TPCGeo.h"
#include "larcorealg/Geometry/WireReadoutGeom.h"
#include "larcoreobj/SimpleTypesAndConstants/PhysicalConstants.h"
#include "lardataalg/DetectorInfo/DetectorPropertiesData.h"
#include "lardataobj/RecoBase/Hit.h"
#include "lardataobj/RecoBase/Track.h"
#include "lardataobj/RecoBase/TrackHitMeta.h"
#include "larevt/SpaceCharge/SpaceCharge.h"

#include <cmath>
#include <limits>  // std::numeric_limits<>
#include <numeric> // std::accumulate

namespace {
  constexpr unsigned int int_max_as_unsigned_int{std::numeric_limits<int>::max()};

  using calo::gnocchi::Config;
  using calo::gnocchi::OrganizedHits;

  std::vector<std::vector<OrganizedHits>> OrganizeHitsIndividual(
    const std::vector<recob::Hit const*>& hits,
    const std::vector<const recob::TrackHitMeta*>& thms,
    const recob::Track& track,
    unsigned nplanes)
  {
    std::vector<std::vector<OrganizedHits>> ret(nplanes);
    for (unsigned i = 0; i < hits.size(); i++) {
      if (calo::gnocchi::HitIsValid(thms[i], track)) {
        ret[hits[i]->WireID().Plane].push_back({i, {}});
      }
    }

    return ret;
  }

  std::vector<std::vector<OrganizedHits>> OrganizeHitsSnippets(
    const std::vector<recob::Hit const*>& hits,
    const std::vector<const recob::TrackHitMeta*>& thms,
    const recob::Track& track,
    unsigned nplanes)
  {
    // In this case, we need to only accept one hit in each snippet
    // Snippets are counted by the Start, End, and Wire. If all these are the same for a hit, then they are on the same snippet.
    //
    // If there are multiple valid hits on the same snippet, we need a way to pick the best one.
    // (TODO: find a good way). The current method is to take the one with the highest charge integral.
    struct HitIdentifier {
      int startTick;
      int endTick;
      int wire;
      float integral;

      // construct
      explicit HitIdentifier(const recob::Hit& hit)
        : startTick(hit.StartTick())
        , endTick(hit.EndTick())
        , wire(hit.WireID().Wire)
        , integral(hit.Integral())
      {}

      // Defines whether two hits are on the same snippet
      inline bool operator==(const HitIdentifier& rhs) const
      {
        return startTick == rhs.startTick && endTick == rhs.endTick && wire == rhs.wire;
      }

      // Defines which hit to pick between two both on the same snippet
      inline bool operator>(const HitIdentifier& rhs) const { return integral > rhs.integral; }
    };

    std::vector<std::vector<OrganizedHits>> ret(nplanes);
    std::vector<std::vector<HitIdentifier>> hit_idents(nplanes);
    for (unsigned i = 0; i < hits.size(); i++) {
      if (calo::gnocchi::HitIsValid(thms[i], track)) {
        HitIdentifier this_ident(*hits[i]);

        // check if we have found a hit on this snippet before
        bool found_snippet = false;
        auto const plane = hits[i]->WireID().Plane;
        for (unsigned j = 0; j < ret[plane].size(); j++) {
          if (this_ident == hit_idents[plane][j]) {
            found_snippet = true;
            if (this_ident > hit_idents[plane][j]) {
              ret[plane][j].second.push_back(ret[plane][j].first);
              ret[plane][j].first = i;
              hit_idents[plane][j] = this_ident;
            }
            else {
              ret[plane][j].second.push_back(i);
            }
            break;
          }
        }
        if (!found_snippet) {
          ret[plane].push_back({i, {}});
          hit_idents[plane].push_back(this_ident);
        }
      }
    }
    return ret;
  }

  geo::Point_t GetLocation(Config const& cfg,
                           const recob::Track& track,
                           const recob::Hit& hit,
                           const recob::TrackHitMeta* meta,
                           spacecharge::SpaceCharge const* sce)
  {
    geo::Point_t loc = track.LocationAtPoint(meta->Index());
    return !cfg.TrackIsFieldDistortionCorrected ?
             calo::gnocchi::WireToTrajectoryPosition(cfg, loc, hit.WireID(), sce) :
             loc;
  }

  geo::Point_t GetLocationAtWires(Config const& cfg,
                                  const recob::Track& track,
                                  const recob::Hit& hit,
                                  const recob::TrackHitMeta* meta,
                                  geo::GeometryCore const& geom,
                                  spacecharge::SpaceCharge const* sce)
  {
    geo::Point_t loc = track.LocationAtPoint(meta->Index());
    return cfg.TrackIsFieldDistortionCorrected ?
             calo::gnocchi::TrajectoryToWirePosition(cfg, loc, hit.WireID(), geom, sce) :
             loc;
  }
}

std::vector<anab::Calorimetry> calo::gnocchi::MakeTrackCalorimetry(
  Config const& cfg,
  const recob::Track& track,
  const std::vector<recob::Hit const*>& hits,
  const std::vector<std::size_t>& hitKeys,
  const std::vector<const recob::TrackHitMeta*>& thms,
  double T0,
  unsigned nplanes,
  const detinfo::DetectorPropertiesData& det_prop,
  geo::GeometryCore const& geom,
  geo::WireReadoutGeom const& wireReadoutGeom,
  spacecharge::SpaceCharge const* sce,
  NormalizeFunction const& normalize,
  DEdxFunction const& calc_dEdx)
{
  std::vector<anab::Calorimetry> outputCalo;
  outputCalo.reserve(nplanes);

  // organize the hits by plane
  std::vector<std::vector<OrganizedHits>> hit_indices =
    OrganizeHits(cfg, hits, thms, track, nplanes);

  for (unsigned plane_i = 0; plane_i < nplanes; plane_i++) {

    float kinetic_energy = 0.;
    std::vector<float> dEdxs;
    std::vector<float> dQdxs;
    std::vector<float> resranges;
    std::vector<float> deadwireresranges;
    float range = 0.;
    std::vector<float> pitches;
    std::vector<geo::Point_t> xyzs;
    std::vector<size_t> tp_indices;
    geo::PlaneID plane;
    std::vector<float> Efields;
    std::vector<float> Phis;

    // setup the plane ID
    plane.Plane = plane_i;
    plane.TPC = 0; // arbitrary -- tracks can cross TPC boundaries
    plane.Cryostat = cfg.Cryostat;
    plane.isValid = true;

    std::vector<float> lengths;
    for (unsigned hit_i = 0; hit_i < hit_indices[plane_i].size(); hit_i++) {
      unsigned hit_index = hit_indices[plane_i][hit_i].first;

      std::vector<recob::Hit const*> sharedHits = {};
      sharedHits.reserve(hit_indices[plane_i][hit_i].second.size());
      for (const unsigned shared_hit_index : hit_indices[plane_i][hit_i].second)
        sharedHits.push_back(hits[shared_hit_index]);

      // Get the location of this point
      geo::Point_t location = GetLocation(cfg, track, *hits[hit_index], thms[hit_index], sce);

      // Get the pitch
      double pitch =
        GetPitch(cfg, track, *hits[hit_index], thms[hit_index], geom, wireReadoutGeom, sce);

      // And the charge
      double charge = GetCharge(cfg, *hits[hit_index], sharedHits);

      // Get the EField
      double EField = GetEfield(cfg, det_prop, track, *hits[hit_index], thms[hit_index], sce);

      // Angle to the drift electric field (in x direction), in units of degrees
      geo::Vector_t direction = track.DirectionAtPoint(thms[hit_index]->Index());
      double phi = std::acos(std::abs(direction.x())) * 180 / M_PI;

      double dQdx = charge / pitch;

      // Normalize out the detector response
      dQdx = normalize(dQdx,
                       *hits[hit_index],
                       track.LocationAtPoint(thms[hit_index]->Index()),
                       track.DirectionAtPoint(thms[hit_index]->Index()),
                       T0);

      // turn into dEdx
      double dEdx = calc_dEdx(
        dQdx, hits[hit_index]->PeakTime(), hits[hit_index]->WireID().Plane, T0, EField, phi);

      // save the length between each pair of hits
      if (xyzs.size() == 0) { lengths.push_back(0.); }
      else {
        lengths.push_back((location - xyzs.back()).r());
      }

      // save stuff
      dEdxs.push_back(dEdx);
      dQdxs.push_back(dQdx);
      pitches.push_back(pitch);
      xyzs.push_back(location);
      kinetic_energy += dEdx * pitch;
      Efields.push_back(EField);
      Phis.push_back(phi);

      // TODO: FIXME
      // It seems weird that the "trajectory-point-index" actually is the
      // index of the hit... is this a bug in the documentation
      // of anab::Calorimetry?
      //
      // i.e. -- I think this piece of code should actually be:
      // tp_indices.push_back(thms[hit_index]->Index());
      tp_indices.push_back(hitKeys[hit_index]);

    } // end iterate over hits

    // turn the lengths vector into a residual-range vector and total length
    if (lengths.size() > 1) {
      range = std::accumulate(lengths.begin(), lengths.end(), 0.);

      // check the direction that the hits are going in the track:
      // upstream (end-start) or downstream (start-end)
      bool is_downstream =
        (track.Trajectory().Start() - xyzs[0]).r() + (track.Trajectory().End() - xyzs.back()).r() <
        (track.Trajectory().End() - xyzs[0]).r() + (track.Trajectory().Start() - xyzs.back()).r();

      resranges.resize(lengths.size());
      if (is_downstream) {
        resranges[lengths.size() - 1] = lengths.back() / 2.;
        for (int i_len = lengths.size() - 2; i_len >= 0; i_len--) {
          resranges[i_len] = resranges[i_len + 1] + lengths[i_len + 1];
        }
      }
      else {
        resranges[0] = lengths[1] / 2.;
        for (unsigned i_len = 1; i_len < lengths.size(); i_len++) {
          resranges[i_len] = resranges[i_len - 1] + lengths[i_len];
        }
      }
    }

    // save the Calorimetry output
    //
    // Bogus if less than two hits on this plane
    if (lengths.size() > 1) {
      outputCalo.push_back(anab::Calorimetry(kinetic_energy,
                                             dEdxs,
                                             dQdxs,
                                             resranges,
                                             deadwireresranges,
                                             range,
                                             pitches,
                                             xyzs,
                                             tp_indices,
                                             plane,
                                             Efields,
                                             Phis));
    }
    else {
      outputCalo.push_back(anab::Calorimetry(
        util::kBogusD, {}, {}, {}, {}, util::kBogusD, {}, {}, {}, plane, {}, {}));
    }

  } // end iterate over planes

  return outputCalo;
}

std::vector<std::vector<calo::gnocchi::OrganizedHits>> calo::gnocchi::OrganizeHits(
  Config const& cfg,
  const std::vector<recob::Hit const*>& hits,
  const std::vector<const recob::TrackHitMeta*>& thms,
  const recob::Track& track,
  unsigned nplanes)
{
  // charge is computed per hit -- we organize hits indivudally
  if (cfg.ChargeMethod == cmIntegral || cfg.ChargeMethod == cmAmplitude) {
    return OrganizeHitsIndividual(hits, thms, track, nplanes);
  }
  // charge is computed per snippet -- we organize hits by snippet
  else {
    return OrganizeHitsSnippets(hits, thms, track, nplanes);
  }
}

bool calo::gnocchi::HitIsValid(const recob::TrackHitMeta* thm, const recob::Track& track)
{
  if (thm->Index() == int_max_as_unsigned_int) return false;
  return track.HasValidPoint(thm->Index());
}

geo::Point_t calo::gnocchi::WireToTrajectoryPosition(Config const& cfg,
                                                     const geo::Point_t& loc,
                                                     const geo::TPCID& tpc,
                                                     spacecharge::SpaceCharge const* sce)
{
  geo::Point_t ret = loc;

  if (sce->EnableCalSpatialSCE() && cfg.FieldDistortion) {
    geo::Vector_t offset = sce->GetCalPosOffsets(ret, tpc.TPC);

    ret.SetX(ret.X() + cfg.FieldDistortionCorrectionXSign * offset.X());
    ret.SetY(ret.Y() + offset.Y());
    ret.SetZ(ret.Z() + offset.Z());
  }

  return ret;
}

geo::Point_t calo::gnocchi::TrajectoryToWirePosition(Config const& cfg,
                                                     const geo::Point_t& loc,
                                                     const geo::TPCID& tpc,
                                                     geo::GeometryCore const& geom,
                                                     spacecharge::SpaceCharge const* sce)
{
  geo::Point_t ret = loc;

  if (sce->EnableCalSpatialSCE() && cfg.FieldDistortion) {
    // Returned X is the drift -- multiply by the drift direction to undo this
    int corr = geom.TPC(tpc).DriftDir().X();

    geo::Vector_t offset = sce->GetPosOffsets(ret);

    ret.SetX(ret.X() + corr * cfg.FieldDistortionCorrectionXSign * offset.X());
    ret.SetY(ret.Y() + offset.Y());
    ret.SetZ(ret.Z() + offset.Z());
  }

  return ret;
}

double calo::gnocchi::GetPitch(Config const& cfg,
                               const recob::Track& track,
                               const recob::Hit& hit,
                               const recob::TrackHitMeta* meta,
                               geo::GeometryCore const& geom,
                               geo::WireReadoutGeom const& wireReadoutGeom,
                               spacecharge::SpaceCharge const* sce)
{
  double angleToVert = wireReadoutGeom.WireAngleToVertical(hit.View(), hit.WireID().asPlaneID()) -
                       0.5 * ::util::pi<>();

  geo::Vector_t dir;
  auto const& plane =
    wireReadoutGeom.Plane({hit.WireID().Cryostat, hit.WireID().TPC, hit.WireID().Plane});

  // "dir" should be the direction that the wires see. If the track already has the field
  // distortion corrections applied, then we need to de-apply them to get the direction as
  // seen by the wire planes
  if (sce->EnableCalSpatialSCE() && cfg.FieldDistortion && cfg.TrackIsFieldDistortionCorrected) {
    geo::Point_t loc = track.LocationAtPoint(meta->Index());

    // compute the dir of the track trajectory
    geo::Vector_t track_dir = track.DirectionAtPoint(meta->Index());
    geo::Point_t loc_mdx = loc - track_dir * plane.WirePitch() / 2.;
    geo::Point_t loc_pdx = loc + track_dir * plane.WirePitch() / 2.;

    loc_mdx = TrajectoryToWirePosition(cfg, loc_mdx, hit.WireID(), geom, sce);
    loc_pdx = TrajectoryToWirePosition(cfg, loc_pdx, hit.WireID(), geom, sce);

    // Direction at wires
    dir = (loc_pdx - loc_mdx) / (loc_mdx - loc_pdx).r();
  }
  // If there is no space charge or the track is not yet corrected, then the dir
  // is the track is what we want
  else {
    dir = track.DirectionAtPoint(meta->Index());
  }

  double cosgamma = std::abs(std::sin(angleToVert) * dir.Y() + std::cos(angleToVert) * dir.Z());
  double pitch{0.};
  if (cosgamma) { pitch = plane.WirePitch() / cosgamma; }

  // now take the pitch computed on the wires and correct it back to the particle trajectory
  geo::Point_t loc_w = GetLocationAtWires(cfg, track, hit, meta, geom, sce);

  geo::Point_t locw_pdx_traj =
    WireToTrajectoryPosition(cfg, loc_w + pitch * dir, hit.WireID(), sce);
  geo::Point_t loc = WireToTrajectoryPosition(cfg, loc_w, hit.WireID(), sce);

  pitch = (locw_pdx_traj - loc).R();

  return pitch;
}

double calo::gnocchi::GetCharge(Config const& cfg,
                                const recob::Hit& hit,
                                const std::vector<recob::Hit const*>& sharedHits)
{
  switch (cfg.ChargeMethod) {
  case cmIntegral: return hit.Integral();
  case cmAmplitude: return hit.PeakAmplitude();
  case cmSummedADC: return hit.ROISummedADC();
  case cmSummedIntegral:
    return std::accumulate(
      sharedHits.cbegin(),
      sharedHits.cend(),
      hit.Integral(),
      [](double sum, recob::Hit const* sharedHit) { return sum + sharedHit->Integral(); });
  default: return 0.;
  }
  return 0.;
}

double calo::gnocchi::GetEfield(Config const& cfg,
                                const detinfo::DetectorPropertiesData& dprop,
                                const recob::Track& track,
                                const recob::Hit& hit,
                                const recob::TrackHitMeta* meta,
                                spacecharge::SpaceCharge const* sce)
{
  double EField = dprop.Efield();
  if (sce->EnableSimEfieldSCE() && cfg.FieldDistortionEfield) {
    // Gets relative E field Distortions
    geo::Vector_t EFieldOffsets = sce->GetEfieldOffsets(GetLocation(cfg, track, hit, meta, sce));
    // Add 1 in X direction as this is the direction of the drift field
    EFieldOffsets = EFieldOffsets + geo::Vector_t{1, 0, 0};
    // Convert to Absolute E Field from relative
    EFieldOffsets = EField * EFieldOffsets;
    // We only care about the magnitude for recombination
    EField = EFieldOffsets.r();
  }
  return EField;
}
