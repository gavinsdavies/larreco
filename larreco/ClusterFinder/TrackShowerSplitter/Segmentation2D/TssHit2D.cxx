/**
 *  @file   TssHit2D.cxx
 *
 *  @author D.Stefan and R.Sulej
 *
 *  @brief  Hit pos in cm, pointer to the original recob hit and its index
 *          in the input hit collection.
 */

#include "TssHit2D.h"
#include "larreco/RecoAlg/PMAlg/Utilities.h"

tss::Hit2D::Hit2D(detinfo::DetectorPropertiesData const& detProp,
                  const recob::Hit& src,
                  std::size_t key)
  : fHit(&src), fKey(key)
{
  fPlane = src.WireID().Plane;
  fWire = src.WireID().Wire;

  // PHLEX-TRANSITIONAL: pma::WireDriftToCm looks up geo::WireReadout through art::ServiceHandle
  fPoint2D = pma::WireDriftToCm(
    detProp, fWire, src.PeakTime(), fPlane, src.WireID().TPC, src.WireID().Cryostat);
}
