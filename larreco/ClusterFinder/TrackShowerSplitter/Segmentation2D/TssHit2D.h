/**
 *  @file   TssHit2D.h
 *
 *  @author D.Stefan and R.Sulej
 *
 *  @brief  Hit pos in cm, pointer to the original recob hit and its index
 *          in the input hit collection.
 */

#ifndef TssHit2D_h
#define TssHit2D_h

#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "lardataobj/RecoBase/Hit.h"
namespace detinfo {
  class DetectorPropertiesData;
}

#include "TVector2.h"

#include <cstddef>

namespace tss {
  class Hit2D;
}

class tss::Hit2D {
public:
  // src must outlive this object; key is the index of src in the input hit collection
  Hit2D(detinfo::DetectorPropertiesData const& detProp, const recob::Hit& src, std::size_t key);

  recob::Hit const* Hit2DPtr() const { return fHit; }
  std::size_t Key() const { return fKey; }

  TVector2 const& Point2D() const { return fPoint2D; }

  unsigned int Cryo() const { return fHit->WireID().Cryostat; }
  unsigned int TPC() const { return fHit->WireID().TPC; }
  unsigned int View() const { return fPlane; }
  unsigned int Wire() const { return fWire; }
  float PeakTime() const { return fHit->PeakTime(); }
  int StartTick() const { return fHit->StartTick(); }
  int EndTick() const { return fHit->EndTick(); }

  float SummedADC() const { return fHit->ROISummedADC(); }
  float GetAmplitude() const { return fHit->PeakAmplitude(); }

private:
  recob::Hit const* fHit; // source 2D hit
  std::size_t fKey;       // index of the source hit in the input hit collection

  unsigned int fPlane, fWire;

  TVector2 fPoint2D; // hit position in 2D wire view, scaled to [cm]
};

#endif
