// Christopher Backhouse - bckhouse@fnal.gov

#ifndef RECO3D_HITTRIPLET_H
#define RECO3D_HITTRIPLET_H

// Moved verbatim from TripletFinder.h so that framework-free code (the
// SpacePointSolverAlg) can use the triplet type without pulling in art::Ptr.
// TripletFinder.h includes this header, so existing users are unaffected.

namespace recob {
  class Hit;
}

namespace reco3d {
  struct XYZ {
    double x, y, z;
  };

  struct HitTriplet {
    const recob::Hit *x, *u, *v;
    XYZ pt;
  };
}

#endif
