# ======================================================================
#
# Testing of the algorithm extracted from SpacePointSolver_module.cc
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

cet_test(SpacePointSolverAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::SpacePointSolver
  lardataobj::RecoBase
  larcorealg::Geometry
  larcoreobj::SimpleTypesAndConstants
)
