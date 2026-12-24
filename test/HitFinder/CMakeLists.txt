# ======================================================================
#
# Testing
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

cet_test(HitAnaAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::HitFinder
)

cet_test(GausHitFinderAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::GausHitFinderAlg
  larreco::HitFinder
  larcorealg::Geometry
  lardataobj::RecoBase
  larcoreobj::SimpleTypesAndConstants
  fhiclcpp::fhiclcpp
)
