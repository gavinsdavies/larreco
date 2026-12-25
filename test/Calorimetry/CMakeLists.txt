# ======================================================================
#
# Testing
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

cet_test(ShowerCalorimetryAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::Calorimetry_ShowerCalorimetryAlg
  larcorealg::Geometry
  larcoreobj::SimpleTypesAndConstants
  lardataobj::AnalysisBase
  lardataobj::RecoBase
  larevt::SpaceCharge
  cetlib_except::cetlib_except
  fhiclcpp::fhiclcpp
  ROOT::Physics
)
