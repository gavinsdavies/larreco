# ======================================================================
#
# Testing
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

cet_test(GnocchiCalorimetryAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::Calorimetry_GnocchiCalorimetryAlg
  larevt::SpaceCharge
  lardataalg::DetectorInfo
  lardataobj::AnalysisBase
  lardataobj::RecoBase
  larcoreobj::SimpleTypesAndConstants
  larcoreobj::geo_vectors
)

# Uses LArTPCdetector.gdml from larcorealg, found through FW_SEARCH_PATH.
cet_test(GnocchiCalorimetryAlgGeometry_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::Calorimetry_GnocchiCalorimetryAlg
  larevt::SpaceCharge
  lardataalg::DetectorInfo
  lardataobj::AnalysisBase
  lardataobj::RecoBase
  larcorealg::Geometry
  larcoreobj::SimpleTypesAndConstants
  larcoreobj::geo_vectors
  fhiclcpp::fhiclcpp
  messagefacility::MF_MessageLogger
  cetlib_except::cetlib_except
)
