# ======================================================================
#
# Testing
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

# The geometry is larcorealg's LArTPCdetector.gdml, found through FW_SEARCH_PATH
# as set up for larcorealg.
cet_test(TrackPlaneCalorimetry_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::Calorimetry_TrackPlaneCalorimetry
  larcorealg::Geometry
  larevt::ChannelStatusProvider
  larevt::SpaceCharge
  lardataalg::DetectorInfo
  lardataobj::AnalysisBase
  lardataobj::RecoBase
  larcoreobj::headers
  fhiclcpp::fhiclcpp
  cetlib_except::cetlib_except
)
