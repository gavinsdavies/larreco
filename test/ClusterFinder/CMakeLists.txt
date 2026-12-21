# ======================================================================
#
# Testing: TrackShowerHitsAlg (extracted from TrackShowerHits_module.cc)
#
# ======================================================================

include(CetTest)
cet_enable_asserts()

# Needs no service and no geometry (see the file comment).
cet_test(TrackShowerHitsAlg_test USE_BOOST_UNIT
  LIBRARIES PRIVATE
  larreco::ClusterFinder_TrackShowerSplitter
  lardataalg::DetectorInfo
  lardataobj::RecoBase
)

# NEEDS FIXTURE, not registered: TrackShowerHitsAlg_services_test.cc builds tss::Hit2D, whose
# constructor looks up geo::WireReadout through art::ServiceHandle (pma::WireDriftToCm). It
# also needs a geometry and detector properties. Register it once a fixture provides them
# (see the file comment and TESTS.md), adding the fixture's libraries and DATAFILES:
#
# cet_test(TrackShowerHitsAlg_services_test USE_BOOST_UNIT
#   LIBRARIES PRIVATE
#   larreco::ClusterFinder_TrackShowerSplitter
#   larcorealg::Geometry
#   lardataalg::DetectorInfo
#   lardataobj::RecoBase
#   fhiclcpp::fhiclcpp
#   # plus the fixture libraries
# )
