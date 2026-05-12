cet_build_plugin(OpHitPeakByChannel art::module
  LIBRARIES REG
    art::Framework_Core
    art::Framework_Principal
    art::Framework_Services_Registry
    art_root_io::TFileService_service
    canvas::canvas
    fhiclcpp::fhiclcpp
    lardataobj::RecoBase
    ROOT::Hist
)

