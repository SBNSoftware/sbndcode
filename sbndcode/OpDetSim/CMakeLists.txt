
cet_build_plugin( sbndPDMapAlg art::tool
                  SOURCE
                    sbndPDMapAlg_tool.cc
                  LIBRARIES
                    larcore::Geometry_Geometry_service
                    lardataobj::Simulation
                    lardata::Utilities
                    lardataobj::RawData
                    lardata::DetectorInfoServices_DetectorClocksServiceStandard_service
                    larpandora::LArPandoraInterface
                    sbncode::OpDet_PDMapAlg
                    sbndcode_Utilities_SignalShapingServiceSBND_service
                    nurandom::RandomUtils_NuRandomService_service
                    art::Framework_Services_Optional_RandomNumberGenerator_service
                    canvas::canvas
                    messagefacility::MF_MessageLogger
                    fhiclcpp::fhiclcpp
                    cetlib::cetlib
                    CLHEP::CLHEP
                    ROOT::Core
)

art_make_library( SOURCE
                    DigiArapucaSBNDAlg.cc
                    DigiPMTSBNDAlg.cc
                    opDetDigitizerSBND_module.cc
                    opDetDigitizerWorker.cc
                    opDetSBNDTriggerAlg.cc
                    TriggerEmulationService.cc
                  LIBRARIES
                    sbndcode_OpDetSim_sbndPDMapAlg_tool
                    larcore::Geometry_Geometry_service
                    lardataobj::Simulation
                    lardata::Utilities
                    lardataobj::RawData
                    lardata::DetectorInfoServices_DetectorClocksServiceStandard_service
                    larpandora::LArPandoraInterface
                    sbndcode::Utilities_SignalShapingServiceSBND_service
                    nurandom::RandomUtils_NuRandomService_service
                    art::Framework_Services_Optional_RandomNumberGenerator_service
                    canvas::canvas
                    messagefacility::MF_MessageLogger
                    fhiclcpp::fhiclcpp
                    cetlib::cetlib
                    CLHEP::CLHEP
                    ROOT::Core
)
set (
  MODULE_LIBRARIES
                    sbndcode_OpDetSim
                    larcore::Geometry_Geometry_service
                    lardataobj::Simulation
                    lardata::Utilities
                    lardataobj::RawData
                    lardataobj::RecoBase
                    lardataobj::headers
                    lardata::Utilities_LArFFT_service
                    lardataobj::AnalysisBase
                    lardata::DetectorInfoServices_DetectorClocksServiceStandard_service
                    sbndcode_Utilities_SignalShapingServiceSBND_service
                    sbndaq_artdaq_core::sbndaq-artdaq-core_Overlays
                    sbndaq_artdaq_core::sbndaq-artdaq-core_Overlays_Common
                    sbndaq_artdaq_core::sbndaq-artdaq-core_Obj_SBND
		    #            sbndcode_CRT
		    #            sbndcode_CRTUtils
                    #sbnobj::SBND_CRT
                    #sbndcode_CRTUtils
                    sbnobj::SBND_Timing
                    nurandom::RandomUtils_NuRandomService_service
                    art::Framework_Core
                    art::Framework_Principal
                    art::Framework_Services_Registry
                    art::Framework_Services_Optional_RandomNumberGenerator_service
                    art::Persistency_Common
                    art::Persistency_Provenance
                    art::Utilities
                    canvas::canvas
                    messagefacility::MF_MessageLogger
                    fhiclcpp::fhiclcpp
                    cetlib::cetlib
                    CLHEP::CLHEP
                    ROOT::Core
                    ROOT::Tree
)

set (
  NOSIGNALSHAPE_LIBRARIES lardata::Utilities_LArFFT_service
                    larcorealg::Geometry
                    larcore::Geometry_Geometry_service
                    lardata::Utilities
                    lardataalg::DetectorInfo
                    art::Framework_Core
                    art::Framework_Principal
                    art::Framework_Services_Registry
                    art::Persistency_Common
                    art::Persistency_Provenance
                    art_root_io::tfile_support
                    art_root_io::TFileService_service
                    art::Framework_Services_System_TriggerNamesService_service
                    art::Utilities
                    canvas::canvas
                    messagefacility::MF_MessageLogger
                    cetlib::cetlib
                    cetlib_except::cetlib_except
                    ROOT::Geom
                    ROOT::Core
)

set (
  OTHER_LIBRARIES
                    sbndcode_OpDetSim
                    larcore::Geometry_Geometry_service
                    lardataobj::Simulation
                    lardata::Utilities
                    lardataobj::RawData
                    lardataobj::RecoBase
                    lardataobj::AnalysisBase
                    lardata::DetectorInfoServices_DetectorClocksServiceStandard_service
                    nurandom::RandomUtils_NuRandomService_service
                    art::Framework_Core
                    art::Framework_Principal
                    art::Framework_Services_Optional_RandomNumberGenerator_service
                    canvas::canvas
                    messagefacility::MF_MessageLogger
                    fhiclcpp::fhiclcpp
                    cetlib::cetlib
                    CLHEP::CLHEP
                    ROOT::Core
                    larcorealg::Geometry
                    larcore::Geometry_Geometry_service
                    larsim::Simulation
                    lardataobj::Simulation
                    larsim::MCCheater_BackTrackerService_service
                    lardata::Utilities
                    larevt::Filters
                    lardataobj::RawData
                    lardataobj::RecoBase
                    lardataobj::AnalysisBase
                    lardataobj::MCBase
                    larreco::RecoAlg
                    lardata::RecoObjects
                    larpandora::LArPandoraInterface
                    nusimdata::SimulationBase
                    art::Framework_Services_Registry
                    art::Persistency_Common
                    art::Persistency_Provenance
                    art::Utilities
                    messagefacility::MF_MessageLogger
                    fhiclcpp::fhiclcpp
                    ROOT::Geom
                    ROOT::XMLIO
                    ROOT::Gdml
                    ROOT::Core
                    sbndcode_RecoUtils
)




#cet_build_plugin(opHitFinderSBND art::module SOURCE opHitFinderSBND_module.cc LIBRARIES ${MODULE_LIBRARIES})
cet_build_plugin(opDetDigitizerSBND art::module SOURCE opDetDigitizerSBND_module.cc LIBRARIES ${MODULE_LIBRARIES} ${OTHER_LIBRARIES})
cet_build_plugin(wvfAna art::module SOURCE wvfAna_module.cc LIBRARIES ${MODULE_LIBRARIES})
cet_build_plugin(SinglePESource art::module SOURCE SinglePESource_module.cc LIBRARIES ${MODULE_LIBRARIES})
cet_build_plugin(BeamRatesCalib art::module SOURCE BeamRatesCalib_module.cc LIBRARIES ${MODULE_LIBRARIES} ${OTHER_LIBRARIES})
#cet_build_plugin(PMTNoiseCounter art::module SOURCE PMTNoiseCounter_module.cc LIBRARIES ${MODULE_LIBRARIES})
#cet_build_plugin(FlashWithNeutrino art::module SOURCE FlashWithNeutrinoInTPC.cc LIBRARIES ${MODULE_LIBRARIES})
#cet_build_plugin(SummedWaveformProducer art::module SOURCE Zero_Surpressed_PMT_Summer_module.cc LIBRARIES ${MODULE_LIBRARIES})
#cet_build_plugin(TimeStampDumper art::module SOURCE TimeStampDumper_module.cc LIBRARIES ${MODULE_LIBRARIES})
#cet_build_plugin(michelETagger art::module SOURCE michelETagger_module.cc LIBRARIES ${MODULE_LIBRARIES})
cet_build_plugin(TriggerEmulationService art::service SOURCE TriggerEmulationService_service.cc TriggerEmulationService.cc LIBRARIES ${NOSIGNALSHAPE_LIBRARIES})
#cet_build_plugin(SimpleBeamRateCalibAnalyzer art::module SOURCE SimpleBeamRateCalibAnalyzer_module.cc LIBRARIES ${OTHER_LIBRARIES})
cet_build_plugin(DumpOpDetPositions art::module SOURCE DumpOpDetPositions_module.cc LIBRARIES ${MODULE_LIBRARIES})

install_headers()
install_fhicl()
install_source()
cet_enable_asserts()
add_subdirectory(PMTAlg)
add_subdirectory(HDWvf)
add_subdirectory(PMTPulseOscillations)

# install sbnd_pds_mapping.json with mapping of the photon detectors
install_fw(LIST sbnd_pds_mapping.json apsaia_larsoft_to_daq.json arara_larsoft_to_daq.json)
