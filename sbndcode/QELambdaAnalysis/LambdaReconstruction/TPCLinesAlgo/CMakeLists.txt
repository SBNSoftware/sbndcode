message(status "Building " ${CMAKE_CURRENT_SOURCE_DIR})

message(status " LARSOFT DEFINED SOBJECTS" )

art_make_library(
    LIBRARY_NAME   sbndcode_TPCLines
    
    SOURCE
        TPCLinesAlgo.cpp             
        TPCLinesHough.cpp            
        TPCLinesTrackFinder.cpp            
        TPCLinesVertexFinder.cpp            
        TPCLinesDBSCAN.cpp            
        TPCLinesDirectionRecoUtils.cpp            
        TPCLinesParameters.cpp
    LIBRARIES
        ROOT::Tree
        ROOT::Core

        sbndcode_SObjects
        sbndcode_FRANS
    )

    install_headers()
    install_source()




