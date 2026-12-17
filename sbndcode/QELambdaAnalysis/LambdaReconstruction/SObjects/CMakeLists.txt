
art_make_library(
    LIBRARY_NAME   sbndcode_SObjects
    
    SOURCE
        TPCSimpleHits.cpp
        TPCLinesHitDistanceUtils.cpp
        TPCSimpleClusters.cpp
        TPCSimpleLines.cpp
        TPCSimpleTriangles.cpp
        TPCLinesDistanceUtils.cpp
        TPCSimpleEvents.cpp
        TPCLinesPCA.cpp
        LambdaRecoVariables.cpp

    LIBRARIES
        ROOT::Tree
        ROOT::Core
        ROOT::TMVA
    )

    install_headers()
    install_source()