message(status "Building " ${CMAKE_CURRENT_SOURCE_DIR})

message(status " LARSOFT DEFINED FRANS" )

art_make_library( 
    LIBRARY_NAME   sbndcode_FRANS
    
    SOURCE
      FRANSObj.cpp
      ChargeDensity.cpp
      LeastSquares.h
      VertexView.h
    
    LIBRARIES
    ROOT::Tree
    ROOT::Core
    ROOT::TMVA

    sbndcode_SObjects
  
  )

  art_dictionary(DICTIONARY_LIBRARIES sbndcode_FRANS)

  install_headers()
  install_source()