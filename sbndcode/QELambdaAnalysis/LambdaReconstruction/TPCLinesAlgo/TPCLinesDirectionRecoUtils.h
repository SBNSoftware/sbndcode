////////////////////////////////////////////////////////////////////////////
//
// \file DirectionRecoUtils.h
//
// \brief Definition of direction reconstruction
//
// \author fjnicolas@ugr.es
//
////////////////////////////////////////////////////////////////////////////
#ifndef DIRECTIONRECO_UTILS_H
#define DIRECTIONRECO_UTILS_H

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <map>


#include "sbndcode/QELambdaAnalysis/LambdaReconstruction/SObjects/TPCSimpleHits.h"
#include "sbndcode/QELambdaAnalysis/LambdaReconstruction/SObjects/TPCSimpleClusters.h"
#include "sbndcode/QELambdaAnalysis/LambdaReconstruction/SObjects/TPCSimpleLines.h"
#include "sbndcode/QELambdaAnalysis/LambdaReconstruction/SObjects/TPCLinesDistanceUtils.h"


namespace TPCLinesDirectionUtils{

    std::vector<qelambda::SLinearCluster> SlopeTrackMerger(std::vector<qelambda::SLinearCluster> trackList, double distTh, double slopeTh, int verbose=0);


    bool GetLineHypoDistance(qelambda::SLinearCluster mergeTrack, qelambda::SLinearCluster track, int tol=1, int verbose=0);


    bool FullTrackContained(qelambda::SLinearCluster mergeTrack, qelambda::SLinearCluster track, double tol = 1.0);


    std::pair<bool, int> GetNHitsInHypo(qelambda::SLinearCluster track1, qelambda::SLinearCluster track2, int fNHits=6, double fWidthTol=1.0);


    bool check_overlap_and_find_region(int a1, int a2, int b1, int b2, int & overlapStart, int & overlapEnd);


    std::vector<qelambda::SLinearCluster> GetVertexTracks(
        std::vector<qelambda::SLinearCluster> trackList,
        std::map<int, std::vector<int>>& shortToLongMap,
        std::map<int, int> & connectionsMap,
        int maxHitsShortTrack,
        float dTol,
        float connTolEps,
        int verbose=0
    );



    std::vector<std::vector<qelambda::SLinearCluster>> GetParallelTracks(
        std::vector<qelambda::SLinearCluster>& trackList, double dist1DTh, double fAngleTh, double fMaxDWires, int verbose=0);



    qelambda::SLinearCluster GetMainDirectionMaxHits(std::vector<std::vector<qelambda::SLinearCluster>> trackClusterList, std::vector<qelambda::SLinearCluster> & selectedTracksList, std::vector<qelambda::SLinearCluster> & freeTracksList );


    qelambda::SLinearCluster GetMainDirectionLongest(std::vector<std::vector<qelambda::SLinearCluster>> trackClusterList, std::vector<qelambda::SLinearCluster> & selectedTracksList, std::vector<qelambda::SLinearCluster> & freeTracksList, int minHits=6);

    qelambda::SLinearCluster GetMainDirectionDownstream(std::vector<std::vector<qelambda::SLinearCluster>> trackClusterList, std::vector<qelambda::SLinearCluster> & selectedTracksList, std::vector<qelambda::SLinearCluster> & freeTracksList, int minHits=6);


}





#endif // TPC_SIMPLE_CLUSTERS_H

