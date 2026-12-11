////////////////////////////////////////////////////////////////////////////
//
// \file DistanceUtils.h
//
// \brief Definition of fistsance functions
//
// \author fjnicolas@ugr.es
//
////////////////////////////////////////////////////////////////////////////
#ifndef DISTANCE_UTILS_H
#define DISTANCE_UTILS_H

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>


#include "TPCSimpleClusters.h"
#include "TPCLinesHitDistanceUtils.h"

namespace TPCLinesDistanceUtils{

    double GetClusterMinDistance(qelambda::SCluster cluster1, qelambda::SCluster cluster2);

    double GetClusterMinDistanceX(qelambda::SCluster cluster1, qelambda::SCluster cluster2);

    double GetClusterConnectedness(qelambda::SCluster cluster1, qelambda::SCluster cluster2);

    double GetClusterConnectednessOverlap(qelambda::SCluster cluster1, qelambda::SCluster cluster2);

    double GetpClusterDistanceW(qelambda::SHit p1, qelambda::SHit p2);

    double GetpClusterDistanceOverlap(qelambda::SHit p1, qelambda::SHit p2);
}

#endif // TPC_SIMPLE_CLUSTERS_H