////////////////////////////////////////////////////////////////////////////
//
// \file TPCLineParameters.h
//
// \brief Definition of LambdaRecoVariables
//
// \author fjnicolas@ugr.es
//
////////////////////////////////////////////////////////////////////////////
#ifndef TPC_LAMBDARECOVARIABLES_H
#define TPC_LAMBDARECOVARIABLES_H

// C++ includes
#include <iostream>
#include <vector>

// ROOT includess
#include "TFile.h"
#include "TTree.h"
#include "TString.h"



// Class to read the TPCAnalyzer TTree

namespace qelambda{
class LambdaRecoVariables {
private:
    
public:

    // Constructors
    LambdaRecoVariables();

    // Event information
    int fEventID;
    int fSubrunID;
    int fRunID;
    int fSliceID;
    std::string fInputFileName;
    std::string *fInputFileNameRead;
    int fmctID;
    
    // True variables
    int fIntOrigin;
    bool fIntDirt;
    int fIntMode;
    int fIntType;
    int fIntCCNC;
    int fIntNuPDG;
    double fIntNuEnergy;
    int fIntNProtons;
    int fIntNNeutrons;
    int fIntNPi0;
    int fIntNPip;
    int fIntNPim;
    int fIntNMuonP;
    int fIntNMuonM;
    int fIntNElectronP;
    int fIntNElectronM;
    int fIntNLambda;
    int fIntNSigma0;
    int fIntNSigmaPlus;
    int fIntNSigmaMinus;
    int fIntNHyperons;

    // True Vertex information
    double fNuvE, fNuvT, fNuvX, fNuvY, fNuvZ;
    bool fTruthIsFiducial;
    bool fTruthIsAV;

    // Slice truth quality
    double fSliceCompleteness;
    double fSlicePurity;

    // Slice main MCParticle
    int fMainMCParticlePDG;
    double fMainMCParticleEnergy;
    double fMainMCParticleStartX;
    double fMainMCParticleStartY;
    double fMainMCParticleStartZ;
    double fMainMCParticleStartT;
    double fMainMCParticleEndX;
    double fMainMCParticleEndY;
    double fMainMCParticleEndZ;
    double fMainMCParticleEndT;
    double fMainMCParticleLength;
    int fMainMCParticleNDaughters;
    bool fMainMCParticleMichelDecay;

    // Lambda decay true information
    double fGap;
    double fLambdaKE;
    double fProtonKE;
    double fPionKE;
    bool fHasLambda;
    bool fHasLambdaVDecayed;
    double fLambdaDecayTransverseMomentum;
    double fLambdaDecayLongitudinalAsymmetry;
    double fLambdaBeta;
    double fLambdaGamma;
    double fLambdaX;
    double fLambdaY;
    double fLambdaZ;

    // Cosmic rejection
    bool fIsClearCosmic;
    double fNuScore;
    double fBcFMScore;

    // Reco Vertex information
    double fRecnuvX;
    double fRecnuvY;
    double fRecnuvZ;
    bool fRecoIsFiducial;

    // PANDORA information
    double fFRANSScorePANDORA;
    int fNVertexTracks;
    double fShowerEnergy;
    int fNShowers;
    int fNShowerHits;
    int fNShwTh75;
    int fNShwTh100;
    int fNShowersOutROI;
    double fMainShowerEnergy;
    double fMainShowerScore;
    std::vector<double> fShowerEnergyVect;
    std::vector<double> fShowerScoreVect;
    std::vector<int> fShowerNHitsVect;
    std::vector<int> fShowerOutROINHitsVect;


    // Reco origins information
    int fNOrigins;
    int fNOriginsMult1;
    int fNOriginsMult2;
    int fNOriginsMultGT3;
    int fNOriginsPairOneTwo;

    // Reco origins information (after V selection)
    int fNUnOrigins;
    int fNUnOriginsMult1;
    int fNUnOriginsMult2;
    int fNUnOriginsMultGT3;

    // Angle information
    int fNAngles;

    double fAngleFRANSScore;
    double fAngleFRANSDelta;
    double fAngleFRANSEta;
    double fAngleFRANSFitScore;
    double fAngleFRANSIota;

    double fAngleGap;
    int fAngleNHits;
    int fAngleNHitsTrack1;
    int fAngleNHitsTrack2;
    int fAngleMinNHits;
    int fAngleNHitsMainTrack;
    double fAngleLengthTrack1;
    double fAngleLengthTrack2;
    double fAngleLengthMainTrack;
    bool fAngleLongestIsMain;
    
    // Angle cleaness
    double fAngleCoveredArea;
    int fAngleDirtHits;
    double fAngleDirtHitsRatio;
    int fAngleDirtHitsWires;
    double fAngleDirtHitsWiresRatio;
    int fNFreeHits;
    int fNUnassociatedHits;
    int fNMaxDirtUnassociatedHits;
   
    // Kinematics
    double fAngleDecayContainedDiff;
    double fAngleOpeningAngle;
    double fAngleMainTrackOverlap;
    int fAnglePzSignMuon;
    int fAnglePzSignLambda;
    int fAnglePzSign;
    double fAngleGapOverlapWithAPAJuntion;

    // Calorimetry
    bool fAnglePassFit;
    double fAngleTwoLinesChi2;

    int fAngleNVertexHits;
    int fAngleNBulkHits;
    double fAngleVertexHitIntegralRatio;
    double fAngleVertexHitIntegralDifference;
    double fAngleVertexHitIntegralRelativeDifference;

    double fAngleTrackLength1;
    double fAngleTrackLength2;
    double fAngleTrackLengthRatio;
    
    double fAngleResidualRange1RMS;
    double fAngleResidualRange2RMS;
    double fAngleResidualRangeMinRMS;
    double fAngleResidualRangeMaxRMS;

    double fAngleResidualRange1AngleRMS;
    double fAngleResidualRange2AngleRMS;
    double fAngleResidualRangeMinAngleRMS;
    double fAngleResidualRangeMaxAngleRMS;

    double fAngleChargeRatioAverage;
    double fAngleChargeDifferenceAverage;
    double fAngleChargeRelativeDifferenceAverage;

    double fAngleChargeRatioIntegral;
    double fAngleChargeDifferenceIntegral;
    double fAngleChargeRelativeDifferenceIntegral;

    bool fAnglePassChargeFit;
    double fAngleBandOverlap;
    double fAngleBandCrossHits;
    double fAngleChargeRatioFit;
    double fAngleChargeDifferenceFit;
    double fAngleChargeRelativeDifferenceFit;

    // Calorimetry
    int fNTracks;
    int fNTracksLI;
    int fNTracksHI;
    double fKEHI;
    double fKELI;
    double fInvariantMass;
    double fOpeningAngle;
    double fKEDecayedMother;
    double fEDecayedMother;
    double fRecoGap;
    double fRecoBeta;
    double fRecoGamma;
    double fRecoTauLab;
    double fRecoTau;
    double fRecoDecayTransverseMomentum;
    double fRecoDecayLongitudinalAsymmetry;
    double fRecoDecayTransverseMomentumFromGap;
    double fRecoDecayLongitudinalAsymmetryFromGap;
    double fRecoDecayGapAngleDifference;

    // Final reco vertices
    double fRecoLeptonX;
    double fRecoLeptonY;
    double fRecoLeptonZ;
    double fRecoHyperonX;
    double fRecoHyperonY;
    double fRecoHyperonZ;

    // Reset all variables
    void ResetVars();

    // Print event information
    void PrintEventInfo();

};
}


#endif // TPC_LAMBDARECOVARIABLES_H