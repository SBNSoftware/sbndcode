#include <numeric>
#include "sbndcode/OpDetSim/DigiArapucaSBNDAlg.hh"
#include "cetlib/search_path.h"
#include "cetlib_except/exception.h"
#include "TH1F.h"
#include "TKey.h"   
#include "TCollection.h" 
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>

//------------------------------------------------------------------------------
//--- opdet::simarapucasbndAlg implementation
//------------------------------------------------------------------------------

namespace opdet {

  // Resolve a data file name: absolute paths are used as given; relative paths
  // are looked up in FW_SEARCH_PATH (sbnd_data, or files installed by sbndcode).
  static std::string resolveDataFile(const std::string& name) {
    if (name.empty() || name.front() == '/') return name;
    std::string fullpath;
    cet::search_path sp("FW_SEARCH_PATH");
    if (!sp.find_file(name, fullpath))
      throw cet::exception("DigiArapucaSBNDAlg")
        << "Cannot find '" << name << "' in FW_SEARCH_PATH\n";
    return fullpath;
  }

  static std::map<int, std::vector<int>> loadChannelMap(const std::string& path) {
  std::map<int, std::vector<int>> result;
  if (path.empty()) return result;
  boost::property_tree::ptree pt;
  boost::property_tree::read_json(resolveDataFile(path), pt);
  for (auto const& kv : pt) {
    int larsoft_ch = std::stoi(kv.first);
    auto const& value = kv.second;
    if (value.empty()) {
      // scalar: single DAQ channel
      result[larsoft_ch].push_back(value.get_value<int>());
    } else {
      // array: multiple DAQ channels
      for (auto const& item : value) {
        result[larsoft_ch].push_back(item.second.get_value<int>());
      }
    }
  }
  return result;
}

  DigiArapucaSBNDAlg::DigiArapucaSBNDAlg(ConfigurationParameters_t const& config)
    : fParams{config}
    , fSampling(fParams.frequency/ 1000.)
    , fADCSaturationHigh(fParams.SaturationHigh)
    , fADCSaturationLow (fParams.SaturationLow)
    , fEngine(fParams.engine)
    , fFlatGen(*fEngine)
    , fPoissonQGen(*fEngine)
    , fGaussQGen(*fEngine)
    , fExponentialGen(*fEngine)
  {
    for(auto& eff : fParams.XArapucaVUVEffVis)
        fXArapucaVUVEffVis.push_back(eff / fParams.larProp->ScintPreScale());
    for(auto& eff : fParams.XArapucaVUVEffVUV)
        fXArapucaVUVEffVUV.push_back(eff / fParams.larProp->ScintPreScale());
    for(auto& eff : fParams.XArapucaVISEff)
        fXArapucaVISEff.push_back(eff / fParams.larProp->ScintPreScale());

    for(size_t i = 0; i < fXArapucaVUVEffVUV.size(); i++) {
      if(fXArapucaVUVEffVUV[i] > 1.0001 || fXArapucaVUVEffVis[i] > 1.0001 || fXArapucaVISEff[i] > 1.0001)
        mf::LogWarning("DigiArapucaSBNDAlg")
          << "Quantum efficiency for model " << i
          << " seems too large! Check ScintPreScale: "
          << fParams.larProp->ScintPreScale();
    }

    std::string fname;
    cet::search_path sp("FW_SEARCH_PATH");
    sp.find_file(fParams.ArapucaDataFile, fname);
    TFile* file = TFile::Open(fname.c_str(), "READ");

    std::vector<double>* timeTPB_p;
    file->GetObject("timeTPB", timeTPB_p);
    fTimeTPB = std::make_unique<CLHEP::RandGeneral>
      (*fEngine, timeTPB_p->data(), timeTPB_p->size());

    std::vector<double>* TimeXArapucaVUV_p;
    file->GetObject("TimeXArapucaVUV", TimeXArapucaVUV_p);
    fTimeXArapucaVUV = std::make_unique<CLHEP::RandGeneral>
      (*fEngine, TimeXArapucaVUV_p->data(), TimeXArapucaVUV_p->size());

    size_t pulseSize = fParams.PulseLength * fSampling;
    size_t nChannels = fParams.nChannels;

    // APSAIA channel map: defines the type of each X-ARAPUCA channel (see IsArara)
    fApsaiaChMap = loadChannelMap(fParams.ApsaiaChannelMapFile);
    mf::LogInfo("DigiArapucaSBNDAlg")
      << "X-ARAPUCA type per channel: " << fApsaiaChMap.size() << " APSAIA channels in "
      << (fParams.ApsaiaChannelMapFile.empty() ? "(no map: using useAraraXA)" : fParams.ApsaiaChannelMapFile);
    for (auto const& [lch, daqs] : fApsaiaChMap)
      for (int daq : daqs)
        if (std::find(fParams.ApsaiaHSDaqChannels.begin(), fParams.ApsaiaHSDaqChannels.end(), daq)
            != fParams.ApsaiaHSDaqChannels.end())
          fApsaiaHSChannels.insert(lch);
    mf::LogInfo("DigiArapucaSBNDAlg")
      << "APSAIA: " << fApsaiaHSChannels.size() << " HS channels, "
      << fApsaiaChMap.size() - fApsaiaHSChannels.size() << " VE channels";

    fWaveformSP_Apsaia.resize(nChannels, std::vector<double>(pulseSize));
    fWaveformSP_Arara.resize(nChannels, std::vector<double>(pulseSize));

    // HD tool and ARARA HD templates are used by both SER models
    fPMTHDOpticalWaveformsPtr = art::make_tool<opdet::HDOpticalWaveform>(fParams.HDOpticalWaveformParams);
    fWaveformSP_Arara_HD.resize(nChannels);

    if(fParams.ArapucaSinglePEmodel) {

            // --- ARARA: try per-channel data-driven SER from Jorge, fall back to legacy ---

      TFile* fileArara = nullptr;
      TH1F* hFallbackArara = nullptr;
      bool useAraraData = false;

        if(!fParams.AraraDataFile.empty()) {
          fileArara = TFile::Open(resolveDataFile(fParams.AraraDataFile).c_str(), "READ");
          if(fileArara && !fileArara->IsZombie()) {
            // ARARA histograms live at the file root (no subdirectory, unlike APSAIA).
            // Use the first "SER_ch" histogram as fallback for missing channels.
            TIter next(fileArara->GetListOfKeys());
            TKey* key;
            while((key = (TKey*)next())) {
              std::string name = key->GetName();
              if(name.rfind("SER_ch", 0) == 0) {
                hFallbackArara = (TH1F*)fileArara->Get(name.c_str());
                if(hFallbackArara) { useAraraData = true; break; }
              }
            }
          }
          if(!useAraraData)
            mf::LogWarning("DigiArapucaSBNDAlg")
              << "ARARA data file specified but could not be opened: " << fParams.AraraDataFile
              << " -- falling back to legacy Daphne HD SER";
      }

        if(useAraraData) {
        // Load LArSoft channel -> Jorge ARARA DAQ channel mapping
          auto araraChMap = loadChannelMap(fParams.AraraChannelMapFile);
          mf::LogInfo("DigiArapucaSBNDAlg")
            << "Loaded ARARA channel map with " << araraChMap.size() << " entries";

          for(size_t ich = 0; ich < nChannels; ich++) {
            TH1F* hWvf = nullptr;
            int larsoft_ch = static_cast<int>(ich);
            if (araraChMap.count(larsoft_ch) && !araraChMap[larsoft_ch].empty()) {
              int daq_ch = araraChMap[larsoft_ch][0];  // ARARA is 1:1
              hWvf = (TH1F*)fileArara->Get(Form("SER_ch%d", daq_ch));
            }
            if(!hWvf) {
              mf::LogWarning("DigiArapucaSBNDAlg")
                << "No ARARA SER for LArSoft channel " << ich
                << " -- using fallback";
              hWvf = hFallbackArara;
            }
            fWaveformSP_Arara[ich].resize(hWvf->GetNbinsX());
            // No baseline subtraction: Jorge's ARARA SERs are already baseline-corrected.
            for(int ibin = 0; ibin < hWvf->GetNbinsX(); ibin++)
              fWaveformSP_Arara[ich][ibin] = hWvf->GetBinContent(ibin + 1);
            fPMTHDOpticalWaveformsPtr->produceSER_HD(fWaveformSP_Arara_HD[ich], fWaveformSP_Arara[ich]);
          }
          fileArara->Close();
        
      }
      else {
        // Fallback: legacy Daphne HD SER, same for all channels
        std::vector<double>* SinglePEVec_40ftCable_Arara;
        file->GetObject("SinglePEVec_40ftCable_Daphne_HD", SinglePEVec_40ftCable_Arara);
        for(size_t ich = 0; ich < nChannels; ich++) {
          fWaveformSP_Arara[ich] = *SinglePEVec_40ftCable_Arara;
          fPMTHDOpticalWaveformsPtr->produceSER_HD(fWaveformSP_Arara_HD[ich], fWaveformSP_Arara[ich]);
        }
      }
    mf::LogDebug("DigiArapucaSBNDAlg") << "HD wvfs size: " << fWaveformSP_Arara_HD[0][0].size();


    TFile* fileApsaia = TFile::Open(resolveDataFile(fParams.ApsaiaDataFile).c_str(), "READ");
    TDirectoryFile* dir = (TDirectoryFile*)fileApsaia->Get("callosana");
    TH1F* hFallback = (TH1F*)dir->Get("hAverageWaveform_1PE_0");

    // Load LArSoft channel -> Jorge APSAIA DAQ channel(s) mapping
    auto& apsaiaChMap = fApsaiaChMap;
    mf::LogInfo("DigiArapucaSBNDAlg")
      << "Loaded APSAIA channel map with " << apsaiaChMap.size() << " entries";

    for(size_t ich = 0; ich < nChannels; ich++) {
      TH1F* hWvf = nullptr;
      int larsoft_ch = static_cast<int>(ich);
      if (apsaiaChMap.count(larsoft_ch) && !apsaiaChMap[larsoft_ch].empty()) {
        // APSAIA has 2 Jorge DAQ channels per LArSoft channel (2 SiPM boards per sensor).
        // For now, use the first one. CALLOS histograms are indexed 0-31 by apsaia_channel,
        // so we need the DAQ -> apsaia_channel mapping. DAQ starts at 700, so apsaia_channel = daq_ch - 700.
        int daq_ch = apsaiaChMap[larsoft_ch][0];
        int apsaia_ch = daq_ch - 700;
        hWvf = (TH1F*)dir->Get(Form("hAverageWaveform_1PE_%d", apsaia_ch));
      }
      if(!hWvf) {
        mf::LogWarning("DigiArapucaSBNDAlg")
          << "No APSAIA SER for LArSoft channel " << ich
          << " -- using channel 0 as fallback";
        hWvf = hFallback;
      }
      fWaveformSP_Apsaia[ich].resize(hWvf->GetNbinsX());

      // Baseline subtraction (last 50 bins) — Jorge's APSAIA SERs are not baseline-corrected.
      double baseline = 0.0;
      int nBaseline = 50;
      int nBins = hWvf->GetNbinsX();
      for(int ibin = nBins - nBaseline; ibin < nBins; ibin++)
        baseline += hWvf->GetBinContent(ibin + 1);
      baseline /= nBaseline;

      for(int ibin = 0; ibin < nBins; ibin++)
        fWaveformSP_Apsaia[ich][ibin] = hWvf->GetBinContent(ibin + 1) - baseline;
    }
    fileApsaia->Close();
    }
    else {
      mf::LogDebug("DigiArapucaSBNDAlg") << " using ideal pe response";
      // ARARA uses the HD path: build the analytical pulse at HD sampling
      const double resHD = fParams.HDOpticalWaveformParams.get<double>("ResolutionIncrease");
      std::vector<double> pulseHD(static_cast<size_t>(pulseSize * resHD));
      Pulse1PE(pulseHD, fSampling * resHD);
      for(size_t ich = 0; ich < nChannels; ich++) {
        Pulse1PE(fWaveformSP_Apsaia[ich], fSampling);
        Pulse1PE(fWaveformSP_Arara[ich],  fSampling);
        fPMTHDOpticalWaveformsPtr->produceSER_HD(fWaveformSP_Arara_HD[ich], pulseHD);
      }
  }
    file->Close();
  }


  DigiArapucaSBNDAlg::~DigiArapucaSBNDAlg() {}


  void DigiArapucaSBNDAlg::ConstructWaveform(
    int ch,
    sim::SimPhotons const& simphotons,
    std::vector<short unsigned int>& waveform,
    std::string pdtype,
    bool is_Arara,
    bool is_Apsaia,
    double start_time,
    unsigned n_samples)
  {
    std::vector<double> waves(n_samples, fParams.Baseline);
    CreatePDWaveform(ch, simphotons, start_time, waves, pdtype, is_Arara, is_Apsaia);
    waveform = std::vector<short unsigned int>(waves.begin(), waves.end());
  }


  void DigiArapucaSBNDAlg::ConstructWaveformVUVXA(
    int ch,
    std::vector<short unsigned int>& waveform,
    std::unordered_map<int, sim::SimPhotons>& DirectPhotonsMap,
    std::unordered_map<int, sim::SimPhotons>& ReflectedPhotonsMap,
    double start_time,
    unsigned n_samples)
  {
    sim::SimPhotons auxphotons;
    bool is_Arara = IsArara(ch);
    int nCT = 1;
    size_t idx = is_Arara ? 2 : (IsApsaiaHS(ch) ? 0 : 1); // [0]=APSAIA-HS, [1]=APSAIA-VE, [2]=ARARA
    std::vector<double> wave(n_samples, fParams.Baseline);

    if(auto it{ DirectPhotonsMap.find(ch) }; it != std::end(DirectPhotonsMap))
      auxphotons = it->second;
    for(size_t j = 0; j < auxphotons.size(); j++) {
      if(fFlatGen.fire(1.0) < fXArapucaVUVEffVUV[idx]) {
        double tphoton = (fTimeXArapucaVUV->fire()) + auxphotons[j].Time - start_time;
        if(tphoton < 0.) continue;
        if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
        else nCT = 1;
        size_t timeBin    = std::floor(tphoton * fSampling);
        double timeBin_HD = tphoton * fSampling;
        size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
        if(timeBin < wave.size()) {
          if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
          else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
        }
      }
    }

    auxphotons = {};
    if(auto it{ ReflectedPhotonsMap.find(ch) }; it != std::end(ReflectedPhotonsMap))
      auxphotons = it->second;
    for(size_t j = 0; j < auxphotons.size(); j++) {
      if(fFlatGen.fire(1.0) < fXArapucaVUVEffVis[idx]) {
        double tphoton = auxphotons[j].Time + fTimeTPB->fire() - start_time;
        if(tphoton < 0.) continue;
        if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
        else nCT = 1;
        size_t timeBin    = std::floor(tphoton * fSampling);
        double timeBin_HD = tphoton * fSampling;
        size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
        if(timeBin < wave.size()) {
          if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
          else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
        }
      }
    }

    if(!is_Arara) AddDarkNoise(wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], fParams.CrossTalk[TypeIndex(ch)]);
    else          AddDarkNoise(wave, fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][0], fParams.CrossTalk[TypeIndex(ch)]);
    CreateSaturation(wave);
    waveform = std::vector<short unsigned int>(wave.begin(), wave.end());
  }


  void DigiArapucaSBNDAlg::ConstructWaveformLite(
    int ch,
    sim::SimPhotonsLite const& litesimphotons,
    std::vector<short unsigned int>& waveform,
    std::string pdtype,
    bool is_Arara,
    bool is_Apsaia,
    double start_time,
    unsigned n_samples)
  {
    std::vector<double> waves(n_samples, fParams.Baseline);
    std::map<int, int> const& photonMap = litesimphotons.DetectedPhotons;
    CreatePDWaveformLite(ch, photonMap, start_time, waves, pdtype, is_Arara, is_Apsaia);
    waveform = std::vector<short unsigned int>(waves.begin(), waves.end());
  }


  void DigiArapucaSBNDAlg::CreatePDWaveform(
    int ch,
    sim::SimPhotons const& simphotons,
    double t_min,
    std::vector<double>& wave,
    std::string pdtype,
    bool is_Arara,
    bool is_Apsaia)
  {
    int nCT = 1;
    size_t idx = is_Arara ? 2 : (IsApsaiaHS(ch) ? 0 : 1); // [0]=APSAIA-HS, [1]=APSAIA-VE, [2]=ARARA
    if(pdtype == "xarapuca_vuv") {
      for(size_t i = 0; i < simphotons.size(); i++) {
        if(fFlatGen.fire(1.0) < fXArapucaVUVEffVUV[idx]) {
          double tphoton = (fTimeXArapucaVUV->fire()) + simphotons[i].Time - t_min;
          if(tphoton < 0.) continue;
          if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
          else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
            else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
          }
        }
      }
    }
    else if(pdtype == "xarapuca_vis") {
      for(size_t i = 0; i < simphotons.size(); i++) {
        if(fFlatGen.fire(1.0) < fXArapucaVISEff[idx]) {
          double tphoton = fExponentialGen.fire(fParams.DecayTXArapucaVIS) + simphotons[i].Time - t_min + fTimeTPB->fire();
          if(tphoton < 0.) continue;
          if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
          else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
            else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
          }
        }
      }
    }
    else {
      throw cet::exception("DigiARAPUCASBNDAlg") << "Wrong pdtype: " << pdtype << std::endl;
    }
    if(fParams.BaselineRMS[TypeIndex(ch)] > 0.0) AddLineNoise(wave, fParams.BaselineRMS[TypeIndex(ch)]);
    if(fParams.DarkNoiseRate > 0.0) {
      if(!is_Arara) AddDarkNoise(wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], fParams.CrossTalk[TypeIndex(ch)]);
      else          AddDarkNoise(wave, fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][0], fParams.CrossTalk[TypeIndex(ch)]);
    }
    CreateSaturation(wave);
  }


  void DigiArapucaSBNDAlg::CreatePDWaveformLite(
    int ch,
    std::map<int, int> const& photonMap,
    double t_min,
    std::vector<double>& wave,
    std::string pdtype,
    bool is_Arara,
    bool is_Apsaia)
  {
    size_t idx = is_Arara ? 2 : (IsApsaiaHS(ch) ? 0 : 1); // [0]=APSAIA-HS, [1]=APSAIA-VE, [2]=ARARA
    if(pdtype == "xarapuca_vuv") {
      SinglePDWaveformCreatorLite(ch, fXArapucaVUVEffVUV[idx], fTimeXArapucaVUV, wave, photonMap, t_min, is_Arara, is_Apsaia);
    }
    else if(pdtype == "xarapuca_vis") {
      SinglePDWaveformCreatorLite(ch, fXArapucaVISEff[idx], wave, photonMap, t_min, is_Arara, is_Apsaia);
    }
    else {
      throw cet::exception("DigiARAPUCASBNDAlg") << "Wrong pdtype: " << pdtype << std::endl;
    }
    if(fParams.BaselineRMS[TypeIndex(ch)] > 0.0) AddLineNoise(wave, fParams.BaselineRMS[TypeIndex(ch)]);
    if(fParams.DarkNoiseRate > 0.0) {
      if(!is_Arara) AddDarkNoise(wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], fParams.CrossTalk[TypeIndex(ch)]);
      else          AddDarkNoise(wave, fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][0], fParams.CrossTalk[TypeIndex(ch)]);
    }
    CreateSaturation(wave);
  }


  void DigiArapucaSBNDAlg::ConstructWaveformLiteVUVXA(
    int ch,
    std::vector<short unsigned int>& waveform,
    std::unordered_map<int, sim::SimPhotonsLite>& DirectPhotonsMap,
    std::unordered_map<int, sim::SimPhotonsLite>& ReflectedPhotonsMap,
    double start_time,
    unsigned n_samples)
  {
    std::vector<double> wave(n_samples, fParams.Baseline);
    double meanPhotons;
    size_t acceptedPhotons;
    double tphoton;
    bool is_Arara = IsArara(ch);
    size_t idx = is_Arara ? 2 : (IsApsaiaHS(ch) ? 0 : 1); // [0]=APSAIA-HS, [1]=APSAIA-VE, [2]=ARARA

    if(auto it{ DirectPhotonsMap.find(ch) }; it != std::end(DirectPhotonsMap)) {
      for(auto& directPhotons : (it->second).DetectedPhotons) {
        meanPhotons = directPhotons.second * fXArapucaVUVEffVUV[idx];
        acceptedPhotons = fPoissonQGen.fire(meanPhotons);
        for(size_t i = 0; i < acceptedPhotons; i++) {
          tphoton = fTimeXArapucaVUV->fire();
          tphoton += directPhotons.first - start_time;
          if(tphoton < 0.) continue;
          int nCT = 1;
          if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
            else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
          }
        }
      }
    }

    if(auto it{ ReflectedPhotonsMap.find(ch) }; it != std::end(ReflectedPhotonsMap)) {
      for(auto& reflectedPhotons : (it->second).DetectedPhotons) {
        meanPhotons = reflectedPhotons.second * fXArapucaVUVEffVis[idx];
        acceptedPhotons = fPoissonQGen.fire(meanPhotons);
        for(size_t i = 0; i < acceptedPhotons; i++) {
          tphoton = fExponentialGen.fire(fParams.DecayTXArapucaVIS);
          tphoton += reflectedPhotons.first - start_time + fTimeTPB->fire();
          if(tphoton < 0.) continue;
          int nCT = 1;
          if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
            else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
          }
        }
      }
    }

    if(fParams.BaselineRMS[TypeIndex(ch)] > 0.0) AddLineNoise(wave, fParams.BaselineRMS[TypeIndex(ch)]);
    if(fParams.DarkNoiseRate > 0.0) {
      if(!is_Arara) AddDarkNoise(wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], fParams.CrossTalk[TypeIndex(ch)]);
      else          AddDarkNoise(wave, fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][0], fParams.CrossTalk[TypeIndex(ch)]);
    }
    CreateSaturation(wave);
    waveform = std::vector<short unsigned int>(wave.begin(), wave.end());
  }


  void DigiArapucaSBNDAlg::SinglePDWaveformCreatorLite(
    int ch,
    double effT,
    std::unique_ptr<CLHEP::RandGeneral>& timeHisto,
    std::vector<double>& wave,
    std::map<int, int> const& photonMap,
    double const& t_min,
    bool is_Arara,
    bool is_Apsaia)
  {
    double meanPhotons;
    size_t acceptedPhotons;
    double tphoton;
    for(auto const& photonMember : photonMap) {
      meanPhotons = photonMember.second * effT;
      acceptedPhotons = fPoissonQGen.fire(meanPhotons);
      for(size_t i = 0; i < acceptedPhotons; i++) {
        tphoton = timeHisto->fire();
        tphoton += photonMember.first - t_min;
        if(tphoton < 0.) continue;
        int nCT = 1;
        if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
        size_t timeBin    = std::floor(tphoton * fSampling);
        double timeBin_HD = tphoton * fSampling;
        size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
        if(timeBin < wave.size()) {
          if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
          else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
        }
      }
    }
  }


  void DigiArapucaSBNDAlg::SinglePDWaveformCreatorLite(
    int ch,
    double effT,
    std::vector<double>& wave,
    std::map<int, int> const& photonMap,
    double const& t_min,
    bool is_Arara,
    bool is_Apsaia)
  {
    double meanPhotons;
    size_t acceptedPhotons;
    double tphoton;
    int nCT;
    for(auto const& photonMember : photonMap) {
      meanPhotons = photonMember.second * effT;
      acceptedPhotons = fPoissonQGen.fire(meanPhotons);
      for(size_t i = 0; i < acceptedPhotons; i++) {
        tphoton = fExponentialGen.fire(fParams.DecayTXArapucaVIS);
        tphoton += photonMember.first - t_min + fTimeTPB->fire();
        if(tphoton < 0.) continue;
        if(fParams.CrossTalk[TypeIndex(ch)] > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk[TypeIndex(ch)]) nCT = 2;
        else nCT = 1;
        size_t timeBin    = std::floor(tphoton * fSampling);
        double timeBin_HD = tphoton * fSampling;
        size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
        if(timeBin < wave.size()) {
          if(!is_Arara) AddSPE(timeBin, wave, fWaveformSP_Apsaia[std::min((size_t)ch, fWaveformSP_Apsaia.size()-1)], nCT);
          else          AddSPE(timeBin, wave, (std::vector<double>)(fWaveformSP_Arara_HD[std::min((size_t)ch, fWaveformSP_Arara_HD.size()-1)][wvf_shift]), nCT);
        }
      }
    }
  }


  void DigiArapucaSBNDAlg::Pulse1PE(std::vector<double>& fWaveformSP, const double sampling)
  {
    double constT1 = fParams.MeanAmplitude;
    for(size_t i = 0; i < fWaveformSP.size(); i++) {
      double time = static_cast<double>(i) / sampling;
      if(time < fParams.PeakTime) fWaveformSP[i] = constT1 * std::exp((time - fParams.PeakTime) / fParams.RiseTime);
      else                        fWaveformSP[i] = constT1 * std::exp(-(time - fParams.PeakTime) / fParams.FallTime);
    }
  }

  void DigiArapucaSBNDAlg::AddSPE(
    const size_t time_bin,
    std::vector<double>& wave,
    const std::vector<double>& fWaveformSP,
    const int nphotons)
  {     
    size_t max = time_bin + fWaveformSP.size() < wave.size() ? time_bin + fWaveformSP.size() : wave.size();
    auto min_it = std::next(wave.begin(), time_bin);
    auto max_it = std::next(wave.begin(), max);
    double nphotons_aux = nphotons;
    if(fParams.MakeAmpFluctuations) nphotons_aux = fGaussQGen.fire(nphotons, std::sqrt(nphotons) * fParams.AmpFluctuation);
    std::transform(min_it, max_it, fWaveformSP.begin(), min_it,
                   [nphotons_aux](double w, double ws) -> double { return w + ws * nphotons_aux; });
  }

  void DigiArapucaSBNDAlg::CreateSaturation(std::vector<double>& wave)
  {
    std::replace_if(wave.begin(), wave.end(), [&](auto w){ return w > fADCSaturationHigh; }, fADCSaturationHigh);
    std::replace_if(wave.begin(), wave.end(), [&](auto w){ return w < fADCSaturationLow;  }, fADCSaturationLow);
  }

  void DigiArapucaSBNDAlg::AddLineNoise(std::vector<double>& wave, double rms)
  {
    std::transform(wave.begin(), wave.end(), wave.begin(),
                   [this, rms](double w) -> double { return w + fGaussQGen.fire(0., rms); });
  }

  void DigiArapucaSBNDAlg::AddDarkNoise(std::vector<double>& wave, std::vector<double>& WaveformSP, double crossTalk)
  {
    int nCT;
    double mean = 1000000000.0 / fParams.DarkNoiseRate;
    double darkNoiseTime = fExponentialGen.fire(mean);
    while(darkNoiseTime < wave.size()) {
      size_t timeBin = std::round(darkNoiseTime);
      if(crossTalk > 0.0 && fFlatGen.fire(1.0) < crossTalk) nCT = 2;
      else nCT = 1;
      if(timeBin < wave.size()) AddSPE(timeBin, wave, WaveformSP, nCT);
      darkNoiseTime += fExponentialGen.fire(mean);
    }
  }

  double DigiArapucaSBNDAlg::FindMinimumTime(sim::SimPhotons const& simphotons)
  {
    double t_min = 1e15;
    for(size_t i = 0; i < simphotons.size(); i++) {
      if(simphotons[i].Time < t_min) t_min = simphotons[i].Time;
    }
    return t_min;
  }

  double DigiArapucaSBNDAlg::FindMinimumTimeLite(std::map<int, int> const& photonMap)
  {
    for(auto const& mapMember : photonMap) {
      if(mapMember.second != 0) return (double)mapMember.first;
    }
    return 1e5;
  }


  DigiArapucaSBNDAlgMaker::DigiArapucaSBNDAlgMaker(Config const& config)
  {
    fBaseConfig.Baseline              = config.baseline();
    fBaseConfig.SaturationHigh        = config.saturationHigh();
    fBaseConfig.SaturationLow         = config.saturationLow();
    fBaseConfig.UseAraraXA            = config.useAraraXA();
    fBaseConfig.UseApsaiaXA           = config.useApsaiaXA();
    


    for(size_t i = 0; i < 3; i++)
      fBaseConfig.XArapucaVUVEffVis.push_back(config.xArapucaVUVEffVis(i));
    for(size_t i = 0; i < 3; i++)
      fBaseConfig.XArapucaVUVEffVUV.push_back(config.xArapucaVUVEffVUV(i));
    for(size_t i = 0; i < 3; i++)
      fBaseConfig.XArapucaVISEff.push_back(config.xArapucaVISEff(i));

    fBaseConfig.RiseTime              = config.riseTime();
    fBaseConfig.FallTime              = config.fallTime();
    fBaseConfig.MeanAmplitude         = config.meanAmplitude();
    fBaseConfig.DarkNoiseRate         = config.darkNoiseRate();
    fBaseConfig.PulseLength           = config.pulseLength();
    fBaseConfig.PeakTime              = config.peakTime();
    fBaseConfig.DecayTXArapucaVIS     = config.decayTXArapucaVIS();
    fBaseConfig.ArapucaFrequency      = config.arapucaFrequency();
    fBaseConfig.ArapucaDataFile       = config.arapucaDataFile();
    fBaseConfig.ApsaiaDataFile        = config.apsaiaDataFile();
    fBaseConfig.AraraDataFile         = config.araraDataFile();
    fBaseConfig.ApsaiaChannelMapFile  = config.apsaiaChannelMapFile();
    fBaseConfig.AraraChannelMapFile   = config.araraChannelMapFile();
    fBaseConfig.ApsaiaHSDaqChannels   = config.apsaiaHSDaqChannels();
    fBaseConfig.ArapucaSinglePEmodel  = config.ArapucasinglePEmodel();
    fBaseConfig.MakeAmpFluctuations   = config.makeAmpFluctuations();
    fBaseConfig.AmpFluctuation        = config.ampFluctuation();
    fBaseConfig.nChannels             = config.nChannels();
    fBaseConfig.BaselineRMS.clear();
    for(size_t i = 0; i < 3; i++)
      fBaseConfig.BaselineRMS.push_back(config.baselineRMS(i));
    fBaseConfig.CrossTalk.clear();
    for(size_t i = 0; i < 3; i++)
      fBaseConfig.CrossTalk.push_back(config.crossTalk(i));
    config.hdOpticalWaveformParams.get_if_present(fBaseConfig.HDOpticalWaveformParams);
  }

  std::unique_ptr<DigiArapucaSBNDAlg> DigiArapucaSBNDAlgMaker::operator()(
    detinfo::LArProperties const& larProp,
    detinfo::DetectorClocksData const& clockData,
    CLHEP::HepRandomEngine* engine) const
  {
    auto params = fBaseConfig;
    params.larProp  = &larProp;
    params.frequency = fBaseConfig.ArapucaFrequency; 
    params.engine   = engine;
    return std::make_unique<DigiArapucaSBNDAlg>(params);
  }

} // namespace opdet