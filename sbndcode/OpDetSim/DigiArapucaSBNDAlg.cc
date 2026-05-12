#include "sbndcode/OpDetSim/DigiArapucaSBNDAlg.hh"

//------------------------------------------------------------------------------
//--- opdet::simarapucasbndAlg implementation
//------------------------------------------------------------------------------

namespace opdet {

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
    //Note: TPB time now implemented at digitization module for both coated pmts and (x)arapucas
    //OpDetSim/digi_arapuca_sbnd.root updated in sbnd_data (now including the TPB times vector)

    // TPB emission time histogram for visible (x)arapucas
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

   fWaveformSP_Apsaia.resize(nChannels, std::vector<double>(pulseSize)); 
   fWaveformSP_Arara.resize(nChannels, std::vector<double>(pulseSize));   
    
  
  if(fParams.ArapucaSinglePEmodel) {
    mf::LogDebug("DigiArapucaSBNDAlg") << " using testbench pe response";

    // --- APSAIA: load per-channel SER from data (Jorge Romeo, CALLOS analysis) ---
    TFile* fileApsaia = TFile::Open(fParams.ArapucaDataFile.c_str(), "READ");
    TDirectoryFile* dir = (TDirectoryFile*)fileApsaia->Get("callosana");
    // Get fallback waveform (channel 0) for channels not yet available in data
    TH1F* hFallback = (TH1F*)dir->Get("hAverageWaveform_1PE_0");
    for(size_t ich = 0; ich < nChannels; ich++) {
      TH1F* hWvf = (TH1F*)dir->Get(Form("hAverageWaveform_1PE_%zu", ich));
      if(!hWvf) {
        mf::LogWarning("DigiArapucaSBNDAlg")
          << "SER waveform not found for APSAIA channel " << ich
          << " -- using channel 0 as fallback";
        hWvf = hFallback;
      }
      // TODO: normalize by Peak_1PE_ch_{ch}->GetEntries() once Jorge provides the file
      fWaveformSP_Apsaia[ich].resize(hWvf->GetNbinsX());
      for(int ibin = 0; ibin < hWvf->GetNbinsX(); ibin++)
        fWaveformSP_Apsaia[ich][ibin] = hWvf->GetBinContent(ibin + 1);
    }
    fileApsaia->Close();

    // --- ARARA: use DAPHNE response as placeholder (to be updated) ---
    TFile* fileArara = TFile::Open(fname.c_str(), "READ");
    std::vector<double>* SinglePEVec_40ftCable_Arara;
    fileArara->GetObject("SinglePEVec_40ftCable_Arara_HD", SinglePEVec_40ftCable_Arara);
    fPMTHDOpticalWaveformsPtr = art::make_tool<opdet::HDOpticalWaveform>(fParams.HDOpticalWaveformParams);
    fWaveformSP_Arara_HD.resize(nChannels);
    for(size_t ich = 0; ich < nChannels; ich++) {
      fWaveformSP_Arara[ich] = *SinglePEVec_40ftCable_Arara;
      fPMTHDOpticalWaveformsPtr->produceSER_HD(fWaveformSP_Arara_HD[ich], fWaveformSP_Arara[ich]);
    }
    mf::LogDebug("DigiArapucaSBNDAlg") << "HD wvfs size: " << fWaveformSP_Arara_HD[0][0].size();
    fileArara->Close();
  }
  else {
    mf::LogDebug("DigiArapucaSBNDAlg") << " using ideal pe response";
    for(size_t ich = 0; ich < nChannels; ich++) {
      Pulse1PE(fWaveformSP_Apsaia[ich], fSampling);
      Pulse1PE(fWaveformSP_Arara[ich],  fSampling);
    }
  }
} // end constructor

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
    waveform = std::vector<short unsigned int> (waves.begin(), waves.end());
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
    bool is_Arara = fParams.UseAraraXA;
    bool is_Apsaia = fParams.UseApsaiaXA; // for now ~rnatieli
    int nCT = 1;
    std::vector<double> wave(n_samples, fParams.Baseline);
    
    

    if(auto it{ DirectPhotonsMap.find(ch) }; it != std::end(DirectPhotonsMap) )
    {auxphotons = it->second;}
    for(size_t j = 0; j < auxphotons.size(); j++) //auxphotons is direct light
    {
      if(fFlatGen.fire(1.0) < fXArapucaVUVEffVUV[idx]) {
          double tphoton = (fTimeXArapucaVUV->fire()) + auxphotons[j].Time - start_time;
          if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
          if(fParams.CrossTalk > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
          else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
            }
            else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
          }
        }
    }
        //Reflected light
    if(auto it{ ReflectedPhotonsMap.find(ch) }; it != std::end(ReflectedPhotonsMap) )
    {auxphotons = it->second;}
    for(size_t j = 0; j < auxphotons.size(); j++) //auxphotons is direct light
    {
      if(fFlatGen.fire(1.0) < fXArapucaVUVEffVis[idx]){
          double tphoton = auxphotons[j].Time + fTimeTPB->fire() - start_time;
          if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
          if(fParams.CrossTalk > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
          else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
            }
            else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
          }
        }
    }

    if (!is_Arara) AddDarkNoise(wave,fWaveformSP_Apsaia[ch]);
    else            AddDarkNoise(wave,fWaveformSP_Arara_HD[ch][0]);
    CreateSaturation(wave);

    waveform = std::vector<short unsigned int> (wave.begin(), wave.end());
  }


  void DigiArapucaSBNDAlg::ConstructWaveformLite(
    int ch,
    sim::SimPhotonsLite const& litesimphotons,
    std::vector<short unsigned int>& waveform,
    std::string pdtype,
    bool is_Arara,
    double start_time,
    unsigned n_samples)
  {
    std::vector<double> waves(n_samples, fParams.Baseline);
    std::map<int, int> const& photonMap = litesimphotons.DetectedPhotons;
    CreatePDWaveformLite(ch,photonMap, start_time, waves, pdtype,is_Arara);
    // std::ofstream ofs("True_PE.log",std::ofstream::out | std::ofstream::app);
    // ofs<<ch<<"\t"<<P_truth<<std::endl;
    // ofs.close();
    // P_truth=0;
    waveform = std::vector<short unsigned int> (waves.begin(), waves.end());
  }


  void DigiArapucaSBNDAlg::CreatePDWaveform(
    sim::SimPhotons const& simphotons,
    double t_min,
    std::vector<double>& wave,
    std::string pdtype,
    bool is_Arara
    int ch)
  {
    int nCT = 1;
    size_t idx = is_Arara ? 2 : 0;
    if(pdtype == "xarapuca_vuv") {
      for(size_t i = 0; i < simphotons.size(); i++) {
        if(fFlatGen.fire(1.0) < fXArapucaVUVEffVUV[idx]) {
          double tphoton = (fTimeXArapucaVUV->fire()) + simphotons[i].Time - t_min;
          if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
          if(fParams.CrossTalk > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
          else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
            }
            else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
          }
        }
      }
    }
    else if(pdtype == "xarapuca_vis") {
      for(size_t i = 0; i < simphotons.size(); i++) {
        if(fFlatGen.fire(1.0) < fXArapucaVISEff[idx]) {
          double tphoton = fExponentialGen.fire(fParams.DecayTXArapucaVIS) + simphotons[i].Time - t_min + fTimeTPB->fire();
          if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
          if(fParams.CrossTalk > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
          else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
            }
            else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);
            }
          }
        }
      }
    }
    else{
      throw cet::exception("DigiARAPUCASBNDAlg") << "Wrong pdtype: " << pdtype << std::endl;
    }
    if(fParams.BaselineRMS > 0.0) AddLineNoise(wave);
    if(fParams.DarkNoiseRate > 0.0)
    {
      if (!is_Arara) AddDarkNoise(wave,fWaveformSP_Apsaia[ch]);
      else            AddDarkNoise(wave,fWaveformSP_Arara_HD[ch][0]);
    } 
    CreateSaturation(wave);
  }


  void DigiArapucaSBNDAlg::CreatePDWaveformLite(
    std::map<int, int> const& photonMap,
    double t_min,
    std::vector<double>& wave,
    std::string pdtype,
    bool is_Arara,
    int ch)
  { 
    size_t idx = is_Arara ? 2 : 0;
    if(pdtype == "xarapuca_vuv"){
      SinglePDWaveformCreatorLite(ch, fXArapucaVUVEffVUV[idx], fTimeXArapucaVUV, wave, photonMap, t_min, is_Arara);
    }
    else if(pdtype == "xarapuca_vis"){
      // creating the waveforms for xarapuca_vis is different than the rest
      // so there's an overload for that which lacks the timeHisto
      SinglePDWaveformCreatorLite(ch, fXArapucaVISEff[idx], wave, photonMap, t_min, is_Arara);
    }
    else{
      throw cet::exception("DigiARAPUCASBNDAlg") << "Wrong pdtype: " << pdtype << std::endl;
    }
    if(fParams.BaselineRMS > 0.0) AddLineNoise(wave);
    if(fParams.DarkNoiseRate > 0.0)
    {
      if (!is_Arara) AddDarkNoise(wave,fWaveformSP_Apsaia[ch]);
      else            AddDarkNoise(wave,fWaveformSP_Arara_HD[ch][0]);
    } 

    CreateSaturation(wave);
  }

  void DigiArapucaSBNDAlg::ConstructWaveformLiteVUVXA(
    int ch,
    std::vector<short unsigned int>& waveform,
    std::unordered_map<int, sim::SimPhotonsLite>& DirectPhotonsMap,
    std::unordered_map<int, sim::SimPhotonsLite>& ReflectedPhotonsMap,
    double start_time,
    unsigned n_samples,
    int ch
    )
  {
    std::vector<double> wave(n_samples, fParams.Baseline);
    double meanPhotons;
    size_t acceptedPhotons;
    double tphoton;
    bool is_Arara = fParams.UseAraraXA; //quick fix
    bool is_Apsaia = fParams.UseApsaiaXA;

    size_t idx = is_Arara ? 2 : 0; 
    // direct light
    if ( auto it{ DirectPhotonsMap.find(ch) }; it != std::end(DirectPhotonsMap) ){
      for (auto& directPhotons : (it->second).DetectedPhotons) {
        // (1-accepted_photons) doesn't introduce some bias
        meanPhotons = directPhotons.second*fXArapucaVUVEffVUV[idx];
        acceptedPhotons = fPoissonQGen.fire(meanPhotons);
        for(size_t i = 0; i < acceptedPhotons; i++) {
          tphoton = fTimeXArapucaVUV->fire();
          tphoton += directPhotons.first - start_time;
          if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
          int nCT=1;
          if(fParams.CrossTalk > 0.0 &&
              fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
            size_t timeBin    = std::floor(tphoton * fSampling);
            double timeBin_HD = tphoton * fSampling;
            size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
            if(timeBin < wave.size()) {
              // P_truth=P_truth+nCT;
              if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
              }
              else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
            }
          }
        }
    }

    // reflected light
    if ( auto it{ ReflectedPhotonsMap.find(ch) }; it != std::end(ReflectedPhotonsMap) ){
      for (auto& reflectedPhotons : (it->second).DetectedPhotons) {
        meanPhotons = reflectedPhotons.second*fXArapucaVUVEffVis[idx];
        acceptedPhotons = fPoissonQGen.fire(meanPhotons);
        for(size_t i = 0; i < acceptedPhotons; i++) {
          tphoton = fExponentialGen.fire(fParams.DecayTXArapucaVIS);
          tphoton += reflectedPhotons.first - start_time + fTimeTPB->fire();
          if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
          int nCT=1;
          if(fParams.CrossTalk > 0.0 &&
              fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
            size_t timeBin    = std::floor(tphoton * fSampling);
            double timeBin_HD = tphoton * fSampling;
            size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
            if(timeBin < wave.size()) {
              // P_truth=P_truth+nCT;
              if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
              }
              else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
            }
          }
      }
    }
    

    if(fParams.BaselineRMS > 0.0) AddLineNoise(wave);
    if(fParams.DarkNoiseRate > 0.0) AddDarkNoise(wave,fWaveformSP_Arara_HD[ch][0]);
    CreateSaturation(wave);
    waveform = std::vector<short unsigned int> (wave.begin(), wave.end());

  }

  void DigiArapucaSBNDAlg::SinglePDWaveformCreatorLite(
    double effT,
    std::unique_ptr<CLHEP::RandGeneral>& timeHisto,
    std::vector<double>& wave,
    std::map<int, int> const& photonMap,
    double const& t_min,
    bool is_Arara,
    int ch
    )
  {
    // TODO: check that this new approach of not using the last
    // (1-accepted_photons) doesn't introduce some bias
    double meanPhotons;
    size_t acceptedPhotons;
    double tphoton;
    for (auto const& photonMember : photonMap) {
      // TODO: check that this new approach of not using the last
      // (1-accepted_photons) doesn't introduce some bias
      meanPhotons = photonMember.second*effT;
      acceptedPhotons = fPoissonQGen.fire(meanPhotons);
      for(size_t i = 0; i < acceptedPhotons; i++) {
        tphoton = timeHisto->fire();
        tphoton += photonMember.first - t_min;
        if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
        int nCT=1;
        if(fParams.CrossTalk > 0.0 &&
           fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            // P_truth=P_truth+nCT;
            if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
            }
            else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
          }
      }
    }
  }


  void DigiArapucaSBNDAlg::SinglePDWaveformCreatorLite(
    double effT,
    std::vector<double>& wave,
    std::map<int, int> const& photonMap,
    double const& t_min,
    bool is_Arara
    )
  {
    double meanPhotons;
    size_t acceptedPhotons;
    double tphoton;
    int nCT;
    for (auto const& photonMember : photonMap) {
      // TODO: check that this new approach of not using the last
      // (1-accepted_photons) doesn't introduce some bias
      meanPhotons = photonMember.second*effT;
      acceptedPhotons = fPoissonQGen.fire(meanPhotons);
      for(size_t i = 0; i < acceptedPhotons; i++) {
        tphoton = fExponentialGen.fire(fParams.DecayTXArapucaVIS);
        tphoton += photonMember.first - t_min + fTimeTPB->fire();
        if(tphoton < 0.) continue; // discard if it didn't made it to the acquisition
        if(fParams.CrossTalk > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
        else nCT = 1;
          size_t timeBin    = std::floor(tphoton * fSampling);
          double timeBin_HD = tphoton * fSampling;
          size_t wvf_shift  = fPMTHDOpticalWaveformsPtr->TimeBinShift(timeBin_HD);
          if(timeBin < wave.size()) {
            // P_truth=P_truth+nCT;
            if (!is_Arara) {AddSPE(timeBin, wave, fWaveformSP_Apsaia[ch], nCT);
            }
            else{ AddSPE(timeBin, wave, (std::vector<double>) (fWaveformSP_Arara_HD[ch][wvf_shift]), nCT);}
          }
      }
    }
  }

  //Ideal single pulse waveform, same shape for both electronics (not realistic: different capacitances, ...) 
  void DigiArapucaSBNDAlg::Pulse1PE(std::vector<double>& fWaveformSP, const double sampling)//TODO: use only one Pulse1PE functions for both electronics ~rodrigoa
  {
    double constT1 = fParams.MeanAmplitude;
    for(size_t i = 0; i<fWaveformSP.size(); i++) {
      double time = static_cast<double>(i) / sampling;
      if (time < fParams.PeakTime) fWaveformSP[i] = constT1 * std::exp((time - fParams.PeakTime) / fParams.RiseTime);
      else fWaveformSP[i] = constT1 * std::exp(-(time - fParams.PeakTime) / fParams.FallTime);
    }
  }
  
  void DigiArapucaSBNDAlg::AddSPE(
    const size_t time_bin,
    std::vector<double>& wave,
    const std::vector<double>& fWaveformSP,
    const int nphotons) //adding single pulse //TODO: use only one function, use pulsize and fWaveformSP as arguments instead ~rodrigoa
  {
    // if(time_bin > wave.size()) return;
    size_t max = time_bin + fWaveformSP.size() < wave.size() ? time_bin + fWaveformSP.size() : wave.size();
    auto min_it = std::next(wave.begin(), time_bin);
    auto max_it = std::next(wave.begin(), max);

    double nphotons_aux= nphotons;
    if(fParams.MakeAmpFluctuations) nphotons_aux = fGaussQGen.fire(nphotons, std::sqrt(nphotons) * fParams.AmpFluctuation);

    std::transform(min_it, max_it,
                   fWaveformSP.begin(), min_it,
                   [nphotons_aux](double w, double ws) -> double {
                     return w + ws*nphotons_aux  ; });
  }

  void DigiArapucaSBNDAlg::CreateSaturation(std::vector<double>& wave)
  {
    std::replace_if(wave.begin(), wave.end(),
                    [&](auto w){return w > fADCSaturationHigh;}, fADCSaturationHigh);

    std::replace_if(wave.begin(), wave.end(),
                    [&](auto w){return w < fADCSaturationLow;}, fADCSaturationLow);
  }


  void DigiArapucaSBNDAlg::AddLineNoise(std::vector< double >& wave)
  {
    // TODO: after running the profiler I can see that this is where
    // most cycles are being used.  Potentially some improvement could
    // be achieved with the below code but the array dynamic allocation
    // is not helping. The function would need to have it passed.
    // ~icaza
    //
    // double *array = new double[wave.size()]();
    // CLHEP::RandGaussQ::shootArray(fEngine, wave.size(), array, 0, fParams.BaselineRMS);
    // for(size_t i = 0; i<wave.size(); i++) {
    //   wave[i] += array[i];
    // }
    // delete array;
    //
    std::transform(wave.begin(), wave.end(), wave.begin(),
                   [this](double w) -> double {
                     return w + fGaussQGen.fire(0., fParams.BaselineRMS) ; });
  }


  void DigiArapucaSBNDAlg::AddDarkNoise(std::vector<double>& wave,std::vector<double>& WaveformSP)
  {
    int nCT;
    // Multiply by 10^9 since fDarkNoiseRate is in Hz (conversion from s to ns)
    double mean = 1000000000.0 / fParams.DarkNoiseRate;
    double darkNoiseTime = fExponentialGen.fire(mean);
    while(darkNoiseTime < wave.size()) {
      size_t timeBin = std::round(darkNoiseTime);
      if(fParams.CrossTalk > 0.0 && fFlatGen.fire(1.0) < fParams.CrossTalk) nCT = 2;
      else nCT = 1;
      if(timeBin < wave.size()) AddSPE(timeBin, wave, WaveformSP, nCT);
      // Find next time to add dark noise
      darkNoiseTime += fExponentialGen.fire(mean);
    }//while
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
    for (auto const& mapMember : photonMap) {
      if(mapMember.second != 0) return (double)mapMember.first;
    }
    return 1e5;
  }


  // -----------------------------------------------------------------------------
  // // ---  opdet::DigiArapucaSBNDAlgMaker
  // // -----------------------------------------------------------------------------
  DigiArapucaSBNDAlgMaker::DigiArapucaSBNDAlgMaker
  (Config const& config)
  {
    // settings
    fBaseConfig.Baseline              = config.baseline();
    fBaseConfig.SaturationHigh        = config.saturationHigh();
    fBaseConfig.SaturationLow         = config.saturationLow ();
    fBaseConfig.XArapucaVUVEffVis     = config.xArapucaVUVEffVis();
    fBaseConfig.XArapucaVUVEffVUV     = config.xArapucaVUVEffVUV();
    fBaseConfig.XArapucaVISEff        = config.xArapucaVISEff();
    fBaseConfig.RiseTime              = config.riseTime();
    fBaseConfig.FallTime              = config.fallTime();
    fBaseConfig.MeanAmplitude         = config.meanAmplitude();
    fBaseConfig.DarkNoiseRate         = config.darkNoiseRate();
    fBaseConfig.BaselineRMS           = config.baselineRMS();
    fBaseConfig.CrossTalk             = config.crossTalk();
    fBaseConfig.PulseLength           = config.pulseLength();
    fBaseConfig.PeakTime              = config.peakTime();
    fBaseConfig.DecayTXArapucaVIS     = config.decayTXArapucaVIS();
    fBaseConfig.ArapucaDataFile       = config.arapucaDataFile();
    fBaseConfig.ArapucaSinglePEmodel  = config.ArapucasinglePEmodel();
    fBaseConfig.MakeAmpFluctuations   = config.makeAmpFluctuations();
    fBaseConfig.AmpFluctuation        = config.ampFluctuation();
    fBaseConfig.nChannels             = config.nChannels();
    config.hdOpticalWaveformParams.get_if_present(fBaseConfig.HDOpticalWaveformParams);
  }

  std::unique_ptr<DigiArapucaSBNDAlg> DigiArapucaSBNDAlgMaker::operator()(
    detinfo::LArProperties const& larProp,
    detinfo::DetectorClocksData const& clockData,
    CLHEP::HepRandomEngine* engine
    ) const
  {
    // set the configuration
    auto params = fBaseConfig;

    // set up parameters
    params.larProp = &larProp;
    params.frequency = clockData.OpticalClock().Frequency();
    params.engine = engine;

    return std::make_unique<DigiArapucaSBNDAlg>(params);
  } // DigiArapucaSBNDAlgMaker::create()

}