#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"

#include "lardataobj/RecoBase/OpHit.h"
#include "art_root_io/TFileService.h"
#include "TH1F.h"

#include <vector>
#include <string>
#include <unordered_map>

namespace sbnd {

class OpHitPeakByChannel : public art::EDAnalyzer {
public:
  explicit OpHitPeakByChannel(fhicl::ParameterSet const& p);
  void analyze(art::Event const& e) override;

private:
  art::InputTag fOpHitTag;
  std::string   fVariable;   // "pe" ou "amp"
  int           fNBins;
  double        fXMin;
  double        fXMax;

  std::unordered_map<int, TH1F*> fH; // canal -> hist
};

OpHitPeakByChannel::OpHitPeakByChannel(fhicl::ParameterSet const& p)
  : EDAnalyzer(p)
  , fOpHitTag(p.get<art::InputTag>("opHitTag", art::InputTag{"ophitpmt"}))
  , fVariable(p.get<std::string>("variable", "pe"))
  , fNBins(p.get<int>("nBins", 240))
  , fXMin(p.get<double>("xMin", 0.0))
  , fXMax(p.get<double>("xMax", 12.0))
{}

void OpHitPeakByChannel::analyze(art::Event const& e)
{
  auto const& hits = *e.getValidHandle<std::vector<recob::OpHit>>(fOpHitTag);
  art::ServiceHandle<art::TFileService> tfs;

  for (auto const& hit : hits) {
    const int ch = (int)hit.OpChannel();

    // cria hist do canal só na primeira vez que ele aparece
    auto it = fH.find(ch);
    if (it == fH.end()) {
      std::string name  = "h_" + fVariable + "_ch" + std::to_string(ch);
      std::string xtitle = (fVariable == "pe") ? "PE" : "Amplitude [ADC]";
      std::string title = name + ";" + xtitle + ";Entries";

      TH1F* h = tfs->make<TH1F>(name.c_str(), title.c_str(), fNBins, fXMin, fXMax);
      it = fH.emplace(ch, h).first;
    }

    double x = 0.0;
    if (fVariable == "pe") x = hit.PE();
    else                   x = hit.Amplitude();

    it->second->Fill(x);
  }
}

} // namespace sbnd

DEFINE_ART_MODULE(sbnd::OpHitPeakByChannel)

