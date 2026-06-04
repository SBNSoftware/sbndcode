////////////////////////////////////////////////////////////////////////
// SinglePESource: injects exactly 1 photon into one XA channel per event.
// Purpose: validate the SER implementation in DigiArapucaSBNDAlg.
//
// Usage in FHiCL:
//   generator: {
//     module_type: "SinglePESource"
//     Channel:     0       # target channel (or -1 to scan all)
//     PhotonTime:  500     # arrival time in ns
//     NChannels:   312     # total PD channels
//   }
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "lardataobj/Simulation/SimPhotons.h"

#include <memory>
#include <vector>

namespace opdet {

class SinglePESource : public art::EDProducer {
public:
  explicit SinglePESource(fhicl::ParameterSet const& p);
  void produce(art::Event& e) override;

private:
  int fChannel;
  int fPhotonTime;
  int fNChannels;
};

SinglePESource::SinglePESource(fhicl::ParameterSet const& p)
  : EDProducer{p}
  , fChannel(p.get<int>("Channel", 0))
  , fPhotonTime(p.get<int>("PhotonTime", 500))
  , fNChannels(p.get<int>("NChannels", 312))
{
  produces<std::vector<sim::SimPhotonsLite>>();
  produces<std::vector<sim::SimPhotonsLite>>("Reflected");
}
void SinglePESource::produce(art::Event& e)
{
  auto photons   = std::make_unique<std::vector<sim::SimPhotonsLite>>();
  auto reflected = std::make_unique<std::vector<sim::SimPhotonsLite>>();

  int target = (fChannel >= 0) ? fChannel : (e.event() % fNChannels);

  for(int ch = 0; ch < fNChannels; ch++) {
    sim::SimPhotonsLite spl(ch);
    photons->push_back(spl);

    // Put photons in Reflected — works for both vis and vuv channels
    sim::SimPhotonsLite spl_ref(ch);
    if(ch == target) {
      spl_ref.DetectedPhotons[fPhotonTime] = 1000;  // 1000 photons → ~18 PE after PDE
    }
    reflected->push_back(spl_ref);
  }

  e.put(std::move(photons));
  e.put(std::move(reflected), "Reflected");
}
} // namespace opdet

DEFINE_ART_MODULE(opdet::SinglePESource)
