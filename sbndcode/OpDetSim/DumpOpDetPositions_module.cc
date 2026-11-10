// DumpOpDetPositions_module.cc
// One-off LArSoft analyzer that dumps the (x, y, z) position of every
// OpDet channel to a JSON file, so the digitizer loader can match
// LArSoft channel IDs to Jorge's CALLOS/APSAIA/ARARA channel IDs by
// geometric position.

#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "larcore/Geometry/WireReadout.h"
#include "larcorealg/Geometry/OpDetGeo.h"   

#include <fstream>
#include <string>

namespace opdet {

class DumpOpDetPositions : public art::EDAnalyzer {
public:
  explicit DumpOpDetPositions(fhicl::ParameterSet const& p);
  void analyze(art::Event const&) override {}
  void beginJob() override;

private:
  std::string fOutputFile;
};

DumpOpDetPositions::DumpOpDetPositions(fhicl::ParameterSet const& p)
  : EDAnalyzer(p)
  , fOutputFile(p.get<std::string>("OutputFile", "channel_positions.json"))
{}

void DumpOpDetPositions::beginJob()
{
  auto const& wireReadoutGeom = art::ServiceHandle<geo::WireReadout const>()->Get();

  std::ofstream out(fOutputFile);
  out << "{\n";

  unsigned int nValid = 0;
  bool first = true;
  unsigned int const maxCh = wireReadoutGeom.MaxOpChannel();

  for (unsigned int ch = 0; ch <= maxCh; ++ch) {
    try {
      auto const pos = wireReadoutGeom.OpDetGeoFromOpChannel(ch).GetCenter();
      if (!first) out << ",\n";
      first = false;
      out << "  \"" << ch << "\": {"
          << "\"x\": " << pos.X() << ", "
          << "\"y\": " << pos.Y() << ", "
          << "\"z\": " << pos.Z()
          << "}";
      nValid++;
    } catch (...) {
      // channel doesn't map to a valid OpDet; skip silently
    }
  }

  out << "\n}\n";
  out.close();

  mf::LogInfo("DumpOpDetPositions")
    << "Wrote " << nValid << " valid OpDet positions to " << fOutputFile;
}

}  // namespace opdet

DEFINE_ART_MODULE(opdet::DumpOpDetPositions)