#include "../script/calculate_v2ptrho.cpp"

#include "TSystem.h"
#include "TTree.h"

#include <fstream>

// Run interpreted from test/: root -l -b -q test_v2ptrho_short_lived.cpp
void test_v2ptrho_short_lived() {
  using namespace ampt_analysis;
  const auto require = [](bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
  };
  const auto config = loadAnalysisConfig("../config/calculate_v2ptrho.json",
                                          "v2_pt_rho_output");
  require(config.v2PtRhoExcludeShortLived &&
              config.v2PtRhoShortLivedCtauMaxCm == 1.,
          "Default lifetime selection must be enabled at 1 cm");
  for (int sign : {1, -1}) {
    for (int pdg : {11, 13, 211, 321, 2212, 3112, 3222, 3312, 3334})
      require(!isShortLivedPdg(sign * pdg, 1.),
              "Stable or long-lived particle removed");
    for (int pdg : {411, 431, 4122, 521, 213, 323, 1114})
      require(isShortLivedPdg(sign * pdg, 1.),
              "Known short-lived particle retained");
  }
  const double pionCtau =
      TDatabasePDG::Instance()->GetParticle(211)->Lifetime() * 2.99792458e10;
  require(!isShortLivedPdg(211, pionCtau), "Threshold must be strict");
  require(isShortLivedPdg(211, pionCtau + 1.),
          "Cached lifetime must still use the requested threshold");
  require(!isShortLivedPdg(411, 0.), "Zero threshold must remove nothing");
  require(!isShortLivedPdg(11, 1.e30), "Electron must always be retained");
  require(!isShortLivedPdg(999999, 1.), "Unknown lifetime cannot imply a cut");

  // Six pions plus e-/e+ survive. D, Ds, Lambda_c and a resonance do not.
  // All have pT=1; all three subevents retain tracks after the lifetime cut.
  const int pdgs[]{211, -211, 211, -211, 211, -211,
                   11, -11, 411, -431, 4122, -213};
  const double etas[]{-.6, -.6, -.2, .2, .6, .6,
                     -.2, .2, -.6, -.2, .2, .6};
  const std::string dir = "/tmp/v2ptrho_short_lived_test";
  gSystem->mkdir(dir.c_str(), true);
  {
    TFile file((dir + "/input_0.root").c_str(), "RECREATE");
    TTree tree("particles", "particles");
    int eventID = 0, pdgPid = 0, nParticles = 12;
    double imp = 3., px = 0., py = 0., pz = 0.;
    tree.Branch("eventID", &eventID);
    tree.Branch("nParticles", &nParticles);
    tree.Branch("imp", &imp);
    tree.Branch("pdgPid", &pdgPid);
    tree.Branch("p_x", &px);
    tree.Branch("p_y", &py);
    tree.Branch("p_z", &pz);
    for (int i = 0; i < 12; ++i) {
      pdgPid = pdgs[i];
      px = std::cos(.41 * i);
      py = std::sin(.41 * i);
      pz = std::sinh(etas[i]);
      tree.Fill();
    }
    tree.Write();
  }
  nlohmann::json document;
  {
    std::ifstream input("../config/calculate_v2ptrho.json");
    input >> document;
    std::ofstream list(dir + "/input.json");
    list << nlohmann::json::array(
        {{{"path", dir + "/input_"}, {"n_files", 1}, {"bin_val", 0}}});
  }
  for (bool enabled : {false, true}) {
    document["v2_pt_rho_output"]["selection"]["exclude_short_lived"] = enabled;
    const std::string tag = enabled ? "on" : "off";
    const std::string cfg = dir + "/" + tag + ".json";
    {
      std::ofstream output(cfg);
      output << document;
    }
    calculate_v2ptrho((dir + "/input.json").c_str(),
                     (dir + "/" + tag + ".root").c_str(), 1, 1, cfg.c_str());
    TFile file((dir + "/" + tag + ".root").c_str());
    auto *qa = file.Get<TH1D>("pid-flow-pt-corr/hPt");
    auto *events = file.Get<TH1D>("pid-flow-pt-corr/hCent");
    auto *charged = file.Get<FlowContainer>("pid-flow-pt-corr/FlowContainerCharged");
    auto *unit = file.Get<FlowContainer>("pid-flow-pt-corr/FlowContainerChargedUnitEvent");
    auto *metadata = file.Get<TNamed>("pid-flow-pt-corr/shortLivedChargedSelection");
    require(qa && events && charged && unit && metadata,
            "Missing output objects or selection metadata");
    require(qa->GetEntries() == (enabled ? 8 : 12), "Wrong charged QA count");
    require(events->GetEntries() == 1., "Lifetime cut changed event counting");
    require(nlohmann::json::parse(metadata->GetTitle()).at("enabled") == enabled,
            "Metadata does not match active selection");
    require(charged->GetProfile()->GetNbinsY() == 19 &&
                unit->GetProfile()->GetNbinsY() == 7,
            "Existing profile layout changed");
    const auto checkWeight = [&](const char *label, double expected) {
      auto &p = *charged->GetProfile();
      const int x = p.GetXaxis()->FindBin(
          centralityFromImpactParameter(3., config));
      int y = 0;
      for (int i = 1; i <= p.GetNbinsY(); ++i)
        if (std::string(p.GetYaxis()->GetBinLabel(i)) == label) y = i;
      require(y != 0, "Missing existing charged profile");
      require(std::abs(p.GetBinEntries(p.GetBin(x, y)) - expected) < 1.e-8,
              "Lifetime cut did not propagate to rho moments or multiplicities");
    };
    checkWeight("hMeanPt", enabled ? 4. : 6.);
    checkWeight("hMeanPtFull", enabled ? 8. : 12.);
    checkWeight("ptSquareAveFull", enabled ? 56. : 132.);
    checkWeight("c22TrackWeight", enabled ? 16. : 54.);
  }
  std::cout << "PASS: lifetime/threshold and antiparticle checks, electron retention, "
               "cfg on/off, charged QA, central/full moments, GFW multiplicities, "
               "metadata and existing output layouts.\n";
}
