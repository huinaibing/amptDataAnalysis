#include "../script/calculate_v2ptrho.cpp"

#include "TSystem.h"
#include "TTree.h"
#include <complex>
#include <fstream>

namespace ampt_threshold_classes_test {
void require(bool ok, const char *message) {
  if (!ok) throw std::runtime_error(message);
}
void near(double a, double b, const char *message) {
  require(std::abs(a - b) < 1.e-10 * (1. + std::abs(b)), message);
}
int label(const TProfile2D &p, const char *name) {
  for (int y = 1; y <= p.GetNbinsY(); ++y)
    if (std::string(p.GetYaxis()->GetBinLabel(y)) == name) return y;
  throw std::runtime_error(std::string("Missing profile: ") + name);
}
double value(const TProfile2D &p, int x, const char *name) {
  return p.GetBinContent(p.GetBin(x, label(p, name)));
}
} // namespace ampt_threshold_classes_test

void test_v2ptrho_threshold_classes(
    const char *configFile = "../config/calculate_v2ptrho.json") {
  using namespace ampt_analysis;
  using namespace ampt_threshold_classes_test;
  const std::string dir = "/tmp/v2ptrho_threshold_classes_test";
  gSystem->mkdir(dir.c_str(), true);
  nlohmann::json document;
  std::ifstream(configFile) >> document;
  document["bootstrap"]["random_seed"] = 42;
  auto &output = document["v2_pt_rho_output"];
  output["nch_centrality"]["enabled"] = true;
  output["use_impact_parameter_centrality"] = false;

  // Both events have 8 <= Nch < 23 and belong to the 80-90% threshold class,
  // but have different fitted percentiles. Independent A-C Q sums supply
  // the expected three profile means and expose the order of subtraction.
  const int multiplicities[]{12, 20};
  const double pts[]{0.5, 1.0};
  double sumW3 = 0., sumA = 0., sumC = 0., sumNB = 0., sumB = 0.;
  {
    TFile file((dir + "/input_0.root").c_str(), "RECREATE");
    TTree tree("particles", "particles");
    int eventID, pdgPid = 211, nParticles;
    double imp = 0., px, py, pz;
    tree.Branch("eventID", &eventID); tree.Branch("nParticles", &nParticles);
    tree.Branch("pdgPid", &pdgPid); tree.Branch("imp", &imp);
    tree.Branch("p_x", &px); tree.Branch("p_y", &py); tree.Branch("p_z", &pz);
    const double eta[]{-0.6, -0.2, 0.2, 0.6};
    for (eventID = 0; eventID < 2; ++eventID) {
      nParticles = multiplicities[eventID];
      std::complex<double> qa{}, qc{};
      int na = 0, nb = 0, nc = 0;
      for (int i = 0; i < nParticles; ++i) {
        const double phi = i * (eventID == 0 ? 0.21 : 0.43);
        px = pts[eventID] * std::cos(phi); py = pts[eventID] * std::sin(phi);
        pz = pts[eventID] * std::sinh(eta[i % 4]);
        if (i % 4 == 0) { qa += std::polar(1., 2. * phi); ++na; }
        else if (i % 4 == 3) { qc += std::polar(1., 2. * phi); ++nc; }
        else ++nb;
        tree.Fill();
      }
      const double gap = (qa * std::conj(qc)).real() / (na * nc);
      const double w3 = double(na) * nb * nc;
      sumW3 += w3; sumA += w3 * gap * pts[eventID]; sumC += w3 * gap;
      sumNB += nb; sumB += nb * pts[eventID];
    }
    tree.Write();
  }
  const nlohmann::json files = nlohmann::json::array(
      {{{"path", dir + "/input_"}, {"n_files", 1}, {"bin_val", 0}}});
  std::ofstream(dir + "/input.json") << files;
  const double expectedCov = sumA / sumW3 - (sumB / sumNB) * (sumC / sumW3);
  require(std::abs(expectedCov) > 1.e-5,
          "Toy events must distinguish broad-bin covariance from fine-bin subtraction");

  for (bool broad : {false, true}) {
    output["nch_centrality"]["use_threshold_classes"] = broad;
    if (broad) {
      // Independently change QA binning: classification and physics bins must
      // still use the 11 percentile classes from the analysis axis.
      output["qa_axes"]["nch_threshold_centrality"] = {
          {"binning", "uniform"}, {"bins", 20}, {"min", 0.}, {"max", 100.}};
    }
    const std::string mode = broad ? "threshold" : "curve";
    const std::string cfg = dir + "/" + mode + ".json";
    const std::string result = dir + "/" + mode + ".root";
    std::ofstream(cfg) << document;
    calculate_v2ptrho((dir + "/input.json").c_str(), result.c_str(), 1, 1, cfg.c_str());
    TFile file(result.c_str());
    auto *fc = file.Get<FlowContainer>("pid-flow-pt-corr/FlowContainerCharged");
    auto *unit = file.Get<FlowContainer>("pid-flow-pt-corr/FlowContainerChargedUnitEvent");
    auto *cent = file.Get<TH1D>("pid-flow-pt-corr/hCent");
    require(fc && unit && cent, "Existing output paths must be retained");
    const auto &p = *fc->GetProfile();
    near(cent->GetEntries(), 2., "QA must count every event");
    require(p.GetNbinsX() == (broad ? 11 : 90), "Switch did not change the analysis axis");
    require(cent->GetNbinsX() == (broad ? 20 : 90), "QA axis must retain its independent configuration");
    require(p.GetNbinsY() == 19 && unit->GetProfile()->GetNbinsY() == 7,
            "Existing profile counts must not change");
    auto *metadata = file.Get<TNamed>("pid-flow-pt-corr/nchCentralityCalibration");
    require(metadata, "Calibration metadata missing");
    const auto calibration = nlohmann::json::parse(metadata->GetTitle());
    require(calibration.at("model") == (broad ? "threshold_midpoint" : "log1p_cubic"),
            "Output metadata does not describe the active mode");
    if (broad) {
      const int x = p.GetXaxis()->FindFixBin(85.);
      near(value(p, x, "covV2Pt"), sumA / sumW3, "Broad-bin a differs from direct Q sums");
      near(value(p, x, "hMeanPt"), sumB / sumNB, "Broad-bin b lost its own NB weight");
      near(value(p, x, "c22TrackWeight"), sumC / sumW3, "Broad-bin c lost its W3 weight");
      near(value(p, x, "covV2Pt") - value(p, x, "hMeanPt") * value(p, x, "c22TrackWeight"),
           expectedCov, "Covariance must subtract after broad-bin profile accumulation");
      near(p.GetBinEntries(p.GetBin(x, label(p, "covV2Pt"))), sumW3, "Wrong a entries");
      near(cent->GetBinContent(cent->FindFixBin(85.)), 2., "Events split across threshold classes");
    } else {
      const auto config = loadAnalysisConfig(cfg, "v2_pt_rho_output");
      const int x0 = p.GetXaxis()->FindFixBin(centralityFromNch(12, config.v2PtRhoNchCentrality));
      const int x1 = p.GetXaxis()->FindFixBin(centralityFromNch(20, config.v2PtRhoNchCentrality));
      require(x0 != x1 && x0 > 0 && x1 <= p.GetNbinsX(), "Toy events must occupy distinct fitted bins");
      for (int x : {x0, x1})
        near(value(p, x, "covV2Pt") - value(p, x, "hMeanPt") * value(p, x, "c22TrackWeight"),
             0., "Fine-bin covariance must vanish for a single event");
    }
  }
  std::cout << "PASS: one switch selects broad/fitted axes and metadata; broad covariance agrees "
               "with independent Q sums and differs from fine-bin subtraction.\n";
}
