#ifndef AMPT_DATA_ANALYSIS_RHO2_PID_MERGE_H
#define AMPT_DATA_ANALYSIS_RHO2_PID_MERGE_H

#include "TFile.h"
#include "THnSparse.h"
#include "TNamed.h"

#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace ampt_rho2_pid {
inline std::unique_ptr<TFile> openBatch(const std::string &path) {
  auto file = std::unique_ptr<TFile>(TFile::Open(path.c_str(), "READ"));
  if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered)) {
    throw std::runtime_error("Cannot read rho2-pid input: " + path);
  }
  return file;
}

inline void requireSameAxes(const THnSparseD &target, const THnSparseD &source,
                            const std::string &objectPath) {
  if (target.GetNdimensions() == source.GetNdimensions()) {
    bool same = true;
    for (int dimension = 0; dimension < target.GetNdimensions() && same; ++dimension) {
      const auto *a = target.GetAxis(dimension);
      const auto *b = source.GetAxis(dimension);
      same = a->GetNbins() == b->GetNbins() &&
             std::string(a->GetTitle()) == b->GetTitle();
      for (int bin = 1; bin <= a->GetNbins() && same; ++bin) {
        same = a->GetBinLowEdge(bin) == b->GetBinLowEdge(bin) &&
               std::string(a->GetBinLabel(bin)) == b->GetBinLabel(bin);
      }
      same = same && a->GetXmax() == b->GetXmax();
    }
    if (same) {
      return;
    }
  }
  throw std::runtime_error("Incompatible rho2-pid axes: " + objectPath);
}

inline void appendSparseBins(THnSparseD &target, const THnSparseD &source) {
  // These raw sums are written with Sumw2 disabled. THnBase::Add reserves
  // space based on the sum of both bin counts, including overlapping bins.
  if (target.GetCalculateErrors() || source.GetCalculateErrors() ||
      target.GetWeightSum() != 0. || source.GetWeightSum() != 0.) {
    target.Add(&source);
    return;
  }
  std::vector<int> coordinates(source.GetNdimensions());
  const Long64_t sourceBins = source.GetNbins();
  for (Long64_t bin = 0; bin < sourceBins; ++bin) {
    const double sum = source.GetBinContent(bin, coordinates.data());
    const Long64_t targetBin = target.GetBin(coordinates.data(), true);
    target.AddBinContent(targetBin, sum);
  }
  target.SetEntries(target.GetEntries() + source.GetEntries());
}

// Keep one output histogram and one input histogram resident at a time.
inline void mergeRho2Files(const char *outputPath,
                           const std::vector<std::string> &inputs) {
  if (inputs.empty()) {
    throw std::runtime_error("No rho2-pid inputs to merge");
  }
  const auto first = openBatch(inputs.front());
  TFile output(outputPath, "RECREATE");
  auto *task = output.mkdir("rho2-pid");
  if (output.IsZombie() || !task) {
    throw std::runtime_error(std::string("Cannot create rho2-pid output: ") + outputPath);
  }
  for (bool threeSubevent : {false, true}) {
    const char *name = threeSubevent ? "ThreeSubevent" : "Baseline";
    auto *directory = task->mkdir(name);
    if (!directory) {
      throw std::runtime_error(std::string("Cannot create rho2-pid directory: ") + name);
    }
    const std::string prefix = std::string("rho2-pid/") + name + "/";
    for (const char *histogram : {"hEventStatus", "hPairMoments", "hInclusiveMoments",
                                 "hDifferentialMoments", threeSubevent ?
                                     "hDilutionStatus" : "hLegacyDiagonalMoments"}) {
      const std::string path = prefix + histogram;
      auto target = std::unique_ptr<THnSparseD>(first->Get<THnSparseD>(path.c_str()));
      if (!target) {
        throw std::runtime_error("Missing " + path + " in " + inputs.front());
      }
      for (std::size_t index = 1; index < inputs.size(); ++index) {
        const auto file = openBatch(inputs[index]);
        auto source = std::unique_ptr<THnSparseD>(file->Get<THnSparseD>(path.c_str()));
        if (!source) {
          throw std::runtime_error("Missing " + path + " in " + inputs[index]);
        }
        requireSameAxes(*target, *source, path);
        appendSparseBins(*target, *source);
      }
      if (directory->WriteTObject(target.get()) <= 0) {
        throw std::runtime_error("Cannot write " + path);
      }
    }
  }
  for (const char *name : {"schema", "analysisConfig"}) {
    const std::string path = std::string("rho2-pid/") + name;
    auto metadata = std::unique_ptr<TNamed>(first->Get<TNamed>(path.c_str()));
    if (metadata && task->WriteTObject(metadata.get()) <= 0) {
      throw std::runtime_error("Cannot write " + path);
    }
  }
  output.Close();
  if (output.TestBit(TFile::kWriteError)) {
    throw std::runtime_error(std::string("Failed to write output file: ") + outputPath);
  }
}
} // namespace ampt_rho2_pid

#endif // AMPT_DATA_ANALYSIS_RHO2_PID_MERGE_H
