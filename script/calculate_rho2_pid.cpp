#include "../include/rho2Pid.h"
#include "../include/rho2PidMerge.h"

#include "TFile.h"
#include "TNamed.h"
#include "TSystem.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace {
class Rho2BatchFiles {
public:
  ~Rho2BatchFiles() {
    if (!directory.empty()) {
      std::error_code error;
      std::filesystem::remove_all(directory, error);
    }
  }

  bool empty() const { return files.empty(); }

  std::string next() {
    if (directory.empty()) {
      std::string pattern =
          (std::filesystem::path(gSystem->TempDirectory()) / "ampt-rho2-XXXXXX").string();
      if (!mkdtemp(pattern.data())) {
        throw std::runtime_error("Cannot create temporary directory for rho2-pid batches");
      }
      directory = pattern;
    }
    files.push_back((directory / (std::to_string(files.size()) + ".root")).string());
    return files.back();
  }

  void merge(const char *outputFile) const {
    ampt_rho2_pid::mergeRho2Files(outputFile, files);
  }

private:
  std::filesystem::path directory;
  std::vector<std::string> files;
};

// Shard-list output: every flushed batch is a complete rho2-pid file and is
// kept as is. The list file names them in order; draw_rho2_pid reduces each
// listed file separately, so no process ever holds the merged THnSparse.
class Rho2ShardList {
public:
  explicit Rho2ShardList(std::string listFile)
      : listFile(std::move(listFile)),
        stem(this->listFile.substr(0, this->listFile.size() - 4)) {}

  bool empty() const { return files.empty(); }
  std::size_t size() const { return files.size(); }

  std::string next() {
    std::ostringstream name;
    name << stem << '_' << std::setw(5) << std::setfill('0') << files.size() << ".root";
    files.push_back(std::filesystem::absolute(name.str()).lexically_normal().string());
    return files.back();
  }

  // Write to a temporary name first so an interrupted job never leaves a
  // list that looks complete.
  void writeList() const {
    const std::string temporary = listFile + ".tmp";
    {
      std::ofstream list(temporary, std::ios::trunc);
      for (const auto &file : files) {
        list << file << '\n';
      }
      if (!list.flush()) {
        throw std::runtime_error("Cannot write rho2-pid shard list: " + temporary);
      }
    }
    std::filesystem::rename(temporary, listFile);
  }

private:
  std::string listFile;
  std::string stem;
  std::vector<std::string> files;
};

bool hasSuffix(const std::string &value, const std::string &suffix) {
  return value.size() > suffix.size() &&
         value.compare(value.size() - suffix.size(), suffix.size(), suffix) == 0;
}

void writeRho2Metadata(TDirectory &task, const nlohmann::json &savedSettings) {
  const nlohmann::json schema = {
      {"species", ampt_rho2_pid::speciesLabels},
      {"validity_mask", "bit X: has POI-ref pairs; bit 6+Y: has mean-pT tracks; bit 12: has ref-ref pairs; species indices start at zero"},
      {"pair_sample", "requires POI-ref pairs, ref-ref pairs and at least one Y track"},
      {"flow", "charged gap pairs counted once; PID numerator and pair count summed across both POI orientations"},
      {"inclusive", "Baseline follows the reference macro's charged mean-pT gate and per-orientation |correlator|<1 cut"},
      {"legacy_diagonal", "Baseline grouped inputs follow calculate_v2ptrho acceptance and multiply both correlator weights by N_Y"},
      {"differential", "spectra count selected POI in the flow eta intervals with valid charged mean-pT; both orientations are included"},
      {"dilution_mask", "bit 0: pion-to-kaon feasible; bit 1: pion-to-proton feasible"},
      {"dilution", "uniform pion sampling without replacement matching the target count separately in A, B and C"},
      {"subsample_unit", "stored final-state event (input configuration, file number, event position)"},
      {"hydro_parent_event_id_available", false},
      {"moments", "bin contents are additive sums; statistical resampling uses the common subsample axis"}};
  const TNamed schemaMetadata("schema", schema.dump().c_str());
  const TNamed configMetadata("analysisConfig", savedSettings.dump().c_str());
  if (task.WriteTObject(&schemaMetadata) <= 0 ||
      task.WriteTObject(&configMetadata) <= 0) {
    throw std::runtime_error("Cannot write rho2-pid metadata");
  }
}

void writeRho2Batch(const char *path, ampt_rho2_pid::Output &baseline,
                    ampt_rho2_pid::Output &threeSubevent,
                    const nlohmann::json *savedSettings = nullptr) {
  TFile file(path, "RECREATE");
  if (file.IsZombie()) {
    throw std::runtime_error(std::string("Cannot create output file: ") + path);
  }
  auto *task = file.mkdir("rho2-pid");
  auto *baselineDir = task ? task->mkdir("Baseline") : nullptr;
  auto *threeSubeventDir = task ? task->mkdir("ThreeSubevent") : nullptr;
  if (!baselineDir || !threeSubeventDir) {
    throw std::runtime_error("Cannot create rho2-pid output directories");
  }
  baseline.writeAndReset(*baselineDir);
  threeSubevent.writeAndReset(*threeSubeventDir);
  if (savedSettings) {
    writeRho2Metadata(*task, *savedSettings);
  }
  file.Close();
  if (file.TestBit(TFile::kWriteError)) {
    throw std::runtime_error(std::string("Failed to write output file: ") + path);
  }
}
} // namespace

// Produce the additive inputs for rho2(v2, [pT]) and rho2(v2^2, [pT]).
// An outputFile ending in ".txt" selects shard-list output: batches are kept
// as <stem>_NNNNN.root and listed in outputFile, with memory bounded by
// rho2_pid_output.max_buffered_bins. A ".root" outputFile merges all batches
// into one file; that merge holds every filled bin and grows with statistics.
void calculate_rho2_pid(
    const char *inputConfigFile = "../config/cent_cfg_ampt.json",
    const char *outputFile = "../results/rho2_pid_moments.root",
    int maxFilesPerConfig = -1, int maxConfigs = -1,
    const char *analysisConfigFile = "../config/calculate_rho2_pid.json",
    int shardIndex = 0, int shardCount = 1) {
  using namespace ampt_analysis;
  nlohmann::json savedSettings;
  AnalysisConfig config =
      loadAnalysisConfig(analysisConfigFile, "rho2_pid_output", &savedSettings);
  const auto &settings = config.rho2PidOutput;
  config.strictPtBounds = settings.grouped.strictPtBounds;
  config.strictEtaBounds = settings.grouped.strictEtaBounds;
  const auto centEdges = makeAxisEdges(settings.grouped.centralityAxis);
  const auto meanPtEdges = makeAxisEdges(settings.grouped.meanPtAxis);
  const auto groupEdges = makeAxisEdges(settings.grouped.bootstrapAxis);
  const auto ptEdges = makeAxisEdges(settings.ptAxis);
  const TAxis ptAxis(static_cast<int>(ptEdges.size()) - 1, ptEdges.data());
  const char *centTitle = settings.centralityMode == "activity"
                             ? "Charged activity (count)"
                             : "Centrality (%)";
  ampt_rho2_pid::Output baseline(centEdges, meanPtEdges, groupEdges, ptEdges,
                                 centTitle, false);
  ampt_rho2_pid::Output threeSubevent(centEdges, meanPtEdges, groupEdges, ptEdges,
                                      centTitle, true);
  const bool shardListOutput = hasSuffix(outputFile, ".txt");
  Rho2BatchFiles batches;
  Rho2ShardList shards(outputFile);
  const Long64_t processedEvents = forEachConfiguredEvent(
      inputConfigFile, maxFilesPerConfig, maxConfigs, shardIndex, shardCount,
      [&](const Event &event, const CentralityConfig &, const EventIdentity &identity) {
        const double random = bootstrapRandomValue(config.randomSeed, identity);
        const double group = sampleAxisCoordinate(groupEdges, random);
        const auto samples = ampt_rho2_pid::collectEvent(event, config, ptAxis, random);
        baseline.fill(samples, group);
        threeSubevent.fill(samples, group);
        if (baseline.bufferedBins() + threeSubevent.bufferedBins() >= settings.maxBufferedBins) {
          if (shardListOutput) {
            writeRho2Batch(shards.next().c_str(), baseline, threeSubevent, &savedSettings);
          } else {
            writeRho2Batch(batches.next().c_str(), baseline, threeSubevent);
          }
        }
      });

  if (shardListOutput) {
    // An empty selection still yields one valid shard with zero events.
    if (shards.empty() || baseline.bufferedBins() + threeSubevent.bufferedBins() > 0) {
      writeRho2Batch(shards.next().c_str(), baseline, threeSubevent, &savedSettings);
    }
    shards.writeList();
    std::cout << "Processed " << processedEvents << " AMPT events; wrote "
              << outputFile << " (" << shards.size() << " shard files).\n";
    return;
  }

  if (batches.empty()) {
    writeRho2Batch(outputFile, baseline, threeSubevent);
  } else {
    if (baseline.bufferedBins() > 0) {
      writeRho2Batch(batches.next().c_str(), baseline, threeSubevent);
    }
    batches.merge(outputFile);
  }

  TFile file(outputFile, "UPDATE");
  auto *task = file.GetDirectory("rho2-pid");
  if (file.IsZombie() || !file.IsWritable() || !task) {
    throw std::runtime_error(std::string("Cannot update output file: ") + outputFile);
  }
  writeRho2Metadata(*task, savedSettings);
  file.Close();
  if (file.TestBit(TFile::kWriteError)) {
    throw std::runtime_error(std::string("Failed to write output file: ") + outputFile);
  }
  std::cout << "Processed " << processedEvents << " AMPT events; wrote "
            << outputFile << ".\n";
}
