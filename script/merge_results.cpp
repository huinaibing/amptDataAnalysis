#include "../external/o2physics/FlowContainerRoot.h"
#include "../include/rho2PidMerge.h"

#include "TFileMerger.h"
#include "TClass.h"

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

// Load FlowContainer before merging so its nominal and bootstrap profiles
// are combined by FlowContainer::Merge, including with a plain ROOT install.
void merge_results(const char *outputFile, const char *inputListFile,
                   bool rho2Pid = false) {
  std::ifstream input(inputListFile);
  if (!input) {
    throw std::runtime_error(std::string("Cannot open merge input list: ") +
                             inputListFile);
  }
  std::vector<std::string> files;
  for (std::string path; std::getline(input, path);) {
    if (!path.empty()) {
      files.push_back(path);
    }
  }
  if (rho2Pid) {
    ampt_rho2_pid::mergeRho2Files(outputFile, files);
    std::cout << "Merged " << files.size() << " files into " << outputFile << '\n';
    return;
  }

  // ClassDefInline supplies I/O but does not register a custom Merge callback.
  FlowContainer::Class()->SetMerge(
      [](void *object, TCollection *inputs, TFileMergeInfo *) -> Long64_t {
        return static_cast<FlowContainer *>(object)->Merge(inputs);
      });

  TFileMerger merger(false, false);
  if (!merger.OutputFile(outputFile, "RECREATE")) {
    throw std::runtime_error(std::string("Cannot create merged output: ") +
                             outputFile);
  }
  for (const auto &file : files) {
    if (!merger.AddFile(file.c_str())) {
      throw std::runtime_error("Cannot add merge input: " + file);
    }
  }
  if (files.empty() || !merger.Merge()) {
    throw std::runtime_error("Failed to merge analysis results");
  }
  std::cout << "Merged " << files.size() << " files into " << outputFile << '\n';
}
