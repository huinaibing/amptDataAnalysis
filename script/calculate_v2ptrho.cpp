#include "../include/analysisConfig.h"
#include "../include/analysisUtils.h"
#include "../include/utils.h"

#include "../external/o2physics/AxisSpec.h"
#include "../external/o2physics/FlowContainerRoot.h"
#include "../external/o2physics/GFWRoot.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TObjArray.h"
#include "TMath.h"
#include "TProfile3D.h"

#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace ampt_v2_pt_rho_macro
{
  using ampt_analysis::CorrelationResult;
  using ampt_analysis::SpeciesDefinition;

  std::unique_ptr<TObjArray> makeChargedProfileNames()
  {
    auto names = std::make_unique<TObjArray>();
    names->SetOwner(true);
    for (const char *name : {"c22", "c32", "c24", "c34", "c22Full",
                             "c22TrackWeight", "c32TrackWeight", "c24TrackWeight",
                             "c34TrackWeight", "c22FullTrackWeight", "covV2Pt",
                             "covV3Pt", "ptSquareAve", "ptAve", "hMeanPt"})
    {
      names->Add(new TNamed(name, name));
    }
    return names;
  }

  std::unique_ptr<TObjArray> makePidProfileNames(const TObjArray &chargedNames)
  {
    auto names = std::unique_ptr<TObjArray>(
        static_cast<TObjArray *>(chargedNames.Clone()));
    names->SetOwner(true);
    for (const char *name :
         {"c22pure", "c22pureFull", "c32pure", "covV2PtPID",
          "c22TrackWeightPID", "c24pure"})
    {
      names->Add(new TNamed(name, name));
    }
    return names;
  }

  std::unique_ptr<TObjArray> makeChargedUnitEventProfileNames()
  {
    auto names = std::make_unique<TObjArray>();
    names->SetOwner(true);
    for (const char *name : {"c22", "c24", "c22Full", "covV2Pt", "hMeanPt",
                             "hMeanPtFull", "ptSquareAveFull"})
    {
      names->Add(new TNamed(name, name));
    }
    return names;
  }

  std::unique_ptr<TProfile3D>
  makeV2PtRhoProfile(const std::string &name,
                     const std::vector<double> &meanPtEdges,
                     const std::vector<double> &centralityEdges,
                     const std::vector<double> &bootstrapEdges)
  {
    return std::make_unique<TProfile3D>(
        name.c_str(), name.c_str(), static_cast<int>(meanPtEdges.size()) - 1,
        meanPtEdges.data(), static_cast<int>(centralityEdges.size()) - 1,
        centralityEdges.data(), static_cast<int>(bootstrapEdges.size()) - 1,
        bootstrapEdges.data());
  }

  struct V2PtRhoSpeciesOutput
  {
    const SpeciesDefinition *definition = nullptr;
    std::unique_ptr<FlowContainer> flow;
    std::unique_ptr<TProfile3D> poiRef;
    std::unique_ptr<TProfile3D> refRef;
    std::unique_ptr<TProfile3D> pure;
    std::unique_ptr<TProfile3D> meanPt;
  };

  V2PtRhoSpeciesOutput
  makeSpeciesOutput(const SpeciesDefinition &definition,
                    const o2::framework::AxisSpec &centralityAxis,
                    TObjArray &profileNames,
                    const std::vector<double> &meanPtEdges,
                    const std::vector<double> &centralityEdges,
                    const std::vector<double> &bootstrapEdges, int nBootstrap)
  {
    V2PtRhoSpeciesOutput output;
    output.definition = &definition;
    output.flow = std::make_unique<FlowContainer>(definition.flowContainerName);
    output.flow->Initialize(&profileNames, centralityAxis, nBootstrap);

    const std::string baseName = definition.speciesName;
    output.poiRef = makeV2PtRhoProfile("h" + baseName, meanPtEdges,
                                       centralityEdges, bootstrapEdges);
    output.refRef = makeV2PtRhoProfile(
        "hCharged" + baseName + "Full", meanPtEdges, centralityEdges,
        bootstrapEdges);
    output.pure = makeV2PtRhoProfile("h" + baseName + baseName, meanPtEdges,
                                     centralityEdges, bootstrapEdges);
    output.meanPt = makeV2PtRhoProfile(
        "h" + baseName + "Meanpt", meanPtEdges, centralityEdges,
        bootstrapEdges);
    return output;
  }

  void writeObject(TDirectory &directory, TObject &object)
  {
    directory.WriteTObject(&object, object.GetName());
  }

  double hydroMotherEventRandomValue(unsigned int seed,
                                    const std::string &filePrefix,
                                    int fileNumber)
  {
    const std::string_view prefix(filePrefix);
    const auto name = prefix.substr(prefix.find_last_of('/') + 1);
    constexpr std::string_view hydroPrefix = "hydro_";
    if (name.size() <= hydroPrefix.size() + 1 ||
        name.substr(0, hydroPrefix.size()) != hydroPrefix || name.back() != '_')
    {
      throw std::runtime_error("Expected a hydro_<ClusterId>_ input prefix: " + filePrefix);
    }
    const char *clusterBegin = name.data() + hydroPrefix.size();
    const char *clusterEnd = name.data() + name.size() - 1;
    std::uint64_t clusterId = 0;
    const auto parsed = std::from_chars(clusterBegin, clusterEnd, clusterId);
    if (parsed.ec != std::errc{} || parsed.ptr != clusterEnd)
    {
      throw std::runtime_error("Invalid Hydro ClusterId in input prefix: " + filePrefix);
    }
    using ampt_analysis::mixEventKey;
    const auto clusterKey = mixEventKey(mixEventKey(seed) ^ clusterId);
    const auto key = mixEventKey(clusterKey ^ static_cast<std::uint64_t>(fileNumber));
    return static_cast<double>(key >> 11) * (1.0 / 9007199254740992.0);
  }
} // namespace ampt_v2_pt_rho_macro

/**
 * Produce the processData-compatible v2-pT-rho FlowContainer and
 * meanptCentNbs output.
 *
 * For a quick test, set maxFilesPerConfig=1 and maxConfigs=1. Negative limits
 * preserve the original full-input behavior.
 */
void calculate_v2ptrho(const char *inputConfigFile = "../config/cent_cfg_ampt.json",
                       const char *outputFile = "../results/myAnalysisResultV2PtRho.root",
                       int maxFilesPerConfig = -1, int maxConfigs = -1,
                       const char *analysisConfigFile =
                           "../config/calculate_v2ptrho.json",
                       int shardIndex = 0, int shardCount = 1)
{
  using namespace ampt_analysis;
  using namespace ampt_v2_pt_rho_macro;

  AnalysisConfig config = loadAnalysisConfig(
      analysisConfigFile, "v2_pt_rho_output");
  config.strictPtBounds = config.v2PtRhoOutput.strictPtBounds;
  config.strictEtaBounds = config.v2PtRhoOutput.strictEtaBounds;
  const auto meanPtEdges = makeAxisEdges(config.v2PtRhoOutput.meanPtAxis);
  const auto bootstrapEdges =
      makeAxisEdges(config.v2PtRhoOutput.bootstrapAxis);
  const bool useNchCentrality = config.v2PtRhoNchCentrality.enabled;
  const bool useNchThresholdClasses =
      useNchCentrality && config.v2PtRhoNchCentrality.useThresholdClasses;
  const bool usePercentileCentrality =
      useNchCentrality || config.v2PtRhoUseImpactParameterCentrality;
  const auto centralityEdges = makeAxisEdges(
      useNchThresholdClasses ? config.v2PtRhoNchCentrality.thresholdAxis
          : (usePercentileCentrality ? config.v2PtRhoOutput.centralityAxis
                                     : config.v2PtRhoNChargedAxis));
  const int nBootstrap = axisBinCount(config.v2PtRhoOutput.bootstrapAxis);
  const o2::framework::AxisSpec centralityAxis{centralityEdges,
      usePercentileCentrality ? "Centrality (%)" : "N_{charged}"};
  const auto qaCentralityEdges = makeAxisEdges(
      useNchThresholdClasses ? config.v2PtRhoQaNchThresholdAxis
          : (usePercentileCentrality ? config.v2PtRhoQa.centralityAxis
                                     : config.v2PtRhoQaNChargedAxis));
  const auto qaPtEdges = makeAxisEdges(config.v2PtRhoQa.ptAxis);
  const auto qaPhiEdges = makeAxisEdges(config.v2PtRhoQa.phiAxis);
  const auto qaEtaEdges = makeAxisEdges(config.v2PtRhoQa.etaAxis);

  TH1D hCent("hCent",
             useNchCentrality
                 ? (useNchThresholdClasses
                        ? "Event centrality distribution (Nch threshold classes);Centrality (%);Events"
                        : "Event centrality distribution (Nch fitted curve);Centrality (%);Events")
                 : (config.v2PtRhoUseImpactParameterCentrality
                        ? "Event centrality distribution (AMPT impact parameter);"
                          "Centrality (%);Events"
                        : "Charged-particle multiplicity distribution;"
                          "N_{charged};Events"),
             static_cast<int>(qaCentralityEdges.size()) - 1,
             qaCentralityEdges.data());
  TH1D hPt("hPt", "Track p_{T} distribution;p_{T} (GeV/#it{c});Tracks",
           static_cast<int>(qaPtEdges.size()) - 1, qaPtEdges.data());
  TH1D hPhi("hPhi", "Track #phi distribution;#phi (rad);Tracks",
            static_cast<int>(qaPhiEdges.size()) - 1, qaPhiEdges.data());
  TH1D hEta("hEta", "Track #eta distribution;#eta;Tracks",
            static_cast<int>(qaEtaEdges.size()) - 1, qaEtaEdges.data());

  auto chargedNames = makeChargedProfileNames();
  auto pidNames = makePidProfileNames(*chargedNames);
  // Append only to charged output, after cloning the existing PID labels.
  for (const char *name : {"hMeanPtFull", "ptAveFull", "ptSquareAveFull",
                           "c22Gap0"})
  {
    chargedNames->Add(new TNamed(name, name));
  }

  FlowContainer chargedFlow("FlowContainerCharged");
  chargedFlow.Initialize(chargedNames.get(), centralityAxis, nBootstrap);

  auto chargedUnitEventNames = makeChargedUnitEventProfileNames();
  FlowContainer chargedUnitEventFlow("FlowContainerChargedUnitEvent");
  chargedUnitEventFlow.Initialize(chargedUnitEventNames.get(), centralityAxis,
                                 nBootstrap);

  std::vector<V2PtRhoSpeciesOutput> speciesOutputs;
  speciesOutputs.reserve(speciesDefinitions().size());
  for (const auto &definition : speciesDefinitions())
  {
    speciesOutputs.emplace_back(
        makeSpeciesOutput(definition, centralityAxis, *pidNames, meanPtEdges,
                          centralityEdges, bootstrapEdges, nBootstrap));
  }
  auto chargedMeanPtC22 = makeV2PtRhoProfile(
      "hCharged", meanPtEdges, centralityEdges, bootstrapEdges);

  GFW gfw;
  CorrConfigManager manager(&gfw, config.flowEtaGap, config.flowEtaMax);

  std::unique_ptr<TH2D> hydroMotherEvents;
  std::unique_ptr<TH2D> hydroHadronSamples;
  std::vector<bool> countedMotherEvent;
  double motherRandomValue = 0.;
  if (config.v2PtRhoGroupByHydroMotherEvent)
  {
    const char *centralityTitle = usePercentileCentrality ? "Centrality (%)" : "N_{charged}";
    const int nCentralityBins = static_cast<int>(centralityEdges.size()) - 1;
    hydroMotherEvents = std::make_unique<TH2D>(
        "hHydroMotherEventsByGroup", (std::string("Input mother events;") + centralityTitle + ";Subsample").c_str(),
        nCentralityBins, centralityEdges.data(), nBootstrap, bootstrapEdges.data());
    hydroHadronSamples = std::make_unique<TH2D>(
        "hHydroHadronSamplesByGroup", (std::string("Input hadron samples;") + centralityTitle + ";Subsample").c_str(),
        nCentralityBins, centralityEdges.data(), nBootstrap, bootstrapEdges.data());
    countedMotherEvent.resize(nCentralityBins + 2);
  }

  const Long64_t processedEvents = forEachConfiguredEvent(
      inputConfigFile, maxFilesPerConfig, maxConfigs, shardIndex, shardCount,
      [&](const Event &event, const CentralityConfig &input,
          const EventIdentity &identity)
      {
        gfw.Clear();
        const EventSamples samples =
            fillGfwAndCollectSamples(gfw, event, config);

        int nCharged = 0;
        int nChargedForCentrality = 0;
        for (const auto &track : event.particles)
        {
          if (useNchCentrality &&
              acceptsNchCentralityTrack(track, config.v2PtRhoNchCentrality))
          {
            ++nChargedForCentrality;
          }
          if (!acceptsV2PtRhoChargedTrack(track, config))
          {
            continue;
          }
          ++nCharged;
          const double phi = track.GetPhi();
          hPhi.Fill(phi >= 0. ? phi : phi + TMath::TwoPi());
          hEta.Fill(track.GetEta());
          hPt.Fill(track.GetPt());
        }
        const double centrality =
            useNchCentrality
                ? centralityFromNch(nChargedForCentrality,
                                    config.v2PtRhoNchCentrality)
                : (config.v2PtRhoUseImpactParameterCentrality
                       ? centralityFromImpactParameter(event.imp, config)
                       : static_cast<double>(nCharged));
        hCent.Fill(centrality);
        if (config.v2PtRhoGroupByHydroMotherEvent && identity.eventIndex == 0)
        {
          motherRandomValue = hydroMotherEventRandomValue(
              config.randomSeed, input.path, identity.fileNumber);
          std::fill(countedMotherEvent.begin(), countedMotherEvent.end(), false);
        }
        const double randomValue = config.v2PtRhoGroupByHydroMotherEvent
                                       ? motherRandomValue
                                       : bootstrapRandomValue(config.randomSeed, identity);
        const double bootstrap =
            sampleAxisCoordinate(bootstrapEdges, randomValue);
        if (hydroMotherEvents)
        {
          const int centBin = hydroMotherEvents->GetXaxis()->FindFixBin(centrality);
          if (!countedMotherEvent[centBin])
          {
            hydroMotherEvents->Fill(centrality, bootstrap);
            countedMotherEvent[centBin] = true;
          }
          hydroHadronSamples->Fill(centrality, bootstrap);
        }
        const Event::PtMoments &chargedMoments = samples.charged;
        if (chargedMoments.count == 0)
        {
          return;
        }

        const CorrelationResult chargedGap =
            calculateCorrelation(gfw, manager, CorrType::Ref08Gap22);
        fillFlowProfile(chargedFlow, "c22", centrality, chargedGap,
                        randomValue);
        if (chargedMoments.count > 0 && chargedGap.isPhysical())
        {
          chargedMeanPtC22->Fill(
              chargedMoments.mean(), centrality, bootstrap, chargedGap.value(),
              static_cast<double>(chargedMoments.count) * chargedGap.pairs);
        }
        const CorrelationResult chargedFullFour =
            calculateCorrelation(gfw, manager, CorrType::Ref0Gap24);
        const CorrelationResult chargedFullTwo =
            calculateCorrelation(gfw, manager, CorrType::Ref0Gap22);
        // Preserve the original central-pT pair profiles; hMeanPt belongs
        // to the comparison inputs and is filled under their common gate.
        fillPtPairMoments(chargedFlow, centrality, chargedMoments, randomValue);

        const Event::PtMoments fullMoments =
            getChargedPtVarianceMoments(event, config);
        fillChargedRhoWeightedInputs(
            chargedFlow, centrality, chargedGap, chargedFullTwo, chargedFullFour,
            calculateCorrelation(gfw, manager, CorrType::RefHalfGap22),
            chargedMoments, fullMoments, samples.chargedRhoCounts, randomValue,
            config.v2PtRhoUseChargedMultiplicitySelection);

        fillChargedRhoUnitEvent(
            chargedUnitEventFlow, centrality, chargedGap, chargedFullTwo,
            chargedFullFour, chargedMoments, fullMoments, randomValue);

        for (auto &output : speciesOutputs)
        {
          const SpeciesDefinition &definition = *output.definition;
          const Event::PtMoments &pidMoments =
              samples.forSpecies(definition.species);

          // Keep the two eta orientations as separate FlowContainer fills;
          // this preserves the processData profile-error bookkeeping.
          const CorrelationResult poiRefA =
              calculateCorrelation(gfw, manager, definition.poiRefA);
          const CorrelationResult poiRefB =
              calculateCorrelation(gfw, manager, definition.poiRefB);
          fillFlowProfile(*output.flow, "c22", centrality, poiRefA,
                          randomValue);
          fillFlowProfile(*output.flow, "c22", centrality, poiRefB,
                          randomValue);

          const CorrelationResult pure =
              calculateCorrelation(gfw, manager, definition.pure);
          fillFlowProfile(*output.flow, "c22pure", centrality, pure,
                          randomValue);
          // Keep the 0.8-gap POI-POI c22 for v2{2}, and also store the
          // no-gap POI-POI c22 needed with c24pure for pure-POI v2{4}.
          fillFlowProfile(
              *output.flow, "c22pureFull", centrality,
              calculateCorrelation(gfw, manager, definition.pureFull),
              randomValue);
          fillFlowProfile(
              *output.flow, "c22Full", centrality,
              calculateCorrelation(gfw, manager, definition.fullTwoA),
              randomValue);
          fillFlowProfile(
              *output.flow, "c22Full", centrality,
              calculateCorrelation(gfw, manager, definition.fullTwoB),
              randomValue);
          fillFlowProfile(*output.flow, "c24", centrality,
                          calculateCorrelation(gfw, manager, definition.fourA),
                          randomValue);
          fillFlowProfile(*output.flow, "c24", centrality,
                          calculateCorrelation(gfw, manager, definition.fourB),
                          randomValue);
          fillFlowProfile(*output.flow, "c24pure", centrality,
                          calculateCorrelation(gfw, manager,
                                               definition.pureFour),
                          randomValue);

          fillFlowMeanPtProduct(*output.flow, "covV2Pt", centrality, pure,
                                chargedMoments, randomValue);
          fillTrackWeightedFlow(*output.flow, "c22TrackWeight", centrality,
                                pure, chargedMoments, randomValue);
          fillFlowMeanPtProduct(*output.flow, "covV2PtPID", centrality, pure,
                                pidMoments, randomValue);
          fillTrackWeightedFlow(*output.flow, "c22TrackWeightPID", centrality,
                                pure, pidMoments, randomValue);

          if (pidMoments.count > 0)
          {
            const CorrelationResult poiRef{poiRefA.numerator +
                                               poiRefB.numerator,
                                           poiRefA.pairs + poiRefB.pairs};
            fillV2PtRhoMeanPtProfiles(
                centrality, bootstrap, pidMoments, chargedGap, poiRef, pure,
                *output.poiRef, *output.refRef, *output.pure, *output.meanPt);
            fillMeanPtMoments(*output.flow, centrality, pidMoments,
                              randomValue);
          }
        }
      });

  TFile outputFileHandle(outputFile, "RECREATE");
  if (outputFileHandle.IsZombie())
  {
    throw std::runtime_error(std::string("Cannot create output file: ") +
                             outputFile);
  }

  TDirectory *taskDirectory = outputFileHandle.mkdir("pid-flow-pt-corr");
  if (hydroMotherEvents)
  {
    const nlohmann::json metadata = {
        {"unit", "hydro_mother_event"},
        {"key", "ClusterId,ProcId"},
        {"random_seed", config.randomSeed},
        {"subsamples", nBootstrap},
        {"mother_event_count", "Once per input file and analysis centrality bin before physics profile selections"}};
    TNamed grouping("hydroMotherEventGrouping", metadata.dump().c_str());
    writeObject(*taskDirectory, grouping);
    writeObject(*taskDirectory, *hydroMotherEvents);
    writeObject(*taskDirectory, *hydroHadronSamples);
  }
  if (useNchCentrality)
  {
    const auto &calibration = config.v2PtRhoNchCentrality;
    nlohmann::json metadata = {
        {"pt_range", {calibration.ptRange.min, calibration.ptRange.max}},
        {"abs_eta_max", calibration.absEtaMax}};
    if (useNchThresholdClasses)
    {
      metadata["model"] = "threshold_midpoint";
      metadata["thresholds"] = calibration.thresholds;
      metadata["centrality_edges"] = centralityEdges;
      metadata["qa_centrality_edges"] = qaCentralityEdges;
      metadata["class_midpoints"] = calibration.classMidpoints;
      metadata["threshold_equality"] = "more central class";
      metadata["tails"] = "first or last class midpoint";
      metadata["covariance_assembly"] = "Accumulate a,b,c in each native class with their own profile weights; downstream calculates a-b*c";
    }
    else
    {
      metadata["model"] = "log1p_cubic";
      metadata["coefficients"] = calibration.coefficients;
      metadata["fit_nch_range"] = calibration.fitNchRange;
      metadata["tails"] = "extrapolate polynomial, then clip to [0,100]";
    }
    TNamed centralityCalibration("nchCentralityCalibration", metadata.dump().c_str());
    writeObject(*taskDirectory, centralityCalibration);
  }
  const nlohmann::json shortLivedMetadata = {
      {"enabled", config.v2PtRhoExcludeShortLived},
      {"max_ctau_cm", config.v2PtRhoShortLivedCtauMaxCm},
      {"ctau_source", "ROOT TDatabasePDG lifetime or width"},
      {"missing_lifetime_and_width", "retained"},
      {"applies_to", "v2_pt_rho charged flow, mean-pT and pT-variance samples"},
      {"electron_behavior", "retained"}};
  TNamed shortLivedSelection("shortLivedChargedSelection",
                             shortLivedMetadata.dump().c_str());
  writeObject(*taskDirectory, shortLivedSelection);
  writeObject(*taskDirectory, hPt);
  writeObject(*taskDirectory, hPhi);
  writeObject(*taskDirectory, hEta);
  writeObject(*taskDirectory, hCent);
  writeObject(*taskDirectory, chargedFlow);
  writeObject(*taskDirectory, chargedUnitEventFlow);
  for (auto &output : speciesOutputs)
  {
    writeObject(*taskDirectory, *output.flow);
  }

  TDirectory *meanPtDirectory = taskDirectory->mkdir("meanptCentNbs");
  writeObject(*meanPtDirectory, *chargedMeanPtC22);
  for (auto &output : speciesOutputs)
  {
    writeObject(*meanPtDirectory, *output.poiRef);
    writeObject(*meanPtDirectory, *output.refRef);
    writeObject(*meanPtDirectory, *output.pure);
  }
  for (auto &output : speciesOutputs)
  {
    writeObject(*meanPtDirectory, *output.meanPt);
  }

  outputFileHandle.Close();
  std::cout << "Processed " << processedEvents << " AMPT events; wrote "
            << outputFile << "." << std::endl;
}
