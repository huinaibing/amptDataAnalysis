#ifndef AMPT_DATA_ANALYSIS_CONFIG_H
#define AMPT_DATA_ANALYSIS_CONFIG_H

#include "corrConfigManager.h"
#include "../dataFrame/json.hpp"

#include "TPDGCode.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace ampt_analysis {
struct PtRange {
  double min = 0.2;
  double max = 3.0;

  bool contains(double pt, bool strict) const {
    return strict ? (pt > min && pt < max) : (pt >= min && pt <= max);
  }
};

enum class AxisBinning { Uniform, Variable };

// Every histogram axis supports uniform bins or explicit variable-width bins.
struct AxisConfig {
  AxisBinning binning = AxisBinning::Uniform;
  int bins = 0;
  double min = 0.;
  double max = 0.;
  std::vector<double> edges;
};

struct OutputConfig {
  bool strictPtBounds = true;
  bool strictEtaBounds = true;
  AxisConfig centralityAxis;
  AxisConfig meanPtAxis;
  AxisConfig bootstrapAxis;
};

struct PidPtCorrelationsOutputConfig {
  bool strictPtBounds = true;
  bool strictEtaBounds = true;
  AxisConfig centralityAxis;
  AxisConfig bootstrapAxis;
};

struct PidV2RPGapVarianceOutputConfig {
  bool strictPtBounds = true;
  bool strictEtaBounds = true;
  double innerAbsEta = 0.4;
  double etaMax = 0.8;
  AxisConfig centralityAxis{AxisBinning::Uniform, 90, 0., 90., {}};
  AxisConfig bootstrapAxis{AxisBinning::Uniform, 30, 0., 30., {}};
};

struct PidChargedScOutputConfig {
  bool strictPtBounds = true;
  bool strictEtaBounds = true;
  double innerAbsEta = 0.4;
  double etaMax = 0.8;
  // "combinations": each correlator uses its own distinct tuple count.
  // "mixed_quadruplets": all three moments use the mixed four-track count.
  // Both choices use multiplicity weights; neither uses unit event weights.
  std::string eventWeight = "combinations";
  // Variance components have their own common sample of valid gap pairs and
  // full-eta same-species quadruplets; never use a mixed-species denominator.
  std::string flowVarianceEventWeight = "combinations";
  AxisConfig centralityAxis{AxisBinning::Uniform, 90, 0., 90., {}};
  AxisConfig bootstrapAxis{AxisBinning::Uniform, 30, 0., 30., {}};
};

struct V2PtRhoQaConfig {
  AxisConfig centralityAxis;
  AxisConfig ptAxis;
  AxisConfig phiAxis;
  AxisConfig etaAxis;
};

struct NchCentralityConfig {
  bool enabled = false;
  bool useThresholdClasses = false;
  PtRange ptRange{0.2, 3.0};
  double absEtaMax = 0.8;
  // Descending Nch thresholds; the corresponding percentile bins live in axes.
  std::vector<double> thresholds;
  AxisConfig thresholdAxis;
  std::vector<double> classMidpoints;
  // C = p0 + p1*u + p2*u^2 + p3*u^3, u = log1p(Nch), clipped to [0,100].
  // Coefficients come from the standalone fit and live in the task JSON,
  // so local, parallel and Condor jobs share exactly the same calibration.
  std::vector<double> coefficients;
  std::vector<double> fitNchRange;
};

struct Rho2PidOutputConfig {
  OutputConfig grouped{
      false, false,
      {AxisBinning::Uniform, 90, 0., 90., {}},
      {AxisBinning::Uniform, 500, 0.2, 3., {}},
      {AxisBinning::Uniform, 30, 0., 30., {}}};
  AxisConfig ptAxis{AxisBinning::Uniform, 28, 0.2, 3., {}};
  bool excludeShortLived = false;
  double shortLivedCtauMaxCm = 1.;
  double threeSubeventMeanPtEtaMax = 0.4;
  std::string centralityMode = "impact_parameter";
  NchCentralityConfig nchCentrality;
  PtRange activityPt{0.2, 3.};
  double activityAbsEtaMin = 0.;
  double activityAbsEtaMax = 0.8;
  std::int64_t maxBufferedBins = 750000;
};

struct PtSpectraOutputConfig {
  double etaMin = -0.8;
  double etaMax = 0.8;
  double rapidityMin = -0.5;
  double rapidityMax = 0.5;
  bool strictPtBounds = true;
  bool strictEtaBounds = true;
  bool strictRapidityBounds = true;
  AxisConfig ptAxis;
  AxisConfig centralityAxis;
  AxisConfig phiAxis;
  AxisConfig etaAxis;
  AxisConfig rapidityAxis;
  AxisConfig impactParameterAxis;
};

struct FlowPbpbPikpOutputConfig {
  double cutEta = 0.8;
  double cutPtPoiMin = 0.2;
  double cutPtPoiMax = 10.;
  double cutPtRefMin = 0.2;
  double cutPtRefMax = 3.;
  int nBootstrap = 10;
  bool useNch = false;

  AxisConfig ptAxis;
  AxisConfig centralityAxis;
  AxisConfig nchAxis;
  AxisConfig qaCentralityAxis;
  AxisConfig qaMultiplicityAxis;
  AxisConfig qaPhiAxis;
  AxisConfig qaEtaAxis;

  std::vector<std::string> regionNames;
  std::vector<double> regionEtaMin;
  std::vector<double> regionEtaMax;
  std::vector<int> regionPtDifferential;
  std::vector<int> regionMasks;

  std::vector<std::string> correlations;
  std::vector<std::string> correlationHeads;
  std::vector<int> correlationPtDifferential;
};

struct AnalysisConfig {
  // Flow particles cover [-flowEtaMax, -flowEtaGap] and
  // [flowEtaGap, flowEtaMax]. Mean-pT particles use an independent interval.
  double flowEtaMax = 0.8;
  double flowEtaGap = 0.4;
  double meanPtEtaMax = 0.4;

  PtRange chargedPt;
  PtRange pionPt;
  PtRange kaonPt;
  PtRange protonPt;

  unsigned int randomSeed = 0;
  double centralityPi = 3.14159265358979323846;
  double centralityReferenceRadiusSquared = 7.84;

  OutputConfig v2PtRhoOutput{
      false,
      false,
      {AxisBinning::Uniform, 90, 0., 90., {}},
      {AxisBinning::Uniform, 1000, 0., 3., {}},
      {AxisBinning::Uniform, 30, 0., 30., {}}};
  bool v2PtRhoUseImpactParameterCentrality = true;
  bool v2PtRhoGroupByHydroMotherEvent = false;
  // When enabled, calibrated Nch percentiles take priority over the legacy
  // impact-parameter / raw-Nch switch. Other workflows do not use this.
  NchCentralityConfig v2PtRhoNchCentrality;
  Rho2PidOutputConfig rho2PidOutput;
  // Additional charged pT variances (unit-event and combination-weighted)
  // use this interval. Covariance keeps the central mean-pT sample.
  double v2PtRhoPtVarianceEtaMax = 0.8;
  bool v2PtRhoUseChargedMultiplicitySelection = true;
  // Optional truth-level removal of charged particles with a short proper
  // decay length.  This is specific to v2-pT-rho; other workflows retain
  // their existing charged-particle definition.
  bool v2PtRhoExcludeShortLived = false;
  double v2PtRhoShortLivedCtauMaxCm = 1.0;
  AxisConfig v2PtRhoNChargedAxis;
  AxisConfig v2PtRhoQaNChargedAxis;
  AxisConfig v2PtRhoQaNchThresholdAxis;
  V2PtRhoQaConfig v2PtRhoQa{
      {AxisBinning::Uniform, 90, 0., 90., {}},
      {AxisBinning::Variable,
       0,
       0.,
       0.,
       {0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65,
        0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.10, 1.20, 1.30,
        1.40, 1.50, 1.60, 1.70, 1.80, 1.90, 2.00, 2.20, 2.40, 2.60,
        2.80, 3.00, 3.50, 4.00, 4.50, 5.00, 5.50, 6.00, 10.0}},
      {AxisBinning::Uniform, 60, 0., 6.283185307179586, {}},
      {AxisBinning::Uniform, 40, -1., 1., {}}};
  OutputConfig c22DeltaPtOutput{
      true,
      true,
      {AxisBinning::Variable,
       0,
       0.,
       0.,
       {0.,  1.,  2.,  3.,  4.,  5.,  6.,  7.,  8.,  9.,  10., 12., 14.,
        16., 18., 20., 25., 30., 35., 40., 45., 50., 55., 60., 65., 70.,
        80., 90.}},
      {AxisBinning::Uniform, 300, 0., 3., {}},
      {AxisBinning::Uniform, 30, 0., 30., {}}};
  PidPtCorrelationsOutputConfig pidPtCorrelationsOutput{
      true,
      true,
      {AxisBinning::Variable,
       0,
       0.,
       0.,
       {0.,  1.,  2.,  3.,  4.,  5.,  6.,  7.,  8.,  9.,  10., 12., 14.,
        16., 18., 20., 25., 30., 35., 40., 45., 50., 55., 60., 65., 70.,
        80., 90.}},
      {AxisBinning::Uniform, 30, 0., 30., {}}};
  PidV2RPGapVarianceOutputConfig pidV2RPGapVarianceOutput;
  PidChargedScOutputConfig pidChargedScOutput;
  FlowPbpbPikpOutputConfig flowPbpbPikpOutput;
  PtSpectraOutputConfig ptSpectraOutput{
      -0.8,
      0.8,
      -0.5,
      0.5,
      true,
      true,
      true,
      {AxisBinning::Variable,
       0,
       0.,
       0.,
       {0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65,
        0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00, 1.10, 1.20, 1.30,
        1.40, 1.50, 1.60, 1.70, 1.80, 1.90, 2.00, 2.20, 2.40, 2.60,
        2.80, 3.00, 3.50, 4.00, 4.50, 5.00, 5.50, 6.00, 10.0}},
      {AxisBinning::Uniform, 90, 0., 90., {}},
      {AxisBinning::Uniform, 60, 0., 6.283185307179586, {}},
      {AxisBinning::Uniform, 40, -1., 1., {}},
      {AxisBinning::Uniform, 1, -0.5, 0.5, {}}};
  bool c22UsePure = false;

  // These working values are set from the selected output mode by each macro.
  bool strictPtBounds = true;
  bool strictEtaBounds = true;
};

inline const AnalysisConfig &defaultConfig() {
  static const AnalysisConfig config;
  return config;
}

inline std::vector<double> makeUniformEdges(int nBins, double min, double max) {
  if (nBins <= 0 || max <= min) {
    throw std::invalid_argument(
        "Uniform axis requires bins > 0 and max > min");
  }
  std::vector<double> edges(static_cast<std::size_t>(nBins) + 1);
  const double width = (max - min) / static_cast<double>(nBins);
  for (int i = 0; i <= nBins; ++i) {
    edges[static_cast<std::size_t>(i)] = min + static_cast<double>(i) * width;
  }
  return edges;
}

inline std::vector<double> makeAxisEdges(const AxisConfig &axis) {
  if (axis.binning == AxisBinning::Variable) {
    if (axis.edges.size() < 2 ||
        !std::is_sorted(axis.edges.begin(), axis.edges.end()) ||
        std::adjacent_find(axis.edges.begin(), axis.edges.end()) !=
            axis.edges.end()) {
      throw std::invalid_argument(
          "Explicit axis edges must contain at least two increasing values");
    }
    return axis.edges;
  }
  return makeUniformEdges(axis.bins, axis.min, axis.max);
}

inline int axisBinCount(const AxisConfig &axis) {
  return static_cast<int>(makeAxisEdges(axis).size()) - 1;
}

// Map a uniform random number to an axis with equal probability per bin.
// This also works for variable-width bootstrap axes without width bias.
inline double sampleAxisCoordinate(const std::vector<double> &edges,
                                   double random) {
  if (edges.size() < 2 || random < 0. || random >= 1.) {
    throw std::invalid_argument("Cannot sample invalid axis or random value");
  }
  const std::size_t nBins = edges.size() - 1;
  const double scaled = random * static_cast<double>(nBins);
  const std::size_t bin =
      std::min(static_cast<std::size_t>(scaled), nBins - 1);
  const double fraction = scaled - static_cast<double>(bin);
  return edges[bin] + fraction * (edges[bin + 1] - edges[bin]);
}

inline PtRange readPtRange(const nlohmann::json &document,
                           const std::string &name) {
  PtRange range{document.at("min").get<double>(),
                document.at("max").get<double>()};
  if (range.max <= range.min) {
    throw std::runtime_error("Invalid pT range for " + name +
                             ": max must be greater than min");
  }
  return range;
}

inline AxisConfig readAxisConfig(const nlohmann::json &document,
                                 const std::string &name) {
  AxisConfig axis;
  const std::string binning = document.at("binning").get<std::string>();
  if (binning == "variable") {
    axis.binning = AxisBinning::Variable;
    axis.edges = document.at("edges").get<std::vector<double>>();
  } else if (binning == "uniform") {
    axis.binning = AxisBinning::Uniform;
    axis.bins = document.at("bins").get<int>();
    axis.min = document.at("min").get<double>();
    axis.max = document.at("max").get<double>();
  } else {
    throw std::runtime_error("Invalid axis '" + name +
                             "': binning must be 'uniform' or 'variable'");
  }
  try {
    makeAxisEdges(axis);
  } catch (const std::exception &error) {
    throw std::runtime_error("Invalid axis '" + name + "': " + error.what());
  }
  return axis;
}

inline OutputConfig readOutputConfig(const nlohmann::json &document,
                                     const std::string &name) {
  const auto &axes = document.at("axes");
  return {document.at("strict_pt_bounds").get<bool>(),
          document.at("strict_eta_bounds").get<bool>(),
          readAxisConfig(axes.at("centrality"), name + ".centrality"),
          readAxisConfig(axes.at("mean_pt"), name + ".mean_pt"),
          readAxisConfig(axes.at("bootstrap"), name + ".bootstrap")};
}

inline V2PtRhoQaConfig readV2PtRhoQaConfig(const nlohmann::json &document,
                                          const std::string &name) {
  const auto &axes = document.at("qa_axes");
  return {readAxisConfig(axes.at("centrality"), name + ".centrality"),
          readAxisConfig(axes.at("pt"), name + ".pt"),
          readAxisConfig(axes.at("phi"), name + ".phi"),
          readAxisConfig(axes.at("eta"), name + ".eta")};
}

inline NchCentralityConfig
readNchCentralityConfig(const nlohmann::json &output,
                        const std::string &name = "v2_pt_rho_output") {
  NchCentralityConfig result;
  if (output.contains("nch_centrality")) {
    const auto &calibration = output.at("nch_centrality");
    result.enabled = calibration.value("enabled", false);
    result.useThresholdClasses = calibration.value("use_threshold_classes", false);
    if (result.useThresholdClasses && !result.enabled) {
      throw std::runtime_error(name + ": threshold classes require nch_centrality.enabled=true");
    }
    if (calibration.contains("thresholds")) {
      result.thresholds = calibration.at("thresholds").get<std::vector<double>>();
      if (result.thresholds.empty()) {
        throw std::runtime_error(name + ": Nch thresholds must not be empty");
      }
      for (std::size_t i = 0; i < result.thresholds.size(); ++i) {
        if (!std::isfinite(result.thresholds[i]) || result.thresholds[i] < 0. ||
            (i > 0 && result.thresholds[i] >= result.thresholds[i - 1])) {
          throw std::runtime_error(name + ": Nch thresholds must be finite, nonnegative and strictly decreasing");
        }
      }
    }
    if (result.useThresholdClasses) {
      if (result.thresholds.empty() || !output.contains("axes") ||
          !output.at("axes").contains("nch_threshold_centrality")) {
        throw std::runtime_error(name + ": threshold classes require thresholds and axes.nch_threshold_centrality");
      }
      result.thresholdAxis = readAxisConfig(
          output.at("axes").at("nch_threshold_centrality"),
          name + ".axes.nch_threshold_centrality");
      const auto edges = makeAxisEdges(result.thresholdAxis);
      if (edges.size() != result.thresholds.size() + 2 || edges.front() != 0. ||
          edges.back() != 100. ||
          !std::all_of(edges.begin(), edges.end(), [](double x) { return std::isfinite(x); })) {
        throw std::runtime_error(name + ": Nch class axis must have thresholds.size()+1 bins covering [0,100]");
      }
      for (std::size_t i = 1; i < edges.size(); ++i) {
        result.classMidpoints.push_back((edges[i - 1] + edges[i]) / 2.);
      }
    }
    result.absEtaMax = calibration.value("abs_eta_max", result.absEtaMax);
    if (calibration.contains("pt_range")) {
      result.ptRange = readPtRange(calibration.at("pt_range"),
                                  name + ".nch_centrality.pt_range");
    }
    if (calibration.contains("curve")) {
      const auto &curve = calibration.at("curve");
      if (curve.at("model").get<std::string>() != "log1p_cubic") {
        throw std::runtime_error("Nch centrality curve requires model log1p_cubic");
      }
      result.coefficients = curve.at("coefficients").get<std::vector<double>>();
      result.fitNchRange = curve.at("fit_nch_range").get<std::vector<double>>();
    } else if (result.enabled && !result.useThresholdClasses) {
      throw std::runtime_error(
          "Enabled nch_centrality requires a fitted curve or explicit threshold classes");
    }
  }
  if (!std::isfinite(result.absEtaMax) || result.absEtaMax <= 0. ||
      !std::isfinite(result.ptRange.min) || result.ptRange.min < 0. ||
      !std::isfinite(result.ptRange.max) ||
      result.ptRange.max <= result.ptRange.min) {
    throw std::runtime_error("Invalid " + name + ".nch_centrality selection");
  }
  if (!result.coefficients.empty() || !result.fitNchRange.empty() ||
      (result.enabled && !result.useThresholdClasses)) {
    if (result.coefficients.size() != 4 || result.fitNchRange.size() != 2 ||
        !std::all_of(result.coefficients.begin(), result.coefficients.end(),
                     [](double p) { return std::isfinite(p); }) ||
        !std::isfinite(result.fitNchRange[0]) || result.fitNchRange[0] < 0. ||
        !std::isfinite(result.fitNchRange[1]) ||
        result.fitNchRange[1] <= result.fitNchRange[0]) {
      throw std::runtime_error("Invalid Nch centrality curve coefficients or fit range");
    }
    const auto &p = result.coefficients;
    const double vertex = p[3] < 0. ? std::max(0., -p[2] / (3. * p[3])) : 0.;
    if (!(p[3] < 0.) ||
        !(p[1] + 2. * p[2] * vertex + 3. * p[3] * vertex * vertex < 0.)) {
      throw std::runtime_error(
          "Nch centrality curve must be monotonically decreasing for Nch >= 0");
    }
  }
  return result;
}

inline Rho2PidOutputConfig
readRho2PidOutputConfig(const nlohmann::json &document, double gap) {
  const std::string name = "rho2_pid_output";
  Rho2PidOutputConfig output;
  output.grouped = readOutputConfig(document, name);
  if (document.contains("max_buffered_bins")) {
    const auto &limit = document.at("max_buffered_bins");
    if (!limit.is_number_integer() || limit.get<std::int64_t>() <= 0) {
      throw std::runtime_error(name + ".max_buffered_bins must be a positive integer");
    }
    output.maxBufferedBins = limit.get<std::int64_t>();
  }
  output.ptAxis = readAxisConfig(document.at("axes").at("pt"), name + ".axes.pt");
  const auto &selection = document.at("selection");
  output.excludeShortLived = selection.value("exclude_short_lived", false);
  output.shortLivedCtauMaxCm = selection.value("short_lived_ctau_max_cm", 1.);
  output.threeSubeventMeanPtEtaMax =
      selection.value("three_subevent_mean_pt_abs_eta_max", gap);
  if (!std::isfinite(output.shortLivedCtauMaxCm) ||
      output.shortLivedCtauMaxCm < 0. ||
      !(output.threeSubeventMeanPtEtaMax > 0. &&
        output.threeSubeventMeanPtEtaMax <= gap)) {
    throw std::runtime_error(name + " requires nonnegative c*tau and a three-subevent mean-pT eta window within the flow gap");
  }
  const auto &centrality = document.at("centrality");
  output.centralityMode = centrality.at("mode").get<std::string>();
  output.nchCentrality = readNchCentralityConfig(centrality, name + ".centrality");
  if (output.centralityMode == "activity") {
    const auto &activity = centrality.at("activity");
    output.activityPt = readPtRange(activity.at("pt_range"), name + ".centrality.activity.pt_range");
    output.activityAbsEtaMin = activity.at("abs_eta_min").get<double>();
    output.activityAbsEtaMax = activity.at("abs_eta_max").get<double>();
    if (!(0. <= output.activityAbsEtaMin &&
          output.activityAbsEtaMin < output.activityAbsEtaMax &&
          std::isfinite(output.activityAbsEtaMax))) {
      throw std::runtime_error("Invalid " + name + ".centrality.activity eta acceptance");
    }
  } else if (output.centralityMode != "impact_parameter" &&
             !(output.centralityMode == "nch_calibrated" &&
               output.nchCentrality.enabled)) {
    throw std::runtime_error(name + " centrality requires impact_parameter, activity or an enabled nch_calibrated curve");
  }
  return output;
}

inline PidPtCorrelationsOutputConfig
readPidPtCorrelationsOutputConfig(const nlohmann::json &document,
                                  const std::string &name) {
  const auto &axes = document.at("axes");
  return {document.at("strict_pt_bounds").get<bool>(),
          document.at("strict_eta_bounds").get<bool>(),
          readAxisConfig(axes.at("centrality"), name + ".centrality"),
          readAxisConfig(axes.at("bootstrap"), name + ".bootstrap")};
}

inline PidV2RPGapVarianceOutputConfig
readPidV2RPGapVarianceOutputConfig(const nlohmann::json &document,
                                    const std::string &name) {
  const auto &selection = document.at("selection");
  const auto &axes = document.at("axes");
  PidV2RPGapVarianceOutputConfig result;
  result.strictPtBounds = selection.at("strict_pt_bounds").get<bool>();
  result.strictEtaBounds = selection.at("strict_eta_bounds").get<bool>();
  result.innerAbsEta = selection.at("inner_abs_eta").get<double>();
  result.etaMax = selection.at("eta_max").get<double>();
  if (!(result.innerAbsEta >= 0. && result.etaMax > result.innerAbsEta) ||
      !std::isfinite(result.innerAbsEta) || !std::isfinite(result.etaMax)) {
    throw std::runtime_error(name + ": require 0 <= inner_abs_eta < eta_max");
  }
  result.centralityAxis = readAxisConfig(axes.at("centrality"),
                                         name + ".axes.centrality");
  result.bootstrapAxis = readAxisConfig(axes.at("bootstrap"),
                                        name + ".axes.bootstrap");
  if (axisBinCount(result.bootstrapAxis) < 2) {
    throw std::runtime_error(name + ": bootstrap axis needs at least 2 bins");
  }
  return result;
}

inline PidChargedScOutputConfig
readPidChargedScOutputConfig(const nlohmann::json &document,
                             const std::string &name) {
  const auto &selection = document.at("selection");
  const auto &axes = document.at("axes");
  PidChargedScOutputConfig result;
  result.strictPtBounds = selection.at("strict_pt_bounds").get<bool>();
  result.strictEtaBounds = selection.at("strict_eta_bounds").get<bool>();
  result.innerAbsEta = selection.at("inner_abs_eta").get<double>();
  result.etaMax = selection.at("eta_max").get<double>();
  if (!std::isfinite(result.innerAbsEta) || !std::isfinite(result.etaMax) ||
      result.innerAbsEta < 0. || result.etaMax <= result.innerAbsEta) {
    throw std::runtime_error(name + ": require 0 <= inner_abs_eta < eta_max");
  }
  result.eventWeight = document.at("event_weight").get<std::string>();
  if (result.eventWeight != "combinations" &&
      result.eventWeight != "mixed_quadruplets") {
    throw std::runtime_error(name +
                             ": event_weight must be combinations or mixed_quadruplets");
  }
  result.flowVarianceEventWeight =
      document.value("flow_variance_event_weight", std::string("combinations"));
  if (result.flowVarianceEventWeight != "combinations" &&
      result.flowVarianceEventWeight != "full_quadruplets") {
    throw std::runtime_error(name +
        ": flow_variance_event_weight must be combinations or full_quadruplets");
  }
  result.centralityAxis =
      readAxisConfig(axes.at("centrality"), name + ".axes.centrality");
  result.bootstrapAxis =
      readAxisConfig(axes.at("bootstrap"), name + ".axes.bootstrap");
  for (const auto &axis : {result.centralityAxis, result.bootstrapAxis}) {
    const auto edges = makeAxisEdges(axis);
    if (!std::all_of(edges.begin(), edges.end(),
                     [](double edge) { return std::isfinite(edge); })) {
      throw std::runtime_error(name + ": axis edges must be finite");
    }
  }
  if (axisBinCount(result.bootstrapAxis) < 2) {
    throw std::runtime_error(name + ": bootstrap axis needs at least 2 bins");
  }
  return result;
}

inline PtSpectraOutputConfig
readPtSpectraOutputConfig(const nlohmann::json &document,
                          const std::string &name) {
  const auto &selection = document.at("selection");
  const auto &axes = document.at("axes");
  PtSpectraOutputConfig config;
  config.etaMin = selection.at("eta_min").get<double>();
  config.etaMax = selection.at("eta_max").get<double>();
  config.rapidityMin = selection.at("rapidity_min").get<double>();
  config.rapidityMax = selection.at("rapidity_max").get<double>();
  config.strictPtBounds =
      selection.at("strict_pt_bounds").get<bool>();
  config.strictEtaBounds =
      selection.at("strict_eta_bounds").get<bool>();
  config.strictRapidityBounds =
      selection.at("strict_rapidity_bounds").get<bool>();
  config.ptAxis = readAxisConfig(axes.at("pt"), name + ".pt");
  config.centralityAxis =
      readAxisConfig(axes.at("centrality"), name + ".centrality");
  config.phiAxis = readAxisConfig(axes.at("phi"), name + ".phi");
  config.etaAxis = readAxisConfig(axes.at("eta"), name + ".eta");
  config.rapidityAxis =
      readAxisConfig(axes.at("rapidity"), name + ".rapidity");
  config.impactParameterAxis = readAxisConfig(
      axes.at("impact_parameter"), name + ".impact_parameter");
  if (config.etaMax <= config.etaMin) {
    throw std::runtime_error(name +
                             " requires eta_min < eta_max");
  }
  const auto rapidityEdges = makeAxisEdges(config.rapidityAxis);
  if (config.rapidityMax <= config.rapidityMin ||
      rapidityEdges.front() != config.rapidityMin ||
      rapidityEdges.back() != config.rapidityMax ||
      rapidityEdges.size() != 2) {
    throw std::runtime_error(name +
                             " requires one rapidity bin spanning rapidity_min to rapidity_max");
  }
  return config;
}

inline FlowPbpbPikpOutputConfig
readFlowPbpbPikpOutputConfig(const nlohmann::json &document,
                             const std::string &name) {
  const auto &selection = document.at("selection");
  const auto &axes = document.at("axes");
  const auto &qaAxes = document.at("qa_axes");
  const auto &regions = document.at("regions");
  const auto &correlations = document.at("correlations");

  FlowPbpbPikpOutputConfig config;
  config.cutEta = selection.at("cut_eta").get<double>();
  config.cutPtPoiMin = selection.at("poi_pt_min").get<double>();
  config.cutPtPoiMax = selection.at("poi_pt_max").get<double>();
  config.cutPtRefMin = selection.at("ref_pt_min").get<double>();
  config.cutPtRefMax = selection.at("ref_pt_max").get<double>();
  config.nBootstrap = document.at("n_bootstrap").get<int>();
  config.useNch = document.at("use_nch").get<bool>();

  config.ptAxis = readAxisConfig(axes.at("pt"), name + ".pt");
  config.centralityAxis =
      readAxisConfig(axes.at("centrality"), name + ".centrality");
  config.nchAxis = readAxisConfig(axes.at("nch"), name + ".nch");
  config.qaCentralityAxis = readAxisConfig(
      qaAxes.at("centrality"), name + ".qa_axes.centrality");
  config.qaMultiplicityAxis = readAxisConfig(
      qaAxes.at("multiplicity"), name + ".qa_axes.multiplicity");
  config.qaPhiAxis =
      readAxisConfig(qaAxes.at("phi"), name + ".qa_axes.phi");
  config.qaEtaAxis =
      readAxisConfig(qaAxes.at("eta"), name + ".qa_axes.eta");

  config.regionNames = regions.at("names").get<std::vector<std::string>>();
  config.regionEtaMin = regions.at("eta_min").get<std::vector<double>>();
  config.regionEtaMax = regions.at("eta_max").get<std::vector<double>>();
  config.regionPtDifferential =
      regions.at("pt_differential").get<std::vector<int>>();
  config.regionMasks = regions.at("masks").get<std::vector<int>>();

  config.correlations =
      correlations.at("configs").get<std::vector<std::string>>();
  config.correlationHeads =
      correlations.at("heads").get<std::vector<std::string>>();
  config.correlationPtDifferential =
      correlations.at("pt_differential").get<std::vector<int>>();

  const std::vector<std::size_t> regionSizes{
      config.regionNames.size(), config.regionEtaMin.size(),
      config.regionEtaMax.size(), config.regionPtDifferential.size(),
      config.regionMasks.size()};
  const std::vector<std::size_t> correlationSizes{
      config.correlations.size(), config.correlationHeads.size(),
      config.correlationPtDifferential.size()};
  if (regionSizes.front() == 0 ||
      !std::all_of(regionSizes.begin() + 1, regionSizes.end(),
                   [&](std::size_t size) { return size == regionSizes[0]; })) {
    throw std::runtime_error(name + " has mismatched GFW region vectors");
  }
  if (correlationSizes.front() == 0 ||
      !std::all_of(correlationSizes.begin() + 1, correlationSizes.end(),
                   [&](std::size_t size) {
                     return size == correlationSizes[0];
                   })) {
    throw std::runtime_error(name +
                             " has mismatched GFW correlation vectors");
  }
  if (config.cutEta <= 0. || config.cutPtPoiMax <= config.cutPtPoiMin ||
      config.cutPtRefMax <= config.cutPtRefMin || config.nBootstrap < 0) {
    throw std::runtime_error(name + " has invalid selection settings");
  }
  return config;
}

inline AnalysisConfig loadAnalysisConfig(
    const std::string &jsonPath, const std::string &requiredOutput = "",
    nlohmann::json *sourceDocument = nullptr) {
  std::ifstream input(jsonPath);
  if (!input.is_open()) {
    throw std::runtime_error("Cannot open analysis configuration: " +
                             jsonPath);
  }

  nlohmann::json document;
  input >> document;
  if (!requiredOutput.empty() && !document.contains(requiredOutput)) {
    throw std::runtime_error("Missing output configuration '" +
                             requiredOutput + "' in " + jsonPath);
  }

  AnalysisConfig config;
  const auto &selection = document.at("selection");
  const auto &flowEta = selection.at("flow_subevents");
  config.flowEtaMax = flowEta.at("eta_max").get<double>();
  config.flowEtaGap = flowEta.at("inner_abs_eta").get<double>();
  config.meanPtEtaMax =
      selection.at("mean_pt_abs_eta_max").get<double>();
  const auto &ptRanges = selection.at("pt_ranges");
  config.chargedPt = readPtRange(ptRanges.at("charged"), "charged");
  config.pionPt = readPtRange(ptRanges.at("pion"), "pion");
  config.kaonPt = readPtRange(ptRanges.at("kaon"), "kaon");
  config.protonPt = readPtRange(ptRanges.at("proton"), "proton");

  const auto &centrality = document.at("centrality_from_impact_parameter");
  config.centralityPi = centrality.at("pi").get<double>();
  config.centralityReferenceRadiusSquared =
      centrality.at("reference_radius_squared").get<double>();

  const auto &bootstrap = document.at("bootstrap");
  config.randomSeed = bootstrap.at("random_seed").get<unsigned int>();

  // Task files contain only their own output block; validate every block
  // that is present, while the caller requires the one used by its workflow.
  if (document.contains("rho2_pid_output")) {
    config.rho2PidOutput =
        readRho2PidOutputConfig(document.at("rho2_pid_output"), config.flowEtaGap);
  }
  if (document.contains("v2_pt_rho_output")) {
    const auto &v2PtRhoOutput = document.at("v2_pt_rho_output");
    config.v2PtRhoOutput =
        readOutputConfig(v2PtRhoOutput, "v2_pt_rho_output");
    config.v2PtRhoUseImpactParameterCentrality =
        v2PtRhoOutput.at("use_impact_parameter_centrality").get<bool>();
    config.v2PtRhoGroupByHydroMotherEvent =
        v2PtRhoOutput.value("group_by_hydro_mother_event", false);
    config.v2PtRhoNchCentrality = readNchCentralityConfig(v2PtRhoOutput);
    config.v2PtRhoPtVarianceEtaMax =
        v2PtRhoOutput.contains("selection")
            ? v2PtRhoOutput.at("selection").value(
                  "pt_variance_abs_eta_max", config.flowEtaMax)
            : config.flowEtaMax;
    config.v2PtRhoUseChargedMultiplicitySelection =
        v2PtRhoOutput.contains("selection")
            ? v2PtRhoOutput.at("selection").value(
                  "charged_rho_multiplicity_selection", true)
            : true;
    config.v2PtRhoExcludeShortLived =
        v2PtRhoOutput.contains("selection")
            ? v2PtRhoOutput.at("selection").value("exclude_short_lived", false)
            : false;
    config.v2PtRhoShortLivedCtauMaxCm =
        v2PtRhoOutput.contains("selection")
            ? v2PtRhoOutput.at("selection").value(
                  "short_lived_ctau_max_cm", 1.0)
            : 1.0;
    if (!std::isfinite(config.v2PtRhoPtVarianceEtaMax) ||
        config.v2PtRhoPtVarianceEtaMax <= 0.) {
      throw std::runtime_error(
          "v2_pt_rho_output.selection.pt_variance_abs_eta_max must be positive and finite");
    }
    if (!std::isfinite(config.v2PtRhoShortLivedCtauMaxCm) ||
        config.v2PtRhoShortLivedCtauMaxCm < 0.) {
      throw std::runtime_error(
          "v2_pt_rho_output.selection.short_lived_ctau_max_cm must be finite and nonnegative");
    }
    config.v2PtRhoNChargedAxis = readAxisConfig(
        v2PtRhoOutput.at("axes").at("n_charged"),
        "v2_pt_rho_output.axes.n_charged");
    config.v2PtRhoQaNChargedAxis = readAxisConfig(
        v2PtRhoOutput.at("qa_axes").at("n_charged"),
        "v2_pt_rho_output.qa_axes.n_charged");
    config.v2PtRhoQa = readV2PtRhoQaConfig(
        v2PtRhoOutput, "v2_pt_rho_output.qa_axes");
    if (config.v2PtRhoNchCentrality.useThresholdClasses) {
      config.v2PtRhoQaNchThresholdAxis = readAxisConfig(
          v2PtRhoOutput.at("qa_axes").at("nch_threshold_centrality"),
          "v2_pt_rho_output.qa_axes.nch_threshold_centrality");
    }
  }
  if (document.contains("c22_delta_pt_output")) {
    const auto &c22Output = document.at("c22_delta_pt_output");
    config.c22DeltaPtOutput =
        readOutputConfig(c22Output, "c22_delta_pt_output");
    config.c22UsePure = c22Output.at("use_pure").get<bool>();
  }
  if (document.contains("pid_pt_correlations_output")) {
    config.pidPtCorrelationsOutput = readPidPtCorrelationsOutputConfig(
        document.at("pid_pt_correlations_output"),
        "pid_pt_correlations_output");
  }
  if (document.contains("pid_v2_rp_gap_variance_output")) {
    config.pidV2RPGapVarianceOutput = readPidV2RPGapVarianceOutputConfig(
        document.at("pid_v2_rp_gap_variance_output"),
        "pid_v2_rp_gap_variance_output");
  }
  if (document.contains("pid_charged_sc_output")) {
    config.pidChargedScOutput = readPidChargedScOutputConfig(
        document.at("pid_charged_sc_output"), "pid_charged_sc_output");
  }
  if (document.contains("flowPbpbPikp_output")) {
    config.flowPbpbPikpOutput = readFlowPbpbPikpOutputConfig(
        document.at("flowPbpbPikp_output"), "flowPbpbPikp_output");
  }
  if (document.contains("pt_spectra_output")) {
    config.ptSpectraOutput = readPtSpectraOutputConfig(
        document.at("pt_spectra_output"), "pt_spectra_output");
  }

  if (config.flowEtaGap < 0. || config.flowEtaMax <= config.flowEtaGap) {
    throw std::runtime_error(
        "selection.flow_subevents requires 0 <= inner_abs_eta < eta_max");
  }
  if (config.meanPtEtaMax <= 0.) {
    throw std::runtime_error(
        "selection.mean_pt_abs_eta_max must be positive");
  }
  if (config.centralityPi <= 0. ||
      config.centralityReferenceRadiusSquared <= 0.) {
    throw std::runtime_error(
        "Centrality conversion constants must be positive");
  }
  if (sourceDocument) {
    *sourceDocument = std::move(document);
  }
  return config;
}

enum class Species { Pion, Kaon, Proton };

struct SpeciesDefinition {
  Species species;
  int absPdg;
  int mask;
  int overlapMask;
  CorrType poiRefA;
  CorrType poiRefB;
  CorrType pure; // 0.8-gap POI-POI c22 for v2{2}
  CorrType fullTwoA;
  CorrType fullTwoB;
  CorrType fourA;
  CorrType fourB;
  CorrType pureFull; // no-gap POI-POI c22 for pure-POI v2{4}
  CorrType pureFour; // no-gap 4POI c24
  const char *flowContainerName;
  const char *speciesName;
  const char *axisLabel;
};

inline const std::array<SpeciesDefinition, 3> &speciesDefinitions() {
  static const std::array<SpeciesDefinition, 3> definitions{
      {{Species::Pion, PDG_t::kPiPlus, Mask::kPion, Mask::kPionOverlap,
        CorrType::Pion08Gap22a, CorrType::Pion08Gap22b, CorrType::PiPi08Gap22,
        CorrType::Pion0Gap22a_Full, CorrType::Pion0Gap22b_Full,
        CorrType::Pion0Gap24a, CorrType::Pion0Gap24b, CorrType::PiPiFull22,
        CorrType::PiPiFull24,
        "FlowContainerPi", "Pion",
        "#pi"},
       {Species::Kaon, PDG_t::kKPlus, Mask::kKaon, Mask::kKaonOverlap,
        CorrType::Kaon08Gap22a, CorrType::Kaon08Gap22b, CorrType::KaKa08Gap22,
        CorrType::Kaon0Gap22a_Full, CorrType::Kaon0Gap22b_Full,
        CorrType::Kaon0Gap24a, CorrType::Kaon0Gap24b, CorrType::KaKaFull22,
        CorrType::KaKaFull24,
        "FlowContainerKa", "Kaon",
        "K"},
       {Species::Proton, PDG_t::kProton, Mask::kProton, Mask::kProtonOverlap,
        CorrType::Prot08Gap22a, CorrType::Prot08Gap22b, CorrType::PrPr08Gap22,
        CorrType::Prot0Gap22a_Full, CorrType::Prot0Gap22b_Full,
        CorrType::Prot0Gap24a, CorrType::Prot0Gap24b, CorrType::PrPrFull22,
        CorrType::PrPrFull24,
        "FlowContainerPr",
        "Proton", "p"}}};
  return definitions;
}

inline const PtRange &ptRangeForPdg(int absPdg, const AnalysisConfig &config) {
  switch (absPdg) {
  case PDG_t::kPiPlus:
    return config.pionPt;
  case PDG_t::kKPlus:
    return config.kaonPt;
  case PDG_t::kProton:
    return config.protonPt;
  default:
    return config.chargedPt;
  }
}

inline const SpeciesDefinition *findSpecies(int absPdg) {
  for (const auto &definition : speciesDefinitions()) {
    if (definition.absPdg == absPdg) {
      return &definition;
    }
  }
  return nullptr;
}
} // namespace ampt_analysis

#endif // AMPT_DATA_ANALYSIS_CONFIG_H
