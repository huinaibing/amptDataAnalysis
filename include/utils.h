#ifndef AMPT_DATA_ANALYSIS_FLOW_CONTAINER_UTILS_H
#define AMPT_DATA_ANALYSIS_FLOW_CONTAINER_UTILS_H

#include "analysisUtils.h"

#include "../external/o2physics/FlowContainerRoot.h"
#include "TProfile3D.h"

inline constexpr int kCompatibilityBootstrapSubsamples = 30;

namespace ampt_analysis {
inline void fillFlowProfile(FlowContainer &output, const char *profileName,
                            double centrality,
                            const CorrelationResult &correlation,
                            double random) {
  if (correlation.isPhysical()) {
    output.FillProfile(profileName, centrality, correlation.value(),
                       correlation.pairs, random);
  }
}

inline void fillFlowMeanPtProduct(FlowContainer &output,
                                  const char *profileName, double centrality,
                                  const CorrelationResult &correlation,
                                  const Event::PtMoments &moments,
                                  double random) {
  if (correlation.isPhysical() && moments.count > 0) {
    output.FillProfile(
        profileName, centrality, correlation.value() * moments.mean(),
        correlation.pairs * static_cast<double>(moments.count), random);
  }
}

inline void fillTrackWeightedFlow(FlowContainer &output,
                                  const char *profileName, double centrality,
                                  const CorrelationResult &correlation,
                                  const Event::PtMoments &moments,
                                  double random) {
  if (correlation.isPhysical() && moments.count > 0) {
    output.FillProfile(profileName, centrality, correlation.value(),
                       correlation.pairs * static_cast<double>(moments.count),
                       random);
  }
}

inline void fillPtPairMoments(FlowContainer &output, double centrality,
                              const Event::PtMoments &moments, double random) {
  if (moments.count < 2) {
    return;
  }

  const double count = static_cast<double>(moments.count);
  const double orderedPairs = count * (count - 1.);
  output.FillProfile("ptAve", centrality, moments.mean(), orderedPairs, random);
  output.FillProfile("ptSquareAve", centrality, moments.distinctPairMean(),
                     orderedPairs, random);
}

inline void fillMeanPtMoments(FlowContainer &output, double centrality,
                              const Event::PtMoments &moments, double random) {
  if (moments.count == 0) {
    return;
  }
  output.FillProfile("hMeanPt", centrality, moments.mean(),
                     static_cast<double>(moments.count), random);
  fillPtPairMoments(output, centrality, moments, random);
}

// Additional charged rho inputs; every valid event contributes weight 1.
// Retain the existing per-correlator validity conditions and central-mean-pT
// event requirement. Full pT moments share the distinct-pair sample (N >= 2).
inline void fillChargedRhoUnitEvent(
    FlowContainer &output, double centrality, const CorrelationResult &gap,
    const CorrelationResult &fullTwo, const CorrelationResult &fullFour,
    const Event::PtMoments &centralMoments,
    const Event::PtMoments &fullMoments, double random) {
  if (centralMoments.count == 0) {
    return;
  }
  const double meanPt = centralMoments.mean();
  output.FillProfile("hMeanPt", centrality, meanPt, 1., random);
  if (gap.isPhysical()) {
    output.FillProfile("c22", centrality, gap.value(), 1., random);
    output.FillProfile("covV2Pt", centrality, gap.value() * meanPt, 1., random);
  }
  if (fullTwo.isPhysical()) {
    output.FillProfile("c22Full", centrality, fullTwo.value(), 1., random);
  }
  if (fullFour.isPhysical()) {
    output.FillProfile("c24", centrality, fullFour.value(), 1., random);
  }
  if (fullMoments.count >= 2) {
    output.FillProfile("hMeanPtFull", centrality, fullMoments.mean(), 1., random);
    output.FillProfile("ptSquareAveFull", centrality,
                       fullMoments.distinctPairMean(), 1., random);
  }
  // No c22TrackWeight: with event weight 1 it is identical to c22.
  // No ptAveFull: with event weight 1 on the same N >= 2 sample it is
  // identical to hMeanPtFull. Downstream can reuse these two profiles.
}

// Only the weighted comparison branch uses this validity rule. In particular,
// finite correlators equal to +/-1 are retained without an absolute-value cut.
inline void fillChargedRhoWeightedValue(
    FlowContainer &output, const char *profileName, double centrality,
    double value, double weight, double random) {
  if (weight > 0. && std::isfinite(weight) && std::isfinite(value)) {
    output.FillProfile(profileName, centrality, value, weight, random);
  }
}

// Combination-weighted full-eta pT inputs. Existing charged c22Full/c24
// already carry their own pair/quadruplet weights; do not duplicate them.
inline void fillChargedRhoWeightedPtMoments(
    FlowContainer &output, double centrality,
    const Event::PtMoments &fullMoments, double random) {
  if (fullMoments.count == 0) {
    return;
  }
  const double count = static_cast<double>(fullMoments.count);
  fillChargedRhoWeightedValue(output, "hMeanPtFull", centrality,
                              fullMoments.mean(), count, random);
  if (fullMoments.count < 2) {
    return;
  }
  const double orderedPairs = count * (count - 1.);
  fillChargedRhoWeightedValue(output, "ptAveFull", centrality,
                              fullMoments.mean(), orderedPairs, random);
  fillChargedRhoWeightedValue(output, "ptSquareAveFull", centrality,
                              fullMoments.distinctPairMean(), orderedPairs,
                              random);
}

// The nine combination-weighted rho inputs share charged multiplicity cuts.
// Other charged profiles, the unit-event container and PID retain their
// existing samples and shared CorrelationResult::isPhysical() checks.
inline void fillChargedRhoWeightedInputs(
    FlowContainer &output, double centrality, const CorrelationResult &gap,
    const CorrelationResult &fullTwo, const CorrelationResult &fullFour,
    const CorrelationResult &halfGap, const Event::PtMoments &centralMoments,
    const Event::PtMoments &fullMoments, const ChargedRhoCounts &counts,
    double random, bool useChargedMultiplicitySelection = true) {
  if (centralMoments.count == 0 ||
      (useChargedMultiplicitySelection && !counts.accepts(centralMoments.count))) {
    return;
  }
  const auto fillCorrelation = [&](const char *name,
                                   const CorrelationResult &correlation,
                                   double valueFactor = 1.,
                                   double weightFactor = 1.) {
    if (!(correlation.pairs > 0.) || !std::isfinite(correlation.pairs)) {
      return;
    }
    const double value = correlation.value();
    if (!std::isfinite(value)) {
      return;
    }
    fillChargedRhoWeightedValue(output, name, centrality, value * valueFactor,
                                correlation.pairs * weightFactor, random);
  };
  const double count = static_cast<double>(centralMoments.count);
  const double meanPt = centralMoments.mean();
  fillCorrelation("covV2Pt", gap, meanPt, count);
  fillCorrelation("c22TrackWeight", gap, 1., count);
  fillChargedRhoWeightedValue(output, "hMeanPt", centrality, meanPt, count,
                              random);
  fillChargedRhoWeightedPtMoments(output, centrality, fullMoments, random);
  if (!useChargedMultiplicitySelection ||
      (counts.negativeHalf > 0 && counts.positiveHalf > 0)) {
    fillCorrelation("c22Full", fullTwo);
    fillCorrelation("c22Gap0", halfGap);
  }
  if (!useChargedMultiplicitySelection ||
      (counts.negativeHalf > 1 && counts.positiveHalf > 1)) {
    fillCorrelation("c24", fullFour);
  }
}

/**
 * Fill the processData-style meanptCentNbs profiles from correlations that
 * were already calculated in the species loop.
 */
inline void fillV2PtRhoMeanPtProfiles(
    double centrality, double bootstrap, const Event::PtMoments &pidMoments,
    const CorrelationResult &refRef,
    const CorrelationResult &poiRef, const CorrelationResult &pure,
    TProfile3D &poiRefProfile, TProfile3D &refRefProfile,
    TProfile3D &pureProfile, TProfile3D &meanPtProfile) {
  if (pidMoments.count == 0 || !refRef.isPhysical() || !poiRef.hasPairs() ||
      poiRef.value() == 0.) {
    return;
  }

  const double meanPt = pidMoments.mean();
  const double count = static_cast<double>(pidMoments.count);
  poiRefProfile.Fill(meanPt, centrality, bootstrap, poiRef.value(),
                     count * poiRef.pairs);
  refRefProfile.Fill(meanPt, centrality, bootstrap, refRef.value(),
                     count * refRef.pairs);
  meanPtProfile.Fill(meanPt, centrality, bootstrap, meanPt, count);

  // POI-ref/ref-ref are valid independently of the POI-POI result.
  if (!pure.isPhysical()) {
    return;
  }
  pureProfile.Fill(meanPt, centrality, bootstrap, pure.value(), pure.pairs);
}
} // namespace ampt_analysis

// Compatibility wrappers for existing user macros outside this repository.
inline void CalculateAndFill(GFW *gfw, const CorrConfigManager &manager,
                             CorrType type, FlowContainer *output,
                             const char *profileName, double centrality,
                             float random) {
  const auto correlation =
      ampt_analysis::calculateCorrelation(*gfw, manager, type);
  ampt_analysis::fillFlowProfile(*output, profileName, centrality, correlation,
                                 random);
}

template <typename Predicate>
inline void CalculateCovV2ChargedPt(GFW *gfw, const CorrConfigManager &manager,
                                    CorrType type, FlowContainer *output,
                                    const Event &event, double centrality,
                                    const Predicate &accept, float random,
                                    const char *profileName = "covV2Pt") {
  const auto correlation =
      ampt_analysis::calculateCorrelation(*gfw, manager, type);
  const auto moments = event.GetPtMoments(accept);
  ampt_analysis::fillFlowMeanPtProduct(*output, profileName, centrality,
                                       correlation, moments, random);
}

template <typename Predicate>
inline void
CalculateC22TrackWeight(GFW *gfw, const CorrConfigManager &manager,
                        CorrType type, FlowContainer *output,
                        const Event &event, double centrality,
                        const Predicate &accept, float random,
                        const char *profileName = "c22TrackWeight") {
  const auto correlation =
      ampt_analysis::calculateCorrelation(*gfw, manager, type);
  const auto moments = event.GetPtMoments(accept);
  ampt_analysis::fillTrackWeightedFlow(*output, profileName, centrality,
                                       correlation, moments, random);
}

inline double getPidC22InOneEvent(GFW *gfw, const GFW::CorrConfig &configA,
                                  const GFW::CorrConfig &configB) {
  const auto a = ampt_analysis::calculateCorrelation(*gfw, configA);
  const auto b = ampt_analysis::calculateCorrelation(*gfw, configB);
  const ampt_analysis::CorrelationResult combined{a.numerator + b.numerator,
                                                  a.pairs + b.pairs};
  return combined.value();
}

inline void
FillMeanptCentBSProfile(const double &centrality, const double &random,
                        const double &pidMeanPt, const double &nPid, GFW *gfw,
                        const CorrConfigManager &manager, CorrType typeA,
                        CorrType typeB, CorrType pureType,
                        TProfile3D *poiRefProfile, TProfile3D *refRefProfile,
                        TProfile3D *pureProfile, TProfile3D *meanPtProfile) {
  if (!gfw || !poiRefProfile || !refRefProfile || !pureProfile ||
      !meanPtProfile || nPid <= 0.) {
    return;
  }

  Event::PtMoments pidMoments;
  pidMoments.count = static_cast<std::size_t>(nPid);
  pidMoments.sum = pidMeanPt * nPid;

  const auto refRef =
      ampt_analysis::calculateCorrelation(*gfw, manager, CorrType::Ref08Gap22);
  const auto poiRef =
      ampt_analysis::calculateCombinedCorrelation(*gfw, manager, typeA, typeB);
  const auto pure =
      ampt_analysis::calculateCorrelation(*gfw, manager, pureType);
  const auto bootstrapEdges = ampt_analysis::makeUniformEdges(
      kCompatibilityBootstrapSubsamples, 0.,
      static_cast<double>(kCompatibilityBootstrapSubsamples));
  const double bootstrap =
      ampt_analysis::sampleAxisCoordinate(bootstrapEdges, random);
  ampt_analysis::fillV2PtRhoMeanPtProfiles(
      centrality, bootstrap, pidMoments, refRef, poiRef, pure,
      *poiRefProfile, *refRefProfile, *pureProfile, *meanPtProfile);
}

#endif // AMPT_DATA_ANALYSIS_FLOW_CONTAINER_UTILS_H
