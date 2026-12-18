#ifndef AMPT_DATA_ANALYSIS_RHO2_PID_H
#define AMPT_DATA_ANALYSIS_RHO2_PID_H

#include "analysisUtils.h"

#include "TAxis.h"
#include "TDirectory.h"
#include "THnSparse.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <initializer_list>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace ampt_rho2_pid {
using ampt_analysis::AnalysisConfig;
using ampt_analysis::CorrelationResult;
using ampt_analysis::Rho2PidOutputConfig;

constexpr int kRealSpecies = 4;
constexpr int kSpecies = 6;
constexpr int kCharged = 0;
constexpr int kPion = 1;
constexpr int kKaon = 2;
constexpr int kProton = 3;
constexpr int kDiluted = 4;
constexpr int kReferenceBit = 1 << (2 * kSpecies);
constexpr int kStatusBins = 2 * kReferenceBit;

struct GapVector {
  std::complex<double> q{0., 0.};
  double count = 0.;

  void add(const std::complex<double> &harmonic) {
    q += harmonic;
    ++count;
  }
};

using GapSides = std::array<GapVector, 2>;

inline CorrelationResult correlate(const GapVector &poi, const GapVector &ref) {
  return {(poi.q * std::conj(ref.q)).real(), poi.count * ref.count};
}

inline CorrelationResult combine(const CorrelationResult &first,
                                 const CorrelationResult &second) {
  return {first.numerator + second.numerator, first.pairs + second.pairs};
}

inline CorrelationResult correlateGap(const GapSides &poi, const GapSides &ref,
                                      bool charged) {
  const auto minus = correlate(poi[0], ref[1]);
  return charged ? minus : combine(minus, correlate(poi[1], ref[0]));
}

struct PionCandidates {
  std::array<std::vector<std::complex<double>>, 2> gap;
  std::vector<double> middlePt;
};

struct EventSamples {
  std::array<GapSides, kSpecies> gap;
  std::array<Event::PtMoments, kSpecies> baselinePt;
  std::array<Event::PtMoments, kSpecies> threeSubeventPt;
  // Include underflow and overflow so differential sums cover the POI range.
  std::vector<std::array<GapSides, kRealSpecies>> differential;
  std::array<bool, 2> dilutionFeasible{};
  double centrality = 0.;
};

template <typename T, typename Add>
void sampleWithoutReplacement(std::vector<T> &candidates, std::size_t count,
                              std::mt19937_64 &random, Add add) {
  for (std::size_t j = 0; j < count; ++j) {
    const auto next = std::uniform_int_distribution<std::size_t>(
        j, candidates.size() - 1)(random);
    std::swap(candidates[j], candidates[next]);
    add(candidates[j]);
  }
}

inline EventSamples collectEvent(const Event &event, const AnalysisConfig &config,
                                 const TAxis &ptAxis, double eventRandom) {
  const auto &output = config.rho2PidOutput;
  EventSamples samples;
  samples.differential.resize(ptAxis.GetNbins() + 2);
  PionCandidates pions;
  int activity = 0;
  for (const auto &track : event.particles) {
    const double pt = track.GetPt();
    const double eta = track.GetEta();
    const double absEta = std::abs(eta);
    const bool charged = ampt_analysis::isChargedPdg(track.pdgPid);
    if (output.centralityMode == "activity" && charged &&
        absEta >= output.activityAbsEtaMin && absEta < output.activityAbsEtaMax &&
        output.activityPt.contains(pt, true)) {
      ++activity;
    }
    if (output.centralityMode == "nch_calibrated" &&
        ampt_analysis::acceptsNchCentralityTrack(track, output.nchCentrality)) {
      ++activity;
    }
    if (!charged || !std::isfinite(absEta) ||
        (output.excludeShortLived &&
         ampt_analysis::isShortLivedPdg(track.pdgPid, output.shortLivedCtauMaxCm))) {
      continue;
    }

    const int absPdg = std::abs(track.pdgPid);
    const auto *definition = ampt_analysis::findSpecies(absPdg);
    const bool isReference = config.chargedPt.contains(pt, config.strictPtBounds);
    const bool isPoi = definition &&
        ampt_analysis::ptRangeForPdg(absPdg, config).contains(pt, config.strictPtBounds);
    const int pid = definition ? 1 + static_cast<int>(definition->species) : 0;
    const bool inBaseline = config.strictEtaBounds ? absEta < config.meanPtEtaMax
                                                   : absEta <= config.meanPtEtaMax;
    const bool inMiddle = absEta < output.threeSubeventMeanPtEtaMax;
    const bool inFlow = absEta > config.flowEtaGap && absEta < config.flowEtaMax;
    const int side = eta < 0. ? 0 : 1;
    const auto addTrack = [&](int species) {
      if (inBaseline) {
        ampt_analysis::addPt(samples.baselinePt[species], pt);
      }
      if (inMiddle) {
        ampt_analysis::addPt(samples.threeSubeventPt[species], pt);
      }
      if (inFlow) {
        const auto harmonic = std::polar(1., 2. * track.GetPhi());
        samples.gap[species][side].add(harmonic);
        samples.differential[ptAxis.FindFixBin(pt)][species][side].add(harmonic);
        if (species == kPion) {
          pions.gap[side].push_back(harmonic);
        }
      }
    };
    if (isReference) {
      addTrack(kCharged);
    }
    if (isPoi) {
      addTrack(pid);
      if (pid == kPion && inMiddle) {
        pions.middlePt.push_back(pt);
      }
    }
  }

  samples.centrality = ampt_analysis::centralityFromImpactParameter(event.imp, config);
  if (output.centralityMode == "activity") {
    samples.centrality = activity;
  } else if (output.centralityMode == "nch_calibrated") {
    samples.centrality = ampt_analysis::centralityFromNch(activity, output.nchCentrality);
  }
  // Reuse the original event identity, with an independent random stream
  // for each target. A/C/B counts match the target event exactly when feasible.
  const auto seed = static_cast<std::uint64_t>(eventRandom * 0x1p53);
  for (int target : {kKaon, kProton}) {
    const int pseudo = kDiluted + target - kKaon;
    const auto middleCount = samples.threeSubeventPt[target].count;
    const auto minusCount = static_cast<std::size_t>(samples.gap[target][0].count);
    const auto plusCount = static_cast<std::size_t>(samples.gap[target][1].count);
    if (middleCount > pions.middlePt.size() || minusCount > pions.gap[0].size() ||
        plusCount > pions.gap[1].size()) {
      continue;
    }
    samples.dilutionFeasible[pseudo - kDiluted] = true;
    std::mt19937_64 random(ampt_analysis::mixEventKey(seed ^ target));
    sampleWithoutReplacement(pions.middlePt, middleCount, random, [&](double pt) {
      ampt_analysis::addPt(samples.threeSubeventPt[pseudo], pt);
    });
    sampleWithoutReplacement(pions.gap[0], minusCount, random,
                             [&](const auto &q) { samples.gap[pseudo][0].add(q); });
    sampleWithoutReplacement(pions.gap[1], plusCount, random,
                             [&](const auto &q) { samples.gap[pseudo][1].add(q); });
  }
  return samples;
}

using Axis = std::vector<double>;

inline Axis integerAxis(int count) {
  Axis edges(count + 1);
  for (int i = 0; i <= count; ++i) {
    edges[i] = i - 0.5;
  }
  return edges;
}

inline std::unique_ptr<THnSparseD> makeHistogram(
    const char *name, std::initializer_list<const Axis *> axes,
    std::initializer_list<const char *> titles) {
  std::vector<int> bins;
  std::vector<double> min, max;
  for (const auto *axis : axes) {
    bins.push_back(static_cast<int>(axis->size()) - 1);
    min.push_back(axis->front());
    max.push_back(axis->back());
  }
  auto result = std::make_unique<THnSparseD>(
      name, name, bins.size(), bins.data(), min.data(), max.data());
  int dimension = 0;
  for (const auto *axis : axes) {
    result->SetBinEdges(dimension, axis->data());
    result->GetAxis(dimension)->SetTitle(*(titles.begin() + dimension));
    ++dimension;
  }
  return result;
}

template <std::size_t N>
void labelAxis(TAxis &axis, const std::array<const char *, N> &labels) {
  for (std::size_t i = 0; i < N; ++i) {
    axis.SetBinLabel(i + 1, labels[i]);
  }
}

template <std::size_t N>
void fillMoments(THnSparseD &histogram, std::array<int, N> bins,
                 std::initializer_list<double> values) {
  // Integer bin addressing avoids a search on each axis for each moment.
  THnBase &base = histogram;
  int moment = 0;
  for (double value : values) {
    bins.back() = ++moment;
    if (value != 0.) {
      base.FillBin(histogram.GetBin(bins.data(), true), value);
    }
  }
}

inline double ptPairs(const Event::PtMoments &moments) {
  const double count = static_cast<double>(moments.count);
  return count * (count - 1.);
}

inline constexpr std::array<const char *, kSpecies> speciesLabels{
    "Charged", "Pion", "Kaon", "Proton", "PionAsKaon", "PionAsProton"};

inline constexpr std::array<const char *, 20> pairLabels{
    "Events", "PoiRefNumerator", "PoiRefPairs", "RefRefNumerator", "RefRefPairs",
    "MeanPt", "MeanPtSquared", "Mult", "PtSum", "PtPairs", "PtPairMeanTimesPairs",
    "MeanPtTimesPtPairs", "PoiRefNumeratorTimesMult", "PoiRefPairsTimesMult",
    "RefRefNumeratorTimesMult", "RefRefPairsTimesMult",
    "PoiRefPerEvent", "RefRefPerEvent", "MeanPtTimesPoiRefPairs",
    "MeanPtTimesPoiRefPairsTimesMult"};

inline constexpr std::array<const char *, 12> inclusiveLabels{
    "PoiRefNumerator", "PoiRefPairs", "PureNumerator", "PurePairs",
    "PtEvents", "MeanPt", "MeanPtSquared", "Mult", "PtSum", "PtPairs",
    "PtPairMeanTimesPairs", "MeanPtTimesPtPairs"};

inline constexpr std::array<const char *, 5> legacyLabels{
    "Events", "PoiRefNumeratorTimesMult", "PoiRefPairsTimesMult",
    "RefRefNumeratorTimesMult", "RefRefPairsTimesMult"};

inline constexpr std::array<const char *, 5> differentialLabels{
    "SelectedPoiInFlowEta", "PoiRefNumerator", "PoiRefPairs",
    "PoiRefNumeratorTimesChargedMult", "PoiRefPairsTimesChargedMult"};

class Output {
public:
  Output(const Axis &cent, const Axis &meanPt, const Axis &groups,
         const Axis &pt, const char *centTitle, bool threeSubevent)
      : threeSubevent(threeSubevent) {
    const Axis species = integerAxis(kSpecies);
    const Axis status = integerAxis(kStatusBins);
    const Axis pair = integerAxis(pairLabels.size());
    const Axis inclusive = integerAxis(inclusiveLabels.size());
    const Axis differential = integerAxis(differentialLabels.size());
    eventStatus = makeHistogram("hEventStatus", {&cent, &groups, &status},
                                {centTitle, "Subsample", "Validity mask"});
    matrix = makeHistogram("hPairMoments",
        {&meanPt, &cent, &groups, &species, &species, &status, &pair},
        {"[p_{T}] (GeV/c)", centTitle, "Subsample", "Flow species X",
         "Mean-p_{T} species Y", "Validity mask", "Moment"});
    centMoments = makeHistogram("hInclusiveMoments",
        {&cent, &groups, &species, &inclusive},
        {centTitle, "Subsample", "Species", "Moment"});
    differentialMoments = makeHistogram("hDifferentialMoments",
        {&pt, &meanPt, &cent, &groups, &species, &status, &differential},
        {"POI p_{T} (GeV/c)", "Charged [p_{T}] (GeV/c)", centTitle,
         "Subsample", "Flow species", "Validity mask", "Moment"});

    labelAxis(*matrix->GetAxis(3), speciesLabels);
    labelAxis(*matrix->GetAxis(4), speciesLabels);
    labelAxis(*matrix->GetAxis(6), pairLabels);
    labelAxis(*centMoments->GetAxis(2), speciesLabels);
    labelAxis(*centMoments->GetAxis(3), inclusiveLabels);
    labelAxis(*differentialMoments->GetAxis(4), speciesLabels);
    labelAxis(*differentialMoments->GetAxis(6), differentialLabels);
    if (threeSubevent) {
      const Axis feasibility = integerAxis(4);
      dilutionStatus = makeHistogram("hDilutionStatus",
          {&cent, &groups, &feasibility}, {centTitle, "Subsample", "Feasibility mask"});
    } else {
      const Axis legacy = integerAxis(legacyLabels.size());
      legacyDiagonal = makeHistogram("hLegacyDiagonalMoments",
          {&meanPt, &cent, &groups, &species, &legacy},
          {"[p_{T}] (GeV/c)", centTitle, "Subsample", "Species", "Moment"});
      labelAxis(*legacyDiagonal->GetAxis(3), speciesLabels);
      labelAxis(*legacyDiagonal->GetAxis(4), legacyLabels);
    }
  }

  void fill(const EventSamples &samples, double group) {
    const int cent = matrix->GetAxis(1)->FindFixBin(samples.centrality);
    const int groupBin = matrix->GetAxis(2)->FindFixBin(group);
    const auto &pt = threeSubevent ? samples.threeSubeventPt : samples.baselinePt;
    const int speciesCount = threeSubevent ? kSpecies : kRealSpecies;
    const auto &ref = samples.gap[kCharged];
    const auto refRef = correlateGap(ref, ref, true);
    std::array<CorrelationResult, kSpecies> flow{};
    std::array<int, kSpecies> meanPtBins{};
    int status = refRef.hasPairs() ? kReferenceBit : 0;
    for (int species = 0; species < speciesCount; ++species) {
      const auto &poi = samples.gap[species];
      flow[species] = correlateGap(poi, ref, species == kCharged);
      if (flow[species].hasPairs()) {
        status |= 1 << species;
      }
      if (pt[species].count > 0) {
        status |= 1 << (kSpecies + species);
        meanPtBins[species] = matrix->GetAxis(0)->FindFixBin(pt[species].mean());
      }
      if (threeSubevent || pt[kCharged].count > 0) {
        fillInclusive(cent, groupBin, species, pt[species], poi, ref);
      }
    }
    const int statusBin = status + 1;
    eventStatus->Fill(samples.centrality, group, status);
    if (dilutionStatus) {
      const int feasible = samples.dilutionFeasible[0] + 2 * samples.dilutionFeasible[1];
      dilutionStatus->Fill(samples.centrality, group, feasible);
    }

    for (int x = 0; x < speciesCount; ++x) {
      if (!flow[x].hasPairs() || !refRef.hasPairs()) {
        continue;
      }
      for (int y = 0; y < speciesCount; ++y) {
        if (pt[y].count == 0) {
          continue;
        }
        const auto &p = pt[y];
        const double count = p.count;
        const double mean = p.mean();
        const double pairs = ptPairs(p);
        const std::array<int, 7> bins{
            meanPtBins[y], cent, groupBin, x + 1, y + 1, statusBin, 0};
        fillMoments(*matrix, bins,
            {1., flow[x].numerator, flow[x].pairs, refRef.numerator, refRef.pairs,
             mean, mean * mean, count, p.sum, pairs, p.sum * p.sum - p.sumSquares,
             mean * pairs, count * flow[x].numerator, count * flow[x].pairs,
             count * refRef.numerator, count * refRef.pairs,
             flow[x].value(), refRef.value(), mean * flow[x].pairs,
             mean * flow[x].pairs * count});
      }
      // Match the distinct group acceptance of calculate_v2ptrho's hCharged
      // and PID meanptCentNbs inputs.
      if (legacyDiagonal && pt[kCharged].count > 0 && pt[x].count > 0 &&
          refRef.isPhysical() &&
          (x == kCharged || flow[x].value() != 0.)) {
        const double count = pt[x].count;
        fillMoments(*legacyDiagonal, std::array<int, 5>{meanPtBins[x], cent, groupBin, x + 1, 0},
                    {1., count * flow[x].numerator, count * flow[x].pairs,
                     count * refRef.numerator, count * refRef.pairs});
      }
    }

    if (pt[kCharged].count > 0) {
      const double count = pt[kCharged].count;
      for (std::size_t bin = 0; bin < samples.differential.size(); ++bin) {
        for (int x = 0; x < kRealSpecies; ++x) {
          const auto &poi = samples.differential[bin][x];
          if (poi[0].count + poi[1].count == 0.) {
            continue;
          }
          // Both orientations define the differential charged POI also.
          // Integrated charged flow counts each unordered pair once.
          const auto d = correlateGap(poi, ref, false);
          fillMoments(*differentialMoments,
                      std::array<int, 7>{static_cast<int>(bin), meanPtBins[kCharged],
                                         cent, groupBin, x + 1, statusBin, 0},
                      {poi[0].count + poi[1].count, d.numerator, d.pairs,
                       d.numerator * count, d.pairs * count});
        }
      }
    }
  }

  Long64_t bufferedBins() const {
    Long64_t bins = 0;
    for (const auto *histogram : histograms()) {
      if (histogram) {
        bins += histogram->GetNbins();
      }
    }
    return bins;
  }

  void writeAndReset(TDirectory &directory) {
    for (auto *histogram : histograms()) {
      if (!histogram) {
        continue;
      }
      if (directory.WriteTObject(histogram) <= 0) {
        throw std::runtime_error(std::string("Cannot write ") + histogram->GetName());
      }
      histogram->Reset();
    }
  }

private:
  std::array<THnSparseD *, 6> histograms() const {
    return {eventStatus.get(), matrix.get(), centMoments.get(),
            differentialMoments.get(), legacyDiagonal.get(), dilutionStatus.get()};
  }

  void fillInclusive(int cent, int group, int species, const Event::PtMoments &pt,
                     const GapSides &poi, const GapSides &ref) {
    auto minus = correlate(poi[0], ref[1]);
    auto plus = correlate(poi[1], ref[0]);
    if (!minus.isPhysical()) {
      minus = {};
    }
    if (!plus.isPhysical() || species == kCharged) {
      plus = {};
    }
    const auto flow = combine(minus, plus);
    auto pure = correlate(poi[0], poi[1]);
    if (!pure.isPhysical()) {
      pure = {};
    }
    const double mean = pt.mean();
    const double pairs = ptPairs(pt);
    fillMoments(*centMoments, std::array<int, 4>{cent, group, species + 1, 0},
                {flow.numerator, flow.pairs, pure.numerator, pure.pairs,
                 pt.count > 0 ? 1. : 0., mean, mean * mean, static_cast<double>(pt.count),
                 pt.sum, pairs, pt.sum * pt.sum - pt.sumSquares, mean * pairs});
  }

  bool threeSubevent;
  std::unique_ptr<THnSparseD> eventStatus;
  std::unique_ptr<THnSparseD> matrix;
  std::unique_ptr<THnSparseD> centMoments;
  std::unique_ptr<THnSparseD> differentialMoments;
  std::unique_ptr<THnSparseD> legacyDiagonal;
  std::unique_ptr<THnSparseD> dilutionStatus;
};
} // namespace ampt_rho2_pid

#endif // AMPT_DATA_ANALYSIS_RHO2_PID_H
