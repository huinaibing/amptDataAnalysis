/**
 * @file corrConfigManager.h
 * @author your name (you@domain.com)
 * @brief
 * @version 0.1
 * @date 2026-04-21
 * @example
 *  GFW gfw;
    CorrConfigManager mgr(gfw);
    auto &cfg_ref = mgr.Get(CorrType::Ref08Gap22);
    double cum = gfw.Calculate(cfg_ref, 0, false).real();
    double npair = gfw.Calculate(cfg_ref, 0, true).real();
 *
 * @copyright Copyright (c) 2026
 *
 */

#ifndef AMPT_DATA_ANALYSIS_CORR_CONFIG_MANAGER_H
#define AMPT_DATA_ANALYSIS_CORR_CONFIG_MANAGER_H

#include "../external/o2physics/GFWRoot.h"
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

// ==================== 1. 定义枚举：彻底替代魔法数字
// ====================
enum class CorrType {
  // --- Reference 流 (0-4) ---
  Ref08Gap22,
  Ref0Gap24,
  Ref0Gap22,
  Ref08Gap32,
  Ref08Gap34,

  // --- 粒子鉴别：0.8 快度区，2阶谐波 (5-10) ---
  Pion08Gap22a,
  Pion08Gap22b,
  Kaon08Gap22a,
  Kaon08Gap22b,
  Prot08Gap22a,
  Prot08Gap22b,

  // --- 粒子鉴别：全快度区，4阶谐波 (11-16) ---
  Pion0Gap24a,
  Pion0Gap24b,
  Kaon0Gap24a,
  Kaon0Gap24b,
  Prot0Gap24a,
  Prot0Gap24b,

  // --- 粒子鉴别：0.8 快度区，3阶谐波 (17-22) ---
  Pion08Gap32a,
  Pion08Gap32b,
  Kaon08Gap32a,
  Kaon08Gap32b,
  Prot08Gap32a,
  Prot08Gap32b,

  // --- 粒子鉴别：全快度区，6阶谐波 (23-28) ---
  Pion0Gap34a,
  Pion0Gap34b,
  Kaon0Gap34a,
  Kaon0Gap34b,
  Prot0Gap34a,
  Prot0Gap34b,

  // --- 相同粒子关联 (29-34) ---
  PiPi08Gap22,
  KaKa08Gap22,
  PrPr08Gap22,
  PiPi08Gap32,
  KaKa08Gap32,
  PrPr08Gap32,

  // --- 粒子鉴别：全快度区，2阶谐波 (35-40) ---
  Pion0Gap22a_Full,
  Pion0Gap22b_Full, // 注意：加了_Full避免与上面重名
  Kaon0Gap22a_Full,
  Kaon0Gap22b_Full,
  Prot0Gap22a_Full,
  Prot0Gap22b_Full,

  // --- 相同粒子关联：全快度区，无 gap ---
  PiPiFull24,
  KaKaFull24,
  PrPrFull24,
  PiPiFull22,
  KaKaFull22,
  PrPrFull22,

  // Charged zero-gap two-subevent term for the rho flow variance.
  RefHalfGap22,

  kTotal // 标记总数，不要删
};

// ==================== 2. 定义元数据结构体 ====================
struct CorrMeta {
  CorrType type;
  const char *config_str; // GFW 配置字符串
  const char *name;       // 配置名字
  // 分类信息，方便后续批量处理
  enum class Particle { kRef, kPi, kKa, kPr };
  Particle particle;
  int harmonic; // 阶数 (2, 3)
};

struct Mask {
  static constexpr int kRef = 1 << 0;           // 1
  static constexpr int kPion = 1 << 1;          // 2
  static constexpr int kKaon = 1 << 2;          // 4
  static constexpr int kProton = 1 << 3;        // 8
  static constexpr int kPionOverlap = 1 << 4;   // 16
  static constexpr int kKaonOverlap = 1 << 5;   // 32
  static constexpr int kProtonOverlap = 1 << 6; // 64
};

// ==================== 3. 管理器类 (核心) ====================
class CorrConfigManager {
public:
  /**
   * @brief 构造函数：一键完成 Region 初始化 和 CorrConfig 生成
   * @param fGFW 指针
   * @param etaGap 默认 0.4
   * @param etaMax 默认 0.8
   */
  explicit CorrConfigManager(GFW &gfw, double etaGap = 0.4, double etaMax = 0.8)
      : mGfw(gfw) {
    if (etaGap < 0. || etaMax <= etaGap) {
      throw std::invalid_argument(
          "CorrConfigManager requires 0 <= etaGap < etaMax");
    }
    // 第一步：初始化所有 Region
    initRegions(etaGap, etaMax);
    // 第二步：初始化所有 CorrConfig
    initConfigs();
    mGfw.CreateRegions();
  }

  CorrConfigManager(GFW *gfw, double etaGap = 0.4, double etaMax = 0.8)
      : CorrConfigManager(requireGfw(gfw), etaGap, etaMax) {}

  // --- 核心访问接口 1：按枚举获取配置 (最推荐，编译期检查) ---
  const GFW::CorrConfig &Get(CorrType type) const {
    return mCorrConfigs.at(static_cast<std::size_t>(type));
  }

  // --- 核心访问接口 2：按名字字符串获取配置 ---
  const GFW::CorrConfig &Get(const std::string &name) const {
    const auto it = mNameToIndex.find(name);
    if (it == mNameToIndex.end()) {
      throw std::runtime_error("CorrConfig name not found: " + name);
    }
    return mCorrConfigs[it->second];
  }

  // --- 批量处理接口：获取某一类粒子的所有配置 ---
  std::vector<CorrType> GetByParticle(CorrMeta::Particle p) const {
    std::vector<CorrType> res;
    for (const auto &meta : mMetas) {
      if (meta.particle == p)
        res.push_back(meta.type);
    }
    return res;
  }

  std::size_t Size() const { return mCorrConfigs.size(); }

private:
  static GFW &requireGfw(GFW *gfw) {
    if (!gfw) {
      throw std::invalid_argument("CorrConfigManager requires a non-null GFW");
    }
    return *gfw;
  }

  GFW &mGfw;
  std::vector<GFW::CorrConfig> mCorrConfigs;
  std::vector<CorrMeta> mMetas;
  std::unordered_map<std::string, std::size_t> mNameToIndex;

  void initRegions(double etaGap, double etaMax) {
    // --- Reference ---
    mGfw.AddRegion("reffull", -etaMax, etaMax, 1, Mask::kRef);
    mGfw.AddRegion("refN08", -etaMax, -etaGap, 1, Mask::kRef);
    mGfw.AddRegion("refP08", etaGap, etaMax, 1, Mask::kRef);
    mGfw.AddRegion("refN", -etaMax, 0, 1, Mask::kRef);
    mGfw.AddRegion("refP", 0, etaMax, 1, Mask::kRef);

    // --- Pions ---
    mGfw.AddRegion("poiPiN08", -etaMax, -etaGap, 1, Mask::kPion);
    mGfw.AddRegion("poiPiP08", etaGap, etaMax, 1, Mask::kPion);
    mGfw.AddRegion("poiPiN", -etaMax, 0, 1, Mask::kPion);
    mGfw.AddRegion("poiPiP", 0, etaMax, 1, Mask::kPion);
    mGfw.AddRegion("poiPiFull", -etaMax, etaMax, 1, Mask::kPion);

    // --- Overlap Pions ---
    mGfw.AddRegion("olPiN", -etaMax, 0, 1, Mask::kPionOverlap);
    mGfw.AddRegion("olPiP", 0, etaMax, 1, Mask::kPionOverlap);

    // --- Kaons ---
    mGfw.AddRegion("poiKaN08", -etaMax, -etaGap, 1, Mask::kKaon);
    mGfw.AddRegion("poiKaP08", etaGap, etaMax, 1, Mask::kKaon);
    mGfw.AddRegion("poiKaN", -etaMax, 0, 1, Mask::kKaon);
    mGfw.AddRegion("poiKaP", 0, etaMax, 1, Mask::kKaon);
    mGfw.AddRegion("poiKaFull", -etaMax, etaMax, 1, Mask::kKaon);

    // --- Overlap Kaons ---
    mGfw.AddRegion("olKaN", -etaMax, 0, 1, Mask::kKaonOverlap);
    mGfw.AddRegion("olKaP", 0, etaMax, 1, Mask::kKaonOverlap);

    // --- Protons ---
    mGfw.AddRegion("poiPrN08", -etaMax, -etaGap, 1, Mask::kProton);
    mGfw.AddRegion("poiPrP08", etaGap, etaMax, 1, Mask::kProton);
    mGfw.AddRegion("poiPrN", -etaMax, 0, 1, Mask::kProton);
    mGfw.AddRegion("poiPrP", 0, etaMax, 1, Mask::kProton);
    mGfw.AddRegion("poiPrFull", -etaMax, etaMax, 1, Mask::kProton);

    // --- Overlap Protons ---
    mGfw.AddRegion("olPrN", -etaMax, 0, 1, Mask::kProtonOverlap);
    mGfw.AddRegion("olPrP", 0, etaMax, 1, Mask::kProtonOverlap);
  }

  void initConfigs() {
    // 在这里集中定义所有 correlation configurations。
    // 格式：{ 枚举类型, 配置字符串, 名字, 粒子类型, 阶数 }
    using P = CorrMeta::Particle;
    mMetas = {
        // --- Reference (0-4) ---
        {CorrType::Ref08Gap22, "refP08 {2} refN08 {-2}", "Ref08Gap22", P::kRef,
         2},
        {CorrType::Ref0Gap24, "reffull {2 2 -2 -2}", "Ref0Gap24", P::kRef,
         2},
        {CorrType::Ref0Gap22, "reffull {2 -2}", "Ref0Gap22", P::kRef, 2},
        {CorrType::Ref08Gap32, "refP08 {3} refN08 {-3}", "Ref08Gap32", P::kRef,
         3},
        {CorrType::Ref08Gap34, "refP08 {3 3} refN08 {-3 -3}", "Ref08Gap34",
         P::kRef, 3},

        // --- 0.8 eta, 2nd harmonic (5-10) ---
        {CorrType::Pion08Gap22a, "poiPiN08 {2} refP08 {-2}", "Pion08gap22a",
         P::kPi, 2},
        {CorrType::Pion08Gap22b, "poiPiP08 {2} refN08 {-2}", "Pion08gap22b",
         P::kPi, 2},
        {CorrType::Kaon08Gap22a, "poiKaN08 {2} refP08 {-2}", "Kaon08gap22a",
         P::kKa, 2},
        {CorrType::Kaon08Gap22b, "poiKaP08 {2} refN08 {-2}", "Kaon08gap22b",
         P::kKa, 2},
        {CorrType::Prot08Gap22a, "poiPrN08 {2} refP08 {-2}", "Prot08gap22a",
         P::kPr, 2},
        {CorrType::Prot08Gap22b, "poiPrP08 {2} refN08 {-2}", "Prot08gap22b",
         P::kPr, 2},

        // --- No-gap POI-3ref c24: POI is N/P; all three refs use reffull ---
        {CorrType::Pion0Gap24a, "poiPiN reffull | olPiN {2 2 -2 -2}",
         "Pion0gap24a", P::kPi, 2},
        {CorrType::Pion0Gap24b, "poiPiP reffull | olPiP {2 2 -2 -2}",
         "Pion0gap24b", P::kPi, 2},
        {CorrType::Kaon0Gap24a, "poiKaN reffull | olKaN {2 2 -2 -2}",
         "Kaon0gap24a", P::kKa, 2},
        {CorrType::Kaon0Gap24b, "poiKaP reffull | olKaP {2 2 -2 -2}",
         "Kaon0gap24b", P::kKa, 2},
        {CorrType::Prot0Gap24a, "poiPrN reffull | olPrN {2 2 -2 -2}",
         "Prot0gap24a", P::kPr, 2},
        {CorrType::Prot0Gap24b, "poiPrP reffull | olPrP {2 2 -2 -2}",
         "Prot0gap24b", P::kPr, 2},

        // --- 0.8 eta, 3rd harmonic (17-22) ---
        {CorrType::Pion08Gap32a, "poiPiN08 {3} refP08 {-3}", "Pion08gap32a",
         P::kPi, 3},
        {CorrType::Pion08Gap32b, "poiPiP08 {3} refN08 {-3}", "Pion08gap32b",
         P::kPi, 3},
        {CorrType::Kaon08Gap32a, "poiKaN08 {3} refP08 {-3}", "Kaon08gap32a",
         P::kKa, 3},
        {CorrType::Kaon08Gap32b, "poiKaP08 {3} refN08 {-3}", "Kaon08gap32b",
         P::kKa, 3},
        {CorrType::Prot08Gap32a, "poiPrN08 {3} refP08 {-3}", "Prot08gap32a",
         P::kPr, 3},
        {CorrType::Prot08Gap32b, "poiPrP08 {3} refN08 {-3}", "Prot08gap32b",
         P::kPr, 3},

        // --- Full eta, 6th harmonic (23-28) ---
        {CorrType::Pion0Gap34a, "poiPiN refN | olPiN {3 3} refP {-3 -3}",
         "Pion0gap34a", P::kPi, 3},
        {CorrType::Pion0Gap34b, "poiPiP refP | olPiP {3 3} refN {-3 -3}",
         "Pion0gap34b", P::kPi, 3},
        {CorrType::Kaon0Gap34a, "poiKaN refN | olKaN {3 3} refP {-3 -3}",
         "Kaon0gap34a", P::kKa, 3},
        {CorrType::Kaon0Gap34b, "poiKaP refP | olKaP {3 3} refN {-3 -3}",
         "Kaon0gap34b", P::kKa, 3},
        {CorrType::Prot0Gap34a, "poiPrN refN | olPrN {3 3} refP {-3 -3}",
         "Prot0gap34a", P::kPr, 3},
        {CorrType::Prot0Gap34b, "poiPrP refP | olPrP {3 3} refN {-3 -3}",
         "Prot0gap34b", P::kPr, 3},

        // --- Same particle correlations (29-34) ---
        {CorrType::PiPi08Gap22, "poiPiN08 {2} poiPiP08 {-2}", "PiPi08gap22",
         P::kPi, 2},
        {CorrType::KaKa08Gap22, "poiKaN08 {2} poiKaP08 {-2}", "KaKa08gap22",
         P::kKa, 2},
        {CorrType::PrPr08Gap22, "poiPrN08 {2} poiPrP08 {-2}", "PrPr08gap22",
         P::kPr, 2},
        {CorrType::PiPi08Gap32, "poiPiN08 {3} poiPiP08 {-3}", "PiPi08gap32",
         P::kPi, 3},
        {CorrType::KaKa08Gap32, "poiKaN08 {3} poiKaP08 {-3}", "KaKa08gap32",
         P::kKa, 3},
        {CorrType::PrPr08Gap32, "poiPrN08 {3} poiPrP08 {-3}", "PrPr08gap32",
         P::kPr, 3},

        // --- No-gap POI-ref c22: POI is N/P; the ref may be either eta side ---
        {CorrType::Pion0Gap22a_Full, "poiPiN reffull | olPiN {2 -2}",
         "Pion0gap22a", P::kPi, 2},
        {CorrType::Pion0Gap22b_Full, "poiPiP reffull | olPiP {2 -2}",
         "Pion0gap22b", P::kPi, 2},
        {CorrType::Kaon0Gap22a_Full, "poiKaN reffull | olKaN {2 -2}",
         "Kaon0gap22a", P::kKa, 2},
        {CorrType::Kaon0Gap22b_Full, "poiKaP reffull | olKaP {2 -2}",
         "Kaon0gap22b", P::kKa, 2},
        {CorrType::Prot0Gap22a_Full, "poiPrN reffull | olPrN {2 -2}",
         "Prot0gap22a", P::kPr, 2},
        {CorrType::Prot0Gap22b_Full, "poiPrP reffull | olPrP {2 -2}",
         "Prot0gap22b", P::kPr, 2},

        // --- Same-particle, full-eta, no-gap cumulants ---
        {CorrType::PiPiFull24, "poiPiFull {2 2 -2 -2}", "PiPiFull24", P::kPi,
         2},
        {CorrType::KaKaFull24, "poiKaFull {2 2 -2 -2}", "KaKaFull24", P::kKa,
         2},
        {CorrType::PrPrFull24, "poiPrFull {2 2 -2 -2}", "PrPrFull24", P::kPr,
         2},
        {CorrType::PiPiFull22, "poiPiFull {2 -2}", "PiPiFull22", P::kPi,
         2},
        {CorrType::KaKaFull22, "poiKaFull {2 -2}", "KaKaFull22", P::kKa,
         2},
        {CorrType::PrPrFull22, "poiPrFull {2 -2}", "PrPrFull22", P::kPr,
         2},
        {CorrType::RefHalfGap22, "refP {2} refN {-2}", "RefHalfGap22",
         P::kRef, 2},
    };

    // 自动生成 corrconfigs 和 name map
    mCorrConfigs.reserve(mMetas.size());
    for (std::size_t i = 0; i < mMetas.size(); ++i) {
      const auto &meta = mMetas[i];
      mCorrConfigs.push_back(
          mGfw.GetCorrelatorConfig(meta.config_str, meta.name, false));
      mNameToIndex[meta.name] = i;
    }
  }
};

// Separate manager for the PID-charged SC workflow. Each eta side contains
// one PID POI and one charged reference in the mixed correlator; GFW handles
// the overlap contraction independently on each side.
class PidChargedScCorrConfigManager {
public:
  // Full-eta storage has separate bits so tracks inside the gap (including
  // eta=0) never leak into the existing subevent correlators.
  static constexpr std::size_t kChargedSpecies = 3;
  static constexpr int kFullChargedMask = 1 << 7;
  static constexpr std::array<int, 3> kFullPidMasks{
      1 << 8, 1 << 9, 1 << 10};

  explicit PidChargedScCorrConfigManager(GFW &gfw, double etaGap,
                                        double etaMax) {
    if (!std::isfinite(etaGap) || !std::isfinite(etaMax) || etaGap < 0. ||
        etaMax <= etaGap || !gfw.fRegions.empty()) {
      throw std::invalid_argument(
          "PidChargedScCorrConfigManager requires an empty GFW and 0 <= etaGap < etaMax");
    }
    // GFW::Fill uses open intervals. Widen the storage bounds by one floating
    // point step so the external strict/inclusive track cut controls endpoints.
    const double infinity = std::numeric_limits<double>::infinity();
    const auto addSides = [&](const std::string &base, int mask) {
      gfw.AddRegion(base + "A", std::nextafter(-etaMax, -infinity),
                    std::nextafter(-etaGap, infinity), 1, mask);
      gfw.AddRegion(base + "B", std::nextafter(etaGap, -infinity),
                    std::nextafter(etaMax, infinity), 1, mask);
    };
    addSides("scRef", Mask::kRef);
    const auto addFull = [&](const std::string &name, int mask) {
      gfw.AddRegion(name, std::nextafter(-etaMax, -infinity),
                    std::nextafter(etaMax, infinity), 1, mask);
    };
    addFull("scRefFull", kFullChargedMask);
    const std::array<const char *, 3> names{"Pi", "Ka", "Pr"};
    const std::array<int, 3> masks{Mask::kPion, Mask::kKaon, Mask::kProton};
    const std::array<int, 3> overlapMasks{
        Mask::kPionOverlap, Mask::kKaonOverlap, Mask::kProtonOverlap};
    for (std::size_t species = 0; species < names.size(); ++species) {
      addSides(std::string("scPoi") + names[species], masks[species]);
      addSides(std::string("scOl") + names[species], overlapMasks[species]);
      addFull(std::string("scPoi") + names[species] + "Full",
              kFullPidMasks[species]);
    }
    mChargedTwo = gfw.GetCorrelatorConfig(
        "scRefA {2} scRefB {-2}", "ScChargedTwo", false);
    mChargedFour = gfw.GetCorrelatorConfig(
        "scRefA {2 2} scRefB {-2 -2}", "ScChargedFour", false);
    mFullTwo[kChargedSpecies] = gfw.GetCorrelatorConfig(
        "scRefFull {2 -2}", "ScChargedFullTwo", false);
    mFullFour[kChargedSpecies] = gfw.GetCorrelatorConfig(
        "scRefFull {2 2 -2 -2}", "ScChargedFullFour", false);
    for (std::size_t species = 0; species < names.size(); ++species) {
      const std::string poi = std::string("scPoi") + names[species];
      const std::string overlap = std::string("scOl") + names[species];
      mPidTwo[species] = gfw.GetCorrelatorConfig(
          poi + "A {2} " + poi + "B {-2}",
          std::string("Sc") + names[species] + "Two", false);
      mMixedFour[species] = gfw.GetCorrelatorConfig(
          poi + "A scRefA | " + overlap + "A {2 2} " +
              poi + "B scRefB | " + overlap + "B {-2 -2}",
          std::string("Sc") + names[species] + "ChargedFour", false);
      mFullTwo[species] = gfw.GetCorrelatorConfig(
          poi + "Full {2 -2}",
          std::string("Sc") + names[species] + "FullTwo", false);
      mFullFour[species] = gfw.GetCorrelatorConfig(
          poi + "Full {2 2 -2 -2}",
          std::string("Sc") + names[species] + "FullFour", false);
    }
    // Derive all required harmonics and weight powers from the configs.
    if (gfw.CreateRegions() != 18) {
      throw std::runtime_error("Failed to create PID-charged SC GFW regions");
    }
  }

  const GFW::CorrConfig &ChargedTwo() const { return mChargedTwo; }
  const GFW::CorrConfig &ChargedFour() const { return mChargedFour; }
  const GFW::CorrConfig &PidTwo(std::size_t species) const {
    return mPidTwo.at(species);
  }
  const GFW::CorrConfig &MixedFour(std::size_t species) const {
    return mMixedFour.at(species);
  }
  const GFW::CorrConfig &FullTwo(std::size_t species) const {
    return mFullTwo.at(species);
  }
  const GFW::CorrConfig &FullFour(std::size_t species) const {
    return mFullFour.at(species);
  }

private:
  GFW::CorrConfig mChargedTwo;
  GFW::CorrConfig mChargedFour;
  std::array<GFW::CorrConfig, 3> mPidTwo;
  std::array<GFW::CorrConfig, 3> mMixedFour;
  // Pion, kaon, proton, charged; full correlators use only that species.
  std::array<GFW::CorrConfig, 4> mFullTwo;
  std::array<GFW::CorrConfig, 4> mFullFour;
};

#endif // AMPT_DATA_ANALYSIS_CORR_CONFIG_MANAGER_H
