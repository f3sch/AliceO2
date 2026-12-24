// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file FollowedTrackStudy.h
/// \brief Every track each iteration's follow left (--followed-tracks), before
///        the cut after it: the inputs a trained score reads
///        (`FollowedTrackInput`) as floats, one track after the other, into
///        <prefix>-inputs.f32; its iteration, whether the length and the pT
///        floors keep it, the model's score and its truth into
///        <prefix>-tracks.csv; every particle the rows carry into
///        <prefix>-particles.csv. With `versions` (--trim-versions) also every
///        version the follow's trim could leave of each track
///        (`follow::TrimVersion`): the inputs into <prefix>-versions.f32, the
///        rest as `VersionRecord`s into <prefix>-versions.bin, `track` the
///        track's line in <prefix>-tracks.csv; and for each track that is not
///        good before the trim the truth's repair: its rows of its majority
///        particle alone, and with that particle's free rows in place of the
///        others, each fitted (`RepairRecord`, <prefix>-repairs.bin, the
///        inputs of both into <prefix>-repairs.f32); and for every version its
///        majority particle (<prefix>-versions.i64) and each of its clusters'
///        evidence, one after the other (`ClusterEvidence`,
///        <prefix>-clusters.bin). With `judges` (--judge-models), for each of
///        the networks NAME: every track before the trim judged and shortened
///        by it step by step (`judgeSteps`), the steps as `StepRecord`s into
///        <prefix>-NAME-steps.bin, their inputs of the score into
///        <prefix>-NAME-steps.f32 and their clusters' evidence into
///        <prefix>-NAME-steps-clusters.bin.

#ifndef GTRK_STUDY_FOLLOWEDTRACKSTUDY_H_
#define GTRK_STUDY_FOLLOWEDTRACKSTUDY_H_

#include "GenericTracking/Tracking/Follow.h"
#include "GenericTracking/Tracking/FollowedTrackInputs.h"
#include "GenericTracking/Tracking/KFTrackFitter.h"
#include "GenericTracking/Tracking/Parallel.h"
#include "GenericTracking/Tracking/RoadFit.h"

#include "ClusterEvidence.h"
#include "ClusterJudge.h"
#include "TrackSelectionStudy.h"

#include <array>
#include <cstdint>
#include <format>
#include <fstream>
#include <limits>
#include <memory>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace o2::gtrk::study
{

/// One version as it is written.
struct VersionRecord {
  std::int64_t good = -1; ///< the particle all its rows carry
  std::uint64_t layers = 0U;
  std::uint32_t track = 0U;
  std::uint32_t iteration = 0U;
  std::uint32_t outward = 0U;
  std::uint32_t inward = 0U;
  std::uint32_t count = 0U;
  std::uint32_t passes = 0U;
  std::uint32_t limits = 0U; ///< whether the iteration's length and pT floor keep it
  float pt = 0.F;
  follow::TrimEvidence beyondOuter{};
  follow::TrimEvidence beyondInner{};
};
static_assert(sizeof(VersionRecord) == 120U);

/// One track's repair by the truth as it is written: the rows of its majority
/// particle alone, and with a free row of that particle in place of each other
/// one where its layer has one (the nearest).
struct RepairRecord {
  std::int64_t particle = -1; ///< the majority's; -1 for noise only
  std::uint64_t layers = 0U;  ///< the whole track's
  std::uint64_t wrongLayers = 0U;
  std::uint64_t swapLayers = 0U; ///< the layers with a row put in
  std::uint32_t track = 0U;
  std::uint32_t wrongRoad = 0U; ///< the wrong rows in the road
  std::uint32_t count = 0U;     ///< the particle's rows on the track
  std::uint32_t passes = 0U;    ///< the road's chi2 cut, without and with the rows put in
  std::uint32_t swapPasses = 0U;
  std::uint32_t reserved = 0U;
};
static_assert(sizeof(RepairRecord) == 56U);

/// One step of a judged track as it is written.
struct StepRecord {
  std::int64_t good = -1; ///< the particle all its rows carry
  std::int64_t majority = -1;
  std::uint64_t layers = 0U;
  std::uint32_t track = 0U;
  std::uint32_t step = 0U; ///< the clusters dropped so far
  std::uint32_t outward = 0U;
  std::uint32_t inward = 0U;
  std::uint32_t count = 0U;
  std::uint32_t passes = 0U; ///< the road's chi2 cut
  std::uint32_t least = 0U;  ///< the place of the least likely cluster, which the next step drops
  float leastChance = 0.F;
  float logChances = 0.F; ///< the sum of the logarithms of its clusters' chances
  float pt = 0.F;
};
static_assert(sizeof(StepRecord) == 64U);

/// A network that judges clusters and its name in the files.
struct Judge {
  std::string name;
  std::shared_ptr<const TrackSelectionModel> model;
};

template <DetectorLayout Det>
class FollowedTrackStudy
{
 public:
  FollowedTrackStudy(std::string prefix, const TrackingTruth& truth, const ComparisonSettings& settings, bool versions, std::vector<Judge> judges) : mPrefix(std::move(prefix)), mTruth(&truth), mSettings(settings), mVersions(versions), mJudges(std::move(judges)), mSteps(mJudges.size())
  {
    if (versions) {
      mRowsOf = rowsOfParticles(truth.rows);
    }
  }

  template <typename Observation>
  void observe(const Observation& iteration, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator, o2::gtrk::detail::TaskArena& arena)
  {
    if (!mTracks.is_open() || iteration.iteration < mNext) {
      mTracks.close();
      mTracks = openOutput(mPrefix + "-tracks.csv");
      mTracks << "iteration,ok,count,added,kept,score,pt,layers,good,majority,carried\n";
      mInputs.close();
      mInputs.open(mPrefix + "-inputs.f32", std::ios::binary);
      if (!mInputs) {
        throw std::runtime_error("cannot write " + mPrefix + "-inputs.f32");
      }
      writeRowParticles(mPrefix, *mTruth, mSettings);
      mTrack = 0U;
      if (mVersions) {
        mVersionRecords.close();
        mVersionRecords.open(mPrefix + "-versions.bin", std::ios::binary);
        mVersionInputs.close();
        mVersionInputs.open(mPrefix + "-versions.f32", std::ios::binary);
        mRepairRecords.close();
        mRepairRecords.open(mPrefix + "-repairs.bin", std::ios::binary);
        mRepairInputs.close();
        mRepairInputs.open(mPrefix + "-repairs.f32", std::ios::binary);
        mMajorities.close();
        mMajorities.open(mPrefix + "-versions.i64", std::ios::binary);
        mClusters.close();
        mClusters.open(mPrefix + "-clusters.bin", std::ios::binary);
        if (!mVersionRecords || !mVersionInputs || !mRepairRecords || !mRepairInputs || !mMajorities || !mClusters) {
          throw std::runtime_error("cannot write " + mPrefix + "-versions, -repairs and -clusters");
        }
      }
      for (std::size_t judge = 0; judge < mJudges.size(); ++judge) {
        const std::string name = mPrefix + "-" + mJudges[judge].name + "-steps";
        const std::array<std::string, 3> files{name + ".bin", name + ".f32", name + "-clusters.bin"};
        for (std::size_t file = 0; file < files.size(); ++file) {
          mSteps[judge][file].close();
          mSteps[judge][file].open(files[file], std::ios::binary);
          if (!mSteps[judge][file]) {
            throw std::runtime_error("cannot write " + files[file]);
          }
        }
      }
    }
    mNext = iteration.iteration + 1U;
    mInputs.write(reinterpret_cast<const char*>(iteration.followedInputs.data()), static_cast<std::streamsize>(iteration.followedInputs.size_bytes()));
    const auto& measurements = frame.measurements();
    std::string text;
    for (std::size_t at = 0; at < iteration.followEndCount.size(); ++at) {
      const std::uint32_t count = iteration.followEndCount[at];
      const std::span<const std::uint32_t> rows{iteration.followEndClusters[at].index, count};
      const auto& state = iteration.followEndState[at];
      const bool ok = iteration.followEndStatus[at] == PropagationStatus::kOk;
      std::uint64_t layers = 0U;
      for (const auto row : rows) {
        layers |= std::uint64_t{1} << static_cast<std::uint32_t>(geometry.surface(measurements.surface[row]).layer);
      }
      const auto good = goodParticle(mTruth->rows, rows);
      const auto majority = majorityParticle(mTruth->rows, rows);
      text += std::format("{},{:d},{},{},{:d},{:.5f},{:.6g},{},{},{},{}\n", iteration.iteration, ok, count, static_cast<std::int32_t>(count) - static_cast<std::int32_t>(iteration.followStartCount[at]), ok && keptAfterFollow(parameters, count, state),
                          iteration.followedScores.empty() ? -1.F : iteration.followedScores[at], std::abs(std::sin(state.theta()) / state.qOverP()), layers,
                          good == kNoTrackParticle ? std::string{"-1"} : std::to_string(good), majority.particle == kNoTrackParticle ? std::string{"-1"} : std::to_string(majority.particle), majority.carried);
    }
    mTracks << text << std::flush;
    mInputs << std::flush;
    if (mVersions) {
      writeVersions(iteration, parameters, frame, geometry);
      writeRepairs(iteration, parameters, frame, geometry, propagator, arena);
      writeClusters(iteration, parameters, frame, geometry, propagator, arena);
    }
    for (std::size_t judge = 0; judge < mJudges.size(); ++judge) {
      writeSteps(judge, iteration, parameters, frame, geometry, propagator, arena);
    }
    mTrack += static_cast<std::uint32_t>(iteration.followEndCount.size());
  }

 private:
  template <typename Observation>
  void writeVersions(const Observation& iteration, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry)
  {
    const auto& measurements = frame.measurements();
    for (std::size_t at = 0; at < iteration.trimVersions.size(); ++at) {
      for (const auto& version : iteration.trimVersions[at]) {
        const std::span<const std::uint32_t> rows{version.rows.index, version.count};
        const auto good = goodParticle(mTruth->rows, rows);
        const Scalar floor = parameters.minPtByClusters[version.count];
        VersionRecord record{
          .good = good == kNoTrackParticle ? std::int64_t{-1} : static_cast<std::int64_t>(good),
          .track = mTrack + static_cast<std::uint32_t>(at),
          .iteration = iteration.iteration,
          .outward = version.outward,
          .inward = version.inward,
          .count = version.count,
          .passes = version.passes,
          .limits = version.count >= parameters.minClustersAfterFollow && (!(floor > 0.F) || version.pt >= floor) ? 1U : 0U,
          .pt = version.pt,
          .beyondOuter = version.beyondOuter,
          .beyondInner = version.beyondInner,
        };
        for (const auto row : rows) {
          record.layers |= std::uint64_t{1} << static_cast<std::uint32_t>(geometry.surface(measurements.surface[row]).layer);
        }
        mVersionRecords.write(reinterpret_cast<const char*>(&record), sizeof(record));
        mVersionInputs.write(reinterpret_cast<const char*>(version.inputs.data()), static_cast<std::streamsize>(sizeof(version.inputs)));
      }
    }
    mVersionRecords << std::flush;
    mVersionInputs << std::flush;
  }

  using Rows = ClusterList<maxChainLayers<Det>>;
  using Inputs = std::array<float, kNFollowedTrackInputs<Det>>;

  template <typename Observation>
  void writeRepairs(const Observation& iteration, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator, o2::gtrk::detail::TaskArena& arena)
  {
    std::vector<std::uint32_t> wrong;
    for (std::uint32_t at = 0; at < iteration.trimVersions.size(); ++at) {
      const auto& versions = iteration.trimVersions[at];
      if (!versions.empty() && goodParticle(mTruth->rows, std::span<const std::uint32_t>{versions.front().rows.index, versions.front().count}) == kNoTrackParticle) {
        wrong.push_back(at);
      }
    }
    std::vector<RepairRecord> records(wrong.size());
    std::vector<std::array<Inputs, 2>> inputs(wrong.size());
    o2::gtrk::detail::parallelFor(arena, 0U, static_cast<std::uint32_t>(wrong.size()), 64U, [&](std::uint32_t begin, std::uint32_t end) {
      for (std::uint32_t i = begin; i < end; ++i) {
        records[i].track = mTrack + wrong[i];
        repair(iteration.trimVersions[wrong[i]].front(), iteration.followUsed, parameters, frame, geometry, propagator, records[i], inputs[i]);
      }
    });
    mRepairRecords.write(reinterpret_cast<const char*>(records.data()), static_cast<std::streamsize>(records.size() * sizeof(RepairRecord)));
    mRepairInputs.write(reinterpret_cast<const char*>(inputs.data()), static_cast<std::streamsize>(inputs.size() * sizeof(inputs[0])));
    mRepairRecords << std::flush;
    mRepairInputs << std::flush;
  }

  [[nodiscard]] const ClusterEvidenceReader<Det>& readerOf(const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator)
  {
    if (!mReader) {
      mReader = std::make_unique<ClusterEvidenceReader<Det>>(frame, geometry, propagator);
    }
    return *mReader;
  }

  /// Every track before the trim, shortened step by step by the network
  /// \a judge, with the truth of each step.
  template <typename Observation>
  void writeSteps(std::size_t judge, const Observation& iteration, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator, o2::gtrk::detail::TaskArena& arena)
  {
    // No rule looked at drops a cluster more likely than this: a track whose
    // least likely one is above it ends its walk.
    constexpr float kMost = 0.98F;
    constexpr std::uint32_t kBatch = 512U;
    const auto& reader = readerOf(frame, geometry, propagator);
    const auto& measurements = frame.measurements();
    const auto tracks = static_cast<std::uint32_t>(iteration.trimVersions.size());
    std::vector<std::vector<JudgedStep<Det>>> steps(tracks);
    o2::gtrk::detail::parallelFor(arena, 0U, (tracks + kBatch - 1U) / kBatch, 1U, [&](std::uint32_t begin, std::uint32_t end) {
      for (std::uint32_t batch = begin; batch < end; ++batch) {
        const std::uint32_t first = batch * kBatch;
        const std::uint32_t last = std::min(first + kBatch, tracks);
        std::vector<std::vector<JudgedStep<Det>>> walks;
        std::vector<std::uint32_t> of;
        for (std::uint32_t at = first; at < last; ++at) {
          if (iteration.trimVersions[at].empty()) {
            continue;
          }
          const auto& whole = iteration.trimVersions[at].front();
          JudgedStep<Det> step;
          step.rows = whole.rows;
          step.count = whole.count;
          step.inward = whole.inward;
          step.outward = whole.outward;
          walks.push_back({step});
          of.push_back(at);
        }
        judgeSteps<Det>(reader, *mJudges[judge].model, parameters, iteration.followUsed.data(), frame, geometry, propagator, kMost, static_cast<std::uint32_t>(mSettings.minLayers), walks);
        for (std::size_t i = 0; i < of.size(); ++i) {
          steps[of[i]] = std::move(walks[i]);
        }
      }
    });
    auto& [records, inputs, clusters] = mSteps[judge];
    for (std::uint32_t at = 0; at < tracks; ++at) {
      for (std::uint32_t k = 0; k < steps[at].size(); ++k) {
        auto& step = steps[at][k];
        const std::span<const std::uint32_t> rows{step.rows.index, step.count};
        const auto good = goodParticle(mTruth->rows, rows);
        const auto majority = majorityParticle(mTruth->rows, rows);
        const bool hasParticle = majority.particle != kNoTrackParticle;
        StepRecord record{
          .good = good == kNoTrackParticle ? std::int64_t{-1} : static_cast<std::int64_t>(good),
          .majority = hasParticle ? static_cast<std::int64_t>(majority.particle) : std::int64_t{-1},
          .track = mTrack + at,
          .step = k,
          .outward = step.outward,
          .inward = step.inward,
          .count = step.count,
          .passes = step.passes,
          .least = step.least,
          .leastChance = step.chance[step.least],
          .pt = step.pt,
        };
        for (std::uint32_t i = 0; i < step.count; ++i) {
          record.layers |= std::uint64_t{1} << static_cast<std::uint32_t>(geometry.surface(measurements.surface[rows[i]]).layer);
          record.logChances += std::log(std::max(step.chance[i], std::numeric_limits<float>::min()));
          step.evidence[i].right = hasParticle && mTruth->rows[rows[i]].carries(majority.particle) ? 1U : 0U;
        }
        records.write(reinterpret_cast<const char*>(&record), sizeof(record));
        inputs.write(reinterpret_cast<const char*>(step.inputs.data()), static_cast<std::streamsize>(sizeof(step.inputs)));
        clusters.write(reinterpret_cast<const char*>(step.evidence.data()), static_cast<std::streamsize>(step.count * sizeof(ClusterEvidence)));
      }
    }
    records << std::flush;
    inputs << std::flush;
    clusters << std::flush;
  }

  /// Every cluster of every version against the rest of its version.
  template <typename Observation>
  void writeClusters(const Observation& iteration, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator, o2::gtrk::detail::TaskArena& arena)
  {
    const auto& reader = readerOf(frame, geometry, propagator);
    std::vector<const follow::TrimVersion<Det>*> versions;
    std::vector<std::size_t> first;
    std::size_t clusters = 0U;
    for (const auto& own : iteration.trimVersions) {
      for (const auto& version : own) {
        versions.push_back(&version);
        first.push_back(clusters);
        clusters += version.count;
      }
    }
    std::vector<std::int64_t> majorities(versions.size());
    std::vector<ClusterEvidence> evidence(clusters);
    o2::gtrk::detail::parallelFor(arena, 0U, static_cast<std::uint32_t>(versions.size()), 64U, [&](std::uint32_t begin, std::uint32_t end) {
      PassStates states;
      for (std::uint32_t at = begin; at < end; ++at) {
        const auto& version = *versions[at];
        const std::span<const std::uint32_t> rows{version.rows.index, version.count};
        const auto majority = majorityParticle(mTruth->rows, rows);
        const bool hasParticle = majority.particle != kNoTrackParticle;
        majorities[at] = hasParticle ? static_cast<std::int64_t>(majority.particle) : std::int64_t{-1};
        const std::span<ClusterEvidence> own{evidence.data() + first[at], version.count};
        static_cast<void>(reader.read(parameters, iteration.followUsed.data(), version.rows, version.count, states, own));
        for (std::uint32_t i = 0; i < version.count; ++i) {
          own[i].part = i < version.inward ? 1U : (i >= version.count - version.outward ? 2U : 0U);
          own[i].right = hasParticle && mTruth->rows[rows[i]].carries(majority.particle) ? 1U : 0U;
        }
      }
    });
    mMajorities.write(reinterpret_cast<const char*>(majorities.data()), static_cast<std::streamsize>(majorities.size() * sizeof(std::int64_t)));
    mClusters.write(reinterpret_cast<const char*>(evidence.data()), static_cast<std::streamsize>(evidence.size() * sizeof(ClusterEvidence)));
    mMajorities << std::flush;
    mClusters << std::flush;
  }

  /// The repair of \a whole, a track before the trim, into \a record and the
  /// inputs of its two forms; \a used the mask the follow read.
  void repair(const follow::TrimVersion<Det>& whole, std::span<const std::uint8_t> used, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator, RepairRecord& record, std::array<Inputs, 2>& inputs) const
  {
    const auto& measurements = frame.measurements();
    const auto layerOf = [&](std::uint32_t row) { return static_cast<std::uint32_t>(geometry.surface(measurements.surface[row]).layer); };
    const std::span<const std::uint32_t> all{whole.rows.index, whole.count};
    const auto majority = majorityParticle(mTruth->rows, all);
    const bool hasParticle = majority.particle != kNoTrackParticle;
    record.particle = hasParticle ? static_cast<std::int64_t>(majority.particle) : std::int64_t{-1};
    record.count = majority.carried;
    // The rows of each form with how many of them are the follow's at either end.
    std::array<Rows, 2> rows{};
    std::array<std::uint32_t, 2> count{};
    std::array<std::uint32_t, 2> inward{};
    std::array<std::uint32_t, 2> outward{};
    const auto keep = [&](std::uint32_t form, std::uint32_t row, std::uint32_t place) {
      rows[form].index[count[form]++] = row;
      inward[form] += place < whole.inward ? 1U : 0U;
      outward[form] += place >= whole.count - whole.outward ? 1U : 0U;
    };
    for (std::uint32_t i = 0; i < whole.count; ++i) {
      const std::uint32_t row = all[i];
      const std::uint64_t layer = std::uint64_t{1} << layerOf(row);
      record.layers |= layer;
      if (hasParticle && mTruth->rows[row].carries(majority.particle)) {
        keep(0U, row, i);
        keep(1U, row, i);
        continue;
      }
      record.wrongLayers |= layer;
      record.wrongRoad += i >= whole.inward && i < whole.count - whole.outward ? 1U : 0U;
      if (const auto own = freeRowNear(majority.particle, row, layerOf(row), used, frame, layerOf); own != kNoRow) {
        record.swapLayers |= layer;
        keep(1U, own, i);
      }
    }
    const auto fitForm = [&](std::uint32_t form) {
      for (std::uint32_t i = count[form]; i < maxChainLayers<Det>; ++i) {
        rows[form].index[i] = Rows::kNoCluster;
      }
      const auto fit = fitMeasurements(propagator, geometry, o2::gtrk::detail::LinkSteps{}, RowChain<Det>{.frame = &frame, .rows = rows[form].index}, static_cast<std::int32_t>(count[form]), kinkBudget(parameters));
      if (fit.status != PropagationStatus::kOk) {
        return 0U;
      }
      follow::versionInputs<Det>(fit, rows[form], count[form], outward[form], inward[form], trackTimeBox(measurements, rows[form].index, count[form]), frame, geometry, propagator, inputs[form].data());
      return passesRoadChi2(parameters, fit) ? 1U : 0U;
    };
    const auto least = static_cast<std::uint32_t>(mSettings.minLayers);
    if (count[0] >= least) {
      record.passes = fitForm(0U);
    }
    if (record.swapLayers != 0U && count[1] >= least) {
      record.swapPasses = fitForm(1U);
    }
  }

  static constexpr std::uint32_t kNoRow = std::numeric_limits<std::uint32_t>::max();

  /// The row of \a particle on \a layer that no track holds in \a used, the
  /// nearest to \a row; kNoRow without one.
  template <typename LayerOf>
  [[nodiscard]] std::uint32_t freeRowNear(std::uint64_t particle, std::uint32_t row, std::uint32_t layer, std::span<const std::uint8_t> used, const TimeFrame<Det>& frame, const LayerOf& layerOf) const
  {
    const auto& measurements = frame.measurements();
    const auto own = mRowsOf.find(particle);
    std::uint32_t nearest = kNoRow;
    float least = std::numeric_limits<float>::max();
    if (own == mRowsOf.end()) {
      return nearest;
    }
    for (const auto other : own->second) {
      if (used[other] != kFree || layerOf(other) != layer) {
        continue;
      }
      const float dx = measurements.x[other] - measurements.x[row];
      const float dy = measurements.y[other] - measurements.y[row];
      const float dz = measurements.z[other] - measurements.z[row];
      if (const float distance = (dx * dx) + (dy * dy) + (dz * dz); distance < least) {
        least = distance;
        nearest = other;
      }
    }
    return nearest;
  }

  std::string mPrefix;
  const TrackingTruth* mTruth = nullptr;
  ComparisonSettings mSettings;
  std::ofstream mTracks;
  std::ofstream mInputs;
  std::uint32_t mNext = 0U;
  bool mVersions = false;
  std::uint32_t mTrack = 0U; ///< the tracks written before this iteration's
  std::ofstream mVersionRecords;
  std::ofstream mVersionInputs;
  std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> mRowsOf; ///< each particle's rows, for the repairs
  std::ofstream mRepairRecords;
  std::ofstream mRepairInputs;
  std::unique_ptr<ClusterEvidenceReader<Det>> mReader;
  std::ofstream mMajorities;
  std::ofstream mClusters;
  std::vector<Judge> mJudges;
  std::vector<std::array<std::ofstream, 3>> mSteps; ///< each judge's records, inputs and clusters
};

} // namespace o2::gtrk::study

#endif // GTRK_STUDY_FOLLOWEDTRACKSTUDY_H_
