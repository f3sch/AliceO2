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

/// \file ClusterJudge.h
/// \brief A track judged cluster by cluster by a network: the least likely
///        cluster dropped, the rest fitted and judged again (`judgeSteps`),
///        every step kept for a study of when to stop; and the chain with it
///        in place of the follow's trim (`ChainJudge`).

#ifndef GTRK_STUDY_TOOLS_CLUSTERJUDGE_H_
#define GTRK_STUDY_TOOLS_CLUSTERJUDGE_H_

#include "GenericTracking/Tracking/Definitions.h"
#include "GenericTracking/Tracking/Follow.h"
#include "GenericTracking/Tracking/FollowedTrackInputs.h"
#include "GenericTracking/Tracking/RoadFit.h"
#include "GenericTracking/Tracking/RowJudge.h"
#include "GenericTracking/Tracking/TrackRefit.h"
#include "GenericTracking/Tracking/TrackSelectionModel.h"
#include "GenericTracking/Study/TrackComparison.h"

#include "ClusterEvidence.h"
#include "RowRate.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <format>
#include <fstream>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace o2::gtrk::study
{

/// What the network reads of a cluster itself, but for its layer: `SideEvidence`
/// of both sides, the prediction from both and which part of the track it is.
inline constexpr std::uint32_t kNClusterValues = 20U;
/// All it reads of a cluster: the track's inputs (`FollowedTrackInput`), the
/// cluster's own values, one input per layer, the values of the cluster inside
/// it and of the one outside it.
template <DetectorLayout Det>
inline constexpr std::uint32_t kNJudgeInputs = kNFollowedTrackInputs<Det> + (3U * kNClusterValues) + static_cast<std::uint32_t>(Detector<Det>::nLayers);

/// \a evidence as the network reads it. The bounds keep the logarithms finite
/// and the counts and chi2 of rare clusters from setting the inputs' scale.
inline void clusterValues(const ClusterEvidence& evidence, float* out)
{
  for (const auto* side : {&evidence.before, &evidence.after}) {
    *out++ = side->window;
    *out++ = side->found;
    *out++ = std::min(side->passing, 20.F);
    *out++ = std::min(side->chi2, 100.F);
    *out++ = side->found > 0.F ? std::log(std::max(side->determinant, 1.e-20F)) : 0.F;
    *out++ = side->logSize;
    *out++ = side->window > 0.F ? std::log(std::max(side->density, 1.e-12F)) : 0.F;
  }
  const bool both = evidence.sides != 0U;
  *out++ = both ? std::log(std::max(evidence.bothChi2, 0.F) + 1.e-2F) : 0.F;
  *out++ = both ? std::log(std::max(evidence.bothSqrtDet, 1.e-20F)) : 0.F;
  *out++ = static_cast<float>(evidence.sides & 1U);
  *out++ = static_cast<float>(evidence.sides >> 1U);
  *out++ = evidence.part == 1U ? 1.F : 0.F;
  *out++ = evidence.part == 2U ? 1.F : 0.F;
}

/// A track with some of its clusters dropped.
template <DetectorLayout Det>
struct JudgedStep {
  static constexpr std::uint32_t kMaxClusters = maxChainLayers<Det>;
  ClusterList<kMaxClusters> rows{};
  std::uint32_t count = 0U;
  std::uint32_t inward = 0U;  ///< its first rows, the inward follow's
  std::uint32_t outward = 0U; ///< its last ones, the outward follow's
  std::uint32_t passes = 0U;  ///< the road's chi2 cut
  float pt = 0.F;
  std::array<float, kNFollowedTrackInputs<Det>> inputs{};
  std::array<ClusterEvidence, kMaxClusters> evidence{};
  std::array<float, kMaxClusters> chance{};
  std::uint32_t least = 0U; ///< the place of the least likely cluster, the innermost of equals
};

/// \a step without its row \a place, not judged.
template <DetectorLayout Det>
[[nodiscard]] JudgedStep<Det> withoutRow(const JudgedStep<Det>& step, std::uint32_t place)
{
  JudgedStep<Det> next;
  next.count = step.count - 1U;
  next.inward = step.inward - (place < step.inward ? 1U : 0U);
  next.outward = step.outward - (place >= step.count - step.outward ? 1U : 0U);
  for (std::uint32_t i = 0; i < JudgedStep<Det>::kMaxClusters; ++i) {
    next.rows.index[i] = i < next.count ? step.rows.index[i < place ? i : i + 1U] : ClusterList<JudgedStep<Det>::kMaxClusters>::kNoCluster;
  }
  return next;
}

/// What the network reads of each cluster of \a step, its inputs and evidence
/// filled, into \a out (`kNJudgeInputs` each, zeroed).
template <DetectorLayout Det>
void judgeInputs(const JudgedStep<Det>& step, float* out)
{
  constexpr auto kLayers = static_cast<std::uint32_t>(Detector<Det>::nLayers);
  std::array<std::array<float, kNClusterValues>, JudgedStep<Det>::kMaxClusters> values{};
  for (std::uint32_t i = 0; i < step.count; ++i) {
    clusterValues(step.evidence[i], values[i].data());
  }
  for (std::uint32_t i = 0; i < step.count; ++i) {
    float* at = out + (std::size_t{i} * kNJudgeInputs<Det>);
    at = std::ranges::copy(step.inputs, at).out;
    at = std::ranges::copy(values[i], at).out;
    at[step.evidence[i].layer] = 1.F;
    at += kLayers;
    if (i > 0U) {
      std::ranges::copy(values[i - 1U], at);
    }
    at += kNClusterValues;
    if (i + 1U < step.count) {
      std::ranges::copy(values[i + 1U], at);
    }
  }
}

/// Each of \a tracks, given as its step 0 with the rows alone, into its steps:
/// fitted and its clusters judged by \a model, the least likely one dropped and
/// so on, until none is below \a most or \a leastClusters are left. A step
/// whose fit fails ends its track's walk and is not kept. On the calling
/// thread; \a used is the mask the tracks' follow read.
template <DetectorLayout Det>
void judgeSteps(const ClusterEvidenceReader<Det>& reader, const TrackSelectionModel& model, const IterationParameters<Det>& parameters, const std::uint8_t* used, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator, float most, std::uint32_t leastClusters, std::span<std::vector<JudgedStep<Det>>> tracks)
{
  constexpr std::uint32_t kInputs = kNJudgeInputs<Det>;
  std::vector<std::uint32_t> live(tracks.size());
  for (std::uint32_t i = 0; i < live.size(); ++i) {
    live[i] = i;
  }
  PassStates states;
  std::vector<float> inputs;
  std::vector<float> chances;
  while (!live.empty()) {
    inputs.clear();
    std::erase_if(live, [&](std::uint32_t track) {
      auto& step = tracks[track].back();
      const auto fit = reader.read(parameters, used, step.rows, step.count, states, step.evidence);
      if (fit.status != PropagationStatus::kOk) {
        tracks[track].pop_back();
        return true;
      }
      step.passes = passesRoadChi2(parameters, fit) ? 1U : 0U;
      step.pt = o2::gpu::CAMath::Abs(sinOf(fit.state.theta()) / fit.state.qOverP());
      follow::versionInputs<Det>(fit, step.rows, step.count, step.outward, step.inward, trackTimeBox(frame.measurements(), step.rows.index, step.count), frame, geometry, propagator, step.inputs.data());
      for (std::uint32_t i = 0; i < step.count; ++i) {
        step.evidence[i].part = i < step.inward ? 1U : (i >= step.count - step.outward ? 2U : 0U);
      }
      const std::size_t first = inputs.size();
      inputs.resize(first + (std::size_t{step.count} * kInputs), 0.F);
      judgeInputs<Det>(step, &inputs[first]);
      return false;
    });
    if (live.empty()) {
      return;
    }
    chances.resize(inputs.size() / kInputs);
    model.score(inputs, chances);
    std::size_t at = 0U;
    std::erase_if(live, [&](std::uint32_t track) {
      auto& steps = tracks[track];
      auto& step = steps.back();
      std::copy_n(chances.begin() + static_cast<std::ptrdiff_t>(at), step.count, step.chance.begin());
      at += step.count;
      step.least = static_cast<std::uint32_t>(std::ranges::min_element(step.chance.begin(), step.chance.begin() + step.count) - step.chance.begin());
      if (!(step.chance[step.least] < most) || step.count <= leastClusters) {
        return true;
      }
      const auto next = withoutRow(step, step.least);
      steps.push_back(next);
      return false;
    });
  }
}

/// A row of an inactive layer the chain judged after its matching.
struct JudgedTofRow {
  float chance = 0.F;
  std::uint8_t matched = 0U; ///< 1 matched after the last iteration, 0 put into the track within one
  std::uint8_t layer = 0U;
  std::uint8_t right = 0U; ///< it carries the majority particle of the track without it
  std::uint8_t good = 0U;  ///< the track without it is good
  std::uint32_t iteration = 0U;
  std::uint32_t count = 0U; ///< the track's rows with it
};
static_assert(sizeof(JudgedTofRow) == 16U);

/// The chain with the network in place of the follow's trim: the least likely
/// cluster of a track dropped while its chance is below \a cut and more than
/// \a leastClusters are left, the last step whose fit passes the road's chi2
/// cut taken (the track as it is where none does); a row of an inactive layer
/// matched later stays where its chance is not below \a tofCut, by \a tofModel.
/// For one timeframe: the reader of the evidence is made once.
template <DetectorLayout Det>
class ChainJudge final : public RowJudge<Det>
{
 public:
  using typename RowJudge<Det>::Context;
  using typename RowJudge<Det>::Tracks;

  ChainJudge(std::shared_ptr<const TrackSelectionModel> model, std::shared_ptr<const TrackSelectionModel> tofModel, float cut, float tofCut, std::uint32_t leastClusters, const TrackingTruth* truth, const std::string& tofRows) : mModel(std::move(model)), mTofModel(std::move(tofModel)), mTruth(truth), mCut(cut), mTofCut(tofCut), mLeastClusters(leastClusters)
  {
    if (!tofRows.empty()) {
      if (truth == nullptr) {
        throw std::runtime_error("the judged rows need the MC truth");
      }
      mTofRows.open(tofRows + ".bin", std::ios::binary);
      mTofInputs.open(tofRows + ".f32", std::ios::binary);
      if (!mTofRows || !mTofInputs) {
        throw std::runtime_error("cannot write " + tofRows);
      }
    }
  }

  std::vector<TrackRow> shorten(const Context& context, Tracks& tracks, std::uint32_t trackOffset) override
  {
    const auto start = Clock::now();
    makeReader(context);
    const auto& parameters = context.iterations[context.iteration];
    const auto view = tracks.view();
    const std::uint32_t count = tracks.size() - trackOffset;
    std::vector<std::vector<TrackRow>> dropped((count + kBatch - 1U) / kBatch);
    mDoubts.assign(count, {});
    std::atomic<std::uint64_t> fits{0U};
    context.forEach(static_cast<std::uint32_t>(dropped.size()), [&](std::uint32_t batch) {
      std::vector<std::vector<JudgedStep<Det>>> walks;
      std::vector<std::uint32_t> of;
      for (std::uint32_t at = batch * kBatch; at < std::min((batch + 1U) * kBatch, count); ++at) {
        if (view.status[trackOffset + at] == PropagationStatus::kOk) {
          walks.push_back({stepOf(tracks, trackOffset + at)});
          of.push_back(at);
        }
      }
      judgeSteps<Det>(*mReader, *mModel, parameters, context.used, *context.frame, *context.geometry, *context.propagator, mCut, mLeastClusters, walks);
      std::uint64_t own = 0U;
      for (std::size_t i = 0; i < of.size(); ++i) {
        const std::uint32_t track = trackOffset + of[i];
        own += walks[i].size();
        std::size_t last = walks[i].empty() ? 0U : walks[i].size() - 1U;
        while (last > 0U && walks[i][last].passes == 0U) {
          --last;
        }
        if (!walks[i].empty()) {
          mDoubts[of[i]] = doubtsOf(walks[i].front(), walks[i][last]);
        }
        if (last == 0U) {
          continue;
        }
        const auto& step = walks[i][last];
        const ClusterList<kMaxClusters> before = view.clusters[track];
        for (std::uint32_t k = 0; k < view.count[track]; ++k) {
          if (std::find(step.rows.index, step.rows.index + step.count, before.index[k]) == step.rows.index + step.count) {
            dropped[batch].push_back({.track = of[i], .row = before.index[k]});
          }
        }
        // The double solve: the fit is written as the track.
        const auto fit = fitMeasurements(*context.propagator, *context.geometry, o2::gtrk::detail::LinkSteps{}, RowChain<Det>{.frame = context.frame, .rows = step.rows.index}, static_cast<std::int32_t>(step.count), kinkBudget(parameters));
        writeFit(view, track, fit, step.rows, static_cast<std::uint8_t>(step.count), trackTimeBox(context.frame->measurements(), step.rows.index, step.count));
        view.addedOutward[track] = static_cast<std::uint8_t>(step.outward);
        view.addedInward[track] = static_cast<std::uint8_t>(step.inward);
      }
      fits += own;
    });
    std::vector<TrackRow> all;
    for (const auto& own : dropped) {
      all.insert(all.end(), own.begin(), own.end());
    }
    mTracks += count;
    mFits += fits;
    mDropped += all.size();
    mSeconds += secondsSince(start);
    return all;
  }

  [[nodiscard]] std::span<const TrackDoubts> doubts() const override { return mDoubts; }

  std::vector<TrackRow> takeOut(const Context& context, Tracks& tracks, std::span<const TrackRow> taken) override
  {
    const auto start = Clock::now();
    const auto used = usedBefore(context, taken);
    const auto view = tracks.view();
    const auto& parameters = context.iterations[context.iteration];
    std::vector<JudgedStep<Det>> steps(taken.size());
    std::vector<std::uint32_t> places(taken.size());
    std::vector<Verdict> verdicts(taken.size());
    makeReader(context);
    context.forEach(static_cast<std::uint32_t>(taken.size()), [&](std::uint32_t i) {
      const auto track = taken[i].track;
      auto step = stepOf(tracks, track);
      places[i] = static_cast<std::uint32_t>(std::find(step.rows.index, step.rows.index + step.count, taken[i].row) - step.rows.index);
      // The row is counted to the end of the track it was put next to or into.
      step.outward += places[i] + step.outward + 1U >= step.count ? 1U : 0U;
      step.inward += places[i] < step.inward ? 1U : 0U;
      verdicts[i] = judge(context, used, parameters, step, places[i]);
      steps[i] = step;
      if (verdicts[i].stays) {
        return;
      }
      const auto without = withoutRow(step, places[i]);
      const auto fit = refitRows<ExactScalar>(parameters, *context.frame, *context.geometry, *context.propagator, o2::gtrk::detail::LinkSteps{}, without.rows.index, without.count, std::max(std::uint32_t{view.kinks[track]}, static_cast<std::uint32_t>(parameters.maxKinks)));
      if (fit.status != PropagationStatus::kOk) {
        verdicts[i] = {.stays = true, .failed = true};
        return;
      }
      writeFit(view, track, fit, without.rows, static_cast<std::uint8_t>(without.count), trackTimeBox(context.frame->measurements(), without.rows.index, without.count));
    });
    std::vector<TrackRow> out;
    for (std::uint32_t i = 0; i < taken.size(); ++i) {
      record(steps[i], places[i], context.iteration, false);
      mFailed += verdicts[i].failed ? 1U : 0U;
      if (!verdicts[i].stays) {
        out.push_back(taken[i]);
      }
    }
    mTaken += taken.size();
    mTakenOut += out.size();
    mTofSeconds += secondsSince(start);
    return out;
  }

  /// A track's rows one after the other along it, each with the track and those
  /// already accepted: a row outside their time box, one with which the fit
  /// fails and one below the cut are refused.
  std::vector<TrackRow> refuse(const Context& context, const Tracks& tracks, std::span<const TrackRow> matched) override
  {
    const auto start = Clock::now();
    const auto used = usedBefore(context, matched);
    const auto view = tracks.view();
    const auto& measurements = context.frame->measurements();
    std::vector<std::uint32_t> firsts;
    for (std::uint32_t i = 0; i < matched.size(); ++i) {
      if (i == 0U || matched[i].track != matched[i - 1U].track) {
        firsts.push_back(i);
      }
    }
    std::vector<JudgedStep<Det>> steps(matched.size());
    std::vector<std::uint8_t> refused(matched.size(), 0U);
    makeReader(context);
    context.forEach(static_cast<std::uint32_t>(firsts.size()), [&](std::uint32_t k) {
      const auto track = matched[firsts[k]].track;
      const auto& parameters = context.iterations[view.iteration[track]];
      auto accepted = stepOf(tracks, track);
      for (std::uint32_t i = firsts[k]; i < matched.size() && matched[i].track == track; ++i) {
        if (accepted.count == kMaxClusters) {
          throw std::runtime_error("a track with more rows matched than it holds");
        }
        refused[i] = 1U;
        if (!trackTimeBox(measurements, accepted.rows.index, accepted.count).isCompatible(timeBoxAt(measurements, matched[i].row))) {
          continue;
        }
        auto step = accepted;
        step.rows.index[step.count++] = matched[i].row;
        ++step.outward;
        const auto verdict = judge(context, used, parameters, step, step.count - 1U);
        steps[i] = step;
        if (verdict.stays && !verdict.failed) {
          refused[i] = 0U;
          accepted = step;
        }
      }
    });
    std::vector<TrackRow> out;
    for (std::uint32_t i = 0; i < matched.size(); ++i) {
      record(steps[i], steps[i].count == 0U ? 0U : steps[i].count - 1U, view.iteration[matched[i].track], true);
      if (refused[i] != 0U) {
        out.push_back(matched[i]);
      }
    }
    mMatched += matched.size();
    mRefused += out.size();
    mTofSeconds += secondsSince(start);
    mTofRows << std::flush;
    mTofInputs << std::flush;
    return out;
  }

  /// What it did since the last report.
  [[nodiscard]] std::string report()
  {
    auto text = std::format("cluster judge: {} tracks after the follow, {} fits judged, {} clusters dropped, {:.3f} s; inactive layers' rows put into tracks: {}, taken out {}, {} not for a failed fit; matched: {}, refused {}; {:.3f} s", mTracks, mFits, mDropped, mSeconds, mTaken, mTakenOut, mFailed, mMatched, mRefused, mTofSeconds);
    mTracks = mFits = mDropped = mTaken = mTakenOut = mFailed = mMatched = mRefused = 0U;
    mSeconds = mTofSeconds = 0.;
    return text;
  }

 private:
  static constexpr std::uint32_t kMaxClusters = maxChainLayers<Det>;
  static constexpr std::uint32_t kBatch = 512U; ///< tracks one call of the model scores together
  using Clock = std::chrono::steady_clock;

  [[nodiscard]] static double secondsSince(Clock::time_point start) { return std::chrono::duration<double>(Clock::now() - start).count(); }

  /// The timeframe's reader, made at its first use.
  void makeReader(const Context& context)
  {
    if (!mReader) {
      mReader = std::make_unique<ClusterEvidenceReader<Det>>(*context.frame, *context.geometry, *context.propagator);
    }
  }

  /// Track \a track as it is, not judged.
  [[nodiscard]] static JudgedStep<Det> stepOf(const Tracks& tracks, std::uint32_t track)
  {
    const auto view = tracks.view();
    JudgedStep<Det> step;
    step.rows = view.clusters[track];
    step.count = view.count[track];
    step.inward = view.addedInward[track];
    step.outward = view.addedOutward[track];
    return step;
  }

  /// What the score after the follow reads of a track judged as \a whole and
  /// left as \a left.
  [[nodiscard]] static TrackDoubts doubtsOf(const JudgedStep<Det>& whole, const JudgedStep<Det>& left)
  {
    const auto sum = [](const JudgedStep<Det>& step) {
      float logs = 0.F;
      for (std::uint32_t i = 0; i < step.count; ++i) {
        logs += std::log(std::max(step.chance[i], std::numeric_limits<float>::min()));
      }
      return -logs;
    };
    return {
      .worst = 1.F - left.chance[left.least],
      .sum = sum(left),
      .worstBefore = 1.F - whole.chance[whole.least],
      .sumBefore = sum(whole),
      .dropped = static_cast<float>(whole.count - left.count),
    };
  }

  struct Verdict {
    bool stays = true;
    bool failed = false; ///< a fit failed: the row could not be judged, or not taken out
  };

  /// The mask before the matching that marked \a rows, as the follow's rows are
  /// judged with the mask before the follow.
  [[nodiscard]] static std::vector<std::uint8_t> usedBefore(const Context& context, std::span<const TrackRow> rows)
  {
    std::vector<std::uint8_t> used(context.used, context.used + context.frame->size());
    for (const auto& taken : rows) {
      used[taken.row] = kFree;
    }
    return used;
  }

  /// \a step fitted and its clusters' chances into it, and whether its row
  /// \a place stays; without rows where the fit fails.
  [[nodiscard]] Verdict judge(const Context& context, const std::vector<std::uint8_t>& used, const IterationParameters<Det>& parameters, JudgedStep<Det>& step, std::uint32_t place) const
  {
    std::vector<std::vector<JudgedStep<Det>>> walk{{step}};
    judgeSteps<Det>(*mReader, *mTofModel, parameters, used.data(), *context.frame, *context.geometry, *context.propagator, 0.F, mLeastClusters, walk);
    if (walk.front().empty()) {
      step = {};
      return {.stays = true, .failed = true};
    }
    step = walk.front().front();
    return {.stays = !(step.chance[place] < mTofCut)};
  }

  void record(const JudgedStep<Det>& step, std::uint32_t place, std::uint32_t iteration, bool matched)
  {
    if (!mTofRows.is_open() || step.count == 0U) {
      return;
    }
    const auto without = withoutRow(step, place);
    const std::span<const std::uint32_t> rows{without.rows.index, without.count};
    const auto majority = majorityParticle(mTruth->rows, rows);
    const JudgedTofRow row{
      .chance = step.chance[place],
      .matched = static_cast<std::uint8_t>(matched),
      .layer = step.evidence[place].layer,
      .right = static_cast<std::uint8_t>(majority.particle != kNoTrackParticle && mTruth->rows[step.rows.index[place]].carries(majority.particle)),
      .good = static_cast<std::uint8_t>(goodParticle(mTruth->rows, rows) != kNoTrackParticle),
      .iteration = iteration,
      .count = step.count,
    };
    std::vector<float> inputs(std::size_t{step.count} * kNJudgeInputs<Det>, 0.F);
    judgeInputs<Det>(step, inputs.data());
    mTofRows.write(reinterpret_cast<const char*>(&row), sizeof(row));
    mTofInputs.write(reinterpret_cast<const char*>(inputs.data() + (std::size_t{place} * kNJudgeInputs<Det>)), static_cast<std::streamsize>(kNJudgeInputs<Det> * sizeof(float)));
  }

  std::shared_ptr<const TrackSelectionModel> mModel;
  std::vector<TrackDoubts> mDoubts;                     ///< the last `shorten`'s, by track
  std::shared_ptr<const TrackSelectionModel> mTofModel; ///< of the inactive layers' rows matched later
  const TrackingTruth* mTruth = nullptr;
  float mCut = 0.F;
  float mTofCut = 0.F;
  std::uint32_t mLeastClusters = 0U;
  std::unique_ptr<ClusterEvidenceReader<Det>> mReader;
  std::ofstream mTofRows;
  std::ofstream mTofInputs;
  std::uint64_t mTracks = 0U;
  std::uint64_t mFits = 0U;
  std::uint64_t mDropped = 0U;
  std::uint64_t mTaken = 0U;
  std::uint64_t mTakenOut = 0U;
  std::uint64_t mMatched = 0U;
  std::uint64_t mFailed = 0U;
  std::uint64_t mRefused = 0U;
  double mSeconds = 0.;
  double mTofSeconds = 0.;
};

} // namespace o2::gtrk::study

#endif // GTRK_STUDY_TOOLS_CLUSTERJUDGE_H_
