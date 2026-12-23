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
///        track's line in <prefix>-tracks.csv.

#ifndef GTRK_STUDY_FOLLOWEDTRACKSTUDY_H_
#define GTRK_STUDY_FOLLOWEDTRACKSTUDY_H_

#include "GenericTracking/Tracking/FollowedTrackInputs.h"
#include "GenericTracking/Tracking/RoadFit.h"

#include "TrackSelectionStudy.h"

#include <cstdint>
#include <format>
#include <fstream>
#include <span>
#include <string>
#include <utility>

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

template <DetectorLayout Det>
class FollowedTrackStudy
{
 public:
  FollowedTrackStudy(std::string prefix, const TrackingTruth& truth, const ComparisonSettings& settings, bool versions) : mPrefix(std::move(prefix)), mTruth(&truth), mSettings(settings), mVersions(versions) {}

  template <typename Observation>
  void observe(const Observation& iteration, const IterationParameters<Det>& parameters, const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry)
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
        if (!mVersionRecords || !mVersionInputs) {
          throw std::runtime_error("cannot write " + mPrefix + "-versions.bin and -versions.f32");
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
      text += std::format("{},{:d},{},{},{:d},{:.5f},{:.6g},{},{},{},{}\n", iteration.iteration, ok, count, count - iteration.followStartCount[at], ok && keptAfterFollow(parameters, count, state),
                          iteration.followedScores.empty() ? -1.F : iteration.followedScores[at], std::abs(std::sin(state.theta()) / state.qOverP()), layers,
                          good == kNoTrackParticle ? std::string{"-1"} : std::to_string(good), majority.particle == kNoTrackParticle ? std::string{"-1"} : std::to_string(majority.particle), majority.carried);
    }
    mTracks << text << std::flush;
    mInputs << std::flush;
    if (mVersions) {
      writeVersions(iteration, parameters, frame, geometry);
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
};

} // namespace o2::gtrk::study

#endif // GTRK_STUDY_FOLLOWEDTRACKSTUDY_H_
