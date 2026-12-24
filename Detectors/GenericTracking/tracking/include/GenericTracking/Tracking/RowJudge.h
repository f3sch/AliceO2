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

/// \file RowJudge.h
/// \brief What decides which rows a track keeps, in place of the follow's
///        trim: asked after the follow, after the inactive layers' rows are
///        put into tracks and after they are matched at the end
///        (`Tracker::setRowJudge`).

#ifndef GTRK_TRACKING_ROWJUDGE_H_
#define GTRK_TRACKING_ROWJUDGE_H_

#include "GenericTracking/Tracking/Definitions.h"
#include "GenericTracking/Tracking/Iteration.h"
#include "GenericTracking/Tracking/Propagator.h"
#include "GenericTracking/Tracking/TimeFrame.h"
#include "GenericTracking/Tracking/TrackRefit.h"

#include <cstdint>
#include <functional>
#include <span>
#include <vector>

namespace o2::gtrk
{

/// What a judge found about a track's rows, which the score after the follow
/// reads behind its own inputs. A row's doubt is 1 less the chance that it
/// belongs to the track, the sum that of -log(chance).
struct TrackDoubts {
  float worst = 0.F;       ///< the largest doubt of the rows left
  float sum = 0.F;         ///< the rows left
  float worstBefore = 0.F; ///< the largest doubt before any was dropped
  float sumBefore = 0.F;
  float dropped = 0.F; ///< the number of rows dropped
};
inline constexpr std::uint32_t kNTrackDoubts = sizeof(TrackDoubts) / sizeof(float);

template <DetectorLayout Det>
class RowJudge
{
 public:
  using Tracks = TrackRefit<Det>::Tracks;

  struct Context {
    const IterationParameters<Det>* iterations = nullptr; ///< every iteration's
    std::uint32_t iteration = 0U;                         ///< the running one
    const TimeFrame<Det>* frame = nullptr;
    const TrackingGeometry<Det>* geometry = nullptr;
    const Propagator* propagator = nullptr;
    const std::uint8_t* used = nullptr;
    /// forEach(count, body) runs body(i) for every i below count.
    std::function<void(std::uint32_t, const std::function<void(std::uint32_t)>&)> forEach;
  };

  RowJudge() = default;
  RowJudge(const RowJudge&) = delete;
  RowJudge& operator=(const RowJudge&) = delete;
  virtual ~RowJudge() = default;

  /// The tracks of \a tracks from \a trackOffset on, as the follow's refit
  /// left them, shortened in place, `used` the mask the follow read. The rows
  /// dropped, ordered by track, with the track's offset from \a trackOffset.
  [[nodiscard]] virtual std::vector<TrackRow> shorten(const Context& context, Tracks& tracks, std::uint32_t trackOffset) = 0;
  /// What the last `shorten` found, by track from its trackOffset on.
  [[nodiscard]] virtual std::span<const TrackDoubts> doubts() const = 0;
  /// Of the rows \a taken just put into tracks, each marked used, those taken
  /// out again.
  [[nodiscard]] virtual std::vector<TrackRow> takeOut(const Context& context, Tracks& tracks, std::span<const TrackRow> taken) = 0;
  /// Of the rows \a matched to tracks after the last iteration, by track then
  /// along it, each marked used, those refused, in that order.
  [[nodiscard]] virtual std::vector<TrackRow> refuse(const Context& context, const Tracks& tracks, std::span<const TrackRow> matched) = 0;
};

} // namespace o2::gtrk

#endif // GTRK_TRACKING_ROWJUDGE_H_
