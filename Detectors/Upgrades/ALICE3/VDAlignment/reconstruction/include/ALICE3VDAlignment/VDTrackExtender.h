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

/// \file VDTrackExtender.h
/// \brief Extends a reference track (VD off) inward onto the VD layers 2, 1, 0.
///        Which VD rows: GTRK's track follower, inward direction only (FollowStage::walk, Follow.h:1167):
///        per layer a search window from the prediction, the rows of the window tried, the gate, the lookahead.
///        Then each row taken is stepped onto as GTRK's own filter step (KFTrackFitter.h filterStepBody):
///        prediction (exact helix + material) -> covariance transport -> Kalman update, kept apart to look at.
#ifndef ALICE3_VDALIGNMENT_VDTRACKEXTENDER_H
#define ALICE3_VDALIGNMENT_VDTRACKEXTENDER_H

#include "GenericTracking/Detectors/TRKFT3.h"
#include "GenericTracking/Tracking/BoundTrackState.h"
#include "GenericTracking/Tracking/Iteration.h"
#include "GenericTracking/Tracking/Measurement.h"
#include "GenericTracking/Tracking/MeasurementUpdate.h"
#include "GenericTracking/Tracking/Propagator.h"
#include "GenericTracking/Tracking/SensorCells.h"
#include "GenericTracking/Tracking/TimeFrame.h"
#include "GenericTracking/Tracking/TrackFitterUtils.h"
#include "GenericTracking/Tracking/TrackingSurface.h"

#include <array>
#include <cstdint>
#include <span>

namespace o2::vdalign
{

using VDDet = o2::gtrk::detectors::TRKFT3;

/// Which material the steps take.
enum class MaterialMode : std::uint8_t {
  kLink, ///< GTRK's link material (MatLUT + layer links): what GTRK's own fit takes
  kNone  ///< none: pure helix + covariance transport, no scattering, no energy loss
};

struct ExtensionConfig {
  MaterialMode material = MaterialMode::kLink;
  float maxChi2 = 50.F; ///< a cluster the follower took is still refused above this chi2 (2 dof) in our step
};

/// What GTRK's follower reads besides the frame and the geometry (FollowStage's constructor, Follow.h:981),
/// made once per timeframe by the workflow.
struct FollowSetup {
  const o2::gtrk::IterationParameters<VDDet>* parameters = nullptr; ///< follow on, inward links onto the VD only
  o2::gtrk::SensorCellsView cells;                                  ///< sensors by place: the hole test
  const std::uint8_t* used = nullptr;                               ///< per row, kFree = may be taken
  const std::uint32_t* maxCandidateWidthPS = nullptr;               ///< per layer, the widest time box of its rows
};

/// One step onto one cluster, every intermediate value kept.
struct ExtensionStep {
  o2::gtrk::PropagationStatus status = o2::gtrk::PropagationStatus::kOk;
  std::uint32_t row = 0;          ///< row in GTRK's measurement table
  std::uint32_t clusterIndex = 0; ///< the cluster (= MC label index)
  std::uint32_t sensor = 0;
  o2::gtrk::BoundTrackState before;         ///< filtered, on the previous plane
  o2::gtrk::BoundTrackState predicted;      ///< on the cluster's plane, covariance with material
  o2::gtrk::detail::StepMaterial material;  ///< what the step crossed
  o2::gtrk::MeasurementUpdateResult update; ///< residuals, chi2
  o2::gtrk::BoundTrackState updated;        ///< after the update
};

/// What happened on one VD layer.
struct LayerOutcome {
  int layer = -1;
  int candidates = 0; ///< VD rows of this layer the follower's window visited
  bool taken = false; ///< false: a hole (the follower took no row here)
  ExtensionStep step; ///< the taken row's step (valid when taken)
};

/// The whole extension of one track.
struct TrackExtension {
  o2::gtrk::BoundTrackState start;    ///< the reference track's inner state
  std::array<LayerOutcome, 3> layers; ///< in step order: VD2, VD1, VD0
  o2::gtrk::BoundTrackState end;      ///< after the last taken cluster
  float chi2 = 0.F;                   ///< sum of the taken steps' chi2
  int taken = 0;
};

class VDTrackExtender
{
 public:
  /// \a geometry and \a prop as GTRK's tracker has them (TrackingInterface::tracking(), ::propagator()); \a follow the follower's inputs.
  VDTrackExtender(const o2::gtrk::TrackingGeometry<VDDet>& geometry, const o2::gtrk::Propagator& prop, ExtensionConfig config, FollowSetup follow)
    : mGeometry(geometry), mProp(prop), mConfig(config), mFollow(follow) {}

  /// Extend \a inner inward onto VD2, VD1, VD0: GTRK's follower chooses the rows of \a frame (inward walk), then each is stepped onto.
  /// \a rows: the reference track's own rows, for its time box.
  [[nodiscard]] TrackExtension extend(const o2::gtrk::BoundTrackState& inner, const o2::gtrk::TimeFrame<VDDet>& frame, std::span<const std::uint32_t> rows) const;

  /// One step onto \a measurement; \a state, \a factors, \a referenceQOverP are updated in place (a fit pass's).
  [[nodiscard]] ExtensionStep step(const o2::gtrk::Measurement& measurement, o2::gtrk::BoundTrackState& state,
                                   o2::gtrk::CovarianceFactors& factors, o2::gtrk::Scalar& referenceQOverP) const;

 private:
  const o2::gtrk::TrackingGeometry<VDDet>& mGeometry;
  o2::gtrk::Propagator mProp;
  ExtensionConfig mConfig;
  FollowSetup mFollow;
};

} // namespace o2::vdalign
#endif
