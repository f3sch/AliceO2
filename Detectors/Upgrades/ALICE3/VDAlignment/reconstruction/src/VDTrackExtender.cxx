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

/// \file VDTrackExtender.cxx

#include "ALICE3VDAlignment/VDTrackExtender.h"
#include "ALICE3VDAlignment/SensorLayer.h"

#include "GenericTracking/Tracking/CovarianceTransport.h"
#include "GenericTracking/Tracking/Follow.h" // FollowStage: the inward walk
#include "GenericTracking/Tracking/RoadFit.h"

#include <array>

namespace o2::vdalign
{

using namespace o2::gtrk;

namespace
{
/// The step, written out from GTRK's filterStepBody (KFTrackFitter.h) so each part can be looked at.
template <typename Material>
ExtensionStep stepWith(const Propagator& prop, const TrackingGeometry<VDDet>& geometry, const Material& material,
                       const Measurement& measurement, BoundTrackState& state, CovarianceFactors& factors, Scalar& referenceQOverP)
{
  ExtensionStep out;
  out.sensor = measurement.surface;
  out.before = state;
  covarianceFromFactors(factors, out.before.cov);
  const auto from = geometry.planeOf(state);
  const auto to = geometry.planeOf(measurement);

  // (1) prediction: exact helix to the cluster's plane (jacobianAnalytic), scattering + energy loss on the way
  SolenoidJacobian jacobian;
  StepNoise noise;
  Scalar nextReference = referenceQOverP;
  out.status = detail::predictStep<false>(prop, geometry, material, measurement, PropagationDirection::kBackward,
                                          state, nextReference, jacobian, noise, 1.F);
  if (out.status != PropagationStatus::kOk) {
    return out;
  }
  // (2) covariance transport: C -> J C J^T + the material's noise
  if (!transportFactors(jacobian, noise, factors)) {
    out.status = PropagationStatus::kNotFinite;
    return out;
  }
  out.predicted = state;
  covarianceFromFactors(factors, out.predicted.cov);
  // the material of this step, looked up as predictStep does, for the record
  Scalar start[3]{};
  Scalar end[3]{};
  surfaceToGlobal(from, out.before.loc0(), out.before.loc1(), start);
  surfaceToGlobal(to, out.predicted.loc0(), out.predicted.loc1(), end);
  out.material = detail::stepMaterial(geometry, from, to, material, start, end);

  // (3) Kalman update with the cluster
  out.update = updateWithMeasurement(state, factors, measurement);
  if (!updateUsable(out.update, factors)) {
    out.status = PropagationStatus::kNotFinite;
    return out;
  }
  referenceQOverP = nextReference;
  out.updated = state;
  covarianceFromFactors(factors, out.updated.cov);
  return out;
}
} // namespace

ExtensionStep VDTrackExtender::step(const Measurement& measurement, BoundTrackState& state, CovarianceFactors& factors, Scalar& referenceQOverP) const
{
  if (mConfig.material == MaterialMode::kNone) {
    return stepWith(mProp, mGeometry, detail::GivenMaterial{}, measurement, state, factors, referenceQOverP); // StepMaterial{} = zero
  }
  return stepWith(mProp, mGeometry, detail::LinkSteps{}, measurement, state, factors, referenceQOverP);
}

namespace
{
/// Counts the rows GTRK's follower tries on each VD layer (its observer hooks, Follow.h NoObserver :555-572).
struct CandidateCount : follow::NoObserver {
  std::array<int, kNVDLayers>* visited = nullptr; ///< index 0 = VD2, 1 = VD1, 2 = VD0
  void candidate(LayerID layer, std::uint32_t /*row*/, StepOutcome /*outcome*/, Scalar /*chi2*/) const
  {
    if (layer < kNVDLayers) {
      ++(*visited)[kNVDLayers - 1 - layer];
    }
  }
};
} // namespace

TrackExtension VDTrackExtender::extend(const BoundTrackState& inner, const TimeFrame<VDDet>& frame, std::span<const std::uint32_t> rows) const
{
  TrackExtension out;
  out.start = inner;
  for (int i = 0; i < kNVDLayers; ++i) {
    out.layers[i].layer = kNVDLayers - 1 - i;
  }

  BoundTrackState state = inner;
  CovarianceFactors factors = factorCovariance(inner.cov);
  Scalar referenceQOverP = inner.qOverP();
  const auto columns = frame.measurements();

  // ---- GTRK's follower, inward only: which VD rows (FollowStage::walk, Follow.h:1167)
  std::array<int, kNVDLayers> visited{};
  std::uint32_t taken[FollowStage<VDDet>::kMaxClusters]{};
  std::uint8_t nTaken = 0U;
  if (mFollow.parameters != nullptr && rows.size() > 1) {
    const FollowStage<VDDet> stage{mFollow.parameters, &frame, &mGeometry, mProp, {}, mFollow.used, mFollow.maxCandidateWidthPS, mFollow.cells, nullptr, true, 0U};
    auto box = timeBoxAt(columns, rows[0]); // the track's time box: every row the follower takes narrows it
    for (std::size_t i = 1; i < rows.size(); ++i) {
      box += timeBoxAt(columns, rows[i]);
    }
    CandidateCount count;
    count.visited = &visited;
    const auto before = mGeometry.surface(columns.surface[rows[1]]).layer; // the layer next to the inner end, as FollowStage::follow gives it
    nTaken = stage.walk(inner, before, PropagationDirection::kBackward, taken, static_cast<std::uint32_t>(kNVDLayers), box, 0U, count);
  }
  for (int i = 0; i < kNVDLayers; ++i) {
    out.layers[i].candidates = visited[i];
  }

  // ---- each row the follower took, stepped onto: prediction, material, covariance transport, update
  for (std::uint8_t done = 0U; done < nTaken; ++done) {
    const std::uint32_t row = taken[done];
    const auto measurement = measurementAt(columns, row);
    const auto layer = mGeometry.surface(measurement.surface).layer;
    const auto st = step(measurement, state, factors, referenceQOverP);
    if (st.status != PropagationStatus::kOk) {
      break; // the step failed: the extension stops here
    }
    if (!(st.update.chi2 <= mConfig.maxChi2)) {
      break; // not compatible: the extension stops here
    }
    if (layer < kNVDLayers) {
      auto& outcome = out.layers[kNVDLayers - 1 - layer];
      outcome.taken = true;
      outcome.step = st;
      outcome.step.row = row;
      outcome.step.clusterIndex = columns.clusterIndex[row];
    }
    out.chi2 += st.update.chi2;
    ++out.taken;
  }

  covarianceFromFactors(factors, state.cov);
  out.end = state;
  return out;
}

} // namespace o2::vdalign
