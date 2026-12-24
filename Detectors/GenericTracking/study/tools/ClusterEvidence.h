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

/// \file ClusterEvidence.h
/// \brief How well each cluster of a track fits the rest of it: predicted from
///        the rows before it, from those after it and from both, without its
///        own update, beside the free rows that compete for the place, its
///        size and its layer's density -- what a network that judges every
///        cluster reads of one.

#ifndef GTRK_STUDY_TOOLS_CLUSTEREVIDENCE_H_
#define GTRK_STUDY_TOOLS_CLUSTEREVIDENCE_H_

#include "GenericTracking/Tracking/Definitions.h"
#include "GenericTracking/Tracking/Follow.h"
#include "GenericTracking/Tracking/KFTrackFitter.h"
#include "GenericTracking/Tracking/RoadFit.h"
#include "GenericTracking/Tracking/SensorCells.h"
#include "GenericTracking/Tracking/ShapeLikelihood.h"
#include "GenericTracking/Tracking/SlicePlan.h"

#include "RowRate.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace o2::gtrk::study
{

/// One side's prediction against the cluster (`FollowStage::rowEvidence`): all
/// 0 where that side has no state.
struct SideEvidence {
  float window = 0.F;
  float found = 0.F;   ///< the cluster passes the gate
  float passing = 0.F; ///< the free rows passing it, the cluster among them
  float chi2 = 0.F;
  float determinant = 0.F; ///< of the innovation covariance [cm^4]
  float logSize = 0.F;     ///< `logSizeRatioAlong`
  float density = 0.F;     ///< the layer's rows in the track's time box [1/cm^2]
};

struct ClusterEvidence {
  SideEvidence before; ///< from the rows inside it
  SideEvidence after;  ///< from those outside it
  float bothChi2 = -1.F;
  float bothSqrtDet = -1.F; ///< [cm^2]
  std::uint8_t layer = 0U;
  std::uint8_t part = 0U;  ///< 0 the road, 1 the inward follow, 2 the outward one
  std::uint8_t right = 0U; ///< it carries the track's majority particle
  std::uint8_t sides = 0U; ///< `bothChi2`'s: 1 the rows inside it, 2 those outside it
};
static_assert(sizeof(ClusterEvidence) == 68U);

/// The searches of a frame's rows that the evidence needs.
template <DetectorLayout Det>
class ClusterEvidenceReader
{
 public:
  static constexpr std::uint32_t kMaxClusters = maxChainLayers<Det>;

  ClusterEvidenceReader(const TimeFrame<Det>& frame, const TrackingGeometry<Det>& geometry, const Propagator& propagator)
    : mFrame(&frame), mGeometry(&geometry), mPropagator(propagator), mCells(geometry), mWidths(frameBounds(frame).widthPS), mAllFree(frame.size(), kFree), mOffsets(static_cast<std::uint32_t>(Detector<Det>::nLayers) + 1U), mLower(frame.size()), mUpper(frame.size()), mAreas(follow::layerAreas(geometry))
  {
    follow::fillLayerOccupancy(frame, geometry, std::span{mOffsets}, std::span{mLower}, std::span{mUpper}, [](std::uint32_t count, const auto& body) {
      for (std::uint32_t layer = 0; layer < count; ++layer) {
        body(layer);
      }
    });
  }
  ClusterEvidenceReader(const ClusterEvidenceReader&) = delete;
  ClusterEvidenceReader& operator=(const ClusterEvidenceReader&) = delete;

  /// The evidence of each of the \a count rows \a rows of a track of
  /// \a parameters' iteration into \a out, \a used the mask its follow read;
  /// `layer` and the evidence only. \a states is the caller's storage. The fit
  /// of the rows, without which there is no evidence.
  TrackFitResult read(const IterationParameters<Det>& parameters, const std::uint8_t* used, const ClusterList<kMaxClusters>& rows, std::uint32_t count, PassStates& states, std::span<ClusterEvidence> out) const
  {
    states.outward.assign(count, {});
    states.inward.assign(count, {});
    const RowChain<Det> chain{.frame = mFrame, .rows = rows.index};
    const auto fit = fitMeasurements(mPropagator, *mGeometry, o2::gtrk::detail::LinkSteps{}, chain, static_cast<std::int32_t>(count), kinkBudget(parameters), states);
    const auto& measurements = mFrame->measurements();
    for (std::uint32_t i = 0; i < count; ++i) {
      out[i].layer = static_cast<std::uint8_t>(mGeometry->surface(measurements.surface[rows.index[i]]).layer);
    }
    if (fit.status != PropagationStatus::kOk) {
      return fit;
    }
    if (parameters.shapeTest) {
      sides<true>(parameters, used, rows, count, states, out);
    } else {
      sides<false>(parameters, used, rows, count, states, out);
    }
    for (std::uint32_t i = 0; i < count; ++i) {
      both(chain[static_cast<std::int32_t>(i)], i, count, states.outward[i], states.inward[i], out[i]);
    }
    return fit;
  }

 private:
  template <bool Shape>
  void sides(const IterationParameters<Det>& parameters, const std::uint8_t* used, const ClusterList<kMaxClusters>& rows, std::uint32_t count, const PassStates& states, std::span<ClusterEvidence> out) const
  {
    using Stage = FollowStage<Det, false, Shape>;
    const Stage masked{&parameters, mFrame, mGeometry, mPropagator, typename Stage::TrackView{}, used, mWidths.data(), mCells.view(), nullptr, true, 0U};
    const Stage open{&parameters, mFrame, mGeometry, mPropagator, typename Stage::TrackView{}, mAllFree.data(), mWidths.data(), mCells.view(), nullptr, true, 0U};
    const follow::LayerOccupancy occupancy{.offsets = mOffsets.data(), .lower = mLower.data(), .upper = mUpper.data(), .area = mAreas.data()};
    const auto& measurements = mFrame->measurements();
    for (std::uint32_t i = 0; i < count; ++i) {
      const std::uint32_t row = rows.index[i];
      const auto layer = static_cast<LayerID>(out[i].layer);
      // The track's time box without the row.
      std::optional<TimeEstPS> box;
      for (std::uint32_t j = 0; j < count; ++j) {
        if (j != i) {
          const auto at = timeBoxAt(measurements, rows.index[j]);
          if (box) {
            *box += at;
          } else {
            box = at;
          }
        }
      }
      if (!box) {
        return;
      }
      const auto side = [&](const PassStates::Entry& from, PropagationDirection direction, SideEvidence& into) {
        if (!from.set) {
          return;
        }
        auto seen = masked.rowEvidence(from.state, from.factors, layer, *box, direction, row);
        if (seen.window && used[row] != kFree) {
          // A row of the road: the mask holds it for this very track.
          const std::uint32_t others = seen.passing;
          seen = open.rowEvidence(from.state, from.factors, layer, *box, direction, row);
          seen.passing = others + (seen.found ? 1U : 0U);
        }
        into.window = seen.window ? 1.F : 0.F;
        into.found = seen.found ? 1.F : 0.F;
        into.passing = static_cast<float>(seen.passing);
        into.chi2 = seen.chi2;
        into.determinant = seen.determinant;
        if (seen.window) {
          into.density = follow::layerDensity(occupancy, layer, seen.box);
        }
        if (seen.found && mFrame->shapes() != nullptr) {
          Scalar dir[3]{};
          unitDirectionOf(seen.phi, seen.theta, dir);
          into.logSize = logSizeRatioAlong<Det>(*mFrame->shapes(), *mGeometry, measurements, row, layer, dir);
        }
      };
      if (i > 0U) {
        side(states.outward[i - 1U], PropagationDirection::kForward, out[i].before);
      }
      if (i + 1U < count) {
        side(states.inward[i + 1U], PropagationDirection::kBackward, out[i].after);
      }
    }
  }

  using Matrix = std::array<std::array<double, kNBoundParams>, kNBoundParams>;

  /// In place, Gauss-Jordan with partial pivoting; false where singular.
  static bool invert(Matrix& a)
  {
    Matrix inverse{};
    for (std::uint32_t i = 0; i < kNBoundParams; ++i) {
      inverse[i][i] = 1.;
    }
    for (std::uint32_t c = 0; c < kNBoundParams; ++c) {
      std::uint32_t pivot = c;
      for (std::uint32_t r = c + 1U; r < kNBoundParams; ++r) {
        pivot = std::abs(a[r][c]) > std::abs(a[pivot][c]) ? r : pivot;
      }
      if (!(std::abs(a[pivot][c]) > 0.) || !std::isfinite(a[pivot][c])) {
        return false;
      }
      std::swap(a[c], a[pivot]);
      std::swap(inverse[c], inverse[pivot]);
      const double scale = 1. / a[c][c];
      for (std::uint32_t k = 0; k < kNBoundParams; ++k) {
        a[c][k] *= scale;
        inverse[c][k] *= scale;
      }
      for (std::uint32_t r = 0; r < kNBoundParams; ++r) {
        if (r == c) {
          continue;
        }
        const double f = a[r][c];
        for (std::uint32_t k = 0; k < kNBoundParams; ++k) {
          a[r][k] -= f * a[c][k];
          inverse[r][k] -= f * inverse[c][k];
        }
      }
    }
    a = inverse;
    return true;
  }

  /// The two passes' filtered states at the measurement \a m combined, its own
  /// update taken out of each, against it: in the information form, I = P^-1
  /// less H^T R^-1 H. In double: the filtered covariances' inverses span the
  /// squares of cm and of 1/GeV, and the update taken out is most of them.
  /// None where the rows it rests on, \a at of them inside the measurement and
  /// the rest of \a count outside it, are fewer than determine a state
  /// (`kPassStart`): what is left of the information is then rounding.
  template <typename Measurement>
  static void both(const Measurement& m, std::uint32_t at, std::uint32_t count, const PassStates::Entry& outward, const PassStates::Entry& inward, ClusterEvidence& out)
  {
    if ((outward.set ? at : 0U) + (inward.set ? count - 1U - at : 0U) < static_cast<std::uint32_t>(o2::gtrk::detail::kPassStart)) {
      return;
    }
    const double loc0 = m.loc0;
    const double loc1 = m.loc1;
    const double r00 = m.varLoc0;
    const double r01 = m.covLoc01;
    const double r11 = m.varLoc1;
    const double rDet = (r00 * r11) - (r01 * r01);
    const double w00 = r11 / rDet;
    const double w01 = -r01 / rDet;
    const double w11 = r00 / rDet;
    Matrix information{};
    std::array<double, kNBoundParams> weighted{};
    double phiReference = 0.;
    std::uint8_t sides = 0U;
    for (const auto* entry : {&outward, &inward}) {
      if (!entry->set) {
        continue;
      }
      BoundTrackState filtered;
      static_cast<BoundParameters&>(filtered) = entry->state;
      covarianceFromFactors(entry->factors, filtered.cov);
      Matrix p{};
      std::array<double, kNBoundParams> x{};
      for (std::uint32_t a = 0; a < kNBoundParams; ++a) {
        x[a] = filtered.par[a];
        for (std::uint32_t b = 0; b < kNBoundParams; ++b) {
          p[a][b] = filtered.covAt(a, b);
        }
      }
      if (!invert(p)) {
        continue;
      }
      if (sides == 0U) {
        phiReference = x[kPhi];
      } else {
        x[kPhi] = phiReference + std::remainder(x[kPhi] - phiReference, 2. * std::numbers::pi);
      }
      for (std::uint32_t a = 0; a < kNBoundParams; ++a) {
        for (std::uint32_t b = 0; b < kNBoundParams; ++b) {
          weighted[a] += p[a][b] * x[b];
        }
      }
      weighted[kLoc0] -= (w00 * loc0) + (w01 * loc1);
      weighted[kLoc1] -= (w01 * loc0) + (w11 * loc1);
      p[kLoc0][kLoc0] -= w00;
      p[kLoc0][kLoc1] -= w01;
      p[kLoc1][kLoc0] -= w01;
      p[kLoc1][kLoc1] -= w11;
      for (std::uint32_t a = 0; a < kNBoundParams; ++a) {
        for (std::uint32_t b = 0; b < kNBoundParams; ++b) {
          information[a][b] += p[a][b];
        }
      }
      sides |= entry == &outward ? 1U : 2U;
    }
    if (sides == 0U || !invert(information)) {
      return;
    }
    std::array<double, 2> predicted{};
    for (std::uint32_t b = 0; b < kNBoundParams; ++b) {
      predicted[0] += information[kLoc0][b] * weighted[b];
      predicted[1] += information[kLoc1][b] * weighted[b];
    }
    const double s00 = information[kLoc0][kLoc0] + r00;
    const double s01 = information[kLoc0][kLoc1] + r01;
    const double s11 = information[kLoc1][kLoc1] + r11;
    const double det = (s00 * s11) - (s01 * s01);
    if (!(det > 0.) || !(information[kLoc0][kLoc0] > 0.) || !(information[kLoc1][kLoc1] > 0.)) {
      return;
    }
    const double d0 = loc0 - predicted[0];
    const double d1 = loc1 - predicted[1];
    const double chi2 = ((d0 * d0 * s11) - (2. * d0 * d1 * s01) + (d1 * d1 * s00)) / det;
    if (!std::isfinite(chi2) || chi2 < 0.) {
      return;
    }
    out.bothChi2 = static_cast<float>(chi2);
    out.bothSqrtDet = static_cast<float>(std::sqrt(det));
    out.sides = sides;
  }

  const TimeFrame<Det>* mFrame;
  const TrackingGeometry<Det>* mGeometry;
  Propagator mPropagator;
  SensorCells<Det> mCells;
  decltype(frameBounds(std::declval<const TimeFrame<Det>&>()).widthPS) mWidths;
  std::vector<std::uint8_t> mAllFree;
  std::vector<std::uint32_t> mOffsets;
  std::vector<std::uint32_t> mLower;
  std::vector<std::uint32_t> mUpper;
  decltype(follow::layerAreas(std::declval<const TrackingGeometry<Det>&>())) mAreas;
};

} // namespace o2::gtrk::study

#endif // GTRK_STUDY_TOOLS_CLUSTEREVIDENCE_H_
