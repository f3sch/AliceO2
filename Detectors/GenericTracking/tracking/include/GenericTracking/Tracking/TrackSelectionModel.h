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

/// \file TrackSelectionModel.h
/// \brief The trained model that scores the selection's records, an ONNX model
///        run by ONNX Runtime (O2's `o2::ml::OrtModel`), kept behind the
///        tracking library's boundary.

#ifndef GTRK_TRACKING_TRACKSELECTIONMODEL_H_
#define GTRK_TRACKING_TRACKSELECTIONMODEL_H_

#ifdef GPUCA_GPUCODE_COMPILEKERNELS
#error "host-only header included in a kernel unit"
#endif

#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace o2::gtrk
{

class TrackSelectionModel
{
 public:
  TrackSelectionModel() = default;
  virtual ~TrackSelectionModel() = default;
  TrackSelectionModel(const TrackSelectionModel&) = delete;
  TrackSelectionModel& operator=(const TrackSelectionModel&) = delete;
  TrackSelectionModel(TrackSelectionModel&&) = delete;
  TrackSelectionModel& operator=(TrackSelectionModel&&) = delete;

  /// The scores of the records whose \a inputs (`TrackSelectionInput`) follow each
  /// other, one per element of \a scores, on the calling thread; several
  /// threads may call it at once.
  virtual void score(std::vector<float>& inputs, std::span<float> scores) const = 0;
};

/// The model of the ONNX file whose bytes are \a onnx, which are not needed
/// after. Its one input takes \a nInputs values per
/// record, its one output gives the score. Throws std::runtime_error for
/// another shape.
[[nodiscard]] std::shared_ptr<const TrackSelectionModel> loadTrackSelectionModel(std::span<const char> onnx, std::uint32_t nInputs);

} // namespace o2::gtrk

#endif // GTRK_TRACKING_TRACKSELECTIONMODEL_H_
