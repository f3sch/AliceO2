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

/// \file TrackSelectionModelCondition.h
/// \brief The model that scores the tracking's selections, a CCDB object: an
///        ONNX file's bytes in O2's `o2::tpc::ORTRootSerializer`.
///
/// Optional: `GTRKReco<DET>.trackSelectionModel` is its CCDB path. Empty, no input
/// is declared and nothing fetched. Else every device that tracks declares
/// it, and what the CCDB delivers goes to the device's `TrackingInterface`,
/// which runs it where the tracking runs. A run is of one collision system, so
/// the object's validity picks the system's model.

#ifndef GTRK_WORKFLOWS_TRACKSELECTIONMODELCONDITION_H_
#define GTRK_WORKFLOWS_TRACKSELECTIONMODELCONDITION_H_

#include "GenericTracking/Base/LayerSpec.h"
#include "GenericTracking/Workflow/DataSpecs.h"
#include "GenericTracking/Workflow/RecoParam.h"
#include "GenericTracking/Workflow/TrackingInterface.h"

#include "ORTRootSerializer.h"

#include "Framework/CCDBParamSpec.h"
#include "Framework/ConcreteDataMatcher.h"
#include "Framework/InputRecord.h"
#include "Framework/InputSpec.h"
#include "Framework/ProcessingContext.h"
#include "Headers/DataHeader.h"

#include <fairlogger/Logger.h>

#include <span>
#include <vector>

namespace o2::gtrk::workflow
{

/// The ONNX file in \a object.
[[nodiscard]] inline std::span<const char> onnxOf(const o2::tpc::ORTRootSerializer& object) { return {object.getONNXModel(), object.getONNXModelSize()}; }

/// \a Det's model as a condition input of a device that tracks (see above).
template <DetectorLayout Det>
struct TrackSelectionModelCondition {
  static void declare(std::vector<o2::framework::InputSpec>& inputs)
  {
    if (!recoParam<Det>().trackSelectionModel.empty()) {
      inputs.emplace_back(inputBinding<Det>(kBinding), detectorOrigin<Det>(), kDescription, 0, o2::framework::Lifetime::Condition, o2::framework::ccdbParamSpec(recoParam<Det>().trackSelectionModel));
    }
  }

  /// At the top of the device's run: delivers a new one through finaliseCCDB.
  static void checkUpdates(o2::framework::ProcessingContext& pc)
  {
    if (!recoParam<Det>().trackSelectionModel.empty()) {
      pc.inputs().get<o2::tpc::ORTRootSerializer*>(inputBinding<Det>(kBinding).c_str());
    }
  }

  /// Whether \a matcher is the model, which \a interface then loads.
  static bool finaliseCCDB(o2::framework::ConcreteDataMatcher& matcher, void* obj, TrackingInterface<Det>& interface)
  {
    if (!(matcher == o2::framework::ConcreteDataMatcher(detectorOrigin<Det>(), kDescription, 0))) {
      return false;
    }
    if (obj == nullptr) {
      LOGP(fatal, "{}'s track selection model from the CCDB ({}) cannot be read", Det::name, recoParam<Det>().trackSelectionModel);
      return true;
    }
    const auto onnx = onnxOf(*static_cast<const o2::tpc::ORTRootSerializer*>(obj));
    interface.loadTrackSelectionModel(onnx);
    LOGP(info, "{}'s track selection model from the CCDB ({}, {} bytes)", Det::name, recoParam<Det>().trackSelectionModel, onnx.size());
    return true;
  }

 private:
  static constexpr const char* kBinding = "trackSelectionModel";
  static constexpr o2::header::DataDescription kDescription{"TRACKSELMODEL"};
};

} // namespace o2::gtrk::workflow

#endif // GTRK_WORKFLOWS_TRACKSELECTIONMODELCONDITION_H_
