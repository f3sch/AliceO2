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

/// \file VDAlignmentSpec.h
/// \brief vd-alignment: GTRK's measurement table, the conditions and GTRK's reference tracks (VD off) in;
///        extends the selected tracks (pT, |eta|) onto the VD with reconstruction/ (VDTrackExtender). No output yet.
#ifndef ALICE3_VDALIGNMENT_WORKFLOW_VDALIGNMENTSPEC_H
#define ALICE3_VDALIGNMENT_WORKFLOW_VDALIGNMENTSPEC_H

#include "ALICE3VDAlignment/VDTrackExtender.h"
#include "ALICE3VDAlignmentWorkflow/VDTrackSources.h"

#include "GenericTracking/Workflow/TrackingInterface.h"
#include "GenericTracking/WorkflowTRK/ConditionsTRK.h"

#include "Framework/DataProcessorSpec.h"
#include "Framework/Task.h"

#include "GenericTracking/Tracking/Iteration.h"
#include "GenericTracking/Tracking/SensorCells.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace o2::vdalign
{

class VDAlignmentTask : public o2::framework::Task
{
 public:
  using RunConditions = o2::gtrk::workflow::Conditions<VDDet, true>; // field, geometry, MatLUT, dictionaries, AlmiraParam

  explicit VDAlignmentTask(std::shared_ptr<RunConditions> conditions) : mConditions(std::move(conditions)) {}

  void init(o2::framework::InitContext& ic) final;
  void finaliseCCDB(o2::framework::ConcreteDataMatcher& matcher, void* obj) final;
  void run(o2::framework::ProcessingContext& pc) final;

 private:
  std::size_t mTimeframe = 0;
  std::shared_ptr<RunConditions> mConditions;
  o2::gtrk::workflow::TrackingInterface<VDDet> mInterface{false};
  ExtensionConfig mConfig;
  float mMinPt = 0.F;   ///< --vd-min-pt: only tracks with pT above this [GeV/c] are extended
  float mMaxEta = -1.F; ///< --vd-max-eta: only tracks with |eta| below this are extended; <= 0: no |eta| cut

  // GTRK's follower (inward walk), set up from GTRK's own iteration-0 settings with the follow on, onto the VD only
  void setupFollower();
  o2::gtrk::IterationParameters<VDDet> mFollowParameters;
  std::unique_ptr<o2::gtrk::SensorCells<VDDet>> mCells;
  std::vector<std::uint8_t> mUsed;                                                            ///< per row of the timeframe: kFree
  std::array<std::uint32_t, o2::gtrk::IterationParameters<VDDet>::kLayerCount> mMaxWidthPS{}; ///< per layer, the widest time box
};

/// Inputs: GTRK/TRKMEAS/0..19 + TRKMEASGEO, the conditions and GTRK's three track messages. No outputs yet.
o2::framework::DataProcessorSpec getVDAlignmentSpec();

} // namespace o2::vdalign

#endif
