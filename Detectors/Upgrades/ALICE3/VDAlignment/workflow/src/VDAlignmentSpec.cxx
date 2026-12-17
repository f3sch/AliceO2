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

/// \file VDAlignmentSpec.cxx
#include "ALICE3VDAlignmentWorkflow/VDAlignmentSpec.h"

#include "ALICE3VDAlignment/ReferenceTrack.h"
#include "ALICE3VDAlignment/TrackKinematics.h"

#include "GenericTracking/Tracking/Definitions.h" // kFree
#include "GenericTracking/Tracking/TimeFrame.h"
#include "GenericTracking/Workflow/DataSpecs.h"  // measurementInputs, readTimeframe
#include "GenericTracking/Workflow/GridConfig.h" // iterationSettings, beamSpotConstraint
#include "GenericTracking/Workflow/RecoParam.h"  // recoParam<Det>(): GTRKRecoTRK

#include "Framework/ConfigParamRegistry.h"
#include "Framework/InputRecord.h"
#include "Framework/ProcessingContext.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

using namespace o2::framework;

namespace o2::vdalign
{

void VDAlignmentTask::init(InitContext& ic)
{
  mConditions->init(ic);
  mInterface.initDevice({.backend = "", .device = 0, .arenaMB = 0}); // host
  mConfig.material = ic.options().get<std::string>("vd-material") == "none" ? MaterialMode::kNone : MaterialMode::kLink;
  mConfig.maxChi2 = ic.options().get<float>("vd-max-chi2");
  mMinPt = ic.options().get<float>("vd-min-pt");
  mMaxEta = ic.options().get<float>("vd-max-eta");
}

void VDAlignmentTask::finaliseCCDB(ConcreteDataMatcher& matcher, void* obj) { mConditions->finaliseCCDB(matcher, obj); }

void VDAlignmentTask::setupFollower()
{
  using namespace o2::gtrk;
  // GTRK's own settings (GTRKRecoTRK, as given to this process), iteration 0, with the follow switched on onto the VD layers only
  const auto& param = recoParam<VDDet>();
  auto settings = workflow::iterationSettings(param, 0);
  settings.follow = true;
  settings.followEarlier = false;
  mFollowParameters = iterationParameters<VDDet>(settings, workflow::beamSpotConstraint(mInterface.beamLine(), param), mInterface.linkMaterial());
  // the inward follow onto the VD layers only: of the links into each layer, keep those that come from a VD layer
  // (what GTRK's former IterationSettings::followLayerMask = 0b111 did)
  constexpr std::uint64_t kVDLayerMask = 0b111U;
  std::uint32_t kept = 0U;
  std::uint32_t begin = 0U;
  for (std::uint32_t layer = 0; layer < IterationParameters<VDDet>::kLayerCount; ++layer) {
    const auto end = mFollowParameters.allInLinkOffsets[layer + 1U];
    for (auto at = begin; at < end; ++at) {
      const auto link = mFollowParameters.allInLinkIndices[at];
      if (((kVDLayerMask >> mFollowParameters.linkSources[link]) & 1U) != 0U) {
        mFollowParameters.allInLinkIndices[kept++] = link;
      }
    }
    begin = end;
    mFollowParameters.allInLinkOffsets[layer + 1U] = kept;
  }
  mCells = std::make_unique<SensorCells<VDDet>>(mInterface.tracking());
  if (!(mConfig.maxChi2 > 0.F)) { // --vd-max-chi2 not given: the same cut as the follower's gate
    mConfig.maxChi2 = mFollowParameters.clusterChi2Max;
  }
}

void VDAlignmentTask::run(ProcessingContext& pc)
{
  // 1. conditions (DPL's CCDB backend; finaliseCCDB on arrival)
  mConditions->checkUpdates(pc);

  // 2. GTRK's measurement table (every cluster, VD included) + its beam line and grid
  const auto input = o2::gtrk::workflow::readTimeframe<VDDet>(pc, false);
  const bool configured = mInterface.configureFor(*mConditions, input.shipped); // TrackingGeometry, link material, Bz
  const o2::gtrk::TimeFrame<VDDet> frame{o2::gtrk::measurementView(input.columns), mInterface.grid(), input.offsets};
  if (configured || !mCells) {
    setupFollower(); // once, and again for a new beam line
  }

  // 3. the reference tracks, from GTRK's messages
  const ReferenceTracks ref = referenceTracksFromGtrk(pc, input);
  ++mTimeframe;

  // the follower's per-timeframe inputs: every row free, the widest time box per layer
  const auto columns = frame.measurements();
  mUsed.assign(frame.size(), o2::gtrk::kFree);
  mMaxWidthPS.fill(0U);
  for (std::uint32_t row = 0; row < frame.size(); ++row) {
    const auto layer = mInterface.tracking().surface(columns.surface[row]).layer;
    mMaxWidthPS[layer] = std::max<std::uint32_t>(mMaxWidthPS[layer], columns.widthPS[row]);
  }

  // 4. the work, in reconstruction/: only the tracks with pT > --vd-min-pt and |eta| < --vd-max-eta
  const VDTrackExtender extender{mInterface.tracking(), mInterface.propagator(), mConfig,
                                 FollowSetup{.parameters = &mFollowParameters, .cells = mCells->view(), .used = mUsed.data(), .maxCandidateWidthPS = mMaxWidthPS.data()}};
  for (std::size_t i = 0; i < ref.tracks.size(); ++i) {
    const auto& t = ref.tracks[i];
    const auto k = kinematics(t.inner);
    if (!(k.pt > mMinPt) || (mMaxEta > 0.F && !(std::abs(k.eta) < mMaxEta))) {
      continue;
    }
    std::vector<std::uint32_t> rows;
    for (auto c = ref.offsets[i]; c < ref.offsets[i + 1]; ++c) {
      if (ref.clusters[c].row != RefCluster::kNoRow) {
        rows.push_back(ref.clusters[c].row);
      }
    }
    [[maybe_unused]] const auto extension = extender.extend(t.inner, frame, rows); // no output yet
  }
}

DataProcessorSpec getVDAlignmentSpec()
{
  auto inputs = o2::gtrk::workflow::measurementInputs<VDDet>(false);
  const auto tracks = gtrkTrackInputs();
  inputs.insert(inputs.end(), tracks.begin(), tracks.end());
  auto conditions = std::make_shared<VDAlignmentTask::RunConditions>(inputs); // adds the condition inputs
  Options options{{"vd-material", VariantType::String, "link", {"material of the inward steps: link (GTRK's) or none"}},
                  {"vd-max-chi2", VariantType::Float, -1.F, {"a VD cluster above this chi2 (2 dof) is not taken; <= 0: GTRK's gate (clusterChi2Max)"}},
                  {"vd-min-pt", VariantType::Float, 0.F, {"only reference tracks with pT above this [GeV/c] are extended"}},
                  {"vd-max-eta", VariantType::Float, -1.F, {"only reference tracks with |eta| below this are extended; <= 0: no |eta| cut"}}};
  return DataProcessorSpec{
    .name = "vd-alignment",
    .inputs = inputs,
    .outputs = {},
    .algorithm = AlgorithmSpec{adaptFromTask<VDAlignmentTask>(conditions)},
    .options = options};
}

} // namespace o2::vdalign
