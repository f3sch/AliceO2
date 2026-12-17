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

/// \file VDTrackSources.cxx
/// \brief The reference tracks from GTRK's track messages.

#include "ALICE3VDAlignmentWorkflow/VDTrackSources.h"
#include "ALICE3VDAlignment/SensorLayer.h"

#include "GenericTracking/Tracking/Definitions.h" // ReferenceRole
#include "GenericTracking/Tracking/TrackStore.h"  // TrackRecord, TrackReferenceRecord, kOwnRows

#include "Framework/InputRecord.h"

#include <gsl/span>

using namespace o2::framework;

namespace o2::vdalign
{

// ------------------------------------------------------------------ GTRK's messages

std::vector<InputSpec> gtrkTrackInputs()
{
  using namespace o2::gtrk::workflow;
  return {InputSpec{"tracks", gDataOrigin, description<VDDet>(kTracks), 0, Lifetime::Timeframe},
          InputSpec{"trackOffsets", gDataOrigin, description<VDDet>(kTrackOffsets), 0, Lifetime::Timeframe},
          InputSpec{"trackReferences", gDataOrigin, description<VDDet>(kTrackReferences), 0, Lifetime::Timeframe}};
}

ReferenceTracks referenceTracksFromGtrk(ProcessingContext& pc, const o2::gtrk::workflow::TimeframeInput<VDDet>& input)
{
  using Record = o2::gtrk::TrackRecord<VDDet>;
  using Reference = o2::gtrk::TrackReferenceRecord<VDDet>;
  const auto records = pc.inputs().get<gsl::span<Record>>("tracks");
  const auto offsets = pc.inputs().get<gsl::span<std::uint32_t>>("trackOffsets");
  const auto references = pc.inputs().get<gsl::span<Reference>>("trackReferences");
  const auto& m = input.columns; // the measurement table: a reference's `row` indexes it

  ReferenceTracks out;
  for (std::size_t i = 0; i < records.size(); ++i) {
    const auto& rec = records[i];
    RefTrack r;
    r.inner = rec.state; // fields as read in AdaptorDevice.h:223-230, 372
    r.outward = rec.outwardState;
    r.track = static_cast<std::uint32_t>(i);
    r.timePS = rec.timePS;
    r.widthPS = rec.widthPS;
    r.chi2 = rec.chi2;
    r.ndf = rec.ndf;
    r.status = static_cast<std::uint8_t>(rec.status);
    r.iteration = rec.iteration;
    // mcParticle: not in GTRK's track record (needs the labels)
    for (auto at = offsets[i]; at < offsets[i + 1]; ++at) {
      const auto& ref = references[at];
      // the track's own clusters, one per layer, as AdaptorHelpers.h:153
      if (ref.source != o2::gtrk::kOwnRows || (ref.role & static_cast<std::uint8_t>(o2::gtrk::ReferenceRole::kLayerRow)) == 0U) {
        continue;
      }
      const auto row = ref.row;
      const auto sensor = static_cast<std::uint32_t>(m.surface[row]);
      const auto layer = layerOfSensor(sensor);
      r.layerMask |= layer == kUnknownLayer ? std::uint64_t{0} : std::uint64_t{1} << layer;
      out.clusters.push_back(RefCluster{.row = row, .clusterIndex = m.clusterIndex[row], .sensor = sensor, .layer = layer, .loc0 = m.loc0[row], .loc1 = m.loc1[row], .x = m.x[row], .y = m.y[row], .z = m.z[row]});
    }
    out.tracks.push_back(r);
    out.offsets.push_back(static_cast<std::uint32_t>(out.clusters.size()));
  }
  return out;
}

} // namespace o2::vdalign
