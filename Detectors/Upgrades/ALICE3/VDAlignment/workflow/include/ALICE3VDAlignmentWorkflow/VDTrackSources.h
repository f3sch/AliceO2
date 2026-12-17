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

/// \file VDTrackSources.h
/// \brief The reference tracks, as ReferenceTracks per timeframe, from GTRK's track messages
///        (o2-gtrk-trk-reco-workflow's tracker), cluster values from its measurement table.
#ifndef ALICE3_VDALIGNMENT_WORKFLOW_VDTRACKSOURCES_H
#define ALICE3_VDALIGNMENT_WORKFLOW_VDTRACKSOURCES_H

#include "ALICE3VDAlignment/ReferenceTrack.h"
#include "ALICE3VDAlignment/VDTrackExtender.h" // VDDet

#include "GenericTracking/Workflow/DataSpecs.h" // TimeframeInput

#include "Framework/InputSpec.h"
#include "Framework/ProcessingContext.h"

#include <vector>

namespace o2::vdalign
{

// ---- GTRK's messages (TRKTRACKS + TRKTRKOFF + TRKTRKREF), cluster values from its measurement table

/// GTRK's three track inputs.
std::vector<o2::framework::InputSpec> gtrkTrackInputs();

/// This timeframe's tracks from the messages; \a input = the measurement table (readTimeframe).
ReferenceTracks referenceTracksFromGtrk(o2::framework::ProcessingContext& pc, const o2::gtrk::workflow::TimeframeInput<VDDet>& input);

} // namespace o2::vdalign

#endif
