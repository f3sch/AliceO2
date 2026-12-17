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

/// \file ReferenceTrack.h
/// \brief Our own reference-track representation, filled from GTRK's track messages.
#ifndef ALICE3_VDALIGNMENT_REFERENCETRACK_H
#define ALICE3_VDALIGNMENT_REFERENCETRACK_H

#include "GenericTracking/Tracking/BoundTrackState.h" // par[5], cov[15], surface, surfacePhi (BoundTrackState.h:39-60)

#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

namespace o2::vdalign
{

/// One reference track: its fitted states and fit summary.
struct RefTrack {
  o2::gtrk::BoundTrackState inner;   ///< on the innermost cluster's sensor, all clusters fitted
  o2::gtrk::BoundTrackState outward; ///< end of the outward pass, on the outermost cluster's sensor
  std::uint32_t track = 0;           ///< index in its timeframe's committed tracks
  std::uint32_t timePS = 0;          ///< time box start [ps from the timeframe's start]
  std::uint32_t widthPS = 0;
  float chi2 = 0.F;
  std::int16_t ndf = 0;
  std::uint8_t status = 0; ///< the refit's PropagationStatus, 0 = ok
  std::uint8_t iteration = 0;
  std::uint64_t layerMask = 0;                                          ///< bit n = GTRK layer n (0 when unknown)
  std::uint64_t mcParticle = std::numeric_limits<std::uint64_t>::max(); ///< MC label, max = none/unknown
};

/// One cluster of a reference track.
struct RefCluster {
  static constexpr std::uint16_t kNoLayer = 0xFFFF;
  static constexpr std::uint32_t kNoRow = 0xFFFFFFFF;
  std::uint32_t row = kNoRow;     ///< row in GTRK's measurement table
  std::uint32_t clusterIndex = 0; ///< index in the converter's cluster list (= MC label index)
  std::uint32_t sensor = 0;       ///< GTRK sensor id (TRK chip, or 51577 + FT3 chip)
  std::uint16_t layer = kNoLayer;
  float loc0 = 0.F;
  float loc1 = 0.F;
  float x = 0.F;
  float y = 0.F;
  float z = 0.F;
};

/// One timeframe's reference tracks: track i's clusters are clusters[offsets[i], offsets[i+1]), innermost first.
struct ReferenceTracks {
  std::vector<RefTrack> tracks;
  std::vector<std::uint32_t> offsets{0U}; ///< ntracks + 1 entries
  std::vector<RefCluster> clusters;
};

// No pointers, trivially copyable: keeps them sendable as DPL messages later.
static_assert(std::is_trivially_copyable_v<RefTrack>);
static_assert(std::is_trivially_copyable_v<RefCluster>);

} // namespace o2::vdalign

#endif