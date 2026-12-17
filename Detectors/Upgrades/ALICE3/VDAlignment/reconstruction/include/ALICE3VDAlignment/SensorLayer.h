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

/// \file SensorLayer.h
/// \brief GTRK layer of a TRKFT3 sensor ID, from GTRK's compiled chip counts (TRKFT3.h:111-136).

#ifndef ALICE3_VDALIGNMENT_SENSORLAYER_H
#define ALICE3_VDALIGNMENT_SENSORLAYER_H

#include "GenericTracking/Detectors/TRKFT3.h"

#include <cstddef>
#include <cstdint>

namespace o2::vdalign
{

inline constexpr std::uint16_t kUnknownLayer = 0xFFFF;
inline constexpr int kNVDLayers = 3;

/// Number of VD sensors: sensor IDs 0 .. n-1 are the VD (TRKFT3.h:27-30).
inline std::uint32_t nVDSensors()
{
  using Det = o2::gtrk::detectors::TRKFT3;
  std::uint32_t n = 0;
  for (int l = 0; l < kNVDLayers; ++l) {
    n += static_cast<std::uint32_t>(Det::barrelLayers[l].sensorCount);
  }
  return n;
}

inline bool isVDSensor(std::uint32_t sensor) { return sensor < nVDSensors(); }

/// VD first, petal by petal (id = 3*petal + layer), then ML/OT chip by chip in layer order,
/// then kFirstDiscSensor + FT3 chip ID, disc by disc.
inline std::uint16_t layerOfSensor(std::uint32_t sensor)
{
  using Det = o2::gtrk::detectors::TRKFT3;
  std::uint32_t first = nVDSensors();
  if (sensor < first) {
    return static_cast<std::uint16_t>(sensor % kNVDLayers);
  }
  for (std::size_t l = kNVDLayers; l < Det::barrelLayers.size(); ++l) {
    first += static_cast<std::uint32_t>(Det::barrelLayers[l].sensorCount);
    if (sensor < first) {
      return static_cast<std::uint16_t>(l);
    }
  }
  first = static_cast<std::uint32_t>(Det::kFirstDiscSensor);
  for (std::size_t d = 0; d < Det::discLayers.size(); ++d) {
    first += static_cast<std::uint32_t>(Det::discLayers[d].sensorCount);
    if (sensor < first) {
      return static_cast<std::uint16_t>(Det::barrelLayers.size() + d);
    }
  }
  return kUnknownLayer;
}

} // namespace o2::vdalign
#endif