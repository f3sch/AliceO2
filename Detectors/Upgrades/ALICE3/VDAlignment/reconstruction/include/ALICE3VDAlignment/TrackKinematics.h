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

/// \file TrackKinematics.h
/// \brief pT, eta, phi, charge from GTRK's bound parameters.

#ifndef ALICE3_VDALIGNMENT_TRACKKINEMATICS_H
#define ALICE3_VDALIGNMENT_TRACKKINEMATICS_H

#include "GenericTracking/Tracking/BoundTrackState.h"

#include <cmath>

namespace o2::vdalign
{

struct TrackKinematics {
  float pt = 0.F;
  float eta = 0.F;
  float phi = 0.F;
  int charge = 0;
};

/// GTRK's phi, theta are the global momentum direction, q/p in 1/(GeV/c) (Definitions.h:50-51).
inline TrackKinematics kinematics(const o2::gtrk::BoundParameters& s)
{
  TrackKinematics k;
  if (s.qOverP() == 0.F) {
    return k;
  }
  const float p = 1.F / std::abs(s.qOverP());
  k.pt = p * std::sin(s.theta());
  k.eta = -std::log(std::tan(0.5F * s.theta()));
  k.phi = s.phi();
  k.charge = s.qOverP() > 0.F ? 1 : -1;
  return k;
}

} // namespace o2::vdalign

#endif