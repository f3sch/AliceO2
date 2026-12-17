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

/// \file alice3-vd-alignment-workflow.cxx
/// \brief o2-alice3-vd-alignment-workflow: one device, vd-alignment. Run piped after o2-gtrk-trk-reco-workflow
///        (VD switched off); options --vd-min-pt, --vd-max-eta select the tracks to extend.

#include "ALICE3VDAlignmentWorkflow/VDAlignmentSpec.h"

#include "CommonUtils/ConfigurableParam.h"
#include "Framework/ConfigContext.h"
#include "Framework/ConfigParamSpec.h"

#include <string>
#include <vector>

using namespace o2::framework;

// Workflow options: read while the topology is built
// (declared before runDataProcessing.h, as trk-reco-workflow.cxx does).
void customize(std::vector<ConfigParamSpec>& workflowOptions)
{
  workflowOptions.push_back(ConfigParamSpec{"configKeyValues", VariantType::String, "", {"semicolon separated key=value strings, e.g. GTRKRecoTRK.*"}});
}

#include "Framework/runDataProcessing.h"

WorkflowSpec defineDataProcessing(const ConfigContext& cfgc)
{
  o2::conf::ConfigurableParam::updateFromString(cfgc.options().get<std::string>("configKeyValues"));
  return {o2::vdalign::getVDAlignmentSpec()};
}
