# Copyright 2019-2020 CERN and copyright holders of ALICE O2.
# See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
# All rights not expressly granted are reserved.
#
# This software is distributed under the terms of the GNU General Public
# License v3 (GPL Version 3), copied verbatim in the file "COPYING".
#
# In applying this license CERN does not waive the privileges and immunities
# granted to it by virtue of its status as an Intergovernmental Organization
# or submit itself to any jurisdiction.

# DPL device vd-alignment: glue between GTRK's messages/conditions and the reconstruction/ functions.
o2_add_library(ALICE3VDAlignmentWorkflow
               SOURCES src/VDTrackSources.cxx
                       src/VDAlignmentSpec.cxx
               PUBLIC_LINK_LIBRARIES O2::ALICE3VDAlignment
                                     O2::GTrkWorkflow
                                     O2::GTrkWorkflowTRK
                                     O2::Framework)

o2_add_executable(vd-alignment-workflow
                  SOURCES src/alice3-vd-alignment-workflow.cxx
                  COMPONENT_NAME alice3
                  PUBLIC_LINK_LIBRARIES O2::ALICE3VDAlignmentWorkflow)
