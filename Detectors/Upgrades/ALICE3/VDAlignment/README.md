<!-- doxy
\page refDetectorsUpgradesALICE3VDAlignment VD alignment
/doxy -->

# ALICE 3 VD alignment

A first, very simple and naive start of the alignment of the ALICE 3 vertex detector (VD, IRIS) petals.

The idea: tracks are reconstructed with GenericTracking (GTRK) in the ML, OT and FT3 discs only, with the VD switched off.
These *reference tracks* are then extended inward onto the VD layers (VD2 → VD1 → VD0), and the VD clusters they meet
can later be used to measure where the petals are.

For now the workflow only does the extension. **It produces no output yet**: no file, no messages.

## What it does

The device `vd-alignment` runs piped after `o2-gtrk-trk-reco-workflow` and receives:

- GTRK's reference tracks (messages `TRKTRACKS`, track offsets and track references: rows of the measurement table);
- GTRK's measurement table (every cluster, VD included), its beam line and grid;
- the conditions (field, geometry, material LUT, cluster dictionaries, AlmiraParam), as GTRK takes them.

For every selected track (see `--vd-min-pt`, `--vd-max-eta`) it starts from the track's inner state and:

1. lets GTRK's own track follower walk inward onto the VD layers only, which picks the VD clusters (search window, χ² gate, lookahead);
2. steps onto each picked cluster as GTRK's Kalman filter does: helix propagation with material, covariance transport, update.

The follower uses GTRK's iteration-0 settings (`GTRKRecoTRK`, as given to this process), with the follow switched on and
restricted to the VD layers.

## Code

- `reconstruction/` (library `ALICE3VDAlignment`): `VDTrackExtender` (the extension), `ReferenceTrack.h` (our track format),
  `SensorLayer.h` (sensor ID → GTRK layer), `TrackKinematics.h` (pT, η, φ, charge from GTRK parameters).
- `workflow/` (library `ALICE3VDAlignmentWorkflow` and executable `o2-alice3-vd-alignment-workflow`):
  `VDTrackSources` (tracks from GTRK's messages), `VDAlignmentSpec` (the DPL device).

## Options

Device options (`vd-alignment`):

| option | default | meaning |
|---|---|---|
| `--vd-min-pt <GeV/c>` | `0` | only tracks with pT above this value are extended |
| `--vd-max-eta <value>` | `-1` | only tracks with \|η\| below this value are extended; `<= 0`: no \|η\| cut |
| `--vd-material <link\|none>` | `link` | material of the inward steps: `link` = GTRK's link material (material LUT), `none` = no scattering, no energy loss |
| `--vd-max-chi2 <value>` | `-1` | a VD cluster above this χ² (2 dof) is not taken and the extension stops; `<= 0`: GTRK's gate (`clusterChi2Max`) |

pT and η are taken from the reference track's inner state. Tracks that fail the cut are skipped.

Workflow option:

| option | meaning |
|---|---|
| `--configKeyValues "<key=value;...>"` | ConfigurableParam settings, e.g. `GTRKRecoTRK.*`. Give the same `GTRKRecoTRK` keys as to the GTRK workflow, since the follower is set up from them. |

## How to run

GTRK has to run with the VD switched off (layer mask bits 3–22 = 8388600, one entry per iteration), and the alignment
workflow is piped after it. Example on a simulated TRK + FT3 sample with a local CCDB in `./ccdb`:

```bash
export ALICE3_MAGFIELD_MACRO=<O2 source>/Detectors/Upgrades/ALICE3/macros/ALICE3Field.C   # must end in .C
REMAP="file://./ccdb=FT3/Calib/ClusterDictionary,TRK/Calib/ClusterDictionary,TRK/Config/AlmiraParam,TRK/Param/MatLUT,GLO/Config/GeometryAligned"
KEYS='GTRKRecoTRK.iterationLayerMask=[8388600,8388600,8388600];GTRKRecoTRK.iterationFollow=[0,0,0];GTRKRecoTRK.vertexer=false'

o2-gtrk-trk-reco-workflow -b \
    --hbfutils-config o2simdigitizerworkflow_configuration.ini \
    --condition-timestamp <timestamp> \
    --condition-remap "$REMAP" \
    --configKeyValues "$KEYS" \
  | o2-alice3-vd-alignment-workflow -b --run \
    --configKeyValues "$KEYS" \
    --vd-min-pt 0.5 --vd-max-eta 1.0
```

Here only reference tracks with pT > 0.5 GeV/c and |η| < 1.0 are extended.

GTRK's compiled TRKFT3 tables (`GenericTracking/Detectors/TRKFT3.h`: VD petals, chip counts, layer links) must match the
geometry of the sample.


