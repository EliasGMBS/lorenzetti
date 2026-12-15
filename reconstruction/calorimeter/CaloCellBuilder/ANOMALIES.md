# Anomaly injection

The anomalies are applied in the digitization, after the pulse generation (signal + nominal
noise) and before the optimal filter. They are configured by a bad run list, a JSON file
with a list of `runs`. Each one has a type, a range of event numbers (both inclusive) and the
cells.

```json
{ "runs": [
  { "Name": "dead_feb", "Type": "dead",
    "StartEventNumber": 1000, "EndEventNumber": 1499,
    "Region": {"Group": "EMB2A_1_05"} },

  { "Name": "noisy_feb", "Type": "noise", "NoiseStdFactor": 5,
    "StartEventNumber": 2000, "EndEventNumber": 2499,
    "Region": {"Group": "EMB2A_1_05"} }
] }
```

## Types

`s[i]` are the samples of the cell and `sigma` its nominal noise.

| Type | Effect | Parameters (default) |
|---|---|---|
| `dead` | `s[i] = 0` | |
| `noise` | adds independent noise with std `NoiseStdFactor*sigma` | `NoiseStdFactor`, `Probability` (1): fraction of the (cell, event) pairs affected |
| `coherent_noise` | same, but a fraction `Correlation` of the variance is common to all cells of the run in the event | `NoiseStdFactor`, `Correlation` (1), `Probability` (1): fraction of the events with the burst |
| `distortion` | `s[i] = SampleGain[i]*s[i] + SampleOffset[i]` | `SampleGain` (1), `SampleOffset` (0, in MeV): a number or one value per sample |
| `hv_drop` | multiplies only the signal, not the noise, by a gain that goes linearly from `SignalGain` to `SignalGainEnd` in the event range | `SignalGain`, `SignalGainEnd` (same as `SignalGain`) |

- The noise is added to the nominal one: the total is `sigma*sqrt(1 + NoiseStdFactor^2)`.
- A pedestal shift is a `distortion` with a single `SampleOffset`. In the LAr samplings the
  optimal filter weights add up to 1.373, so the energy moves by 1.373*SampleOffset. In Tile
  they add up to zero and the energy does not change.
- LAr has 5 samples and Tile has 7. A `distortion` with one value per sample must have only
  cells with that number of samples.
- The affected cells have `anomalous = true`. `edep` and `sigma` are never changed.
- If a cell is in more than one active run, only the first one is applied (with a warning).

The old format (`DeadModules`, `NoiseStdFactor` and `Cells`, without `Type`) still works. There,
`DeadModules: true` kills full samplings: `Cells` has the module ids (sampling + 17*side).

## Cells

Use `Cells` (list of hashes) or `Region` (a selection or a list of them). All the cuts of a
selection must pass:

| Key | Example |
|---|---|
| `Group` | `"EMB2A_1_05"`: readout group with up to 128 channels, like a front-end board |
| `Sampling` | `"EMB2"` or `["PSB","EMB1","EMB2","EMB3"]` |
| `Side` | `"A"` (eta > 0) or `"C"` (eta < 0) |
| `Sector` | `5` or `[5,6]`: phi sector, from 0 to 31 |
| `Eta`, `Phi` | `[0.0, 0.8]`: range for the center of the cell |

For example, a front-end crate of the barrel is
`{"Sampling": ["PSB","EMB1","EMB2","EMB3"], "Side": "A", "Sector": 5}`. See `CellGroups.py`.

## Running

```bash
simu_trf.py -i jets.EVT.root -o jets.HIT.root --pre-exec "from CaloCellBuilder import get_cells_from_brl as reader; HIT.setProperty('KeepCells',reader('brl.json'))"
digit_trf.py -i jets.HIT.root -o jets.ESD.root --save-all-cells --pre-init "from CaloCellBuilder import CaloFlags, AnomalyFlags; CaloFlags.DoDefects=True; CaloFlags.Seed=1234; AnomalyFlags.BadRunListFile='brl.json'"
```

With `CaloFlags.Seed` different from zero, the noise depends only on the seed, run, event and
cell. So the same HIT file digitized with and without the anomalies, with the same seed, has
identical cells outside of the affected regions. With the default (zero) the noise is
different in each job. Events with the same run and event numbers get the same noise, so the
event numbers must be unique in a production.
