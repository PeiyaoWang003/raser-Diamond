# Signal

Signal calculates the electrical response of a Device to a particle Source.
The application project binds one Device component, one Source component, and
the frontend electronics used to read the sensor.

## Setup

The Device component selects the sensor state and Field configuration. The
Source component supplies the particle definition and its incidence on the
Device Geant4 geometry. The frontend selection identifies the sensor
electrical model and the AFE, PCB, or ASIC circuit connected to its electrodes.

Run configuration supplies the event count, seed, execution mode, and any
values selected for that run. The resolved setup is recorded in `run.json`.

## Calculation

For each event, Signal performs the following calculation:

1. [Interaction](../core/interaction.md) places the Source in the Device
   Geant4 description and produces carrier populations from the deposited
   energy.
2. [Current](../core/current.md) transports the carriers through the selected
   Field data and produces an induced current source for each electrode.
3. [Frontend](../core/frontend.md) connects those sources to the sensor and
   selected electronics netlists and calculates the readout waveforms.

Signal stores interaction data, electrode currents, and frontend waveforms for
each event. Applications such as [Charge collection](cce.md) and
[Time resolution](timeres.md) may use this calculation with their own setup
and analysis definitions.

Add `par_num` to a Source to emit multiple primary particles in one Geant4
event; it defaults to 1 when omitted:

```json
"par_num": 3
```

The ROOT output contains a `particle_edep` tree with one row per Geant4
`track_id` and an `edep_steps` tree with the corresponding step positions and
deposited energies. The event total remains in `e_dep`. Export CSV statistics
and check the per-event closure with:

```bash
raser edep \
  --root work/MIM-Diamond/signal \
  --out work/MIM-Diamond/edep_analysis
```

`particle_summary.csv` contains per-track values and
`particle_event_summary.csv` compares their sum with `e_dep`; the
`closure_error_MeV` column should be close to zero.

For a direct single `signal` run, the same two tables are written to the run
directory as `particle_edep.csv` and `particle_event_edep.csv`.
