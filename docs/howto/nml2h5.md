---
title: "Reconstruct Namelist Input Parameter Changes"
nav_order: 6
parent: "Post-processing"
grand_parent: "Howto"
layout: default
render_with_liquid: false
---

# Reconstruct namelist input parameter changes

A long JOREK simulation is usually run in several segments: it is restarted from a restart file,
often with modified input parameters. To make it possible to find out later which parameters were
used in which part of the simulation, every HDF5 restart file (`jorekNNNNNN.h5`, `rst_hdf5=1`)
contains the namelist `&in1` of the run segment that wrote it **and of all earlier run segments**.

## What is stored

```
/namelist/000000/in1     namelist of the segment that started at time step 0 (new simulation)
/namelist/000000/date    date and time at which that segment was started
/namelist/000450/in1     namelist of the segment that was restarted at time step 450
/namelist/000450/date    ...
```

The group names have six digits like the restart file names. Groups with five-digit names
(written by earlier versions) are read as well and are rewritten with six digits.

- The text is the namelist as written by the Fortran compiler (`write(unit, nml=in1)`) directly
  after the input was read, before any model-specific adjustments (such as `freeboundary` being
  switched off for `n_tor=1`). It therefore contains **all** parameters: the values from the
  input file completed by the default values.
- Since it is genuine namelist output, it can be used directly as input file for a rerun.
- When the simulation is restarted, the history is taken over from `jorek_restart.h5`: segments
  that started before the restart index are kept, the new segment is added.
- Only the simulation itself records the history: `jorek2_main` and `kinetic_main` (the particle
  simulation, which always restarts from `jorek_restart.h5`). Diagnostics and other programs that
  read restart files or the namelist do not modify it.
- Binary restart files (`rst_hdf5=0`) contain no history.

## The file namelist.h5

In addition, the simulation keeps the file `namelist.h5` in the run directory, with the same
layout (`/namelist/<NNNNNN>/in1` and `date`). It is updated once at every start of the simulation:

- **New simulation:** `namelist.h5` is created anew and contains only the segment `000000`.
- **Restart at time step n:** entries of segments that started after n are removed, an entry
  starting at n is replaced by the new run, earlier entries are kept, and the new run is added as
  segment n. Earlier segments that are missing in `namelist.h5` (for example because the file was
  deleted) are taken from the history of `jorek_restart.h5`.

So after restarting from an earlier step, `namelist.h5` describes exactly the runs that led to
the current state of the simulation. It is written even for binary restart files, but then
cannot be completed from the restart file.

## Reading the history

`util/jorek_nml_history.py` (needs `h5py`) lists, prints and compares the stored namelists.
A run segment is selected as `FILE[:STEP]`, where `STEP` can be any time step index; the segment
that was active at that step is used. Without `STEP`, the last segment in the file is used.

```bash
# Which run segments does this file know about, and how many parameters changed each time?
util/jorek_nml_history.py list jorek001000.h5

# Print the namelist that was used at time step 700, or write it to a file for a rerun
util/jorek_nml_history.py show jorek001000.h5:700
util/jorek_nml_history.py show jorek001000.h5:700 -o input_700.nml

# Which parameters were changed at the last restart?
util/jorek_nml_history.py diff jorek001000.h5

# Compare two particular segments, or two different simulations
util/jorek_nml_history.py diff jorek001000.h5:0 jorek001000.h5:450
util/jorek_nml_history.py diff run1/jorek000500.h5 run2/jorek000500.h5

# Plain text diff instead of the per-parameter comparison
util/jorek_nml_history.py diff --text jorek001000.h5
```

To compare **all** run segments of a file at once, use `compare`. By default it lists, for every
restart, the parameters that changed compared with the previous run segment:

```bash
# What changed at each restart?
util/jorek_nml_history.py compare namelist.h5

# Table: parameters that change at least once (rows) x all run segments (columns)
util/jorek_nml_history.py compare namelist.h5 --table

# Follow particular parameters through all run segments (wildcards, case-insensitive)
util/jorek_nml_history.py compare namelist.h5 --table -p 'ETA*' -p TSTEP -p NSTEP

# All parameters of all run segments with full values, e.g. for a spreadsheet
util/jorek_nml_history.py compare namelist.h5 --all --csv all_params.csv
```

To check a run segment against a **namelist input file**, use `check`. Only the parameters set in
the `&in1` group of the input file are compared, and they are compared by value, so `1.d-6` equals
`1.0000000000000001E-006` and `.true.` equals `T`. Element assignments such as `tstep_n(2) = 0.5`
or `tstep_n(2:3) = ...` are compared with the corresponding array elements.

```bash
# Was the segment active at step 450 run with the values set in my_input?
util/jorek_nml_history.py check jorek001000.h5:450 my_input

# Also list the parameters that are the same
util/jorek_nml_history.py check namelist.h5 my_input --all
```

The exit code is 1 if a parameter differs or does not exist in the stored namelist (e.g. a typo
in the input file), so `check` can also be used in scripts.

In tables, long values (arrays) are cut to 24 characters; use `--width N` to change this
(`--width 0`: no limit) or `--csv` to get the full values.

All commands work on `namelist.h5` as well, e.g. `util/jorek_nml_history.py list namelist.h5`.
Without the script, the text can also be printed with `h5dump -d /namelist/000450/in1 jorek001000.h5`.

## Implementation

The history is handled by `communication/mod_nml_history.f90` on MPI rank 0:

- every model's `initialise_parameters` writes `&in1` to a scratch file directly after reading it
  and stores the text (`nml_history_open`, `nml_history_capture`); new models need these three
  lines as well,
- reading a restart file (`import_hdf5_restart`, or `import_restart` for binary files) takes
  over its history and start step (`nml_history_load`); files read after the simulation has
  started, e.g. the fields of particle simulations, do not change the history,
- `jorek2_main` and `kinetic_main` then update `namelist.h5` and start recording
  (`nml_history_update_file`),
- `export_hdf5_restart` writes the history into every restart file (`nml_history_write`).

Restart files only receive the history in the simulation itself (once `nml_history_update_file`
was called), not in diagnostics or converters that also read the namelist. Problems (for example a
restart file without history) only produce a message; they never stop the simulation.
