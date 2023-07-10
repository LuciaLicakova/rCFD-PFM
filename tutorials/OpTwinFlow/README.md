# RH Plant Simulation (Ti Homogenization)

## Contents

- Runs CFD on a 2.5M grid
- Prepares rCFD database
- Runs rCFD of Ti Homogenization


## Retrieve Ansys/Fluent cas and dat Files

- switch to folder ./ansys_fluent
- retriever files by following the links given in the local README file
- switch back

## Run CFD

- start Ansys/fluent by *fluent 3ddp -t32 &* from this folder
- from the file menu read the scheme CFD_run.scm
- type into fluent console (cfd_run)

- case-specific udf's will be compiled into /libudf_rh
- pure CFD simulation is run

- close Ansys/fluent

## Prepare rCFD

- start Ansys/fluent by *fluent 3ddp -t32 &* from this folder
- from the file menu read the scheme rCFD_prep.scm
- type into fluent console (rcfd_prep_2.5M_50f)

- c2c patterns will be stored into ./data/c2c
- jump vector will be stored into ./rec

- close Ansys/fluent

## Run rCFD in GUI mode

- start Ansys/fluent by *fluent 3ddp -t32 &* from this folder
- from the file menu read the scheme rCFD_run.scm
- type into fluent console (rcfd_run_2.5M_50f)

- balances will be stored into ./post/rCFD_2.5M_50f
- run transcript will be stored into ./post/rCFD_2.5M_50f
- animation snap-shots will be stored into ./post/rCFD_2.5M_50f

- close Ansys/fluent

## Run rCFD in batch mode

- not implemented for this case ...

## Known Limitations

- (rcfd_run) works only after (rcfd_prep)
- Ansys/fluent has to be closed between *prepare rCFD* and *run rCFD*

## License

[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.html)

- This software is distributed under the [GNU General Public License](https://www.gnu.org/licenses/gpl-3.0.html).
- Copyright © 2021 JKU Linz
