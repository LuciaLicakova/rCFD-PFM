# Mould Flow Tutorial

## Contents

- Runs reference CFD simulation
- Generates rCFD database
- Runs rCFD considering copper-slag and copper-gas reactions

## Retrieve Ansys/Fluent cas and dat Files

- switch to folder ./ansys_fluent
- retrieve files by following the links given in the local README file
- switch back

## Reference CFD

- start Ansys/fluent by *fluent 3ddp -t32 &* from this folder
- from the file menu read the scheme tutorial_CFD.scm
- type into fluent console (cfd_run)

- close Ansys/fluent

## Prepare rCFD

- start Ansys/fluent by *fluent 3ddp -t32 &* from this folder
- from the file menu read the scheme tutorial_rCFD_prep.scm
- type into fluent console (rcfd_prep)

- c2c Files will be stored into ./data/c2c
- rec Files will be stored into ./rec

- close Ansys/fluent

## Run rCFD in GUI mode

- start Ansys/fluent by *fluent 3ddp -t32&* from this folder
- from the file menu read the scheme tutorial_rCFD_run.scm
- type into fluent console (rcfd_run) or (rcfd_run_post)

- balances will be stored into ./post
- monitors will be stored into ./post
- run transcript will be stored into ./post
- animation snap-shots will be stored into ./post

- close Ansys/fluent

## Run rCFD in batch mode

- tbd

## Known Limitations

- tbd

## License

[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.html)

- This software is distributed under the [GNU General Public License](https://www.gnu.org/licenses/gpl-3.0.html).
- Copyright © 2022 JKU Linz
