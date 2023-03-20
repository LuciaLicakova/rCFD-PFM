# Copper Converter Tutorial

## Contents

- Generated *.ip files for phase velocity fields
- Generates rCFD database
- Runs rCFD considering copper-slag and copper-gas reactions

## Retrieve Ansys/Fluent cas and dat Files

- switch to folder ./ansys_fluent
- retrieve files by following the links given in the local README file
- switch back

## Generate ip Files

- start Ansys/fluent by *fluent 3ddp -t24 &* from this folder
- from the file menu read the scheme tutorial_create_ip_files.scm
- type into fluent console (cfd_1), followed by (cfd_2), ..., (cfd_6); or simply (cfd_run)

- ip Files will be stored into ./data/ip

- close Ansys/fluent

## Prepare rCFD

- start Ansys/fluent by *fluent 3ddp -t24 &* from this folder
- from the file menu read the scheme tutorial_rCFD_prep.scm
- type into fluent console (cfd_p1), followed by (cfd_p2), ..., (cfd_p11); or simply (cfd_prep)

- c2c Files will be stored into ./data/c2c
- vof Files will be stored into ./data/vof
- rec Files will be stored into ./rec

- close Ansys/fluent

## Run rCFD in GUI mode

- start Ansys/fluent by *fluent 3ddp -t24 &* from this folder
- from the file menu read the scheme tutorial_rCFD_run.scm
- type into fluent console (rcfd_r1), followed by (rcfd_r2), ..., (rcfd_r7); 
  or simply (rcfd_run) or (rcfd_run_post)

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
