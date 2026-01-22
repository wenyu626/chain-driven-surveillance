# chain-driven-surveillance

This repository provides R code to generate synthetic transmission chain data and simulation outputs for the study "A Chain Driven Epidemic Surveillance Strategy on Contact Networks".

## Contents
- `simulation.R`  
  Main script for simulation data generation.

## Requirements
- R (recommended 4.0 or later)
- Required R packages are installed by the user as needed.

## Data
This project uses simulation generated data. No human subject data are included.

Some simulations require a public external file named `wifi.db` for the Urban network. The file is not included in this repository because it exceeds GitHub's per file size limit.

Download `wifi.db` from the following public source and place it in the same folder as `simulation.R`.
- [https://ieee-dataport.org/open-access/crawdad-ilesansfilwifidog?check_logged_in=1]

## How to run
1. Download `wifi.db` if you plan to run the Urban network setting.
2. Place `wifi.db` next to `simulation.R`.
3. Run the script in the repository folder.

```bash
Rscript simulation.R
