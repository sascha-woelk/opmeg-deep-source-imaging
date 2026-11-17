# Assessing deep source imaging with OP-MEG by leveraging flexible sensor placement and advanced forward model

This repository contains the MATLAB code supporting the research manuscript *“Assessing deep source imaging with OP-MEG by leveraging flexible sensor placement and advanced forward model”*, submitted to *Imaging Neuroscience*.

The study investigates the potential of optically pumped magnetoencephalography (OP-MEG) for imaging deep neural sources by exploiting flexible sensor placement and advanced electromagnetic forward modelling.

The analyses examine:

- **Sensor coverage:** Whole-head arrays incorporating face and neck sensors compared with conventional scalp-only arrangements.
- **Sensor orientation:** Triaxial versus radial-only magnetic field measurements.
- **Forward modelling:** Comparisons between finite element (FEM), boundary element (BEM), and analytical approximations.
- **Source sensitivity:** Regional signal-to-noise ratio (SNR) and information capacity across cortical and subcortical regions.
- **Conductivity sensitivity:** Effects of tissue conductivity assumptions on forward-model accuracy.

## Code availability

The repository contains MATLAB analysis scripts and supporting functions. Large head-model datasets and third-party atlas resources are excluded and will be documented separately.

## External MATLAB dependency: `point2trimesh`

`Analysis_scripts/S1_Main_analysis_script.m` uses `point2trimesh`, a third-party MATLAB function by **Daniel Frisch** (*Distance Between Point and Triangulated Surface*, version 1.0.0). It is **not included** in this repository or covered by this repository's GPL-3.0 licence.

Obtain the function directly from [MATLAB File Exchange, submission 52882](https://www.mathworks.com/matlabcentral/fileexchange/52882-point2trimesh-distance-between-point-and-triangulated-surface) and place `point2trimesh.m` in the local `Functions/` folder before running the main analysis. That path is excluded by `.gitignore`. Users should review the original author's licence terms before reuse or redistribution.
