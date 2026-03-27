# Compositional EOS Modeling for Eagle Ford Shale

A 14-component Peng-Robinson equation of state (EOS) model calibrated to NETL Eagle Ford benchmark targets, implemented in MATLAB using the MRST (MATLAB Reservoir Simulation Toolbox) framework.

## Overview

This repository contains a compositional EOS calibration and validation pipeline developed for CO₂-EOR and sequestration research in unconventional shale reservoirs. The model reproduces key PVT properties of volatile oil from the Central Eagle Ford Shale (McMullen County, Texas) at reservoir conditions.

### Validated PVT Targets (NETL Benchmark)

| Property | Target | Model Output |
|----------|--------|--------------|
| Bubble Point Pressure (Pb) | 3,456 psia | ~3,456 psia |
| Gas-Oil Ratio (GOR) | 1,200 scf/STB | ~1,200 scf/STB |
| Formation Volume Factor (Bo) | 1.64 RB/STB | ~1.64 RB/STB |
| Oil Gravity | 43° API | ~43° API |

## Technical Approach

### Compositional Framework
- **14-component system**: C1, N2, C2, C3, CO2, iC4, nC4, iC5, nC5, nC6, C7+, C11+, C15+, C20+
- **Equation of State**: Peng-Robinson (1976)
- **Heavy fraction characterization**: Sancet and Lee-Kesler correlations for Tc, Pc, and acentric factors

### Calibration Parameters (Locked)

| Parameter | Value | Description |
|-----------|-------|-------------|
| α(C1) | 1.35 | Methane composition scaling factor |
| Δkij(C1-heavy) | −0.12929687 | Binary interaction coefficient adjustment for C1 with C11+/C15+/C20+ |
| mMW(C11+:C20+) | 1.169 | Heavy fraction molecular weight multiplier |
| Volume Shift | −0.4625 m³/mol | Peneloux volume translation for heavy pseudocomponents |

### Key Features
- **Robust flash calculations**: Multi-seed convergence strategy with Wilson K-factor initialization and variable liquid fraction seeding
- **Dual-EOS workflow**: Unshifted EOS for phase equilibrium (Pb, GOR, API); shifted EOS for liquid density (Bo)
- **Reproducible pipeline**: Single-script execution with locked calibration parameters

## Repository Structure

```
compositional-eos-eagle-ford/
├── README.md                    # This file
├── LICENSE                      # MIT License
├── CITATION.cff                 # Citation metadata for academic use
├── src/
│   ├── eos_building.m          # Main EOS construction and validation script
│   └── standaloneFlash.m       # Flash calculation helper (required dependency)
├── docs/
│   └── calibration_methodology.md  # Detailed calibration documentation
└── examples/
    └── run_validation.m        # Example validation script
```

## Requirements

### Software Dependencies
- **MATLAB** R2020a or later
- **MRST** (MATLAB Reservoir Simulation Toolbox) — [Download from SINTEF](https://www.sintef.no/projectweb/mrst/)
  - Required modules: `ad-core`, `ad-props`, `compositional`

### MRST Setup
```matlab
% Add MRST to MATLAB path
addpath('path/to/mrst-20xx.x/');
startup;

% Load required modules
mrstModule add ad-core ad-props compositional
```

## Quick Start

```matlab
% 1. Ensure MRST is on your path and modules are loaded
mrstModule add ad-core ad-props compositional

% 2. Run the main EOS building script
run('src/eos_building.m')

% Expected output:
% LOCKED KNOBS:
%   alpha(C1)  = 1.35000000
%   Dc1h       = -0.12929687
%   mMW(12:14) = 1.169000
%   volShift   = opt=2, s=-0.462500
%
% === FINAL EOS (NO TUNING) RESULTS ===
% Pb    = 3456.xx psia
% GOR   = 1200.xx scf/STB
% Bo    = 1.64xx RB/STB
% API   = 43.xxx
```

## Methodology

### Heavy Fraction Characterization
The four pseudo-components (C7+, C11+, C15+, C20+) were characterized using:

1. **Critical temperature (Tc)**: Assigned based on typical Eagle Ford fluid behavior
2. **Critical pressure (Pc)**: Calculated via Sancet correlation
3. **Acentric factor (ω)**: Derived using Lee-Kesler correlation with Sancet boiling point estimates
4. **Molecular weight (MW)**: Initial estimates scaled by factor 1.169 to match observed phase behavior

### Binary Interaction Coefficients (BICs)
- Literature values for light-light and light-intermediate pairs
- CO2-hydrocarbon interactions tuned for miscibility prediction
- C1-heavy fraction BICs adjusted by Δkij = −0.129 to match bubble point pressure

### Volume Shift Correction
Peneloux volume translation applied to heavy pseudocomponents (C11+, C15+, C20+) to correct liquid density predictions without affecting phase equilibrium.

## Benchmark Reference

This EOS was calibrated against reservoir data from:

> **NETL (2019).** *Reservoir Simulation of Enhanced Tight Oil Recovery: Eagle Ford Shale.* National Energy Technology Laboratory, U.S. Department of Energy. DOE/NETL-2019.

Key reservoir parameters from the benchmark:
- **Location**: Central Eagle Ford, McMullen County, Texas
- **Depth**: ~10,000 ft
- **Temperature**: 260°F
- **Initial Pressure**: 6,425 psia
- **Net Pay**: 120 ft (Lower Eagle Ford)
- **Matrix Porosity**: 9%

## Integration with Reservoir Simulation

This EOS has been integrated into unconventional shale simulation workflows using:
- **pEDFM** (projection-based Embedded Discrete Fracture Model)
- **Hydraulic and natural fracture networks**
- **Shale-specific mechanisms**: molecular diffusion, Gangi stress-dependent permeability

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

**Note**: MRST has its own license (GPLv3 for academic use). Users must comply with MRST licensing requirements.

## Citation

If you use this code in your research, please cite:

```bibtex
@software{abdulmuumin2026eos,
  author = {Abdul-Muumin, Baaba-Ya'kuub},
  title = {Compositional EOS Modeling for Eagle Ford Shale},
  year = {2026},
  url = {https://github.com/projectsbaabayakuub/compositional-eos-eagle-ford}
}
```

See [CITATION.cff](CITATION.cff) for machine-readable citation metadata.

## Author

**Baaba-Ya'kuub Abdul-Muumin**  
Petroleum Engineering  
Kwame Nkrumah University of Science and Technology (KNUST)  
[GitHub](https://github.com/projectsbaabayakuub) • [LinkedIn](https://www.linkedin.com/in/baaba-yakuub-abdul-muumin-4b181729a/)

## Acknowledgments

- SINTEF Digital for the MRST framework
- NETL for the Eagle Ford benchmark study and reservoir characterization data
