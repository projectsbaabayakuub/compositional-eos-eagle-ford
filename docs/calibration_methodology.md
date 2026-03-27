# EOS Calibration Methodology

This document details the calibration approach used to match the 14-component Peng-Robinson EOS model to NETL Eagle Ford benchmark targets.

## 1. Target Properties

From the NETL Eagle Ford Shale Reservoir Simulation study (2019), the following PVT targets were established for the Central Eagle Ford volatile oil window (McMullen County):

| Property | Symbol | Target Value | Units |
|----------|--------|--------------|-------|
| Bubble Point Pressure | Pb | 3,456 | psia |
| Gas-Oil Ratio | GOR | 1,200 | scf/STB |
| Formation Volume Factor | Bo | 1.64 | RB/STB |
| Stock-Tank Oil Gravity | API | 43 | °API |
| Reservoir Temperature | T | 260 | °F |
| Initial Reservoir Pressure | Pi | 6,425 | psia |

## 2. Fluid Composition

The 14-component composition at GOR = 1,200 scf/STB was interpolated from published data:

| Component | Mole % |
|-----------|--------|
| C1 (Methane) | 47.929 |
| N2 (Nitrogen) | 0.112 |
| C2 (Ethane) | 6.284 |
| C3 (Propane) | 4.598 |
| CO2 | 1.960 |
| iC4 | 1.285 |
| nC4 | 2.874 |
| iC5 | 1.431 |
| nC5 | 1.601 |
| nC6 | 2.936 |
| C7+ | 10.350 |
| C11+ | 8.078 |
| C15+ | 6.379 |
| C20+ | 4.186 |

## 3. Heavy Fraction Characterization

### 3.1 Critical Temperature Assignment

Heavy pseudo-component critical temperatures were assigned based on typical values for Eagle Ford volatile oil systems:

| Component | Tc (K) | Tc (°R) |
|-----------|--------|---------|
| C7+ | 580 | 1044 |
| C11+ | 650 | 1170 |
| C15+ | 720 | 1296 |
| C20+ | 800 | 1440 |

### 3.2 Critical Pressure (Sancet Correlation)

Critical pressure was calculated using the Sancet correlation:

```
Pc (psia) = 82.82 + 653 × exp(-0.007427 × MW)
```

Where MW is derived from the inverse Sancet Tc-MW relationship:
```
MW = 4.075 + exp((Tc[°R] + 778.5) / 383.5)
```

### 3.3 Boiling Point (Sancet Eq. 4)

Normal boiling point in °R:
```
Tb = 194 + 0.001241 × Tc^1.869
```

### 3.4 Acentric Factor (Lee-Kesler)

For reduced boiling temperature Tbr = Tb/Tc ≤ 0.8, use Lee-Kesler Eq. 5:

```
ω = [ln(Pbr) - 5.92714/Tbr + 1.28862×ln(Tbr) - 0.169347×Tbr^6] /
    [15.2518 - 15.6875/Tbr - 13.4721×ln(Tbr) + 0.43577×Tbr^6]
```

Where Pbr = 14.696/Pc (reduced pressure at normal boiling point).

## 4. Calibration Parameters

### 4.1 Methane Composition Scaling (α)

**Parameter**: α(C1) = 1.35

**Purpose**: Adjust effective methane content to match bubble point pressure.

**Implementation**:
```matlab
z(C1) = α × z0(C1)
z = z / sum(z)  % Renormalize
```

**Effect**: Increasing α increases dissolved gas content, raising Pb.

### 4.2 Binary Interaction Coefficient Adjustment (Δkij)

**Parameter**: Δkij(C1-heavy) = −0.12929687

**Purpose**: Fine-tune C1 interactions with heavy pseudocomponents to match Pb.

**Implementation**:
```matlab
for ih = [C11+, C15+, C20+]
    BIC(C1, ih) = BIC(C1, ih) + Δkij
end
```

**Effect**: Negative Δkij increases mutual solubility, adjusting phase behavior.

### 4.3 Heavy Fraction Molecular Weight Scaling (mMW)

**Parameter**: mMW(C11+:C20+) = 1.169

**Purpose**: Adjust heavy fraction properties to match stock-tank oil density (API gravity).

**Implementation**:
```matlab
MW(12:14) = MW_base(12:14) × mMW
```

**Effect**: Higher MW increases oil density, lowering API gravity.

### 4.4 Volume Shift Correction (Peneloux)

**Parameter**: s = −0.4625 m³/mol (applied to C11+, C15+, C20+)

**Purpose**: Correct liquid molar volume predictions without affecting phase equilibrium.

**Implementation**:
```matlab
volumeShift([C11+, C15+, C20+]) = s
V_corrected = V_EOS + Σ(xi × ci)
```

**Effect**: Adjusts Bo by correcting reservoir liquid density while preserving Pb, GOR, and API.

## 5. Dual-EOS Workflow

A key insight in this calibration is the separation of phase equilibrium calculations from density corrections:

### 5.1 Unshifted EOS (Phase Equilibrium)

Used for:
- Bubble point pressure determination (Pb)
- Stock-tank flash calculations (GOR, API)
- Phase compositions (x, y)

The unshifted EOS ensures that fugacity-based equilibrium calculations remain thermodynamically consistent.

### 5.2 Shifted EOS (Liquid Density)

Used for:
- Reservoir liquid density at saturation (ρL,sat)
- Formation volume factor (Bo)

The Peneloux volume shift corrects EOS-predicted molar volumes without modifying fugacity coefficients.

### 5.3 Bo Calculation

```
Bo = V_reservoir / V_stock_tank
   = (m_oil / ρL,sat_shifted) / (m_oil / ρL,ST_unshifted)
   = ρL,ST / ρL,sat_shifted
```

## 6. Flash Calculation Strategy

### 6.1 Stability and Convergence

The `robustFlash2P_chooseMaxL` function implements a multi-seed convergence strategy:

1. **K-factor initialization**: Wilson correlation with scaling factors [1, 0.5, 2, 0.2, 5]
2. **L-fraction seeding**: Initial guesses [0.5, 0.05, 0.95, 0.2, 0.8]
3. **Solution selection**: Choose result with maximum liquid fraction (most physically reasonable for near-bubble-point conditions)

### 6.2 Bubble Point Search

Binary search algorithm with:
- Initial pressure range: 20,000 psia down to 5 psia
- Logarithmic pressure scan (80 points)
- Convergence tolerance: 2 psia
- Maximum iterations: 80

## 7. Validation Results

Final calibrated EOS output:

```
=== FINAL EOS RESULTS ===
Pb    = 3456.xx psia    (Target: 3456)
GOR   = 1200.xx scf/STB (Target: 1200)
Bo    = 1.64xx RB/STB   (Target: 1.64)
API   = 43.xxx          (Target: 43)
```

## 8. References

1. Peng, D.Y. and Robinson, D.B. (1976). "A New Two-Constant Equation of State." *Ind. Eng. Chem. Fundam.*, 15(1), 59-64.

2. Peneloux, A., Rauzy, E., and Freze, R. (1982). "A Consistent Correction for Redlich-Kwong-Soave Volumes." *Fluid Phase Equilibria*, 8(1), 7-23.

3. Lee, B.I. and Kesler, M.G. (1975). "A Generalized Thermodynamic Correlation Based on Three-Parameter Corresponding States." *AIChE Journal*, 21(3), 510-527.

4. NETL (2019). *Reservoir Simulation of Enhanced Tight Oil Recovery: Eagle Ford Shale.* DOE/NETL-2019.

5. Gala, D. and Sharma, M. (2018). "Compositional and Geomechanical Effects in Huff-n-Puff Gas Injection IOR in Tight Oil Reservoirs." SPE-191488-MS.
