# Molecular Simulations: Poisson-Nernst-Planck (PNP) Solver

This project implements a numerical solution to the Poisson-Nernst-Planck equations for modeling ion transport in biological systems, specifically calcium ion transport through ion channels.

## Overview

The simulation consists of two main components:
1. **Charge density extraction** from molecular structure data
2. **PNP equation solving** using the finite element method

## Files Description

### `extract_charge_density.py`
Extracts charge density distribution from molecular structure data:
- **Input**: PDB structure file (`CAC.pdb`) and topology file (`NAR_GMX.top`)
- **Output**: Discretized charge density data (`patchclamp/charge_density.txt`)
- **Function**: Processes atomic coordinates and charges to create a spatial charge density distribution

**Key Features:**
- Reads atomic coordinates from PDB files
- Maps atomic charges from topology files
- Converts units from Angstroms to meters
- Bins charge data into spatial histogram
- Outputs charge density in C/m³

### `run_pnp.py`
Solves the coupled Poisson-Nernst-Planck equations:
- **Input**: Charge density data from `extract_charge_density.py`
- **Output**: Electrostatic potential and ion concentration profiles
- **Method**: Finite Element Method using FEniCS library

**Physics Solved:**
1. **Poisson Equation**: ∇·(ε∇φ) = -ρ
2. **Nernst-Planck Equation**: ∇·(D∇c + (zF/RT)c∇φ) = 0

## System Parameters

- **Domain Length**: 10 nm
- **Ion Species**: Calcium (Ca²⁺, z = +2)
- **Diffusion Coefficient**: 7.92×10⁻¹⁰ m²/s
- **Permittivity**: 80 × ε₀ (relative permittivity of water)
- **Thermal Voltage**: 25.7 mV (kT/q at room temperature)

## Boundary Conditions

- **Left Boundary (x=0)**: φ = 0 V, c = 1000 mol/m³
- **Right Boundary (x=L)**: φ = 0.1 V, c = 100 mol/m³

## Dependencies

```bash
# Required Python packages
pip install fenics
pip install numpy
pip install matplotlib
pip install biopython
```

## Usage

1. **Prepare input files:**
   - `CAC.pdb`: PDB structure file of the ion channel
   - `NAR_GMX.top`: GROMACS topology file with atomic charges

2. **Extract charge density:**
   ```bash
   python extract_charge_density.py
   ```
   This creates `patchclamp/charge_density.txt`

3. **Run PNP simulation:**
   ```bash
   python run_pnp.py
   ```

## Output Files

### Generated Data
- `patchclamp/charge_density.txt`: Spatial charge density distribution
- `puneetpnp/patchclamp/results.txt`: Combined results (position, potential, concentration)

### Visualization
- `puneetpnp/patchclamp/electrostatic_potential.jpeg`: Potential profile plot
- `puneetpnp/patchclamp/calcium_concentration.jpeg`: Concentration profile plot

## Directory Structure

```
molecular_sims/
├── extract_charge_density.py     # Charge density extraction
├── run_pnp.py                   # PNP solver
├── README.md                    # This file
├── CAC.pdb                      # Input: PDB structure
├── NAR_GMX.top                  # Input: Topology file
├── patchclamp/
│   └── charge_density.txt       # Output: Charge density data
└── puneetpnp/patchclamp/
    ├── results.txt              # Output: Combined results
    ├── electrostatic_potential.jpeg
    └── calcium_concentration.jpeg
```

## Physical Interpretation

The simulation models calcium ion transport through a voltage-gated calcium channel:
- **Charge density**: Represents the fixed charges of the protein channel
- **Electrostatic potential**: Shows how the protein structure creates electric fields
- **Ion concentration**: Predicts calcium distribution under applied voltage

## Applications

This simulation framework can be used for:
- Ion channel permeation studies
- Drug-channel interaction modeling
- Membrane protein electrostatics
- Bioelectronics device design

## Technical Notes

- Uses 1D finite element discretization for computational efficiency
- Assumes steady-state conditions (no time dependence)
- Linear approximation of the Nernst-Planck equation
- Cross-sectional area assumed to be 1 m² for simplicity

## References

- Poisson-Nernst-Planck theory for ion transport
- FEniCS finite element library documentation
- Biological ion channel literature

## Contact

For questions or contributions, please refer to the project documentation or contact the development team.


## run_pnp.py

The script solves the Poisson-Nernst-Planck (PNP) equations to model ion transport through biological membranes or ion channels. Specifically, it's simulating how calcium ions (Ca²⁺) move and distribute in response to electric fields.

What it's trying to produce:
1. Electrostatic Potential Distribution
Solves the Poisson equation: ∇·(ε∇φ) = -ρ
Shows how the electric potential varies across the 10 nm domain
Accounts for both applied voltage (0V to 0.1V boundary conditions) and the influence of fixed charges from the protein structure
2. Ion Concentration Profile
Solves the Nernst-Planck equation for calcium transport
Predicts how Ca²⁺ concentration changes from 1000 mol/m³ (left) to 100 mol/m³ (right)
Includes both:
Diffusion: Natural spreading of ions
Electromigration: Movement due to electric fields
3. Physical Outputs
The script generates:

Numerical data: Position vs. potential vs. concentration (results.txt)
Visualization: Two plots showing the spatial profiles
Quantitative predictions: How ions behave under specific voltage conditions
Real-world Application
This simulation models what happens in voltage-gated calcium channels in cell membranes:

When a voltage is applied across a membrane
How the protein's charge distribution affects ion flow
The resulting calcium concentration gradients
This is crucial for understanding nerve signal transmission, muscle contraction, and cellular signaling
The script essentially answers: "Given a specific protein structure and applied voltage, how will calcium ions distribute and move through the channel?"