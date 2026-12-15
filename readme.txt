## OrbVista ##

OrbVista is an advanced cross-platform desktop suite for the interactive 3D 
visualization, analysis, and rendering of quantum chemical data. It bridges 
the gap between raw quantum chemical calculations and publication-grade 3D 
graphics or animations.

## Key Capabilities

• Comprehensive Electronic & Magnetic Visualization: Inspect Molecular Orbitals 
(MOs), Electrostatic Potentials (ESP), Electron & Spin Densities, and 3D Nucleus-Independent 
Chemical Shift (NICS) fields and shielding tensors (ellipsoid, dumbbell, iso, zz).
• Broad File & Software Compatibility:
	• Natively reads .xyz, Z-matrix, .molden, .fchk, .cube (including GPAW / ASE 
  grids), and pre-compiled BatchMol Data Files (.bdf).
	• Parses log files and generates ready-to-run inputs for ORCA, NWChem, Psi4, PySCF, and MOPAC.
• Built-in Molecule & Template Editor: Draw and modify organic and organometallic structures 
from scratch, supported by an extensible molecular template database (*.obd).

• Specialized Analysis & Trajectory Tools:
	• 2D Plane Slicing: Interactive cross-section inspection inside 3D scalar fields with synchronized 
  3D and 2D viewports.
	• NEB Helper Tool: Prepare Nudged Elastic Band inputs, synchronize atom ordering 
  automatically, and generate linear TS guesses.
	• BDF Player: Interactive physically-based rendering (PBR) trajectory player for .bdf files 
  with direct export to MP4 video, Blender (.glb), and POV-Ray (.inc).
• Persistent Workspaces (*.obv): Save, restore, and append complete sessions—including 
camera settings, active meshes, and colormaps—in a compact binary format.

## Documentation & User Manual

For detailed installation instructions, step-by-step workflows, and full tool documentation, 
please refer to the OrbVista User Manual:
• Inside OrbVista: Open Help → 📖 Manual from the top menu bar.
• Offline / Repository: See the bundled manual.pdf (or the manual/ directory) in this repository.

## Project Structure

```text
.
├── main.py               # Main application entry point
├── requirements.txt      # Project dependencies
├── README.md             # Documentation
├── /examples             # examples
    ├── ex1               # orca example
    ├── ex2               # NWChem example
    ├── ex3               # Psi-4 example
    ├── ex4               # GPAW example
    ├── ex5               # NICS example
├── /modules              # Core logic and UI components
│   ├── ...               # 


## Examples & Tutorials

Ex1: Benzoic acid (B3LYP/6-31G)
ORCA:
F. Neese, "Software update: the ORCA program system — Version 6.0", Wiley Interdiscip. Rev.: Comput. Mol. Sci., 
15, e70019 (2025). doi: 10.1002/wcms.70019.

Ex2: Methylamine (B3LYP/6-31G)
NWChem:
E. Aprà, D. Mejía-Rodríguez, et al., "NWChem: Recent and Ongoing Developments", J. Chem. Theory Comput., 
19, 7077–7096 (2023). doi: 10.1021/acs.jctc.3c00421. 

Ex3: Allyl radical (UHF/cc-pVDZ)
PSI-4:
D. G. A. Smith, L. A. Burns, et al., "Psi4 1.4: Open-source software for high-throughput quantum chemistry", 
J. Chem. Phys., 152, 184108 (2020). doi: 10.1063/5.0006002.

Ex4: Sodium-Tungsten-Bronze (PBE, E_cutoff 550 eV, Grid: 2x2x2 Monkhorst-Pack k-points)
GPAW:
J. J. Mortensen et al., GPAW: An open Python package for electronic structure calculations, J. Chem. Phys. 160, 092503 (2024).

Ex5: 1,5-Hydrogen Shift in (Z)-1,3-Pentadiene — PBE0/def2-SVP
      Transistion State Structure with Rectangular, Radial, Ellipsoid, Iso-Surfcace and 3D Vol. Grid
      nics_input.obv - input grids
      nics_output.pbv - bundled LOG files
NWChem:
E. Aprà, D. Mejía-Rodríguez, et al., "NWChem: Recent and Ongoing Developments", J. Chem. Theory Comput., 
19, 7077–7096 (2023). doi: 10.1021/acs.jctc.3c00421.

# Rendering Software:
Blender Foundation (2026). Blender (Version 5.1): Cycles Rendering Engine [Computer software]. Retrieved from blender.org
POV-Ray Team (2013). Persistence of Vision Raytracer (Version 3.7) [Computer software]. GNU Affero General Public License. Retrieved from povray.org

## Installation

1. Clone the repository
    git clone https://github.com/ts-quantum/OrbVista
    cd OrbVista

2. Install dependencies (using a VENV is recommended)
    pip install -r requirements.txt

3. Requirements
    - Python 3.x
    - PySide6, or compatible Qt wrapper
    - Matplotlib, NumPy, SciPy
    - PySCF (for on-the-fly grid generation from Molden/FCHK)
    - Scikit-Image (Marching Cubes algorithm)
    - ...

## Usage

    python3 main.py

Note: Precompiled executable is available for macOS, for Windows x64, Linux arm64, and Linux x64 see 'MolSuite'

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file 
for details.

