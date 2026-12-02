<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="static/img/prelym-logo-dark.png">
    <img src="static/img/prelym-logo.png" alt="PRELYM: automated prediction of lysine modifications on proteins" width="560">
  </picture>
</p>

# PRELYM Web Application

A user-friendly web interface for predicting lysine reactivity patterns in protein structures using computational analysis.

## Features

- **Web-based Interface**: Easy-to-use drag-and-drop file upload
- **Automated File Preparation**: Enter a protein name or PDB ID and PRELYM builds all three input files with PDB2PQR at your chosen pH and force field
- **Example Files**: Ready-to-run chymotrypsin (PDB 4CHA) inputs on the Getting Started page
- **Real-time Progress Tracking**: Monitor analysis progress with detailed status updates
- **Comprehensive Analysis**:
  - Exposed Surface Area (ESA) calculation using FreeSASA
  - pKa prediction using PROPKA 3
  - Hydrogen bond analysis using MDTraj
  - Secondary structure determination using DSSP
  - Surface charge calculations
  - Decision tree-based reactivity prediction
- **Results Visualization**: Interactive table preview and Excel download
- **Robust Error Handling**: File validation and detailed error messages

## Installation

### Option 1: Using Conda (Recommended)

1. Clone or download this repository
2. Navigate to the directory:
   ```bash
   cd prelym-webapp
   ```
3. Run the setup script:
   ```bash
   python setup.py
   ```
4. Activate the environment:
   ```bash
   conda activate ATRP
   ```

### Option 2: Using pip

1. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```
2. Install DSSP separately (required for secondary structure analysis):
   ```bash
   # On Ubuntu/Debian:
   sudo apt-get install dssp

   # On macOS with Homebrew:
   brew install dssp

   # Using conda:
   conda install -c speleo3 dssp
   ```

## Usage

1. Start the web application:
   ```bash
   python app.py
   ```

2. Open your web browser and navigate to:
   ```
   http://localhost:5002
   ```
   (set the `PORT` environment variable to use a different port)

3. Don't have input files yet? Open **Getting Started** and either enter a protein name or PDB ID for automated preparation, or download the chymotrypsin example files.

4. Upload your files:
   - **PDB Structure File**: Main protein structure (.pdb)
   - **H-Bond Analysis File**: PDB file for hydrogen bond analysis (.pdb)
   - **Charge File**: File containing charge information (.pqr, .txt)

5. Set the probe radius (default: 1.4 Å)

6. Click "Start Analysis" and monitor progress

7. Download results as Excel file when complete

## File Requirements

### PDB Structure File
- Standard PDB format
- Contains ATOM or HETATM records
- Should include lysine residues for analysis

### H-Bond Analysis File
- PDB format file **with hydrogen atoms**, used for hydrogen bond calculations
- Typically the clean structure after hydrogen addition (MolProbity/`reduce`, or PDB2PQR's `--pdb-output`)
- Without hydrogens every residue is reported as `H-Donor: No`

### Charge File
- PQR file with partial charges and radii (e.g. from PDB2PQR or the APBS server), generated at your experimental pH (8.0 by default)
- Files with or without chain IDs are both accepted
- Formats supported: PQR, TXT

### Example Files
The `chmyotrypsin/` folder holds α-chymotrypsin inputs built from PDB 4CHA (waters removed; hydrogens and AMBER charges from PDB2PQR with PROPKA protonation at pH 8.0):
- `4CHA.pdb` - clean structure
- `4CHAFH.pdb` - structure with hydrogens
- `4CHA.pqr` - charges and radii

These are also downloadable from the Getting Started page. Note that `*.pdb` and `*.pqr` are gitignored, so new example files must be added with `git add -f`.

## Automated File Preparation

The Getting Started page (and `prelym_prep_agent.py` on the command line) prepares all three files from a protein name or PDB ID:

1. **Download**: fetches the structure from RCSB (protein names are searched and the best X-ray structure is chosen)
2. **Clean** (`*_clean.pdb`): removes water molecules with BioPython
3. **Hydrogens** (`*FH.pdb`): uses `reduce` (MolProbity) if installed, otherwise PDB2PQR, which protonates titratable groups with PROPKA at the chosen pH
4. **Charges** (`*.pqr`): PDB2PQR with the chosen force field (AMBER, CHARMM or PARSE) and PROPKA protonation at the chosen pH

```bash
python prelym_prep_agent.py --pdb-id 4CHA --ph 8.0 --forcefield AMBER --output-dir prepared/
```

PDB2PQR is installed from `requirements.txt` and is called through the current Python environment, so it does not need to be on your `PATH`. If it cannot be found, the app falls back to a basic agent whose output is **not suitable for analysis** (no hydrogens, placeholder charges); those files are marked with `REMARK   WARNING` lines at the top.

## Output

The analysis generates an Excel file (`Results.xlsx`) containing:

- **Chain**: Protein chain identifier
- **Residue**: Residue number
- **Amino Group**: Residue type (LYS for lysine, N for N-terminus)
- **ESA**: Exposed Surface Area (Ų)
- **pKa**: Predicted pKa value
- **Secondary Structure**: Helix, Strand, or Coil
- **H-Donor**: Whether residue acts as hydrogen donor (Yes/No)
- **Area Of Lower Charge**: Whether in low charge density area (Yes/No)
- **Interaction**: Final prediction (fast-reacting, slow-reacting, non-reacting)

## Technical Details

The web application preserves the exact functionality of the original PRELYM script:

1. **ESA Calculation**: Uses FreeSASA with configurable probe radius
2. **pKa Prediction**: PROPKA 3 on the protein atoms. PropkaTraj is used if installed; otherwise PROPKA is run directly in the same way (PropkaTraj pins `propka==3.1`, which conflicts with PDB2PQR's `propka>=3.5`). On 4CHA both routes give identical residues and pKa values.
3. **Hydrogen Bonding**: Baker-Hubbard algorithm implementation
4. **Secondary Structure**: DSSP analysis for structure classification
5. **Surface Charges**: Electrostatic calculations from the PQR charges around each lysine NZ
6. **Decision Tree**: Rule-based classification of lysine reactivity. pKa and local charge both feed into it (strand and steric-hindrance branches), so they must be populated for reliable predictions.

### Pipeline Fixes (December 2026)

Several problems meant the hosted app returned incomplete or unreliable inputs and predictions. They are now fixed:

- **Automated preparation produced placeholder files.** The app always fell back to the basic agent, so the "hydrogen" file had no hydrogens and the PQR had made-up charges. The full agent now runs, using PDB2PQR for hydrogens and charges.
- **The chosen pH was ignored during preparation.** PDB2PQR was called with `--pH`, which PDB2PQR 3 doesn't accept, and silently retried without a pH. It now uses `--titration-state-method propka --with-ph`.
- **The pKa column was blank.** propkatraj wasn't installed, so placeholder values were used that never matched any residue. pKa now comes from PROPKA (see above).
- **"Area Of Lower Charge" was blank for PQR files with chain IDs.** The chain column shifted every field; it is now detected and skipped.
- **Preparation errors stopped the server.** The agent called `sys.exit`; it now raises an error that is shown to the user.
- **A crafted PDB ID could write a file outside the job folder.** PDB IDs are now validated (4 characters, starting with a digit) before download.

**Results from before these fixes will differ from current results.** For chymotrypsin (4CHA, probe radius 4.2 Å) the summary changed from 3 fast / 23 slow / 8 non-reacting to 13 / 9 / 12, and the predictions for K202 (fast) and K203 (non-reacting) now agree with the experimental data in the original paper. Re-run any earlier analyses.

## Dependencies

Core scientific libraries (see `requirements.txt` for versions):
- BioPython, biopandas
- MDAnalysis, MDTraj
- FreeSASA
- PDB2PQR (3.6.2 or later), which also installs PROPKA 3
- pandas, numpy
- propkatraj (optional; not installed by default because of the PROPKA version conflict)

Web framework:
- Flask (2.3.3)
- Werkzeug (2.3.7)

External tools:
- DSSP (for secondary structure)
- reduce (optional; preferred for hydrogen placement during automated preparation)

## Troubleshooting

### Common Issues

1. **DSSP not found**: Install DSSP using conda or system package manager
2. **File upload errors**: Check file formats and sizes (max 50MB per file)
3. **Analysis fails**: Ensure PDB files contain valid ATOM records
4. **Dependencies missing**: Run setup.py or install from requirements.txt
5. **pKa or Area Of Lower Charge columns empty**: Check that PROPKA imports (`python -c "import propka"`) and that the charge file is a PQR with charges
6. **H-Donor is "No" for every residue**: The H-bond file has no hydrogens; prepare it with `reduce` or PDB2PQR

### Error Messages

- **"File doesn't appear to be a valid PDB file"**: Check PDB format
- **"Charge file appears to be empty"**: Verify charge file contains data
- **"Probe radius must be between 0.1 and 10.0 Å"**: Adjust probe radius value

## Development

To modify or extend the application:

1. Original analysis functions are in `atrp_predictor.py`
2. Web interface logic is in `app.py`
3. Frontend templates are in `templates/`
4. Styles, logo and favicon are in `static/` (`prelym-theme.css`, `img/`)
5. Automated preparation is in `prelym_prep_agent.py` (fallback: `simple_prep_agent.py`)

## License

See LICENSE.txt for details.

## Citation

If you use PRELYM in your research, please cite the original work.
