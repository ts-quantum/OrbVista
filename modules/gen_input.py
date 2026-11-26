
def gen_orca(mem, n_proc, charge, mult, job, method, basis, xyz_string, bq_sym):
    # 1. Translate job types for ORCA.
    job_kw = ""
    elprop_block = ""
    scf_block = ""
    irc_block = ""
    neb_block = ""

    if method == "GFN-xTB": basis = ""

    if job == "opt":
        job_kw = "Opt"
    elif job == "freq":
        job_kw = "Freq"
        scf_block = """%scf Guess MORead
  MOInp "...gbw" # enter filename
 end
 """ 
    elif job == "ts":
        job_kw = "OptTS"
    elif job == "opt/freq":
        job_kw = "Opt Freq"
    elif job == "irc":
        job_kw = "IRC"
        scf_block = """%scf Guess MORead
  MOInp "...gbw" # enter filename
 end
 """ 
        irc_block = """%irc
  InitHess read
  Hess_Filename "...hess" # enter filename
  MaxIter 100 # enter suitable value
  TolRMSG 5.e-5 # enter suitable value
  TolMaxG 2.e-4
end
"""
    elif job == "neb":
        job_kw = "NEB"  # Complex paths require an additional %neb block later.
        neb_block = """%neb
  neb_end_xyzfile "..xyz"  enter filename
  NImages 25 # enter suitable value
end
"""
    elif job == "nics":
        job_kw = ""  # ORCA primarily controls NICS through %eprnmr.
        elprop_block = f"%eprnmr\n  Nuclei = all {bq_sym.strip(':')} {{ shift }}\nend\n"

    # 2. Build the parallelization and memory blocks.
    # ORCA expects memory per core (MaxCore) in MB.
    try:
        mem_per_core = int(mem) // int(n_proc)
    except (ValueError, ZeroDivisionError):
        mem_per_core = 2000  # Safe fallback.

    pal_block = f"%pal nprocs {n_proc} end\n" if int(n_proc) > 1 else ""
    maxcore_block = f"%maxcore {mem_per_core}\n"


    # 3. Assemble the final input string.
    # ORCA requires an exclamation mark before the main keywords.
    orca_input = f"""! {method} {basis} {job_kw}

{pal_block}{maxcore_block}{scf_block}{irc_block}{neb_block}
* xyz {charge} {mult}
{xyz_string}*
{elprop_block}
"""
    return orca_input

def gen_nwchem(mem, n_proc, charge, mult, job, method, basis, xyz_string, bq_sym):
    name = "OrbVista_Job"
    
    # 1. Prepare the job task and additional blocks for NWChem.
    if method in {'HF', 'UHF', 'ROHF'}:
        theory = 'scf'
        if method == 'HF': m = 'RHF' 
        else: m = method
        if mult == "1": mult = "singlet"
        elif mult == "2": mult = "doublet"
        elif mult == "3": mult = "triplet" 
        elif mult == "4": mult = "quartet"
        elif mult == "5": mult = "quintet"
        elif mult == "6": mult = "sextet"
        else: mult = "#enter mulitplicity manually"
        theory_block = f"scf\n {m}\n {mult}\nend"
    else:
        theory = "dft" 
        theory_block = f"dft\n xc {method}\n mult {mult}\nend"
    basis_block = f"basis\n * library {basis} \nend"
    end_geom = ""
    neb_block = ""
    if job == "opt":
        task_line = f"task {theory} optimize"
    elif job == "freq":
        task_line = f"task {theory} frequencies"
    elif job == "ts":
        task_line = f"task {theory} saddle"
    elif job == "opt/freq":
        # NWChem allows tasks to be executed sequentially.
        task_line = f"task {theory} optimize\ntask {theory} frequencies"
    elif job == "irc":
        task_line = f"task {theory} irc" # The DFT block may require additional settings.
    elif job == "neb":
        end_geom = f"geometry endgeom units angstroms noautoz\n*paste geometry from fileview here*\nend "
        neb_block = f"neb\n nbeads 20\n kbeads 1.0\n stepsize 1.0\n maxiter 30\nend"
        task_line = f"task {theory} neb ignore"
    elif job == "nics":
        task_line = f"task {theory} property"
        
        # =====================================================================
        # DYNAMIC BASIS SCANNER FOR NWCHEM
        # =====================================================================
        # Split xyz_string into lines and extract the first word (the element symbol).
        # Store each symbol exactly once in a Python set.
        found_elements = set()
        for line in xyz_string.splitlines():
            tokens = line.strip().split()
            if tokens:
                sym = tokens[0]
                # Skip the ghost atom when scanning the actual elements.
                if sym != bq_sym:
                    found_elements.add(sym)
        
        # Build the library assignment line by line for each detected element.
        element_basis_lines = []
        for element in sorted(found_elements):
            element_basis_lines.append(f"  {element} library {basis}")
        full_element_basis_text = "\n".join(element_basis_lines)
        
        # Robust basis block: keep real atoms and BQs completely separate.
        basis_block = f"""basis 
{full_element_basis_text}
  {bq_sym} s
            100000.0   0.0000001
end"""
    elif "properties":
        task_line = f"""task {theory} energy

property 
  esp 
  grid pad 4.0 ngrid 20 output nw_esp.cube # modify padding and volume grid resolution
end

task {theory} property # execute esp cube calculation

property 
  moldenfile
  molden_norm none
  aimfile
end

task {theory} property # create molden file

dplot
 TITLE dens
  LimitXYZ
  -4.0 4.0 20   # modify volume grid grid parameters
  -4.0 4.0 20
  -4.0 4.0 20
  spin total
  gaussian
  output nw_dens.cube # file name
end

task dplot # create dens cube

dplot 
  LimitXYZ
  -4.0 4.0 20  # modify volume grid grid parameters
  -4.0 4.0 20
  -4.0 4.0 20
 vectors mo.movecs # specify 'mo.movecs' output in dft/scf section
 gaussian 
 orbitals view; 1; 9;  # enter orbital number
 output mo09.cube
end

task dplot
"""

    property_block = "\nproperty\n shielding\n print low\nend\n" if job == "nics" else ""
    dont_verify = "set geom:dont_verify .true.\n" if job == "nics" else ""

    # 2. Memory management (NWChem uses total memory in the input).
    # n_proc is usually controlled by the mpirun command when NWChem starts,
    # but it can remain in the file as a comment or documentation.

    nwchem_input = f"""Title "{name}"

start job
memory {mem} mb
permanent_dir ./
scratch_dir ./scr

charge {charge}

{theory_block}
{property_block}
{dont_verify}
geometry units angstroms noautoz noautosym 
{xyz_string}end

{end_geom}

{basis_block}

{neb_block}

{task_line}
"""
    return nwchem_input

def gen_psi4_file(mem, n_proc, charge, mult, job, method, basis, xyz_string):
    method_upper = method.upper().strip()
    method_txt = method  # Fallback for standard functionals (e.g., PBE, B3LYP)
    ref = ''
    
    mult_int = int(mult)
    
    if method_upper in {'HF', 'UHF', 'ROHF'}:
        # --- HARTREE-FOCK CASES ---
        method_txt = 'scf' # Psi4 internal keyword for HF
        if method_upper == 'UHF':
            ref = 'uhf'
        elif method_upper == 'ROHF':
            ref = 'rohf'
        else: # Standard HF
            ref = 'rhf' if mult_int == 1 else 'uhf'    
    else:
        # --- DFT FUNCTIONAL CASES (PBE, B3LYP, etc.) ---
        ref = 'rks' if mult_int == 1 else 'uks'
    
    # 1. Translate the job command strictly matching Psi4 Standalone Text Syntax.
    # NO quotes around the method names inside the brackets!
    if job == "opt":
        task_cmd = f"""set {{
    basis {basis}
    reference {ref}
    geom_maxiter 100
    maxiter 120
}}
nrg = optimize('{method_txt}')"""

    elif job == "freq":
        task_cmd = f"""set {{
    basis {basis}
    reference {ref}
    T           298.15
}}
nrg = frequencies('{method_txt}')"""

    elif job == "ts":
        task_cmd = f"""set {{
    basis {basis}
    reference {ref}   
    opt_type         ts
    geom_maxiter 100
    maxiter 120
}}
nrg = optimize('{method_txt}')"""

    elif job == "opt/freq":
        task_cmd = f"""set {{
    basis {basis}
    reference {ref}
    T           298.15
    geom_maxiter 100
    maxiter 120
}}
nrg = optimize('{method_txt}')
nrg = frequencies('{method_txt}')"""

    elif job == "irc":
        task_cmd = f"""set {{
    basis {basis}
    reference {ref}
    irc_direction forward      # Options: forward, backward
    irc_step_size 0.2          
}}

set hessian_write true
nrg = frequencies('{method_txt}')

optimize('{method_txt}', engine='optking', mode='irc')"""

    elif job == "properties":
        task_cmd = f"""set {{
            basis {basis}
            reference {ref}
            # define tasks
            cubeprop_tasks ['density', 'esp', 'orbitals']
            # select orbital numbers
            cubeprop_orbitals [10, 11]
            # define grid parameters
            cubic_grid_spacing [0.15, 0.15, 0.15]
            cubic_grid_overage [4.0, 4.0, 4.0]
        }}
        
nrg, wfn = energy('{method_txt}', return_wfn = True)
        
cubeprop(wfn)
molden(wfn, 'job.molden')
fchk(wfn, 'job.fchk')"""
        

    # 2. Memory format and template assembly
    if job in {'opt', 'freq', 'ts', 'opt/freq', 'irc', 'properties'}:
        psi4_input = f"""# Created with OrbVista
memory {mem} MB
set_num_threads({n_proc})

molecule {{
{charge} {mult}
{xyz_string}}}

{task_cmd}
"""
    else:
        psi4_input = "No valid option"
        
    return psi4_input

def gen_psi4_api(mem, n_proc, charge, mult, job, method, basis, xyz_string):
    """
    Generates a high-performance Python script utilizing the Psi4 API.
    Includes automated task scaling for OPT, FREQ, TS, NEB, IRC, and NICS Shielding maps.
    """
    # Indent the XYZ string correctly for the Python multiline string.
    indented_xyz = "".join([f"    {line}" for line in xyz_string.splitlines(keepends=True)])

    method_upper = method.upper().strip()
    method_txt = method  # Fallback for standard functionals (e.g., PBE, B3LYP)
    ref = ''
    
    if method_upper in {'HF', 'UHF', 'ROHF'}:
        # --- HARTREE-FOCK CASES ---
        method_txt = 'scf' # Psi4 internal keyword for HF
        if method_upper == 'UHF':
            ref = 'uhf'
        elif method_upper == 'ROHF':
            ref = 'rohf'
        else: # Standard HF
            ref = 'rhf' if mult == "1" else 'uhf'    
    else:
        # --- DFT FUNCTIONAL CASES (PBE, B3LYP, etc.) ---
        # If mult == 1, it must strictly be restricted kohn-sham (rks)
        # If mult != 1, it must strictly be unrestricted kohn-sham (uks)
        ref = 'rks' if mult == "1" else 'uks'
    
    ts_block = ''
    if job == "opt":
        task_cmd = f"""energy, wfn = psi4.optimize('{method_txt}', molecule=mol, return_wfn=True)
wfn.molecule().save_xyz_file(f'{{prefix}}_final.xyz', True)

# Generation of output files for OrbVista
psi4.fchk(wfn, f'{{prefix}}.fchk')
psi4.molden(wfn, f'{{prefix}}.molden')"""
   
    elif job == "freq":
        task_cmd = f"""energy, wfn = psi4.frequency('{method_txt}', molecule=mol, return_wfn=True)

# Generation of output files for OrbVista
energy, wfn_en = psi4.energy('{method_txt}', molecule=mol, return_wfn=True)
psi4.fchk(wfn_en, f'{{prefix}}.fchk')
psi4.molden(wfn_en, f'{{prefix}}.molden')"""
    
    elif job == "ts":
        ts_block = f"'opt_type': 'ts', # switch to TS mode\n'full_hess_every': 0 # calculate HESS at beginning"
        task_cmd = f"""energy, wfn = psi4.optimize('{method_txt}', molecule=mol, return_wfn=True)
wfn.molecule().save_xyz_file(f'{{prefix}}_final.xyz', True)

# Generation of output files for OrbVista
psi4.fchk(wfn, f'{{prefix}}.fchk')
psi4.molden(wfn, f'{{prefix}}.molden')"""
   
    elif job == "opt/freq":
        task_cmd = f"""# Geometry Optimization
energy, wfn = psi4.optimize('{method_txt}', molecule=mol, return_wfn=True)
wfn.molecule().save_xyz_file(f'{{prefix}}_final.xyz', True)

# Generation of output files for OrbVista
psi4.fchk(wfn, f'{{prefix}}.fchk')
psi4.molden(wfn, f'{{prefix}}.molden')

wfn.to_file('opt.npy') # temporarily save wfn to file

# FREQ Calculation
wfn_rel = psi4.core.Wavefunction.from_file('opt.npy')
psi4.set_options({{
    'normal_modes_write': True,
    'guess': 'read'
}})
energy, wfn = psi4.frequency('{method_txt}', molecule=mol, return_wfn=True)
"""

    elif job == 'properties':
        task_cmd = f"""# Single Point
energy, wfn = psi4.energy('{method_txt}', molecule=mol, return_wfn=True)
psi4.fchk(wfn, f'{{prefix}}.fchk')
psi4.molden(wfn, f'{{prefix}}.molden')

#CUBE JOB
psi4.set_options({{
     'g_convergence': 'gau_tight',
     'cubeprop_tasks': ['esp','density','orbitals'],
     'cubeprop_orbitals': [8, 9, 10],  # enter orbital numbers
     'cubic_grid_overage': [4.0, 4.0, 4.0 ], # buffer around molecule
     'cubic_grid_spacing': [0.2, 0.2, 0.2 ]
}})

psi4.cubeprop(wfn)

if os.path.exists('Dt.cube'): os.rename('Dt.cube', f'{{prefix}}_dens.cube')
if os.path.exists('ESP.cube'): os.rename('ESP.cube', f'{{prefix}}_esp.cube')
"""

    if job not in {'neb', 'irc'}:
        psi4_api_text = f"""import psi4, os

# Memory and Threads Setup
psi4.set_memory('{mem} MB')
psi4.set_num_threads({n_proc})

prefix = 'job' # enter custom name
# Geometry Block
mol = psi4.geometry(\"\"\"
{charge} {mult}
{indented_xyz}
units angstrom
no_reorient
no_com
\"\"\")

# Global Options
psi4.set_options({{
    'basis': '{basis}',
    'scf_type': 'df',
    'reference': '{ref}',
    'g_convergence': 'gau_tight',
    {ts_block}
}})

# Execution Task
{task_cmd}
"""
    elif job == 'neb':
        n_atms = len(indented_xyz.splitlines())
        psi4_api_text = f"""import psi4
from ase import io
import io as sys_io
from ase.io import read
from ase.mep import NEB
from ase.optimize import BFGS
from ase.calculators.psi4 import Psi4

# Initial Geometry
xyz_string_1 = (\"\"\" {n_atms}

{indented_xyz}
\"\"\")
mol_obj_1 = sys_io.StringIO(xyz_string_1.strip())
initial = read(mol_obj_1, format="xyz")
# Final Geometry
xyz_string_2 = (\"\"\" {n_atms}

# paste xyz Geometry here
# or use "final = io.read('your_final_geo.xyz')"
\"\"\")
mol_obj_2 = sys_io.StringIO(xyz_string_2.strip())
final = read(mol_obj_2, format="xyz")

# --- 2. Create the Band (Images) ---
n_images = 9  # or enter desired number of NEB images
images = [initial.copy() for _ in range(n_images)]
images[0] = initial
images[-1] = final

# --- 3. Initialize NEB with improved tangent method ---
neb = NEB(images, climb=True, method='improvedtangent')
neb.interpolate(method='idpp')

# --- 4. Setup Psi4 Calculator ---
calc_params = {{
    'method': '{method_txt}',
    'basis': '{basis}',
    'memory': '{mem} Mb',
    'num_threads': {n_proc},
    'reference': '{ref}',
    'charge': '{charge}',
    'multiplicity': '{mult}'
}}

for image in images:
    image.calc = Psi4(**calc_params)

# --- 5. Run the Optimization ---
optimizer = BFGS(neb, trajectory='neb_progress.traj')
optimizer.run(fmax=0.05)

# --- 6. Export Final Path ---
final_path = io.read('neb_progress.traj', index=f'-{{n_images}}:')
io.write('neb_final_path.xyz', final_path, columns=['symbols', 'positions'])"""

    elif job == 'irc':
        # FIX: Fixed typo inside ASE calculator block ('num_threds' -> 'num_threads')
        n_atms = len(indented_xyz.splitlines())
        psi4_api_text = f"""import psi4
from ase import io
import io as sys_io
from ase.io import read
from ase.calculators.psi4 import Psi4
from ase.optimize import FIRE
from ase.vibrations import Vibrations
import numpy as np

xyz_string = (\"\"\" {n_atms}
#### comment line ######
{indented_xyz}
\"\"\")

# Set up method and molecule 
mol_obj = sys_io.StringIO(xyz_string.strip())
atoms = read(mol_obj, format="xyz")
calc = Psi4(method='{method_txt}', basis='{basis}', num_threads={n_proc}, memory='{mem} Mb',
            reference='{ref}', charge='{charge}', multiplicity='{mult}'
)
atoms.calc = calc

# --- 2. Identify the Reaction Mode (Imaginary Frequency) ---
vib = Vibrations(atoms, name='ts_vib')
vib.run()
mode = vib.get_mode(0) 

# --- 3. Run "Manual" IRC Forward ---
atoms_fwd = atoms.copy()
atoms_fwd.set_positions(atoms.get_positions() + 0.1 * mode)
atoms_fwd.calc = calc
opt_fwd = FIRE(atoms_fwd, trajectory='irc_forward.traj')
opt_fwd.run(fmax=0.05, steps=50)

# --- 4. Run "Manual" IRC Backward ---
atoms_bwd = atoms.copy()
atoms_bwd.set_positions(atoms.get_positions() - 0.1 * mode)
atoms_bwd.calc = calc
opt_bwd = FIRE(atoms_bwd, trajectory='irc_backward.traj')
opt_bwd.run(fmax=0.05, steps=50)

# --- 5. Final Export  ---
fwd_path = io.read('irc_forward.traj', index=':')
bwd_path = io.read('irc_backward.traj', index=':')

io.write('ts.ircf.xyz', fwd_path)
io.write('ts.ircb.xyz', bwd_path)"""

    return psi4_api_text

def gen_pyscf_nics(mem, n_proc, charge, mult, job, method, basis, xyz_string, bq_sym='Ghost:He'):
    if job == 'nics':
        # === 1. LOCAL PRE-FILTER: SEPARATE REAL ATOMS FROM GHOST BQ POINTS ===
        real_atom_lines = []
        bq_points = []
        target_bq_sym = bq_sym
        
        for line in xyz_string.splitlines():
            line_strip = line.strip()
            if not line_strip:
                continue
            parts = line_strip.split()
            if len(parts) >= 4:
                if parts[0] == target_bq_sym:
                    try:
                        xyz = [float(parts[1]), float(parts[2]), float(parts[3])]
                        bq_points.append(xyz)
                    except ValueError:
                        pass
                else:
                    real_atom_lines.append(line)
                    
        indented_xyz = "".join([f"    {line}\n" for line in real_atom_lines])
        
        indented_bq = ""
        if bq_points:
            for bq in bq_points:
                indented_bq += f"    Ghost:He  {bq[0]:14.8f} {bq[1]:14.8f} {bq[2]:14.8f}\n"
                
        n_bq_len = len(bq_points)
        
        # === 2. GENERATOR-LEVEL METHOD & SPIN WEICHE ===
        # We enforce integer cast just to be absolutely safe with GUI strings
        mult_int = int(mult)
        method_upper = method.upper().strip()
        
        # Determine if we are running pure Hartree-Fock or a DFT functional
        is_hf = method_upper in {'HF', 'UHF', 'ROHF'}
        
        if is_hf:
            # Hartree-Fock mapping names in PySCF
            pyscf_module = "scf"
            if method_upper == 'UHF':
                pyscf_method = "UHF"
            elif method_upper == 'ROHF':
                pyscf_method = "ROHF"
            else:
                pyscf_method = "RHF" if mult_int == 1 else "UHF"
            xc_setting = "" # HF doesn't have an exchange-correlation functional
        else:
            # DFT mapping names in PySCF
            pyscf_module = "dft"
            pyscf_method = "RKS" if mult_int == 1 else "UKS"
            xc_setting = f'mf.xc = "{method_upper}"'

        # === 3. THE NATIVE PYSCF HYBRID SCRIPT TEMPLATE ===
        pyscf_text = f"""import numpy as np
import pyscf
from pyscf import gto, scf, dft, lib
import pyscf.prop.nmr as nmr
import time

start = time.time()
print("PySCF NICS Calculation")
print("Input created with OrbVista")
print(f"calculation started at: {{time.ctime()}}")

# 1. Activate Parallelization
lib.num_threads({n_proc})
print(f"PySCF Engine initialized with {{lib.num_threads()}} OpenMP threads.")

# 2. Molecular Geometry Block (Including synchronized Ghost:He centers)
pyridine_with_pyscf_ghosts = \"\"\"
{indented_xyz}{indented_bq}\"\"\"

mol = gto.Mole()
mol.atom = pyridine_with_pyscf_ghosts
mol.basis = '{basis}'  # PySCF automatically skips the 'Ghost' centers during setup!
mol.charge = {charge}
mol.spin = {mult_int - 1}  
mol.unit = "Angstrom"
mol.build()
print(f"Native PySCF Grid initialized. Total basis functions: {{mol.nao}}")

# 3. ELECTRONIC DENSITY CONVERGENCE LOOP
# Dynamically switches between scf.RHF/UHF and dft.RKS/UKS based on GUI selection
print("Launching native electronic structure calculation ({method_upper})...")
mf = {pyscf_module}.{pyscf_method}(mol)
{xc_setting}
mf.kernel()

# 4. INITIALIZE THE GIAO-NMR PROPERTIES EXTRACTOR
print("\\n--- Starting NICS Shielding Tensor Extraction ---")
nmr_obj = nmr.{pyscf_method}(mf)

# Compute the full set of shielding tensors
# cphf=False bypasses sensitive iterative steps, ensuring absolute stability
nmr_obj.cphf = False
all_shielding_tensors = nmr_obj.kernel()

# The ghost indices always occupy the exact last positions in the completed array block
total_atoms = len(mol._atom)
n_bq_points = {n_bq_len}
ghost_indices = list(range(total_atoms - n_bq_points, total_atoms))

# === COORDINATES BLOCK FOR THE ORBVISTA OUTPUT PARSER ===
print("\\n##################################################")
print("####   Molecule Geometry #########################")
print("##################################################")
points = mol.atom_coords() * 0.529177249
types = [mol.atom_symbol(i) for i in range(mol.natm)]

for i in range(len(points)):
    print(f"{{types[i]:8s}} {{points[i][0]:14.8f}} {{points[i][1]:14.8f}} {{points[i][2]:14.8f}}")
print("##################################################")

# === STANDARDIZED TEXT PRINT FOR ORBVISTA PARSING ===
print("\\n##################################################")
print("####   NICS Results ##############################")
print("##################################################")
for idx, atom_idx in enumerate(ghost_indices):
    tensor = all_shielding_tensors[atom_idx]
    isotropic_shielding = np.trace(tensor) / 3.0
    nics_value = -isotropic_shielding
    bq_pos = points[atom_idx]

    print(f"\\nBq Point {{idx}} (Ghost Atom at Index {{atom_idx}}) at Angstrom [{{bq_pos[0]:.4f}}, {{bq_pos[1]:.4f}}, {{bq_pos[2]:.4f}}]:")
    print(f"  --> Full 3x3 GIAO Tensor Matrix (ppm):\\n{{tensor}}")
    print(f"  --> Isotropic Shielding (sigma): {{isotropic_shielding:10.4f}} ppm")
    print(f"  --> NATIVE NICS VALUE:           {{nics_value:10.4f}} ppm")
print("\\n##################################################")

finish = time.time()
duration = finish - start

print(f"NICS Calculation completed, time elapsed: {{duration:.2f}} s")
"""
    else:
        pyscf_text = " NICS ONLY - optional post-processing for Psi4 calculations"
    return pyscf_text
    
def gen_mopac(charge, mult, job, method, z_mat):
    spin_dict = {'1': 'singlet', '2': 'doublet', '3': 'triplet', '4':'quartet', 
                 '5': 'quintet', '6': 'sextet'}
    spin = spin_dict.get(str(mult).strip(), '*ENTER MULTIPLICITY*')
    z_mat_2 = ""
    if job == 'opt':
        header_1=f"{method} OPT CHARGE={charge} {spin}"
    elif job == 'force':
        header_1=f"{method} FORCE CHARGE={charge} {spin}"
    elif job == 'ts':
        header_1=f"{method} TS CHARGE={charge} {spin}"
    elif job == 'irc':
        header_1=f"{method} IRC=1* X-PRIO=0.06 CHARGE={charge} {spin}"
    elif job == 'saddle':
        header_1=f"{method} SADDLE CHARGE={charge} {spin}"
        z_mat_2 = "*copy and paste Z-Matrix from file-view here*"
    header_2 = f"created with OrbVista"

    # 1. Ensure that z_mat is a clean string (if it is still a list).
    if isinstance(z_mat, list):
        z_mat_string = "\n".join(z_mat)
    else:
        z_mat_string = z_mat

    # 2. Combine the blocks with line breaks.
    # MOPAC requires a new line after the keywords and title.
    mopac_input = f"{header_1}\n{header_2}\n\n{z_mat_string}\n\n{z_mat_2}"

    return mopac_input
