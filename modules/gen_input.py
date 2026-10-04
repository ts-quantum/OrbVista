
def gen_orca(mem, n_proc, charge, mult, job, method, basis, xyz_string):
    # 1. Translate job types for ORCA.
    job_kw = ""
    elprop_block = ""
    scf_block = ""
    irc_block = ""
    neb_block = ""
    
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
        job_kw = ""  # ORCA primarily controls NICS through %elprop.
        elprop_block = "%elprop\n  Shielding = True\nend\n"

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

{pal_block}{maxcore_block}{elprop_block}{scf_block}{irc_block}{neb_block}
* xyz {charge} {mult}
{xyz_string}*
"""
    return orca_input

def gen_nwchem(mem, n_proc, charge, mult, job, method, basis, xyz_string, bq_sym):
    name = "OrbVista_Job"
    
    # 1. Prepare the job task and additional blocks for NWChem.
    if method in {'HF', 'UHF', 'ROHF'}:
        theory = 'scf'
        theory_block = f"scf\n {method}\n mult {mult}\nend"
    else:
        theory = "dft" 
        theory_block = f"dft\n xc {method}\n mult {mult}\nend"
    basis_block = f"basis\n * library {basis} \nend"
    end_geom = ""
    neb_block = ""
    geom_name = '"startgeom"' if job == "neb" else ""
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
        end_geom = f"geometry endgeom units angstroms noautoz\n*copy geometry from fileview here*\nend "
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
    else:
        task_line = f"task {theory} energy"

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

{basis_block}

charge {charge}

{theory_block}
{property_block}
{dont_verify}
geometry {geom_name} units angstroms noautoz 
{xyz_string}end

{end_geom}

{neb_block}

{task_line}
"""
    return nwchem_input

def gen_psi4_file(mem, n_proc, charge, mult, job, method, basis, xyz_string):
    # 1. Translate the job command.
    if job == "opt":
        task_cmd = f"optimize('{method}')"
    elif job == "freq":
        task_cmd = f"frequency('{method}')"
    elif job == "ts":
        task_cmd = f"set opt_type ts\noptimize('{method}')"
    elif job == "opt/freq":
        task_cmd = f"optimize('{method}')\nfrequency('{method}')"
    elif job == "irc":
        task_cmd = f"set opt_type irc\noptimize('{method}')"
    elif job == "nics":
        task_cmd = f"properties('{method}', properties=['properties'])" # Psi4 notation for shieldings.
    else:
        task_cmd = f"energy('{method}')"

    # 2. Memory format (Psi4 accepts "10 Gb" or "10000 Mb").
    psi4_input = f"""# Created with OrbVista
memory {mem} mb
set_num_threads({n_proc})

molecule mol {{
{charge} {mult}
{xyz_string}}}

set basis {basis}

{task_cmd}
"""
    return psi4_input

def gen_psi4_api(mem, n_proc, charge, mult, job, method, basis, xyz_string):
    # The logic is similar to the file version but is wrapped in Python function calls.
    # Indent the XYZ string correctly for the Python multiline string.
    indented_xyz = "".join([f"    {line}" for line in xyz_string.splitlines(keepends=True)])

    if job == "opt":
        task_cmd = f"psi4.optimize('{method}')"
    elif job == "freq":
        task_cmd = f"psi4.frequency('{method}')"
    elif job == "ts":
        task_cmd = f"psi4.set_options({{'opt_type': 'ts'}})\npsi4.optimize('{method}')"
    elif job == "opt/freq":
        task_cmd = f"psi4.optimize('{method}')\npsi4.frequency('{method}')"
    elif job == "irc":
        task_cmd = f"psi4.set_options({{'opt_type': 'irc'}})\npsi4.optimize('{method}')"
    elif job == "nics":
        task_cmd = f"psi4.properties('{method}', properties=['properties'])"
    else:
        task_cmd = f"psi4.energy('{method}')"

    psi4_api_text = f"""import psi4

# Memory and Threads Setup
psi4.set_memory('{mem} MB')
psi4.set_num_threads({n_proc})

# Geometry Block
mol = psi4.geometry(\"\"\"
{charge} {mult}
{indented_xyz}\"\"\")

# Global Options
psi4.set_options({{'basis': '{basis}'}})

# Execution Task
{task_cmd}
"""
    return psi4_api_text

def gen_mopac(charge, mult, job, method, z_mat):
    spin_dict = {'1': 'singlet', '2': 'doublet', '3': 'triplet', '4':'quartet', 
                 '5': 'quintet', '6': 'sextet'}
    spin = spin_dict.get(str(mult).strip(), '*ENTER MULTIPLICITY*')
    z_mat_2 = ""
    if job == 'opt':
        header_1=f"{method} OPT CHARGE={charge} {spin}"
    elif job == 'freq':
        header_1=f"{method} FORCE CHARGE={charge} {spin}"
    elif job == 'ts':
        header_1=f"{method} TS CHARGE={charge} {spin}"
    elif job == 'opt/freq':
        return "not implemented"
    elif job == 'irc':
        header_1=f"{method} IRC=1* X-PRIO=0.06 CHARGE={charge} {spin}"
    elif job == 'neb':
        header_1=f"{method} SADDLE CHARGE={charge} {spin}"
        z_mat_2 = "*copy and paste Z-Matrix from file-view here*"
    elif job == 'nics':
        return "not implemented"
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
