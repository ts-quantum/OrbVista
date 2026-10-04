import math

def berechne_abstand(p1, p2):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(p1, p2)))

def berechne_winkel(p1, p2, p3):
    # Angle p1-p2-p3 with vertex at p2
    v1 = [a - b for a, b in zip(p1, p2)]
    v2 = [a - b for a, b in zip(p3, p2)]
    dot = sum(a * b for a, b in zip(v1, v2))
    mag1 = math.sqrt(sum(a**2 for a in v1))
    mag2 = math.sqrt(sum(a**2 for a in v2))
    if mag1 * mag2 == 0: return 0.0
    cos_theta = max(-1.0, min(1.0, dot / (mag1 * mag2)))
    return math.degrees(math.acos(cos_theta))

def berechne_dieder(p1, p2, p3, p4):
    # Dihedral angle between the planes p1-p2-p3 and p2-p3-p4
    b1 = [b - a for a, b in zip(p1, p2)]
    b2 = [b - a for a, b in zip(p2, p3)]
    b3 = [b - a for a, b in zip(p3, p4)]
    
    mag_b2 = math.sqrt(sum(x**2 for x in b2))
    if mag_b2 == 0: return 0.0
    
    # Cross products for the normal vectors
    n1 = [b1[1]*b2[2] - b1[2]*b2[1], b1[2]*b2[0] - b1[0]*b2[2], b1[0]*b2[1] - b1[1]*b2[0]]
    n2 = [b2[1]*b3[2] - b2[2]*b3[1], b2[2]*b3[0] - b2[0]*b3[2], b2[0]*b3[1] - b2[1]*b3[0]]
    
    m1 = math.sqrt(sum(x**2 for x in n1))
    m2 = math.sqrt(sum(x**2 for x in n2))
    if m1 == 0 or m2 == 0: return 0.0
    
    n1 = [x/m1 for x in n1]
    n2 = [x/m2 for x in n2]
    
    dot = sum(a * b for a, b in zip(n1, n2))
    cos_phi = max(-1.0, min(1.0, dot))
    phi = math.degrees(math.acos(cos_phi))
    
    # Determine the sign
    b2_n = [x/mag_b2 for x in b2]
    cx = n1[1]*b2_n[2] - n1[2]*b2_n[1]
    cy = n1[2]*b2_n[0] - n1[0]*b2_n[2]
    cz = n1[0]*b2_n[1] - n1[1]*b2_n[0]
    
    if sum(a*b for a, b in zip([cx, cy, cz], n2)) < 0:
        phi = -phi
    return phi

def xyz_to_mopac_zmat(xyz_text, header=True):
    lines = [line.strip().split() for line in xyz_text.strip().split('\n') if line.strip()]
    
    # Skip the first two standard XYZ lines (atom count and comment)
    if header: atom_lines = lines[2:]
    else: atom_lines = lines
    
    atoms = []
    for tokens in atom_lines:
        if len(tokens) >= 4:
            atoms.append({
                'symbol': tokens[0],
                'pos': [float(tokens[1]), float(tokens[2]), float(tokens[3])]
            })
            
    # MOPAC header lines
    if header: zmat = [f"{len(atom_lines)}", "created with OrbVista", ""]
    else: zmat = []
    
    for i in range(len(atoms)):
        sym = atoms[i]['symbol']
        p = atoms[i]['pos']
        
        if i == 0:
            # First atom: element symbol only
            zmat.append(f"{sym:<2} {0:10.5f} {0:1d} {0:10.5f} {0:1d} {0:10.5f} {0:1d}  {0:4d} {0:4d} {0:4d}")
        elif i == 1:
            # Second atom: bond to atom 1 (index 1 in MOPAC)
            d = berechne_abstand(p, atoms[0]['pos'])
            zmat.append(f"{sym:<2} {d:10.5f} {1:1d} {0:10.5f} {0:1d} {0:10.5f} {0:1d}  {1:4d} {0:4d} {0:4d}")
        elif i == 2:
            # Third atom: bond to atom 2, angle to atom 1
            d = berechne_abstand(p, atoms[1]['pos'])
            a = berechne_winkel(p, atoms[1]['pos'], atoms[0]['pos'])
            zmat.append(f"{sym:<2} {d:10.5f} {1:1d} {a:10.5f} {1:1d} {0:10.5f} {0:1d}  {2:4d} {1:4d} {0:4d}")
        else:
            # From the fourth atom onward: bond to i, angle to i-1, dihedral to i-2
            d = berechne_abstand(p, atoms[i-1]['pos'])
            a = berechne_winkel(p, atoms[i-1]['pos'], atoms[i-2]['pos'])
            di = berechne_dieder(p, atoms[i-1]['pos'], atoms[i-2]['pos'], atoms[i-3]['pos'])
            zmat.append(f"{sym:<2} {d:10.5f} {1:1d} {a:10.5f} {1:1d} {di:10.5f} {1:1d}  {i:4d} {i-1:4d} {i-2:4d}")

    return "\n".join(zmat)

