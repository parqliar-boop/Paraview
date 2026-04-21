"""
Molecular Orbitals - Formaldehyde H2CO
Generates HOMO, LUMO, and key orbitals for ParaView visualization.
Author: Kayla Jewelle Middlebrooks
"""
import math

# Smaller grid for manageable file size
nx, ny, nz = 30, 30, 35
grid_min, grid_max = -5.0, 5.0

dx = (grid_max - grid_min) / (nx - 1)
dy = (grid_max - grid_min) / (ny - 1)
dz = (grid_max - grid_min) / (nz - 1)

# Formaldehyde atoms (Bohr)
atoms = [
    {"symbol": "C", "pos": (0.0, 0.0, 0.0), "zeta": 1.6},
    {"symbol": "O", "pos": (0.0, 0.0, 2.3), "zeta": 2.3},
    {"symbol": "H", "pos": (1.8, 0.0, -1.1), "zeta": 1.2},
    {"symbol": "H", "pos": (-1.8, 0.0, -1.1), "zeta": 1.2},
]

def slater(x, y, z, center, n, l, m, zeta):
    dx, dy, dz = x - center[0], y - center[1], z - center[2]
    r = math.sqrt(dx**2 + dy**2 + dz**2) + 1e-10
    radial = (r ** (n-1)) * math.exp(-zeta * r)
    
    if l == 0:
        return radial
    elif l == 1:
        if m == 0: return radial * dz / r
        elif m == 1: return radial * dx / r
        elif m == -1: return radial * dy / r
    return 0

def write_vtk(filename, values, title):
    with open(filename, "w") as f:
        f.write(f"# vtk DataFile Version 2.0\n{title}\nASCII\nDATASET STRUCTURED_POINTS\n")
        f.write(f"DIMENSIONS {nx} {ny} {nz}\nORIGIN {grid_min} {grid_min} {grid_min}\n")
        f.write(f"SPACING {dx:.4f} {dy:.4f} {dz:.4f}\nPOINT_DATA {nx*ny*nz}\n")
        f.write("SCALARS wavefunction float\nLOOKUP_TABLE default\n")
        for v in values:
            f.write(f"{v:.6f}\n")
        f.write("SCALARS probability float\nLOOKUP_TABLE default\n")
        for v in values:
            f.write(f"{v*v:.6f}\n")
    print(f"Generated: {filename}")

def compute_orbital(orbital_type):
    values = []
    for k in range(nz):
        z = grid_min + k * dz
        for j in range(ny):
            y = grid_min + j * dy
            for i in range(nx):
                x = grid_min + i * dx
                
                if orbital_type == "HOMO":
                    psi_C = slater(x, y, z, atoms[0]["pos"], 2, 1, 1, 1.6)
                    psi_O = slater(x, y, z, atoms[1]["pos"], 2, 1, 1, 2.3)
                    psi = 0.6 * psi_C + 0.8 * psi_O
                elif orbital_type == "LUMO":
                    psi_C = slater(x, y, z, atoms[0]["pos"], 2, 1, 1, 1.6)
                    psi_O = slater(x, y, z, atoms[1]["pos"], 2, 1, 1, 2.3)
                    psi = 0.8 * psi_C - 0.6 * psi_O
                elif orbital_type == "sigma":
                    psi_C = slater(x, y, z, atoms[0]["pos"], 2, 1, 0, 1.6)
                    psi_O = slater(x, y, z, atoms[1]["pos"], 2, 1, 0, 2.3)
                    psi = 0.5 * psi_C + 0.7 * psi_O
                elif orbital_type == "lone_pair":
                    psi = slater(x, y, z, atoms[1]["pos"], 2, 1, -1, 2.3)
                else:
                    psi = 0
                values.append(psi)
    return values

# Generate 4 key orbitals
for name in ["HOMO", "LUMO", "sigma", "lone_pair"]:
    write_vtk(f"{name}.vtk", compute_orbital(name), f"Formaldehyde {name}")

print("Done! Open in ParaView: Contour filter, isovalue ±0.02")
