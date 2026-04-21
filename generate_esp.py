"""
Electrostatic Potential - Organic Molecules
ESP mapping for reactivity prediction.
Author: Kayla Jewelle Middlebrooks
"""
import math

nx, ny, nz = 30, 30, 30

def compute_esp(atoms, filename, title, grid_range=6.0):
    dx = 2*grid_range/(nx-1)
    
    data = {"density": [], "esp": []}
    
    for k in range(nz):
        z = -grid_range + k*dx
        for j in range(ny):
            y = -grid_range + j*dx
            for i in range(nx):
                x = -grid_range + i*dx
                
                rho, esp = 0, 0
                for a in atoms:
                    r = math.sqrt((x-a["pos"][0])**2 + (y-a["pos"][1])**2 + (z-a["pos"][2])**2) + 0.1
                    zeta = {1: 1.2, 6: 1.6, 7: 1.9, 8: 2.2, 17: 2.0}.get(a["Z"], 1.5)
                    rho += a["Z"] * (zeta**3/math.pi) * math.exp(-2*zeta*r)
                    esp += a.get("q", 0) / r
                
                data["density"].append(rho)
                data["esp"].append(esp)
    
    with open(filename, "w") as f:
        f.write(f"# vtk DataFile Version 2.0\n{title}\nASCII\nDATASET STRUCTURED_POINTS\n")
        f.write(f"DIMENSIONS {nx} {ny} {nz}\nORIGIN {-grid_range} {-grid_range} {-grid_range}\n")
        f.write(f"SPACING {dx:.4f} {dx:.4f} {dx:.4f}\nPOINT_DATA {nx*ny*nz}\n")
        for name, vals in data.items():
            f.write(f"SCALARS {name} float\nLOOKUP_TABLE default\n")
            for v in vals:
                f.write(f"{v:.6f}\n")
    print(f"Generated: {filename}")

# Acetone - carbonyl reactivity
acetone = [
    {"pos": (0, 0, 0), "Z": 6, "q": 0.5},
    {"pos": (0, 0, 2.3), "Z": 8, "q": -0.5},
    {"pos": (2.5, 0, -0.8), "Z": 6, "q": -0.2},
    {"pos": (-2.5, 0, -0.8), "Z": 6, "q": -0.2},
    {"pos": (2.5, 1.7, -1.7), "Z": 1, "q": 0.1},
    {"pos": (2.5, -1.7, -1.7), "Z": 1, "q": 0.1},
    {"pos": (-2.5, 1.7, -1.7), "Z": 1, "q": 0.1},
    {"pos": (-2.5, -1.7, -1.7), "Z": 1, "q": 0.1},
]
compute_esp(acetone, "acetone_esp.vtk", "Acetone ESP - Carbonyl")

# Aniline - EDG aromatic
C_C = 2.64
aniline = []
for i in range(6):
    angle = i * math.pi / 3
    cx, cy = C_C * math.cos(angle), C_C * math.sin(angle)
    q = -0.15 if i in [2, 4] else 0.0
    aniline.append({"pos": (cx, cy, 0), "Z": 6, "q": q})
    if i != 0:
        aniline.append({"pos": ((C_C+2)*math.cos(angle), (C_C+2)*math.sin(angle), 0), "Z": 1, "q": 0.1})
aniline.append({"pos": (C_C+2.5, 0, 0), "Z": 7, "q": -0.8})
aniline.append({"pos": (C_C+3.5, 1.5, 0), "Z": 1, "q": 0.35})
aniline.append({"pos": (C_C+3.5, -1.5, 0), "Z": 1, "q": 0.35})
compute_esp(aniline, "aniline_esp.vtk", "Aniline ESP - EDG", 8.0)

# Nitrobenzene - EWG aromatic
nitro = []
for i in range(6):
    angle = i * math.pi / 3
    cx, cy = C_C * math.cos(angle), C_C * math.sin(angle)
    q = 0.15 if i in [2, 4] else 0.05
    nitro.append({"pos": (cx, cy, 0), "Z": 6, "q": q})
    if i != 0:
        nitro.append({"pos": ((C_C+2)*math.cos(angle), (C_C+2)*math.sin(angle), 0), "Z": 1, "q": 0.1})
nitro.append({"pos": (C_C+2.7, 0, 0), "Z": 7, "q": 0.7})
nitro.append({"pos": (C_C+3.5, 1.5, 0), "Z": 8, "q": -0.35})
nitro.append({"pos": (C_C+3.5, -1.5, 0), "Z": 8, "q": -0.35})
compute_esp(nitro, "nitrobenzene_esp.vtk", "Nitrobenzene ESP - EWG", 8.0)

print("\nDone! Contour on density=0.01, color by esp")
print("Blue = electrophilic (δ+), Red = nucleophilic (δ-)")
