"""
Electron Density - Benzene C6H6
Generates density and Laplacian for bonding analysis.
Author: Kayla Jewelle Middlebrooks
"""
import math

nx, ny, nz = 35, 35, 20
grid_min, grid_max, z_min, z_max = -6.0, 6.0, -3.0, 3.0

C_C = 2.64
atoms = []
for i in range(6):
    angle = i * math.pi / 3
    atoms.append({"pos": (C_C * math.cos(angle), C_C * math.sin(angle), 0), "Z": 6, "zeta": 1.6})
    atoms.append({"pos": ((C_C+2.06) * math.cos(angle), (C_C+2.06) * math.sin(angle), 0), "Z": 1, "zeta": 1.2})

def density_at(x, y, z):
    rho = 0
    for a in atoms:
        r = math.sqrt((x-a["pos"][0])**2 + (y-a["pos"][1])**2 + (z-a["pos"][2])**2) + 0.1
        rho += a["Z"] * (a["zeta"]**3/math.pi) * math.exp(-2*a["zeta"]*r)
    # Add pi density
    r_ring = math.sqrt(x**2 + y**2)
    if abs(r_ring - C_C) < 1.5:
        rho += 0.03 * math.exp(-2*(r_ring-C_C)**2) * math.exp(-z**2/0.8)
    return rho

dx = (grid_max-grid_min)/(nx-1)
dy = (grid_max-grid_min)/(ny-1)
dz = (z_max-z_min)/(nz-1)
h = 0.2

data = {"rho": [], "laplacian": [], "elf": []}

for k in range(nz):
    z = z_min + k*dz
    for j in range(ny):
        y = grid_min + j*dy
        for i in range(nx):
            x = grid_min + i*dx
            rho = density_at(x, y, z)
            
            # Laplacian
            lap = (density_at(x+h,y,z) + density_at(x-h,y,z) + 
                   density_at(x,y+h,z) + density_at(x,y-h,z) +
                   density_at(x,y,z+h) + density_at(x,y,z-h) - 6*rho) / h**2
            
            # Simplified ELF
            elf = 0.8 * math.exp(-abs(lap)/10) if rho > 0.01 else 0.3
            
            data["rho"].append(rho)
            data["laplacian"].append(lap)
            data["elf"].append(elf)

with open("benzene_density.vtk", "w") as f:
    f.write(f"# vtk DataFile Version 2.0\nBenzene Electron Density\nASCII\nDATASET STRUCTURED_POINTS\n")
    f.write(f"DIMENSIONS {nx} {ny} {nz}\nORIGIN {grid_min} {grid_min} {z_min}\n")
    f.write(f"SPACING {dx:.4f} {dy:.4f} {dz:.4f}\nPOINT_DATA {nx*ny*nz}\n")
    for name, vals in data.items():
        f.write(f"SCALARS {name} float\nLOOKUP_TABLE default\n")
        for v in vals:
            f.write(f"{v:.6f}\n")

print("Generated: benzene_density.vtk")
print("Open in ParaView: Contour on rho=0.05, color by laplacian")
