import json

import numpy as np

#The expected energies and forces do not use the expressions of the kernel: the distance to the
#tip, and its direction, come from the closest point of a finely sampled profile of the tip.

tol = 2e-3 #Relative

with open("parameters.json", "r") as f:
    param = json.load(f)

with open("results/simulation.json", "r") as f:
    state = json.load(f)["state"]
positions = {row[0]:np.asarray(row[state["labels"].index("position")]) for row in state["data"]}

#Only the first measure, at step 0
measure = {}
with open("results/forces.dat") as f:
    for line in f:
        if line.strip().startswith("#"):
            if line.split()[1].isdigit() and measure:
                break
            continue
        fields = [float(v) for v in line.split()]
        measure[int(fields[0])] = np.asarray(fields[1:5]) #Energy, force

R = param["radiusTip"]

def closest(rho, z, angle):
    polar = np.linspace(0.0, np.pi/2.0-angle, 100001)
    along = np.linspace(0.0, 2.0*param["coneHeight"], 200001)
    profile = np.concatenate([np.column_stack([R*np.sin(polar), -R*np.cos(polar)]),
                              np.column_stack([R*np.cos(angle)+along*np.sin(angle),
                                               -R*np.sin(angle)+along*np.cos(angle)])])
    i = np.argmin((profile[:,0]-rho)**2 + (profile[:,1]-z)**2)
    return profile[i]

allOk = True
offset = 0
for i,N in enumerate(param["N"]):
    eps, sigma = param["epsilon"][i], param["sigma"][i]
    A, B = (1.0,-2.0) if eps < 0.0 else (0.0,1.0)
    eps = abs(eps)

    tip  = positions[offset]
    energyError, forceError = 0.0, 0.0
    energyScale, scale = 0.0, 0.0 #Largest expected energy and force
    total = np.zeros(3)
    for j in range(1,N+1):
        d = positions[offset+j]-tip
        rho = np.hypot(d[0],d[1])
        n = np.array([rho,d[2]]) - closest(rho,d[2],param["tipAngle"][i])
        dst = np.linalg.norm(n)
        n /= dst
        s6 = (sigma/dst)**6
        energy = eps*(A*s6*s6+B*s6)
        force  = eps*6.0*(2.0*A*s6*s6+B*s6)/dst*np.array([n[0]*d[0]/rho, n[0]*d[1]/rho, n[1]])
        total += force
        energyError = max(energyError, abs(measure[offset+j][0]-energy))
        forceError  = max(forceError, np.abs(measure[offset+j][1:]-force).max())
        energyScale = max(energyScale, abs(energy))
        scale       = max(scale, np.abs(force).max())

    K = np.array([param["Kxy"][i],param["Kxy"][i],param["K"][i]])
    tipForce = K*(np.asarray(param["chipPos"][i])-tip) - total
    tipError = np.abs(measure[offset][1:]-tipForce).max()

    ok = energyError < tol*energyScale and forceError < tol*scale and tipError < tol*max(np.abs(tipForce).max(),scale)
    allOk = allOk and ok
    print(f"AFM {i}, angle {param['tipAngle'][i]:.3f}: max error in energy {energyError:.2e} (max energy {energyScale:.2f}), "
          f"sample force {forceError:.2e} (max force {scale:.2f}), tip force {tipError:.2e} "
          f"(tip force z {tipForce[2]:.2f}). OK: {ok}")

    offset += N+1

print("All OK:", allOk)
