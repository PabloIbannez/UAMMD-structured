import os
import json

import numpy as np

import pyUAMMD

#The sample particles are placed at random around the tip, at a distance to its surface in
#the range distanceRange, over the sphere and over the cone. There is one AFM per batch.

with open("parameters.json", "r") as f:
    param = json.load(f)

rng = np.random.default_rng(0)

R = param["radiusTip"]

def positionsAroundTip(n, angle):
    dst = rng.uniform(*param["distanceRange"], n)
    phi = rng.uniform(0.0, 2.0*np.pi, n)

    #Half of the particles over the sphere, the angle is measured from -z to the tangency circle
    polar  = rng.uniform(0.0, np.pi/2.0-angle, n)
    sphere = np.arange(n) % 2 == 0

    #The other half over the cone, height is measured along the cone from the tangency circle
    height = rng.uniform(0.0, param["coneHeight"], n)

    rho = np.where(sphere, (R+dst)*np.sin(polar), (R+dst)*np.cos(angle) + height*np.sin(angle))
    z   = np.where(sphere,-(R+dst)*np.cos(polar),-(R+dst)*np.sin(angle) + height*np.cos(angle))

    return np.column_stack([rho*np.cos(phi), rho*np.sin(phi), z])

simMerged = None

for i,N in enumerate(param["N"]):

    tipPos = np.asarray(param["tipPos"][i])

    sim = pyUAMMD.simulation(debug=True)

    sim["system"] = {"info":{"type":["Simulation","Information"],
                             "parameters":{"name":"AFMConicTipTest"}}}

    sim["global"] = {"types":{"type":["Types","Basic"],
                              "labels":["name","mass","radius","charge"],
                              "data":[["TIP",param["massTip"],R,0.0],
                                      ["SAMPLE",param["massSample"],param["radiusSample"],0.0]]},
                     "ensemble":{"type":["Ensemble","NVT"],
                                 "labels":["box","temperature"],
                                 "data":[[param["box"],param["temperature"]]]}}

    sim["integrator"] = {"bbk":{"type":["Langevin","BBK"],
                                "parameters":{"timeStep":param["timeStep"],
                                              "frictionConstant":param["frictionConstant"]}},
                         "schedule":{"type":["Schedule","Integrator"],
                                     "labels":["order","integrator","steps"],
                                     "data":[[1,"bbk",1]]}}

    positions = positionsAroundTip(N, param["tipAngle"][i]) + tipPos

    sim["state"] = {"labels":["id","position"],
                    "data":[[0,tipPos.tolist()]] + [[j+1,p.tolist()] for j,p in enumerate(positions)]}

    sim["topology"] = {"structure":{"labels":["id","type"],
                                    "data":[[0,"TIP"]] + [[j+1,"SAMPLE"] for j in range(N)]},
                       "forceField":{"AFM":{"type":["AFM","SphericallyBluntedConicTip"],
                                            "parameters":{},
                                            "labels":["idSet_i","idSet_j",
                                                      "epsilon","sigma","K","Kxy","tipAngle",
                                                      "tipVelocity","startChipPosition","indentationStartStep"],
                                            "data":[[[0],list(range(1,N+1)),
                                                     param["epsilon"][i],param["sigma"][i],
                                                     param["K"][i],param["Kxy"][i],param["tipAngle"][i],
                                                     -0.5,param["chipPos"][i],0]]}}}

    sim["simulationStep"] = {"forces":{"type":["ParticlesListMeasure","PotentialMeasure"],
                                       "parameters":{"intervalStep":1,"outputFilePath":"forces.dat"},
                                       "labels":["id"],
                                       "data":[[j] for j in range(N+1)]}}

    if simMerged is None:
        simMerged = sim
    else:
        simMerged.append(sim)

os.makedirs("results",exist_ok=True)
simMerged.write("results/simulation.json")
