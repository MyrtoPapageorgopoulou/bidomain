#runs for passiv model
# run_key: ai75_70_30
# model: passive
# alpha_i: 0.75              # Volumenfraktion intra  
# Ajx_percent: 70            # 70% area disc perp in x
# Ajy_percent: 30            # 30% area disc perp in y
# chi_cm_inv: 2625           # 1/cm
# domain_cm: [0.30, 0.03, 0] # (Lx, Ly, Lz)
# grid: [25, 25, 1]          # Nx, Ny, Nz (Anzahl Zellen)
# refines: 0
# grid: "25x25"
# dx_cm: 0.012
# dy_cm: 0.0012
# stimulus:
#   x_cm: [0.00, 0.075]
#   y_cm: [0.00, 0.0075]
#   t_ms: [0.00, 2.00]
#   amplitude: "-25",
# Iscale: 4.5
# Mi_mS_per_cm: {x: 1.78, y: 0.1765, z: 0.0}
# Me_mS_per_cm: {x: 5.0,    y: 5.0,    z: 0.0}
# V_mV_min_max: [-80, 39]
# Ue_mV_min_max: [-0.59, 0.61]
# field_names: {V: V, Ue: Ue}
# notes: "passiver Lauf, anisotropes Mi, isotropes Me"

import sys
sys.path.append("../.")
import math
import modsimtools as util
import ug4py.pylimex as limex
import ug4py.pyugcore as core
import ug4py.pyconvectiondiffusion as cd
import numpy as np
import sympy as sp
import os

# --- MODEL PARAMETERS ---
Cm = 1e-8            # μF/cm²
u0 = -83             # mV
sigma_ix = 1.78e-4   # mS/μm
sigma_iy = 0.1765e-4 # mS/μm
sigma_ex = 5e-4      # mS/μm
sigma_ey = 5e-4      # mS/μm
uinfty = u0
ueinfty = 0.0
Vinfty = 0.0

# Rabbit model parameters
g_Na = 1.1e-7   # mS/μm
g_K = 3.0e-9    # mS/μm
v_Na = 65.0     # mV
v_K = -83.0     # mV
b_K = 0.047     # 1/mV
Em = -41.0      
km = -4.0
Eh = -74.9      
kh = 4.4
tau_h_0 = 6.8
delta_h = 0.8
m0 = 0.0
h0 = 0.9
chi = 0.2625      # 1/μm


# Initialize UG4
dim = 2
core.InitUG(dim, core.AlgebraType("CPU", 1))
gridName = "grids/cells25x25.ugx"
numRef = 0
requiredSubsets = {"Inner", "Boundary"}
dom = util.CreateDomain(gridName, numRef, requiredSubsets)

approxSpace = core.ApproximationSpace2d(dom)
approxSpace.add_fct("V", "Lagrange", 1)
approxSpace.add_fct("Ue", "Lagrange", 1)
approxSpace.init_levels()
approxSpace.init_top_surface()

print("approximation space:")
approxSpace.print_statistic()

elemDisc = {}
elemDisc["V"] = cd.ConvectionDiffusionFV12d("V", "Inner")
elemDisc["Ue"] = cd.ConvectionDiffusionFV12d("Ue", "Inner")

chiCm = chi * Cm
print("chiCm =", chiCm)

elemDisc["V"].set_mass(0.0)
elemDisc["V"].set_mass_scale(chiCm)
elemDisc["Ue"].set_mass(0.0)
elemDisc["Ue"].set_mass_scale(0.0)

diffTensorInner = core.ConstUserMatrix2d()
diffTensorInner.set_entry(0, 0, sigma_ix)
diffTensorInner.set_entry(1, 1, sigma_iy)
diffTensorExtra = core.ConstUserMatrix2d()
diffTensorExtra.set_entry(0, 0, sigma_ex)
diffTensorExtra.set_entry(1, 1, sigma_ey)

#sum of extra and intracellular Matrix Mi+Me
diffTensor = core.ScaleAddLinkerMatrix2d() 
diffTensor.add(1, diffTensorInner)
diffTensor.add(1, diffTensorExtra)

elemDisc["V"].set_diffusion(diffTensorInner)
elemDisc["Ue"].set_diffusion(diffTensor)

diffTensorInnerMinus = core.ScaleAddLinkerMatrix2d()
diffTensorInnerMinus.add(-1.0, diffTensorInner)

fluxU = core.ScaleAddLinkerVectorMatrix2d()
fluxU.add(diffTensorInnerMinus, elemDisc["V"].gradient())

fluxUe = core.ScaleAddLinkerVectorMatrix2d()
fluxUe.add(diffTensorInnerMinus, elemDisc["Ue"].gradient())

elemDisc["V"].set_flux(fluxUe)
elemDisc["Ue"].set_flux(fluxU)
elemDisc["Ue"].set_stationary()

# set reaction
# for V
def ReactionV(V):
    return chi*(V-u0)/Rm

def ReactionV_dV(V):
    return chi/Rm



# create Function Object compatible with UG4
nonlinearGrowth = {}
nonlinearGrowth["V"] = core.PythonUserFunction2d(ReactionV, 1)
nonlinearGrowth["V"].set_input_and_deriv(0, elemDisc["V"].value(),  ReactionV_dV)


Istim = -2.5e-7 # μA/μm**2
Iscale = 4.5
# add source
def MySource(x, y, t, si):
    if t<=2.0 and 0<=x<=750.0 and 0<=y<=75.0: 
        return -1.0*Istim*chi*Iscale
    else: 
        return 0.0

elemDisc["V"].set_source(core.PythonUserNumber2d(MySource))


# Initial Values
def MyInitialValueV(x, y, t, si):
    return uinfty

def MyInitialValueUe(x, y, t, si):
    return ueinfty


V0 = core.PythonUserNumber2d(MyInitialValueV)
Ue0 = core.PythonUserNumber2d(MyInitialValueUe)

u = core.GridFunction2dCPU1(approxSpace)
core.Interpolate(V0, u, "V")
core.Interpolate(Ue0, u, "Ue")


# Boundary Conditions
dirichletBND = core.DirichletBoundary2dCPU1()
dirichletBND.add(ueinfty, "Ue", "Boundary")

domainDisc = core.DomainDiscretization2dCPU1(approxSpace)
domainDisc.add(elemDisc["V"])
domainDisc.add(elemDisc["Ue"])
domainDisc.add(dirichletBND)


lu = core.LUCPU1()

# LIMEX Setup
estimator = limex.CompositeGridFunctionEstimator2dCPU1()
H1SemiCompSpaceV = core.H1SemiComponentSpace2dCPU1("V", 2)
H1SemiCompSpaceUe = core.H1SemiComponentSpace2dCPU1("Ue", 2)
estimator.add(H1SemiCompSpaceV)
estimator.add(H1SemiCompSpaceUe)
estimator.use_strict_relative_norms(True)

limexCostStrategy = limex.LimexNonlinearCost()
limexConvCheck = core.ConvCheckCPU1(1, 5e-10, 1e-10, True)
limexConvCheck.set_supress_unsuccessful(True)
limexNewtonSolver = core.NewtonSolverCPU1()
limexNewtonSolver.set_linear_solver(lu)
limexNewtonSolver.set_convergence_check(limexConvCheck)

limexTimeIntegrator = limex.LimexTimeIntegrator2dCPU1(3)
limexTimeIntegrator.add_stage(1, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(2, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(3, limexNewtonSolver, domainDisc)
limexTimeIntegrator.set_dt_min(1e-9)
limexTimeIntegrator.add_error_estimator(estimator)
limexTimeIntegrator.set_increase_factor(2.0)
limexTimeIntegrator.select_cost_strategy(limexCostStrategy)
limexTimeIntegrator.enable_matrix_cache()

limexTimeIntegrator.set_time_step(0.1)
limexTimeIntegrator.set_tolerance(1e-3)

# Simulation:
startTime = 0.0
endTime = 20.0 #ms
output_interval = 0.1 # ms
lastT = -output_interval

# Define target folder for vtk
output_folder = "grids_output"

# Create folder if not exist
os.makedirs(output_folder, exist_ok=True)  

vtk_files = []

def MyVTKCallback(u, step, time, dt):
    global lastT
    
    if time - lastT >= output_interval or time == endTime:
        filename = f"sol_{time:03.2f}.vtu"
        output_path = os.path.join(output_folder, filename)
        core.WriteGridFunctionToVTK(u, output_path)
        vtk_files.append((filename, time))
        lastT = time
        
vtkobserver = core.PythonCallbackObserver2dCPU1(MyVTKCallback) 
limexTimeIntegrator.attach_observer(vtkobserver)


# We want to simulate for 20ms
# the LIMEX time integrator can be called via

try:
    limexTimeIntegrator.apply(u, 2.0, u, startTime)
    limexTimeIntegrator.set_time_step(0.1)
    limexTimeIntegrator.apply(u, endTime, u, 2.0)
except Exception as error:
    print(error)

# function for writing the .pvd-file
def write_pvd_file(vtk_files, output_folder, pvd_name="output.pvd"):
    pvd_path = os.path.join(output_folder, pvd_name)
    with open(pvd_path, "w") as f:
        f.write('<?xml version="1.0"?>\n')
        f.write('<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">\n')
        f.write('    <Collection>\n')
        for filename, time in vtk_files:
            f.write(f'        <DataSet timestep="{time:.3f}" group="" part="0" file="{filename}"/>\n')
        f.write('    </Collection>\n')
        f.write('</VTKFile>\n')

# after simulation writing the .pvd-file
write_pvd_file(vtk_files, output_folder)   

