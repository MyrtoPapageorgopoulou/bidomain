# Grid hier ist 1x1 cm, für Iion passives model genutzt
# Insgesamt range für V:-83mV bis 41mV
# Wellenfront ist scharf und wandert bis Signal ausgeschaltet ist.
# Dirichlet Ue = 0 am ganzen rand
# Werte für Ue: -10 bis 9.3mV
# chi = 2000 und numRef = 5 simulation for 20ms
# a_stim = -25.0 # μA/cm² mal 3
# l_stim = 0.45 # radius im cm
# numRef = 6 macht keinen signifikanten Unterschied zu 5


import sys
sys.path.append("../.")
import math
import modsimtools as util
import ug4py.pylimex as limex
import ug4py.pyugcore as core
import ug4py.pyconvectiondiffusion as cd
import numpy as np
import os

# --- MODEL PARAMETERS ---
Cm = 1  # [μF/cm²] = 1e-11 [mA*ms/mV*μm²]
u0 = -83  # mV
sigma_ix = 3.0 # S/μm = 3mS/cm
sigma_iy = 3.0 # S/μm = 3mS/cm
sigma_ex = 10.0 # S/μm = 10mS/cm
sigma_ey = 10.0 # S/μm = 10mS/cm
uinfty = u0
ueinfty = 0.0
Vinfty = 0.0


# Initialize UG4
dim = 2
core.InitUG(dim, core.AlgebraType("CPU", 1))
gridName = "grids/plane2D.ugx"
numRef = 6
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
chi = 2000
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

diffTensorInnerMinus = core.ScaleAddLinkerMatrix2d()
diffTensorInnerMinus.add(-1.0, diffTensorInner)

diffTensor = core.ScaleAddLinkerMatrix2d() #sum of extra and intracellular Matrix Mi+Me
diffTensor.add(1, diffTensorInner)
diffTensor.add(1, diffTensorExtra)

elemDisc["V"].set_diffusion(diffTensorInner)
elemDisc["Ue"].set_diffusion(diffTensor)

fluxU = core.ScaleAddLinkerVectorMatrix2d()
fluxU.add(diffTensorInnerMinus, elemDisc["V"].gradient())

fluxUe = core.ScaleAddLinkerVectorMatrix2d()
fluxUe.add(diffTensorInnerMinus, elemDisc["Ue"].gradient())

elemDisc["V"].set_flux(fluxUe)
elemDisc["Ue"].set_flux(fluxU)
elemDisc["Ue"].set_stationary()

Rm = 5  # kOhm*cm² 
# for V set reaction
def ReactionV(V):
    return chi*(V-u0)/Rm

def ReactionV_dV(V):
    return chi/Rm
    

# create Function Object compatible with UG4
nonlinearGrowth = {}
nonlinearGrowth["V"] = core.PythonUserFunction2d(ReactionV, 1)
nonlinearGrowth["V"].set_input_and_deriv(0, elemDisc["V"].value(), ReactionV_dV)
elemDisc["V"].set_reaction(nonlinearGrowth["V"])


t_stim = 0.0 # ms
d_stim = 2.0 # ms
a_stim = -25.0 # uA/cm²
l_stim = 0.45 # radius im cm

# add source
def MySource(x, y, t, si):
    return -3.0*chi*a_stim * ((t >= t_stim) & (t <= t_stim + d_stim)) * (np.sqrt(x**2 + y**2) <= l_stim)
    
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
#limexNewtonSolver.set_line_search(core.StandardLineSearchCPU1())

limexTimeIntegrator = limex.LimexTimeIntegrator2dCPU1(4)
limexTimeIntegrator.add_stage(1, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(2, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(3, limexNewtonSolver, domainDisc)
limexTimeIntegrator.set_dt_min(1e-9)
limexTimeIntegrator.add_error_estimator(estimator)
limexTimeIntegrator.set_increase_factor(2.0)
limexTimeIntegrator.select_cost_strategy(limexCostStrategy)
#limexTimeIntegrator.enable_matrix_cache()

limexTimeIntegrator.set_time_step(0.01)
limexTimeIntegrator.set_tolerance(1e-3)

# Simulation:
startTime = 0.0
endTime = 20.0 #ms

"""
lastT=startTime

def MyVTKCallback(usol, step, time, dt) :
    global lastT
    core.WriteGridFunctionToVTK(usol, "bid-"+str(int(step)).zfill(3)+".vtu")
    lastT=time
        
vtkobserver = core.PythonCallbackObserver2dCPU1(MyVTKCallback) 
limexTimeIntegrator.attach_observer(vtkobserver)

try:
    limexTimeIntegrator.apply(u, endTime, u, startTime)
except Exception as error:
    print(error)
"""
output_interval = 0.001 # ms
lastT = -output_interval

# Define target folder for vtk
output_folder = "grids_output"

# Create folder if not exist
os.makedirs(output_folder, exist_ok=True)  

vtk_files = []

def MyVTKCallback(u, step, time, dt):
    global lastT
    
    if time - lastT >= output_interval or time == endTime:
        filename = f"sol_{time:03.2f}ms.vtu"
        output_path = os.path.join(output_folder, filename)
        core.WriteGridFunctionToVTK(u, output_path)
        vtk_files.append((filename, time))
        lastT = time
        
vtkobserver = core.PythonCallbackObserver2dCPU1(MyVTKCallback) 
limexTimeIntegrator.reset_observers()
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

