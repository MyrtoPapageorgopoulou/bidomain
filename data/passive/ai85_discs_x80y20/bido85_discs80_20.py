# Passives Modell
# grid cells25x25.ugx 3000x300μm²
# V: -80 bis 30mV
# Ue: -0.81 bis 0.9mV
# 0 refinements dx=120μm, dy = 12μm
# Istim * 3; Simulation 10ms
# Volume of one cell is: 17280μm³
# surface to volume ratio is: 0.2975 1/μm
# Value sigmaix: 2.125e-07 S/μm
# Value sigmaiy: 1.36e-08 S/μm
# Value sigmaex: 3e-07 S/μm
# Value sigmaey: 3e-07 S/μm
# Vi in V_omega 85%
# Area intercalated discs perpendicular in x 80%, in y 20%

import sys
sys.path.append("../.")
import math
import modsimtools as util
import ug4py.pylimex as limex
import ug4py.pyugcore as core
import ug4py.pyconvectiondiffusion as cd
import numpy as np
import os

# MODEL PARAMETERS
Cm = 1e-11 # 1[μF/cm²] = 1e-11 [mA*ms/mV*μm²]
#Cg = 5e-12 # μF/μm²
Rm = 5e11 # Ohm*μm² specific membrane resistance
Rg = 1.5e8 # Ohm*μm² specific gap junction resistance
u0 = -80 # mV resting membrane potential
sigmai = 4e-7 # S/μm 
sigmae = 2e-6 # S/μm
uinfty = u0
ueinfty = 0.0
Vinfty = 0.0
Nx = 25 # number of cells in x direction
Ny = 25 # number of cells in y direction
Nz = 1 # number of cells in z direction
lx = 120 # cell length[μm] in x direction
ly = 12 # cell length[μm] in y direction
lz = 12 # cell length[μm] in z direction


# volume intra- and extracellular space
gridofcells = Nx * Ny * Nz # omega domain with 25x25 cells in 2D
Lx = Nx * lx # length[μm] of omega domain in x direction
Ly = Ny * ly # length[μm] of omega domain in y direction
Lz = Nz * lz # length[μm] of omega domain in z direction
Vcell = lx * ly * lz # volume[μm³] of one cell
print(f"Volume of one cell is: {Vcell}μm³")
Vomegaintra = gridofcells * Vcell # volume[μm³] of intracellular space
Vomega = Vomegaintra/0.85 # volume of omega domain
Vomegaextra = Vomega - Vomegaintra # volume of extracellular space
print(f"Volume of domain is: {Vomega}μm³")
print(f"Volume of intracellular space is: {Vomegaintra}μm³")
print(f"Volume of extracellular space is: {Vomegaextra}μm³")


# compute surface to volume ratio
Acell = 2*lx*ly + 2*ly*lz + 2*lx*lz # total area[μm²] of one cell
Agamaomega = Acell * gridofcells # total membrane area of all cells in the domain
chi = Agamaomega/Vomega
print(f"surface to volume ratio is: {chi} 1/μm\n")


# total area of one intercalated disc
Ajx = ly * lz * 80/100 # area single intercalated disc perpendicular to the x direction
Ajy = lx * lz * 20/100 # area single intercalated disc perpendicular to the y direction
Ajz = lx * ly * 20/100 # area single intercalated disc perpendicular to the z direction
print(f"Area single intercalated disc perpendicular to the x direction: {Ajx}μm²")
print(f"Area single intercalated disc perpendicular to the y direction: {Ajy}μm²")
print(f"Area single intercalated disc perpendicular to the z direction: {Ajz}μm²")


# total area of intercalated discs in omega domain
discx = Nx - 1 # num of intercalated discs in x direction
discy = Ny - 1 # num of intercalated discs in y direction
discz = Nz - 1 # num of intercalated discs in z direction
Ajomegax = Ny * Nz * discx * Ajx # total area of all intercalated discs perpendicular to the x direction
Ajomegay = Nx * Nz * discy * Ajy # total area of all intercalated discs perpendicular to the y direction
Ajomegaz = Nx * Ny * discz * Ajz # total area of all intercalated discs perpendicular to the y direction
print(f"Area intercalated discs perpendicular to the x direction: {Ajomegax}μm²")
print(f"Area intercalated discs perpendicular to the y direction: {Ajomegay}μm²")
print(f"Area intercalated discs perpendicular to the z direction: {Ajomegaz}μm²")


# intracellular conductivity tensor
gxnumerator = sigmai * (Nx-1) * (Nx-1) * Rg * Vomegaintra
gxdenominator = Lx * Lx * Ajomegax
gx = gxnumerator / gxdenominator
gynumerator = sigmai * (Ny-1) * (Ny-1) * Rg * Vomegaintra
gydenominator = Ly * Ly * Ajomegay
gy = gynumerator / gydenominator
# ****  no z direction  ******
#gznumerator = sigmai * (Nz-1) * (Nz-1) * Rg * Vomegaintra
#gzdenominator = Lz * Lz * Ajomegaz
#gz = gznumerator / gzdenominator
print(f"Value gx: {gx}")
print(f"Value gy: {gy}")
#print(f"Value gz: {gz}")
sigmaix = (Vomegaintra * sigmai) / (Vomega * (1 + gx))
sigmaiy = (Vomegaintra * sigmai) / (Vomega * (1 + gy))
#sigmaiz = (Vomegaintra * sigmai) / (Vomega * (1 + gz))
print(f"Value sigmaix: {sigmaix} S/μm")
print(f"Value sigmaiy: {sigmaiy} S/μm")
#print(f"Value sigmaiz: {sigmaiz} S/μm")


# extracellular conductivity tensor
sigmaex = Vomegaextra * sigmae / Vomega
sigmaey = sigmaex
sigmaez = sigmaex
print(f"Value sigmaex: {sigmaex} S/μm")
print(f"Value sigmaey: {sigmaey} S/μm")
print(f"Value sigmaez: {sigmaez} S/μm")


# init UG with dim = 2 and CPU block algebra
dim = 2
core.InitUG(dim, core.AlgebraType("CPU", 1))
gridName = "grids/cells25x25.ugx"
numRef = 0


# create domain (\Omega)
requiredSubsets = {"Inner", "Boundary"}
dom = util.CreateDomain(gridName, numRef, requiredSubsets)


# create approximation space
approxSpace = core.ApproximationSpace2d(dom)


# add unknown functions to approximation space and define
# interpolation method (Lagrange Interpolation first order)
approxSpace.add_fct("V", "Lagrange", 1) # add function membrane potential, V = Ui - Ue
approxSpace.add_fct("Ue", "Lagrange", 1) # add function extracellular potential
approxSpace.init_levels()
approxSpace.init_top_surface()
print("approximation space:")
approxSpace.print_statistic()


# create element discretization (FV of convection diffusion equation)
# we need one discretization per unknown, we can handle them
# by putting them in a dictionary
elemDisc = {}
elemDisc["V"] = cd.ConvectionDiffusionFV12d("V", "Inner")
elemDisc["Ue"] = cd.ConvectionDiffusionFV12d("Ue", "Inner")


# set mass scale for V and Ue
#elemDisc["V"].set_mass(0.0)
chiCm = chi * Cm
print("chiCm =", chiCm)
elemDisc["V"].set_mass_scale(chiCm)
elemDisc["Ue"].set_mass(0.0)
elemDisc["Ue"].set_mass_scale(0.0)


# enable diffusion
diffTensorInner = core.ConstUserMatrix2d() # create Intracellular Matrix Mi
diffTensorInner.set_entry(0, 0, sigmaix)
diffTensorInner.set_entry(1, 1, sigmaiy)
diffTensorExtra = core.ConstUserMatrix2d() # create Extracellular Matrix Me 
diffTensorExtra.set_entry(0, 0, sigmaex)
diffTensorExtra.set_entry(1, 1, sigmaey)
diffTensor = core.ScaleAddLinkerMatrix2d() # sum of extra-intracellular Matrix Mi+Me
diffTensor.add(1, diffTensorInner)
diffTensor.add(1, diffTensorExtra)
elemDisc["V"].set_diffusion(diffTensorInner)
elemDisc["Ue"].set_diffusion(diffTensor)
gradV = elemDisc["V"].gradient()
gradUe = elemDisc["Ue"].gradient()


# Define "-Mi".
diffTensorInnerMinus = core.ScaleAddLinkerMatrix2d()
diffTensorInnerMinus.add(-1.0, diffTensorInner)
# diffTensorMinus = core.ScaleAddLinkerMatrix2d()
# diffTensorMinus.add(-1.0, diffTensor)


# Define "-Mi*grad U"
fluxV = core.ScaleAddLinkerVectorMatrix2d()
fluxV.add(diffTensorInnerMinus, gradV)
fluxUe = core.ScaleAddLinkerVectorMatrix2d()
fluxUe.add(diffTensorInnerMinus, gradUe)


# set flux
elemDisc["V"].set_flux(fluxUe)
elemDisc["Ue"].set_flux(fluxV)
elemDisc["Ue"].set_stationary()


# Ion Current I(V) = (V-V0)/Rm
# define functions and derivatives describing the reaction term:

# for V
def ReactionV(V):
    return chi*(V-u0)/Rm

def ReactionV_dV(V):
    return chi/Rm


# create Function Object compatible with UG4
nonlinearGrowth = {}
nonlinearGrowth["V"] = core.PythonUserFunction2d(ReactionV, 1)
nonlinearGrowth["V"].set_input_and_deriv(0, elemDisc["V"].value(),  ReactionV_dV)


# add reaction term to discretization
elemDisc["V"].set_reaction(nonlinearGrowth["V"])

Istim = -4e-10 # mA/μm^2
# add source
def MySource(x, y, t, si):
    if t<=2.0 and x<=600.0 and y<=60.0: 
        return -3.0*Istim*chi   
    else: 
        return 0.0

elemDisc["V"].set_source(core.PythonUserNumber2d(MySource))


# define initial values via functions (will be interpolated over domain!)
def MyInitialValueV(x, y, t, si):
    return uinfty

def MyInitialValueUe(x, y, t, si):
    return ueinfty


# create UserNumber Object compatible with UG4:
V0 = core.PythonUserNumber2d(MyInitialValueV)
Ue0 = core.PythonUserNumber2d(MyInitialValueUe)


# define boundary conditions:
dirichletBND = core.DirichletBoundary2dCPU1()
dirichletBND.add(ueinfty, "Ue", "Boundary")


# add element discretization and boundary conditions to 
# the domain discretization
domainDisc = core.DomainDiscretization2dCPU1(approxSpace)
domainDisc.add(elemDisc["V"])
domainDisc.add(elemDisc["Ue"])
domainDisc.add(dirichletBND)


# create gridFunction that stores an unknown variabel for each
# function in our approximation space
u = core.GridFunction2dCPU1(approxSpace)


# create LU solver (direct solver -> be careful for simulations
# with higher degrees of freedom, will get slow (O(n**3)))
lu = core.LUCPU1()


# interpolate initial conditions over domain
core.Interpolate(V0, u, "V")
core.Interpolate(Ue0, u, "Ue")

"""
linSolver =
  { type = "bicgstab",            # linear solver type ["bicgstab", "cg", "linear"]
    precond =
    { type         = "gmg",                              # preconditioner ["gmg", "ilu", "ilut", "jac", "gs", "sgs"]
      smoother     = {type = "ilu", overlap = true},    # gmg-smoother ["ilu", "ilut", "jac", "gs", "sgs"]
      cycle        = "V",                                  # gmg-cycle ["V", "F", "W"]
      preSmooth    = 3,                                  # number presmoothing steps
      postSmooth     = 3,                               # number postsmoothing steps
      rap            = true,                           # comutes RAP-product instead of assembling if true
      baseLevel    = params.numPreRefs,                # gmg - baselevel
    },
    convCheck =
      { type        = "standard",
        iterations    = 30,        -- number of iterations
        absolute    = 0.5e-8,    -- absolut value of defact to be reached; usually 1e-8 - 1e-10 (must be stricter / less than in newton section)
        reduction    = 1e-7,        -- reduction factor of defect to be reached; usually 1e-7 - 1e-8 (must be stricter / less than in newton section)
        verbose        = true        -- print convergence rates if true
      }
  }
"""


# LIMEX SOLVER CONFIGURATION
estimator = limex.CompositeGridFunctionEstimator2dCPU1()
L2CompSpaceV = core.L2ComponentSpace2dCPU1("V", 2)
L2CompSpaceUe = core.L2ComponentSpace2dCPU1("Ue", 2)
estimator.add(L2CompSpaceV)
estimator.add(L2CompSpaceUe)
limexCostStrategy = limex.LimexNonlinearCost()
limexConvCheck = core.ConvCheckCPU1(1, 5e-10, 1e-10, True)
limexConvCheck.set_supress_unsuccessful(True)
limexNewtonSolver = core.NewtonSolverCPU1()
limexNewtonSolver.set_linear_solver(lu)
limexNewtonSolver.set_convergence_check(limexConvCheck)
limexLinearSolver = core.LUCPU1()
limexTimeIntegrator = limex.LimexTimeIntegrator2dCPU1(2)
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
# END LIMEX SOLVER CONFIGURATION


# Create callback observer for file I/O.
# Parameter für die Zeitschleife
startTime = 0.0
endTime = 20.0
output_interval = 0.001  # in ms
#dt = (endTime - startTime)/200.0
lastT = -output_interval

# Define target folder for vtk
output_folder = "grids_output"


# Create folder if not exist
os.makedirs(output_folder, exist_ok=True)  

vtk_files = []

def MyVTKCallback(u, step, time, dt):
    global lastT
    
    if time - lastT >= output_interval or time == endTime:
        filename = f"t={time:03.2f}ms.vtu"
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


# Funktion zum Schreiben der .pvd-Datei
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

# Nach der Simulation die .pvd-Datei schreiben
write_pvd_file(vtk_files, output_folder)    










