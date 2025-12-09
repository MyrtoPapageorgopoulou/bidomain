# Passiv Model auf 0.3x0.03cm²
# bei 0 refinements 25x25 zellen
# Volume of one cell is: 1.728e-08cm³
# Volume of domain is: 0.0004154cm³
# Volume of intracellular space is: 0.00027cm³
# Volume of extracellular space is: 0.000145cm³
# Area intercalated discs perpendicular to the x direction: 0.01512cm²
# Area intercalated discs perpendicular to the y direction: 0.0648cm²
# Area intercalated discs perpendicular to the z direction: 0.0432cm²
# surface to volume ratio is: 2275.0 1/cm(calculated with the jaeger paper formulas)
# Value sigmaix: 1.54 mS/cm
# Value sigmaiy: 0.1523 mS/cm
# Value sigmaex: 7.0 mS/cm
# Value sigmaey: 7.0 mS/cm
# V: -80 bis 41mV
# Ue: -0.35 bis 0.42mV
# Vintra is 65% of the domain
# Vextra is 35% of the domain
# Intercalated discs are 70% of the membrane area perpendicular to the x direction,
# 30% of the area perpendicular to the y direction
# and 20% of the area perpendicular to the z direction
# length of a cell is 120um=0.012cm
# width of a cell is 1200um=0.0012cm
# higth of a cell is 1200um=0.0012cm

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
Cm = 1 # 1[μF/cm²] = 1e-11 [mA*ms/mV*μm²]
#Cg = 5e-12 # μF/μm²
Rm = 5 # kOhm*cm² specific membrane resistance
Rg = 0.0015 # kOhm*cm² specific gap junction resistance
u0 = -80 # mV resting membrane potential
sigmai = 4 # mS/cm 
sigmae = 20 # mS/cm
uinfty = u0
ueinfty = 0.0
Vinfty = 0.0
Nx = 25 # number of cells in x direction
Ny = 25 # number of cells in y direction
Nz = 25 # number of cells in z direction
lx = 0.012 # cell length[cm] in x direction
ly = 0.0012 # cell length[cm] in y direction
lz = 0.0012 # cell length[cm] in z direction


# volume intra- and extracellular space
gridofcells = Nx * Ny * Nz # omega domain with 25x25 cells in 2D
Lx = Nx * lx # length[cm] of omega domain in x direction
Ly = Ny * ly # length[cm] of omega domain in y direction
Lz = Nz * lz # length[cm] of omega domain in z direction
Vcell = lx * ly * lz # volume[cm³] of one cell
print(f"Volume of one cell is: {Vcell}cm³")
Vomegaintra = gridofcells * Vcell # volume[cm³] of intracellular space
Vomega = Vomegaintra/0.65 # volume of omega domain
Vomegaextra = Vomega - Vomegaintra # volume of extracellular space
print(f"Volume of domain is: {Vomega}cm³")
print(f"Volume of intracellular space is: {Vomegaintra}cm³")
print(f"Volume of extracellular space is: {Vomegaextra}cm³")


# compute surface to volume ratio
Acell = 2*lx*ly + 2*ly*lz + 2*lx*lz # total area[cm²] of one cell
Agamaomega = Acell * gridofcells # total membrane area of all cells in the domain
chi = Agamaomega/Vomega
print(f"surface to volume ratio is: {chi} 1/cm\n")


# total area of one intercalated disc
Ajx = ly * lz * 70/100 # area single intercalated disc perpendicular to the x direction
Ajy = lx * lz * 30/100 # area single intercalated disc perpendicular to the y direction
Ajz = lx * ly * 20/100 # area single intercalated disc perpendicular to the z direction
print(f"Area single intercalated disc perpendicular to the x direction: {Ajx}cm²")
print(f"Area single intercalated disc perpendicular to the y direction: {Ajy}cm²")
print(f"Area single intercalated disc perpendicular to the z direction: {Ajz}cm²")


# total area of intercalated discs in omega domain
discx = Nx - 1 # num of intercalated discs in x direction
discy = Ny - 1 # num of intercalated discs in y direction
discz = Nz - 1 # num of intercalated discs in z direction
Ajomegax = Ny * Nz * discx * Ajx # total area of all intercalated discs perpendicular to the x direction
Ajomegay = Nx * Nz * discy * Ajy # total area of all intercalated discs perpendicular to the y direction
Ajomegaz = Nx * Ny * discz * Ajz # total area of all intercalated discs perpendicular to the y direction
print(f"Area intercalated discs perpendicular to the x direction: {Ajomegax}cm²")
print(f"Area intercalated discs perpendicular to the y direction: {Ajomegay}cm²")
print(f"Area intercalated discs perpendicular to the z direction: {Ajomegaz}cm²")


# intracellular conductivity tensor
gxnumerator = sigmai * (Nx-1) * (Nx-1) * Rg * Vomegaintra
gxdenominator = Lx * Lx * Ajomegax
gx = gxnumerator / gxdenominator
gynumerator = sigmai * (Ny-1) * (Ny-1) * Rg * Vomegaintra
gydenominator = Ly * Ly * Ajomegay
gy = gynumerator / gydenominator
# ****  no z direction  ******
gznumerator = sigmai * (Nz-1) * (Nz-1) * Rg * Vomegaintra
gzdenominator = Lz * Lz * Ajomegaz
gz = gznumerator / gzdenominator
print(f"Value gx: {gx}")
print(f"Value gy: {gy}")
print(f"Value gz: {gz}")
sigmaix = (Vomegaintra * sigmai) / (Vomega * (1 + gx))
sigmaiy = (Vomegaintra * sigmai) / (Vomega * (1 + gy))
sigmaiz = (Vomegaintra * sigmai) / (Vomega * (1 + gz))
print(f"Value sigmaix: {sigmaix} mS/cm")
print(f"Value sigmaiy: {sigmaiy} mS/cm")
print(f"Value sigmaiz: {sigmaiz} mS/cm")


# extracellular conductivity tensor
sigmaex = Vomegaextra * sigmae / Vomega
sigmaey = sigmaex
sigmaez = sigmaex
print(f"Value sigmaex: {sigmaex} mS/cm")
print(f"Value sigmaey: {sigmaey} mS/cm")
print(f"Value sigmaez: {sigmaez} mS/cm")


# init UG with dim = 2 and CPU block algebra
dim = 2
core.InitUG(dim, core.AlgebraType("CPU", 1))
gridName = "grids/2dgrid.ugx"
numRef = 0


# create domain (\Omega)
requiredSubsets = {"Inner", "Boundary"}
dom = util.CreateDomain(gridName, numRef, requiredSubsets)


# create approximation space (Ansatzraum)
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
diffTensor = core.ScaleAddLinkerMatrix2d() # sum of extra and intracellular Matrix Mi+Me
diffTensor.add(1, diffTensorInner)
diffTensor.add(1, diffTensorExtra)
elemDisc["V"].set_diffusion(diffTensorInner)
elemDisc["Ue"].set_diffusion(diffTensor)
gradV = elemDisc["V"].gradient()
gradUe = elemDisc["Ue"].gradient()


# Define "-Mi".
diffTensorInnerMinus = core.ScaleAddLinkerMatrix2d()
diffTensorInnerMinus.add(-1.0, diffTensorInner)
diffTensorMinus = core.ScaleAddLinkerMatrix2d()
diffTensorMinus.add(-1.0, diffTensor)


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

Istim = -25 # μA/cm^2 
# add source
def MySource(x, y, t, si):
    if t<=2.0 and x<=0.06 and y<=0.006: 
        return -6.0*Istim*chi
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


# define boundary conditions for Ue:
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
limexTimeIntegrator = limex.LimexTimeIntegrator2dCPU1(4)
limexTimeIntegrator.add_stage(1, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(2, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(3, limexNewtonSolver, domainDisc)
limexTimeIntegrator.add_stage(4, limexNewtonSolver, domainDisc)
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
endTime = 10.0
output_interval = 0.001  # in ms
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
limexTimeIntegrator.attach_observer(vtkobserver)


# We want to simulate for 10ms
# the LIMEX time integrator can be called via

try:
    limexTimeIntegrator.set_time_step(0.001)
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
