# Aktives Model mit Berechnung der Leitfähigkeiten und chi 
# angewandt auf das 25x25 2Dgrid mit 3000x300μm²
# domain_cm_hoch_2: 0.3x0.03
# dx_μm: 120; dy_μm: 12;
# dx_cm: 0.012; dy_cm: 0.0012;
# Vi = 65%; 80%discs_x; 20%discs_y
# Werte V: [-83, 39] mV
# Ue: [-2.8, 2.1] mV
# m: [4.1e-7, 1.00]; h: [6.8e-11, 0.9]
# Istim unten links auf 1/4 des Gebiets x:[0,750.0]; y :[0, 75.0]
# amplitude_μA_μm_hoch2_inv: -2.5e-7
# amplitude_μA_cm_hoch2_inv: -25
# Iscale = 2.0
# sigmaix_mS_pro_μm: 1.625e-4; sigmaiy_mS_pro_μm: 1.04e-05
# sigmaix_mS_pro_cm: 1.625; sigmaiy_mS_pro_cm: 1.04
# sigmaex_mS_pro_μm: 7.0e-4; sigmaey_mS_pro_μm: 7.0e-4
# sigmaex_mS_pro_cm: 7.0; sigmaey_mS_pro_cm: 7.0
# chi_μm_inv: 0.2275; t_end_ms = 20ms; numrefs = 0; dt_init_ms = 0.1
# chi_cm_inv: 2275
# LimexTimeIntegrator: 3
# H1SemiCompSpaceV; H1SemiCompSpaceUe;L2CompSpaceM;L2CompSpaceH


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
Cm = 1e-8  # μF/μm²
Rg = 1.5e5 # kOhm*μm²
u0 = -83   # mV
sigmai = 4e-4  # mS/μm
sigmae = 2e-3  # mS/μm
uinfty = u0
ueinfty = 0.0
Vinfty = 0.0
Nx, Ny, Nz = 25, 25, 1
lx, ly, lz = 120, 12, 12  # μm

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

# Compute volumes and areas
gridofcells = Nx * Ny * Nz
Lx = Nx * lx
Ly = Ny * ly
Lz = Nz * lz
Vcell = lx * ly * lz
Vomegaintra = gridofcells * Vcell
Vomega = Vomegaintra / 0.65
Vomegaextra = Vomega - Vomegaintra

Acell = 2*lx*ly + 2*ly*lz + 2*lx*lz
Agamaomega = Acell * gridofcells
chi = Agamaomega / Vomega

# Intercalated disc areas (only x,y used here)
Ajx = ly * lz * 0.8
Ajy = lx * lz * 0.2
Ajz = lx * ly * 0.2

discx = Nx - 1
discy = Ny - 1
discz = Nz - 1

Ajomegax = Ny * Nz * discx * Ajx
Ajomegay = Nx * Nz * discy * Ajy
#Ajomegaz = Nx * Ny * discz * Ajz

gxnumerator = sigmai * (Nx-1)**2 * Rg * Vomegaintra
gxdenominator = Lx**2 * Ajomegax
gx = gxnumerator / gxdenominator
gynumerator = sigmai * (Ny-1)**2 * Rg * Vomegaintra
gydenominator = Ly**2 * Ajomegay
gy = gynumerator / gydenominator

sigmaix = (Vomegaintra * sigmai) / (Vomega * (1 + gx))
sigmaiy = (Vomegaintra * sigmai) / (Vomega * (1 + gy))
print(f"sigmaix ist {sigmaix}mS/μm und sigmaiy ist {sigmaiy}mS/μm")

sigmaex = Vomegaextra * sigmae / Vomega
sigmaey = sigmaex
print(f"sigmaex ist gleich sigmaey = {sigmaex}mS/μm")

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
approxSpace.add_fct("m", "Lagrange", 1)
approxSpace.add_fct("h", "Lagrange", 1)
approxSpace.init_levels()
approxSpace.init_top_surface()

print("approximation space:")
approxSpace.print_statistic()

elemDisc = {}
elemDisc["V"] = cd.ConvectionDiffusionFV12d("V", "Inner")
elemDisc["Ue"] = cd.ConvectionDiffusionFV12d("Ue", "Inner")
elemDisc["m"] = cd.ConvectionDiffusionFV12d("m", "Inner")
elemDisc["h"] = cd.ConvectionDiffusionFV12d("h", "Inner")

chiCm = chi * Cm
print(f"chi = {chi} μm^-1 und chiCm = {chiCm}μF/μm³")

elemDisc["V"].set_mass(0.0)
elemDisc["V"].set_mass_scale(chiCm)
elemDisc["Ue"].set_mass(0.0)
elemDisc["Ue"].set_mass_scale(0.0)

diffTensorInner = core.ConstUserMatrix2d()
diffTensorInner.set_entry(0, 0, sigmaix)
diffTensorInner.set_entry(1, 1, sigmaiy)
diffTensorExtra = core.ConstUserMatrix2d()
diffTensorExtra.set_entry(0, 0, sigmaex)
diffTensorExtra.set_entry(1, 1, sigmaey)

elemDisc["V"].set_diffusion(diffTensorInner)
elemDisc["Ue"].set_diffusion(diffTensorExtra)

diffTensorInnerMinus = core.ScaleAddLinkerMatrix2d()
diffTensorInnerMinus.add(-1.0, diffTensorInner)
diffTensorMinus = core.ScaleAddLinkerMatrix2d()
diffTensorMinus.add(-1.0, diffTensorInner)
diffTensorMinus.add(-1.0, diffTensorExtra)

fluxU = core.ScaleAddLinkerVectorMatrix2d()
fluxU.add(diffTensorInnerMinus, elemDisc["V"].gradient())

fluxUe = core.ScaleAddLinkerVectorMatrix2d()
fluxUe.add(diffTensorInnerMinus, elemDisc["Ue"].gradient())

elemDisc["V"].set_flux(fluxUe)
elemDisc["Ue"].set_flux(fluxU)
elemDisc["Ue"].set_stationary()

# set reaction
def ReactionI(V, m, h):
    I_Na = g_Na*(m**3)*h*(V - v_Na)
    I_K = g_K*np.exp(-b_K*(V - v_K))*(V - v_K)
    return 1.0*chi*(I_Na + I_K)

def ReactionI_dV(V, m, h):
    return 1.0*chi*(-b_K*g_K*(V - v_K)*np.exp(-b_K*(V - v_K)) + g_K*np.exp(-b_K*(V - v_K)) + g_Na*h*m**3)
    
def ReactionI_dM(V, m, h):
    return 3.0*chi*g_Na*h*m**2*(V - v_Na)
    
def ReactionI_dH(V, m, h):
    return 1.0*chi*g_Na*m**3*(V - v_Na)
    
def m_inf(V):
    return 1.0/(1 + np.exp((V - Em) / km))
    
def m_inf_deriv(V):
    return -np.exp((-Em + V)/km)/(km*(np.exp((-Em + V)/km) + 1)**2)

def h_inf(V):
    return 1.0/(1 + np.exp((V - Eh) / kh))
    
def h_inf_deriv(V):
    return -np.exp((-Eh + V)/kh)/(kh*(np.exp((-Eh + V)/kh) + 1)**2) 

def tau_m(V):
    return 0.12

def tau_m_deriv(V):
    return 0.0

def tau_h(V):
    return 2*tau_h_0*np.exp(delta_h*(V - Eh)/kh) / (1 + np.exp((V - Eh) / kh))
    
def tau_h_deriv(V):
    return 2*delta_h*tau_h_0*np.exp(delta_h*(-Eh + V)/kh)/(kh*(np.exp((-Eh + V)/kh) + 1)) - 2*tau_h_0*np.exp((-Eh + V)/kh)*np.exp(delta_h*(-Eh + V)/kh)/(kh*(np.exp((-Eh + V)/kh) + 1)**2)

def h_q(V, h):
    value = (h_inf(V) - h)/ tau_h(V)
    return value
    
def dh_q_dV(V, h):
    f = h_inf(V)
    g = tau_h(V)
    f1 = h_inf_deriv(V)
    g1 = tau_h_deriv(V)
    g2 =  (f1 / g) - ((f - h) * g1) / (g**2)
    return g2
    
def dh_q_dh(V, h):
    return -1/tau_h(V)

# create Function Object compatible with UG4
nonlinearGrowth = {}
nonlinearGrowth["V"] = core.PythonUserFunction2d(ReactionI, 3)
nonlinearGrowth["V"].set_input_and_deriv(0, elemDisc["V"].value(), ReactionI_dV)
nonlinearGrowth["V"].set_input_and_deriv(1, elemDisc["m"].value(), ReactionI_dM)
nonlinearGrowth["V"].set_input_and_deriv(2, elemDisc["h"].value(), ReactionI_dH)
elemDisc["V"].set_reaction(nonlinearGrowth["V"])

taum = 0.12
minfty = core.PythonUserFunction2d(m_inf, 1)
minfty.set_input_and_deriv(0, elemDisc["V"].value(), m_inf_deriv)
elemDisc["m"].set_mass_scale(taum)
elemDisc["m"].set_mass(0.0)
elemDisc["m"].set_diffusion(0.0)
elemDisc["m"].set_reaction_rate(1.0)
elemDisc["m"].set_source(minfty)

tauh = core.PythonUserFunction2d(tau_h, 1)
tauh.set_input_and_deriv(0, elemDisc["V"].value(), tau_h_deriv)

hinfty = core.PythonUserFunction2d(h_inf, 1)
hinfty.set_input_and_deriv(0, elemDisc["V"].value(), h_inf_deriv)

haux =core.PythonUserFunction2d(h_q, 2)
haux.set_input_and_deriv(0, elemDisc["V"].value(), dh_q_dV)
haux.set_input_and_deriv(1, elemDisc["h"].value(), dh_q_dh)

# elemDisc["h"].set_mass_scale(tauh)
elemDisc["h"].set_mass_scale(1.0)
elemDisc["h"].set_mass(0.0)
elemDisc["h"].set_diffusion(0.0)
elemDisc["h"].set_source(haux)

Istim = -2.5e-7 # μA/μm²
Iscale = 2.0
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

def MyInitialValueM(x, y, t, si):
    return m0

def MyInitialValueH(x, y, t, si):
    return h0

V0 = core.PythonUserNumber2d(MyInitialValueV)
Ue0 = core.PythonUserNumber2d(MyInitialValueUe)
M0 = core.PythonUserNumber2d(MyInitialValueM)
H0 = core.PythonUserNumber2d(MyInitialValueH)

u = core.GridFunction2dCPU1(approxSpace)
core.Interpolate(V0, u, "V")
core.Interpolate(Ue0, u, "Ue")
core.Interpolate(M0, u, "m")
core.Interpolate(H0, u, "h")


# Boundary Conditions
dirichletBND = core.DirichletBoundary2dCPU1()
dirichletBND.add(ueinfty, "Ue", "Boundary")

domainDisc = core.DomainDiscretization2dCPU1(approxSpace)
domainDisc.add(elemDisc["V"])
domainDisc.add(elemDisc["Ue"])
domainDisc.add(elemDisc["m"])
domainDisc.add(elemDisc["h"])
domainDisc.add(dirichletBND)


lu = core.LUCPU1()

# LIMEX Setup
estimator = limex.CompositeGridFunctionEstimator2dCPU1()
H1SemiCompSpaceV = core.H1SemiComponentSpace2dCPU1("V", 2)
H1SemiCompSpaceUe = core.H1SemiComponentSpace2dCPU1("Ue", 2)
L2CompSpaceM = core.L2ComponentSpace2dCPU1("m", 2)
L2CompSpaceH = core.L2ComponentSpace2dCPU1("h", 2)
estimator.add(H1SemiCompSpaceV)
estimator.add(H1SemiCompSpaceUe)
estimator.add(L2CompSpaceM)
estimator.add(L2CompSpaceH)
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

