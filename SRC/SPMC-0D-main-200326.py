#!/usr/bin/python3
import sys
import math as mt
import numpy as np
from scipy.special import erf
from scipy.interpolate import interp1d as interp
from random import random
import time
import csv
import yaml
import cantera as ct

# Define file names
case_file_name = sys.argv[1]
output_file = sys.argv[2]
case_base_name = case_file_name.split('.')[0]
SPMC_save_file = case_base_name + "_results/" + case_base_name+'-SPMC-'+ output_file+ '.csv'
CFD_T_of_x_file = 'T_of_x-'+case_base_name+'.csv'
cantera_save_file = case_base_name + "_results/" + case_base_name+'-cantera.csv'
nuclest_file = case_base_name + "_results/" + case_base_name+'-nuclest.csv'
with open(case_file_name) as f:
    for line in f:
        line = line.split("#", 1)[0].strip()
        if line.startswith("yaml_file"):
            rxmech = line.split()[1]
            break

# set some constants
PI  = 3.14159265359             # 
N_A = 6.02214129e+23            # Avogadro number           in 1/mol CAUTION: cantera uses kg and kmol!
R_m = 8.3145                    # Univ. gas const.          in J/mol/K
k_B = R_m / N_A                 # Boltzmann const. 1.38e-23 in m^2*kg/s^2/K or J/K
h_P = 6.6261e-34                # Plancks const.            in m^2*kg/s
c_l = 299792458                 # Speed of light            in m/s
SBc = 5.670374419e-8            # Stefan-Boltzmann const.   in J/s/m^2/K^4
SBp = k_B/h_P/c_l * SBc * 3.84  # Modified SBc              in J/s/m^2/K^5 
epsilon_p = 4.e-8               # Particle emissivity       in m
# Some small and big value 
small = 1e-31                   # a sufficiently small number
large = 1e+31                   # a sufficiently large number

################### READ FLAME DATA FROM THE CSV FILE (GENERATED THROUGH CANTERA)
data = np.genfromtxt(cantera_save_file, delimiter=",", names=True)

# Read basic flame data
f_z   = data["grid"]
f_T   = data["T"]
T_burner = f_T[0]
f_rho = data["density"]
f_vel = data["velocity"]
f_P   = data["pressure"]

# Flame mesh no. of cells
f_points = len(f_z)
# Initialise cantera time array (derive from grid and velocity)
f_time = np.zeros(f_points)
for i in range(1, f_points):
    f_time[i] = f_time[i-1] + (f_z[i] - f_z[i-1]) / (0.5 * (f_vel[i] + f_vel[i-1]))

#Some thermo species data have to be taken from Cantera
gas = ct.Solution(rxmech)
    
################### READ FLAME DATA END #######################################

################### READ PARTICLE PROPERTIES ##################################

# Open input file
with open('part_params.yaml', 'r') as f:
    conf = yaml.safe_load(f)

# Particle parameters
ni_FE_pMC    = int(conf['particle']['initial']['n_Fe'])         # initial number of metal atoms
ni_FE_init   = ni_FE_pMC                                         # initial no. of metal atoms (for the Fe depletion)
ni_O_pMC     = int(conf['particle']['initial']['n_O'])          # initial number of oxygen
T_p_auto     = conf['particle']['initial']['T_p'] == 'auto'     # Initial particle temperature: gas T at the start position
if not T_p_auto:                                                 # (set once the start position is known)
    T_pMC   = float(conf['particle']['initial']['T_p'])               # Read the value
metal_spec  = str(conf['particle']['initial']['metal_spec'])   # name of the particle metallic species
rho_p_fe    = float(conf['particle']['material']['rho_fe'])    # Metal density
rho_p_fe2o3 = float(conf['particle']['material']['rho_fe2o3']) # Maximum metal oxidation species density
pST_max     = float(conf['particle']['material']['pST_max'])   # maximum oxygen/metal ratio
C_pMC       = float(conf['particle']['material']['C_p'])       # particle specific heat capacity (J/kg/K, C_p_mode mass)
C_p_mode    = str(conf['particle']['material'].get('C_p_mode', 'mass'))      # mass: C_p*M, atom: c_atom*k_B per atom
c_atom      = float(conf['particle']['material'].get('c_atom', 3.0)) * k_B   # heat capacity per atom (J/K)
epsilon_p   = float(conf['particle']['material']['epsilon_p']) # particle emissivity

# Gas metal reservoir properties (nucleation properties)
nucl_mode   = str(conf['nucleation']['mode'])
pool_coll   = str(conf['nucleation'].get('pool_collisions', 'monomer'))  # monomer: pool collides as Fe atoms, clusters: each FEk collides itself
# Remaining variables read further in the code

# Evaporation parameters
H_evap     = float(conf['evaporation']['H_evap']) / N_A        # thermal dissociation of Fe and O expressed as an Arrhenius fit to literature values
A_evap     = float(conf['evaporation']['A_evap'])              # Arrhenius fit preexponential factor
T_Aevap    = float(conf['evaporation']['T_Aevap'])             # Arrhenius fit activation temperature
Evap_relax = float(conf['evaporation']['relax'])               # evaporation relaxation factor
evap_sampling = str(conf['evaporation'].get('sampling', 'trunc'))  # trunc: int(ndot*dt) events (legacy), poisson: Poisson draw

# Particle energy bookkeeping (defaults reproduce the legacy model)
en_conf      = conf.get('energy') or {}
energy_model = str(en_conf.get('model', 'legacy'))             # legacy: Hr from the collision list, thermo: from enthalpies
accom_model  = str(en_conf.get('accommodation', 'legacy'))     # legacy: (4+shape)/2 k, rotational: 2k translation + rot. DoF/2 k
keep_T       = bool(en_conf.get('keep_T_on_mass_change', False))  # legacy only: T unchanged when atoms are added/removed
T_ref        = float(en_conf.get('T_ref', 298.15))             # reference T of the formation enthalpies (K)
oxide_OFe    = np.array(en_conf.get('oxide_OFe', [0.0, 1.0, 4.0/3.0, 1.5]), dtype=float)
oxide_Hf     = np.array(en_conf.get('oxide_Hf', [0.0, -272.04, -373.63, -412.75]), dtype=float) * 1e3 / N_A  # J per Fe atom
sigma_p      = float(en_conf.get('surface_energy', 0.0))       # particle surface energy (J/m^2), 0: bulk enthalpies only
endo_barrier = bool(en_conf.get('endothermic_barrier', True))  # thermo: activation temperature at least the endothermicity
for key, val, ok in (('energy.model', energy_model, ('legacy', 'thermo')),
                     ('energy.accommodation', accom_model, ('legacy', 'rotational')),
                     ('particle.material.C_p_mode', C_p_mode, ('mass', 'atom')),
                     ('nucleation.pool_collisions', pool_coll, ('monomer', 'clusters')),
                     ('evaporation.sampling', evap_sampling, ('trunc', 'poisson'))):
    if val not in ok:
        raise ValueError(f"{key}: '{val}' is not one of {ok}")
if len(oxide_OFe) != len(oxide_Hf) or len(oxide_OFe) < 2 or np.any(np.diff(oxide_OFe) <= 0) or oxide_OFe[0] != 0.0:
    raise ValueError("energy.oxide_OFe must start at 0, increase, and match energy.oxide_Hf in length")
print(f"Energy model: {energy_model}, accommodation: {accom_model}, C_p: {C_p_mode}, "
      f"pool collisions: {pool_coll}, evaporation sampling: {evap_sampling}")

# Collision parameters and definitions
class proto_SOI:        # Define the collision/reaction class
    def __init__(self, name, shape, T_a, Hr, collision_type, star, addO, addFE, sc1, sc2, energy_mode="standard", Hr_surplus=0.0, accommod=1.0, products=None):
        self.name = name
        self.products = list(products) if products is not None else None   # gas products (energy model thermo)
        self.shape = shape
        self.T_a = T_a
        self.Hr = Hr / N_A
        self.collision_type = collision_type
        self.star = star
        self.addO = addO
        self.addFE = addFE
        self.sc1 = sc1
        self.sc2 = sc2
        self.energy_mode = energy_mode
        self.accommod = accommod
        self.Hr_surplus = Hr_surplus / N_A
        self.coll_count = 0
        self.coll_comp = 0.0
    
    # Method to compute the energy change of the particle upon collision, depending on the selected mode
    def get_energy(self, pST_rat, pST_max):
        if self.energy_mode == "surf_partner":
            if random() < pST_rat:
                return self.Hr + self.Hr_surplus
            return self.Hr

        elif self.energy_mode == "pST_lin_interp":
            factor = pST_rat * pST_max / (1.0 + pST_rat * pST_max)
            return self.Hr - factor * self.Hr_surplus

        else:
            return self.Hr
        
SOI = []

coll_defs = [dict(c) for c in conf['collisions']]
# Pool clusters as their own collision partners: copy the metal stick entry for each FEk (k > 1) of the
# pool, with its mass, diameter and k Fe atoms per collision (the legacy heats scale with k)
cluster_names = []
if pool_coll == 'clusters':
    if nucl_mode != 'add':
        raise ValueError("nucleation.pool_collisions: clusters needs nucleation.mode: add")
    base = next((c for c in coll_defs if c['name'].upper() == metal_spec.upper()), None)
    if base is None:
        raise ValueError(f"pool_collisions clusters: no collision entry for the metal species {metal_spec}")
    rot_shape = {'atom': 0, 'linear': 1, 'nonlinear': 2}
    for item in conf['nucleation'].get('added_species', []):
        k = int(item['factor'])
        if item['name'].upper() == metal_spec.upper():
            continue
        if gas.species(item['name']).composition != {'Fe': float(k)}:
            raise ValueError(f"pool_collisions clusters: {item['name']} is not a pure Fe{k} cluster")
        c = dict(base, name=item['name'], addFE=k, addO=0, products=[],
                 shape=rot_shape[gas.species(item['name']).transport.geometry],
                 Hr=k*base['Hr'], Hr_surplus=k*base.get('Hr_surplus', 0.0))
        coll_defs.append(c)
        cluster_names.append(item['name'])

for c in coll_defs:        # Read collision/reaction types
    # Logic for stick/oxi/red/etch coefficients
    # interaction if (random() < (sc1[s] + sc2[s]*pST))
    #                 sc1=+1, sc2=-1 : interaction with surface-Fe --> oxydation or etching
    #                 sc1= 0, sc2=+1 : interaction with surface-O  --> reduction
    #                 sc1=+1, sc2=+1 : stick always
    #                 sc1= 0, sc2= 0 : stick never
    if c["collision_type"] == "stick":
        sc1, sc2 = 1, 1
    elif c["collision_type"] == "oxi":
        sc1, sc2 = 1, -1
    elif c["collision_type"] == "red":
        sc1, sc2 = 0, 1
    elif c["collision_type"] == "etch":
        sc1, sc2 = 1, -1
    elif c["collision_type"] == "elastic":
        sc1, sc2 = 0, 0
    else:
        raise ValueError(f"Unknown collision type: {c['collision_type']}")

    try:
        SOI.append(proto_SOI(
            c['name'],
            c['shape'],
            c['T_a'],
            c['Hr'],
            c['collision_type'],
            c['star'],
            c['addO'],
            c['addFE'],
            sc1,
            sc2,
            energy_mode=c.get('energy_mode', 'standard'),
            Hr_surplus=c.get('Hr_surplus', 0.0),
            accommod=c.get('accommod', 1.0),
            products=c.get('products')
        ))
        print(f"Loaded collision: {c['name']} ({c['collision_type']})")
    except KeyError as e:
        raise KeyError(f"Missing collision field {e.args[0]} for reaction {c.get('name', '<unknown>')}") from e
    except Exception as e:
        raise RuntimeError(f"Failed to load collision {c.get('name', '<unknown>')}: {e}") from e

# Read MC parameters
if conf['MC_params']['z_max'] == 'auto':                    # MC sim. until z_max
    z_max    = f_z[-1]                                          # Same as last Cantera flame point
    t_max    = f_time[-1]                                       # Same as last Cantera flame point
else:
    z_max    = float(conf['MC_params']['z_max'])                 # Read the value    
    t_max    = np.interp(z_max, f_z, f_time)                     # Time at z_max
MBD_points  = int(conf['MC_params']['MBD_points'])      # Maxwell-Boltzmann func. distribution resolution
MBD_width   = float(conf['MC_params']['MBD_width'])     # Distribution width (multiple of mean molecule speed)
MBD_deltaT  = float(conf['MC_params']['MBD_deltaT'])    # max. temp. deviation from current before recalculating Maxwell-Botzmann

################### READ PARTICLE PROPERTIES END ##############################

################### READ NUCLEATION FILE ######################################

with open(nuclest_file) as f:
    first_line = f.readline().strip()

# Start simulation after a certain amount of precursor decomposes
# (prevents particle extinction in unfavourable growth conditions)
start_idx = int(first_line.split(":")[1].strip())
if T_p_auto:
    T_pMC = f_T[start_idx]          # particle starts at the gas temperature of the start position

# Read the estimated seeds (number density) and the Fe atoms locked in them when they nucleated
# (columns x, N_seeds, Fe_nucl; old 2-column files: every seed holds ni_FE_init atoms)
nucl_data = np.genfromtxt(str(nuclest_file), delimiter=',', comments='#', ndmin=2)
f_z_nucl, ni_mono = nucl_data[:, 0], nucl_data[:, 1]
fe_nucl = nucl_data[:, 2] if nucl_data.shape[1] > 2 else ni_mono * ni_FE_init

################### READ NUCLEATION FILE END ##################################

################### NOW DO THE MONTE CARLO MAGIC ##############################

#---------------------------------
# Initialise all necessary vectors
#---------------------------------

# Open the results file
MC_file = open(SPMC_save_file,'w')

# For each collision species, read the gas mole fractions from Cantera file
n_species = len(SOI)
f_X = np.zeros((n_species, f_points))
for s in range(n_species):
    col_name = "X_" + SOI[s].name.upper()
    f_X[s] = data[col_name]
    # Get the particle metal species index
    if col_name == ('X_' + metal_spec):
        metal_idx = s
    if col_name == 'X_O':
        oxi_idx = s

# Define the gas metal reservoir (nucleation source)
# Two modes available:
#   - add: add all defined metallic species
#   - decomp: precursor decomposed minus selected removed species 
if nucl_mode == 'decomp':
    # Read precursor from the input file
    prec_name = conf['nucleation']['precursor']
    X_prec = data[prec_name]
    # Read removed species from input file
    removed_species = conf['nucleation'].get('removed_species',[])
    
    # Calculate number of molecules
    N_permass = X_prec * f_P / k_B / f_T / f_rho
    Delta_N = N_permass[0] - N_permass

    # Recalculate the particle metal gas pool
    f_X[metal_idx] = Delta_N * f_rho * f_T * k_B / f_P
    for item in removed_species:
        spec = item['name']
        fac = item['factor']
        print(spec+' removed from iron concentration')
        col_name = "X_" + spec
        if col_name not in data.dtype.names:         # Check if the species exists in the CSV cantera file
            raise ValueError(f"{col_name} not found in input file")
        remove = data[col_name] * fac
        f_X[metal_idx] -= remove
        f_X[metal_idx] = np.clip(f_X[metal_idx],0.0,None)

elif nucl_mode == 'add':
    # Read added species from input file
    added_species = conf['nucleation'].get('added_species',[])
    
    # Create temp metal array
    f_X_metal = np.zeros_like(f_z)

    for item in added_species:
        spec = item['name']
        fac = item['factor']
        col_name = "X_" + spec  # column name in CSV

        if col_name not in data.dtype.names:         # Check if the species exists in the CSV cantera file
            raise ValueError(f"{col_name} not found in input file")
        if spec in cluster_names:                    # collides as itself (pool_collisions: clusters)
            print(f"{spec} collides as a cluster of {fac} Fe atoms")
            continue

        print(f"{spec} added to the iron concentration")

        f_X_metal += data[col_name] * fac

    f_X[metal_idx] = f_X_metal

# Collision partners that make up the gas Fe pool, and the Fe atoms each carries (for the depletion)
pool_idx = [metal_idx] + [s for s in range(n_species) if SOI[s].name in cluster_names]
pool_w   = np.array([1.0 if s == metal_idx else SOI[s].addFE for s in pool_idx])

# Initialise vectors for thermo species data (taken usually from Cantera)
W_g     = np.zeros(n_species)       # molar weight
M_g     = np.zeros(n_species)       # molecule weight    
s_g     = np.zeros(n_species)       # sigma (transport diameter)
geo_g   = [None]*n_species          # molecule geometry
rel_g   = np.zeros(n_species)       # rotational relaxation

# fetch SOI data from Cantera mechanism
for s in range(len(SOI)):
    s_SOI      = gas.species_index(SOI[s].name)
    W_g[s]     = gas.molecular_weights[s_SOI]
    M_g[s]     = W_g[s] / N_A * 1e-3
    s_g[s]     = gas.species(s_SOI).transport.diameter * 0.5        #WHY *0.5???? TO BE CHECKED
    geo_g[s]   = gas.species(s_SOI).transport.geometry
    rel_g[s]   = gas.species(s_SOI).transport.rotational_relaxation

# Rotational degrees of freedom of each collision partner (accommodation: rotational)
rot_dof = np.array([{'atom': 0.0, 'linear': 2.0, 'nonlinear': 3.0}[geo] for geo in geo_g])

#---------------------------------
# Particle thermodynamics
#---------------------------------
def particle_mass(nFe, nO):
    return nFe * M_g[metal_idx] + nO * M_g[oxi_idx]

def particle_radius(nFe, nO):
    pST = nO / nFe
    rho = rho_p_fe - (rho_p_fe - rho_p_fe2o3) * pST / pST_max
    return (3.0 * (particle_mass(nFe, nO) / rho) / 4.0 / PI)**(1.0/3.0)

def heat_capacity(nFe, nO):
    ''' Particle heat capacity (J/K): C_p per mass (legacy) or c_atom per atom '''
    if C_p_mode == 'atom':
        return c_atom * (nFe + nO)
    return C_pMC * particle_mass(nFe, nO)

def formation_enthalpy(nFe, nO):
    ''' Formation enthalpy of Fe_nFe O_nO at T_ref (J), relative to Fe(s) and O2(g): bulk Fe/FeO/Fe3O4/Fe2O3,
        piecewise linear in O/Fe (linear extrapolation above the last point), plus the surface energy '''
    pST = nO / nFe
    if pST <= oxide_OFe[-1]:
        hf = np.interp(pST, oxide_OFe, oxide_Hf)
    else:
        hf = oxide_Hf[-1] + (oxide_Hf[-1] - oxide_Hf[-2]) / (oxide_OFe[-1] - oxide_OFe[-2]) * (pST - oxide_OFe[-1])
    return nFe * hf + sigma_p * 4.0 * PI * particle_radius(nFe, nO)**2

gas_species = gas.species()
def h_gas(name, T):
    ''' Gas species enthalpy (J per molecule) on the formation scale of the mechanism '''
    return gas_species[gas.species_index(name)].thermo.h(T) / 1e3 / N_A

def reaction_heat(s, nFe0, nO0, nFe1, nO1, T):
    ''' Heat released into the particle by collision s that turns Fe_nFe0 O_nO0 into Fe_nFe1 O_nO1:
        enthalpy of the incident gas molecule minus the gas products minus the change of the particle
        formation enthalpy, all at the particle temperature (the molecule is accommodated beforehand) '''
    Q = h_gas(SOI[s].name, T) - sum(h_gas(p, T) for p in SOI[s].products)
    return Q - (formation_enthalpy(nFe1, nO1) - formation_enthalpy(nFe0, nO0))

if energy_model == 'thermo':
    # every reactive collision needs its gas products, and the elements must balance
    for s in range(n_species):
        if SOI[s].collision_type == 'elastic':
            continue
        if SOI[s].products is None:
            raise ValueError(f"energy.model thermo: collision {SOI[s].name} has no 'products' list")
        bal = dict(gas.species(SOI[s].name).composition)
        bal['Fe'] = bal.get('Fe', 0.0) - SOI[s].addFE
        bal['O']  = bal.get('O', 0.0)  - SOI[s].addO
        for p in SOI[s].products:
            for el, n in gas.species(p).composition.items():
                bal[el] = bal.get(el, 0.0) - n
        if any(abs(v) > 1e-9 for v in bal.values()):
            raise ValueError(f"energy.model thermo: collision {SOI[s].name} -> {SOI[s].products} "
                             f"(addFE {SOI[s].addFE}, addO {SOI[s].addO}) does not balance: {bal}")
    gas.species_index('FEO')        # evaporation leaves as FeO(g): must be in the mechanism
    # heats at 1500 K for a particle at O/Fe 0 and 1 (10 Fe atoms), for the log
    for s in range(n_species):
        if SOI[s].collision_type != 'elastic':
            q = [reaction_heat(s, 10, nO, 10 + SOI[s].addFE, nO + SOI[s].addO, 1500.0) * N_A / 1e3
                 if nO + SOI[s].addO >= 0 else float('nan') for nO in (0, 10)]
            print(f"  {SOI[s].name:5s} -> {' + '.join(SOI[s].products) or 'particle':10s} heat at 1500 K: "
                  f"{q[0]:7.1f} (O/Fe 0), {q[1]:7.1f} (O/Fe 1) kJ/mol")

# Initialise some incident gas molecules instantaneous arrays
X_g   = np.zeros(n_species)       # incident gas spec. mole fraction
n_g   = np.zeros(n_species)       # incident gas spec. number of molecules
cp_g  = np.zeros(n_species)       # incident gas spec. heat capacity

# Initialise particle-gas (pg) collision arrays
f_pg    = np.zeros(n_species)          # collision frequency
M_red   = np.zeros(n_species)          # particle-gas molecule reduced mass 

# Initialise MonteCarlo particle properties variables
M_pMC   = ni_FE_pMC * M_g[metal_idx] + ni_O_pMC * M_g[oxi_idx]  # total mass of the particle based on number of atoms
C_tot   = heat_capacity(ni_FE_pMC, ni_O_pMC)                    # particle heat capacity (J/K)
E_pMC   = C_tot * T_pMC                                         # particle internal energy
pST_pMC = ni_O_pMC/ni_FE_pMC                                    # particle stoichiometry O/FE
rho_pMC = rho_p_fe - (rho_p_fe - rho_p_fe2o3)*pST_pMC/pST_max   # stoichiometry weighted particle density
R_pMC   = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)               # particle radius

# Collision counters
n_ell = 0               # total number of elastic collisions
n_ine = 0               # total number of inelastic collisions
n_rejected = 0          # reactions rejected because the particle lacked the energy (energy model thermo)
count_ell = 0           # currently not in use, but later for reduced output

# Record computation real time arrays (after progressing by 1 mm along the centreline)
t_hist = []
z_ref = f_z[start_idx]
t_ref = time.time()
CompTime_file = open(case_base_name + '_results/CompTime.dat','w')

#---------------------------------
# Maxwell Boltzmann cum. function
#---------------------------------

def CMBD(v, m, T):
    ''' Cumulative Distribution function of the Maxwell-Boltzmann speed distribution '''
    k_B = 1.38065e-23
    a = np.sqrt(k_B*T/m)
    # expression could be simplified but is used for conformity with text books
    return erf(v/(np.sqrt(2)*a)) - np.sqrt(2/np.pi)* v* np.exp(-v**2/(2*a**2))/a
    
MBD_v   = np.zeros((n_species,MBD_points))      # CMBD x-axis (molecule velocity)
MBD_cdf = np.zeros((n_species,MBD_points))      # CMBD y-axis (cum. probability)
MBD_T   = 100                                   # CMBD temperature (if it deviates too much from current, recalc. CMBD)

#---------------------------------
# Start MC loop
#---------------------------------

z = f_z[start_idx]              # Start point
t = f_time[start_idx]           # Start time
icount = 1                      # Iteration counter
# Results file 
MC_head_str = '#time, z, Tg, Tp, Dp, Mp,S p, n_ine, n_ell, n_coll, n_FE, n_O, SOI, coll_type'
MC_file.write(MC_head_str+'\n')

# Loop start
while (z<z_max):
   
    #''''''''''''''''''''''''''''''''''''
    # Interpolate current position & flame conditions (Cantera resolution much larger than MC)
    #''''''''''''''''''''''''''''''''''''
    T_g = np.interp(t, f_time, f_T)             # Gas temp
    P_g = np.interp(t, f_time, f_P)             # Pressure
    z = np.interp(t, f_time, f_z)               # Grid position
    n_FE_seeds = np.interp(z, f_z_nucl, ni_mono)    # Seeds
    n_FE_nucl  = np.interp(z, f_z_nucl, fe_nucl)    # Fe atoms that went into the seeds when they nucleated
    
    # Set current gas state (to get correct thermo data)
    gas.TP = T_g, P_g
    
    # Update gas metal concentration (Fe depletion/coupling): Fe in the nuclei plus the growth
    # of every seed, assumed equal to the growth of the tracked particle (monodisperse)
    Fe_depl = n_FE_nucl + n_FE_seeds * max(ni_FE_pMC - ni_FE_init, 0)
    
    for s in range(len(SOI)):
        s_SOI    = gas.species_index(SOI[s].name)               # species name
        X_g[s]   = np.interp(t, f_time, f_X[s])                 # species mol. frac.
        n_g[s]   = P_g / T_g / k_B * X_g[s]                     # convert to no. of molecules
        cp_g[s]  = gas.species(s_SOI).thermo.cp(T_g) / W_g[s]   # specific heat
    # Remove the depleted Fe from the pool, every pool species by the same fraction (cannot go negative)
    n_pool = np.dot(pool_w, n_g[pool_idx])
    n_g[pool_idx] *= max(1.0 - Fe_depl / n_pool, 0.0) if n_pool > 0.0 else 0.0

    #''''''''''''''''''''''''''''''''''''
    # (re-) Compute the Maxwell-Boltznamm distribution if T_g deviates too much from MBD_T
    #''''''''''''''''''''''''''''''''''''
    if abs(T_g-MBD_T) > MBD_deltaT:
        for s in range(len(SOI)):                       # Build MB distribution for each incident species

            # Build the velocity axis (x-axis)
            v_mean = np.sqrt(3.0 * k_B * T_g / M_g[s])  # kinetic th. mean mol. speed
            v_max = v_mean * MBD_width                  # max. distribution width (speed)     
            v_inc = v_max / (len(MBD_v[s]) + 1)         # distribution (speed) increment  
            for j in range(1, len(MBD_v[s])):           # Build the distribution x axis for each MBD point
                MBD_v[s][j] = MBD_v[s][j-1] + v_inc
            # Build the probability axis (y-axis)
            MBD_cdf[s] = CMBD(MBD_v[s], M_g[s], T_g) 
        
        # Update the temperature for which the CMBD was calculated
        MBD_T = T_g                                     
        
    #''''''''''''''''''''''''''''''''''''
    # kMC algorithm: collision frequencies and timestepping
    #''''''''''''''''''''''''''''''''''''
    for s in range(len(SOI)):
        M_red[s] = (M_pMC * M_g[s]) / (M_pMC + M_g[s])    # Particle-gas molec. reduced mass
        f_pg[s]   = n_g[s] * PI * (R_pMC + s_g[s])**2 * (8.0*k_B*T_g/PI/M_red[s])**0.5   # species collision frequency
    f_cum = sum(f_pg)                                   # Cumulative collision frequency (of any species molecule)        
    dt_av = 1.0/f_cum                                   # Collision characteristic time (average)
    dt = -np.log(max(random(), 1.0e-7)) * dt_av         # MC time step (derived from Poisson distribution)

    # computed averaged collision event: how many theoretical collision events of each species would happen within current timestep?
    for s in range(len(SOI)):
        SOI[s].coll_comp = SOI[s].coll_comp + dt*f_pg[s]

    #''''''''''''''''''''''''''''''''''''
    # kMC algorithm: determine the collision partner (random process)
    #''''''''''''''''''''''''''''''''''''
    rnd = random()
    prob = 0.
    for s in range(len(SOI)):
        prob += f_pg[s]*dt_av
        if rnd < prob:          # if rnd smaller than cumulative prob => select species
            break
    
    # actual collision event with species s: increase the count
    SOI[s].coll_count = SOI[s].coll_count + 1
    
    #''''''''''''''''''''''''''''''''''''
    # Compute the kinetic energy of incident gas molecule sampled from Maxwell-Boltzmann distribution (random process)
    #''''''''''''''''''''''''''''''''''''
    v_gm = interp(MBD_cdf[s], MBD_v[s])(random())            # gas molecule velocity sampled from MBD
    E_gm = 0.5 * M_g[s] * v_gm**2                       # gas molecule kinetic energy
    T_gm = M_g[s] * v_gm**2 / 3.0 / k_B                 # convert to gas molecule temperature
    
    #''''''''''''''''''''''''''''''''''''
    # Single particle just before collision
    #''''''''''''''''''''''''''''''''''''
    # Particle stoichiometry ratio: 0: metal only, 1: fully oxidised
    pST_pMC = ni_O_pMC/ni_FE_pMC
    pST_rat = pST_pMC / pST_max
    # Save particle temperature before the collision and potential reaction (this temp. will be considered for Arrh. constants)
    Tbefore_pMC = T_pMC
    
    #''''''''''''''''''''''''''''''''''''
    # Single particle - gas molecule collision
    #''''''''''''''''''''''''''''''''''''
    if accom_model == 'rotational':
        # translation: 2k per collision (flux-weighted), sampled molecule speed; rotation: k/2 per DoF at T_g
        E_pMC += -k_B*(2.0*(T_pMC - T_gm) + 0.5*rot_dof[s]*(T_pMC - T_g)) * SOI[s].accommod
    else:
        E_pMC += -(4+SOI[s].shape)*0.5*k_B*(T_pMC - T_gm) * SOI[s].accommod  # Particle energy change (equilibration with gas molecule)
    T_pMC = E_pMC / C_tot                                                   # Updated particle temperature
 
    #''''''''''''''''''''''''''''''''''''
    # Determine collision partner at the particle surface (random process)
    #''''''''''''''''''''''''''''''''''''
    if random() < (SOI[s].sc1 + SOI[s].sc2*pST_rat):        # True: matching reaction partner; else, elastic collision
        
        #''''''''''''''''''''''''''''''''''''
        # Again MBD for the gas molecule (only applicable if stoichiometry condition for reactive collision is met) (random process) 
        #''''''''''''''''''''''''''''''''''''
        v_mean = np.sqrt(3.0 * k_B * T_pMC / M_g[s])
        v_max = v_mean * MBD_width
        v_arr = np.linspace(0.0,v_max,num=MBD_points)
        
        cdf_arr = CMBD(v_arr, M_g[s], T_pMC) 

        v_cur = interp(cdf_arr, v_arr)(random())
        T_cur = M_g[s] * v_cur**2 / 3.0 / k_B

        # Energy model thermo: heat of this reaction, and the activation temperature it needs
        T_a_eff, energy_ok = SOI[s].T_a, True
        if energy_model == 'thermo':
            nFe1, nO1 = ni_FE_pMC + SOI[s].addFE, ni_O_pMC + SOI[s].addO
            Q_r = reaction_heat(s, ni_FE_pMC, ni_O_pMC, nFe1, nO1, T_pMC)
            if endo_barrier:                        # detailed balance: barrier >= endothermicity
                T_a_eff = max(T_a_eff, -Q_r / k_B)
            # the particle must hold the energy an endothermic reaction takes
            energy_ok = E_pMC + Q_r + (heat_capacity(nFe1, nO1) - C_tot)*T_ref > 0.0

        #''''''''''''''''''''''''''''''''''''
        # Potential inelastic collision (if molecule temperature > activation temperature)
        #''''''''''''''''''''''''''''''''''''
        if T_cur > T_a_eff and not energy_ok:
            n_rejected += 1                         # energetically impossible: counted as elastic below
        if (T_cur > T_a_eff and energy_ok):         # else, elastic col.
            print(f'Part. temp:  {T_pMC:6.1f}')                   
            print(f'Molec. temp: {T_cur:6.1f}')
            nFe0, nO0, C0 = ni_FE_pMC, ni_O_pMC, C_tot  # particle before the reaction
            ni_FE_pMC += SOI[s].addFE               # add metal atoms
            ni_O_pMC  += SOI[s].addO                # add oxygen atoms
            star = SOI[s].star                      # collision type for output    
            n_ine += 1                              # inelastic coll. increase
            count_ell = 0   
            n_coll = n_ine+n_ell
            M_pMC  = ni_FE_pMC * M_g[metal_idx] + ni_O_pMC * M_g[oxi_idx]   # compute new mass of particle
            pST_pMC = ni_O_pMC/ni_FE_pMC                                    # compute new particle stoichiometry    
            rho_pMC = rho_p_fe - (rho_p_fe - rho_p_fe2o3)*pST_pMC/pST_max   # compute new particle density
            R_pMC = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)                 # compute new particle radius
            C_tot = heat_capacity(ni_FE_pMC, ni_O_pMC)                      # new particle heat capacity
            if energy_model == 'thermo':
                # C'(T'-T_ref) = C(T-T_ref) + Q: the atoms keep their sensible energy, Q from enthalpies
                E_pMC += Q_r + (C_tot - C0)*T_ref
            else:
                if keep_T:
                    E_pMC *= C_tot / C0                                     # added/removed atoms at T_p
                E_pMC += SOI[s].get_energy(pST_rat, pST_max)                # compute new particle energy (depending on the selected mode)
            T_pMC = E_pMC / C_tot                                           # compute new particle temperature
            # output
            outstr = f"{t:1.8e}, {z:1.8e}, {T_g:6.1f}, {T_pMC:6.1f}, {R_pMC*2:1.5e}, {M_pMC:1.5e}, {pST_pMC:4.3f}, {n_ine:6d}, {n_ell:6d}, {n_coll:6d}, {ni_FE_pMC:5d}, {ni_O_pMC:5d}, {SOI[s].name:3s}, {star:3s}, {Tbefore_pMC:6.1f}"
            print(outstr)
            MC_file.write(outstr+'\n')
        
        #''''''''''''''''''''''''''''''''''''
        # Else, elastic collision (activation energy not met)
        #''''''''''''''''''''''''''''''''''''
        else:
            n_ell += 1
            n_coll = n_ine+n_ell
            count_ell += 1
            star = 'el'
            # this part is actually not needed anymore, as after the second MDB roll we have plenty of reactive reactions at all stages
            if count_ell == 200:
                outstr = f"{t:1.8e}, {z:1.8e}, {T_g:6.1f}, {T_pMC:6.1f}, {R_pMC*2:1.5e}, {M_pMC:1.5e}, {pST_pMC:4.3f}, {n_ine:6d}, {n_ell:6d}, {n_coll:6d}, {ni_FE_pMC:5d}, {ni_O_pMC:5d}, {SOI[s].name:3s}, {star:3s}, {Tbefore_pMC:6.1f}"
                count_ell = 0
                print(outstr)
                MC_file.write(outstr+'\n')
    
    #''''''''''''''''''''''''''''''''''''
    # Else, elastic collision (collision partner not matching reaction criteria)
    #''''''''''''''''''''''''''''''''''''
    else:
        n_ell += 1
        n_coll = n_ine+n_ell
        count_ell += 1
        star = 'el'
        # this part is actually not needed anymore, as after the second MDB roll we have plenty of reactive reactions at all stages
        if count_ell == 200:
            outstr = f"{t:1.8e}, {z:1.8e}, {T_g:6.1f}, {T_pMC:6.1f}, {R_pMC*2:1.5e}, {M_pMC:1.5e}, {pST_pMC:4.3f}, {n_ine:6d}, {n_ell:6d}, {n_coll:6d}, {ni_FE_pMC:5d}, {ni_O_pMC:5d}, {SOI[s].name:3s}, {star:3s}, {Tbefore_pMC:6.1f}"
            count_ell = 0
            print(outstr)
            MC_file.write(outstr+'\n')
    
    #''''''''''''''''''''''''''''''''''''
    # Evaporation process (if particle is hot enough and has enough material to evaporate)
    #''''''''''''''''''''''''''''''''''''
    if (ni_O_pMC > 5 and ni_FE_pMC > 5):
        T_pMC = E_pMC / C_tot
        ndot_FEO = A_evap * mt.exp(-T_Aevap/T_pMC) * N_A * 4.0*PI*R_pMC**2.0 * Evap_relax
        if evap_sampling == 'poisson':
            n_FEO = np.random.poisson(ndot_FEO * dt)    # events in dt (the rate at the start of dt)
        else:
            n_FEO = mt.trunc(ndot_FEO * dt)
        # loosing Fe and O one by one until particle is too cold
        while (n_FEO>0 and ni_O_pMC > 8 and ni_FE_pMC > 8):
            print(E_pMC/C_tot, ndot_FEO * dt, n_FEO)
            nFe0, nO0, C0 = ni_FE_pMC, ni_O_pMC, C_tot
            if energy_model == 'thermo':
                # FeO(g) leaves at T_p: minus its enthalpy, minus the change of the particle formation enthalpy
                dE_ev = (-h_gas('FEO', T_pMC) - (formation_enthalpy(nFe0-1, nO0-1) - formation_enthalpy(nFe0, nO0))
                         + (heat_capacity(nFe0-1, nO0-1) - C0)*T_ref)
                if E_pMC + dE_ev <= 0.0:     # not enough energy left to evaporate another FeO
                    break
            ni_O_pMC  -= 1   # loosing FE+O atoms
            ni_FE_pMC -= 1
            star = 'ev'
            M_pMC  = ni_FE_pMC * M_g[metal_idx] + ni_O_pMC * M_g[oxi_idx] # compute new mass of particle
            pST_pMC = ni_O_pMC / ni_FE_pMC
            rho_pMC = rho_p_fe - (rho_p_fe - rho_p_fe2o3)*pST_pMC/pST_max
            R_pMC = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)
            C_tot = heat_capacity(ni_FE_pMC, ni_O_pMC)
            if energy_model == 'thermo':
                E_pMC += dE_ev
                T_pMC = E_pMC / C_tot
            else:
                if keep_T:
                    E_pMC *= C_tot / C0
                E_pMC += H_evap        # loosing a lot of heat
                T_pMC = max(T_g, E_pMC/C_tot)
            outstr = f"{t:1.8e}, {z:1.8e}, {T_g:6.1f}, {T_pMC:6.1f}, {R_pMC*2:1.5e}, {M_pMC:1.5e}, {pST_pMC:4.3f}, {n_ine:6d}, {n_ell:6d}, {n_coll:6d}, {ni_FE_pMC:5d}, {ni_O_pMC:5d}, {SOI[s].name:3s}, {star:3s}, {Tbefore_pMC:6.1f}"
            print(outstr)
            MC_file.write(outstr+'\n')
            if evap_sampling == 'poisson':
                n_FEO -= 1
            else:
                ndot_FEO = A_evap * mt.exp(-T_Aevap/T_pMC) * N_A * 4.0*PI* R_pMC**2.0 * Evap_relax
                n_FEO = mt.trunc(ndot_FEO * dt)
    
    # Radiation losses/gain according to Landstroem et al. (2005) https://doi.org/10.1007/s00339-005-3284-3
    # But at least, they are integrated at the end of the large dt
    dErdt_R =  -4.0*PI*(R_pMC)**2 * epsilon_p * SBp * (T_pMC-T_g)**5
    E_pMC +=  dErdt_R * dt

    icount +=1

    # record computation time after progressing by 1 mm forward
    if z >= z_ref+0.001:
        z_ref = z
        time_elapsed = time.time() - t_ref
        CompTime_file.write(f"{time_elapsed:1.8e}"+'\n')
        t_hist.append(time_elapsed)
        t_ref = time.time()

    t += dt
    if (ni_FE_pMC < 6) or (t > t_max):
        print('# particle burned or evaporated or time up - finalized')
        MC_file.close()
        CompTime_file.close()
        print(f'reactions rejected for lack of particle energy: {n_rejected}')
        print('computed vs counted collisions')
        for s in range(len(SOI)):
            print(int(SOI[s].coll_comp), SOI[s].coll_count)
        exit()

print(f'reactions rejected for lack of particle energy: {n_rejected}')
print('computed vs counted collisions')
for s in range(len(SOI)):
    print(int(SOI[s].coll_comp), SOI[s].coll_count)
print('# maximum number of iterations reached')
MC_file.close()
CompTime_file.close()

