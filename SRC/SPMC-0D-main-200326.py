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
# Particle density: linear (legacy): rho_fe -> rho_fe2o3 linear in O/Fe up to pST_max;
# liquid: well-mixed liquid, molar volume per Fe atom interpolated between the liquid compounds of rho_liquid
dens_model  = str(conf['particle']['material'].get('density_model', 'linear'))
liq_conf    = conf['particle']['material'].get('rho_liquid') or {}
liq_OFe     = np.array(liq_conf.get('OFe', [0.0, 1.0, 1.5]), dtype=float)           # Fe, FeO, Fe2O3
liq_rho     = np.array(liq_conf.get('rho', [7000.0, 4600.0, 4200.0]), dtype=float)  # kg/m3
if dens_model not in ('linear', 'liquid'):
    raise ValueError(f"particle.material.density_model: '{dens_model}' is not one of ('linear', 'liquid')")
if len(liq_OFe) != len(liq_rho) or len(liq_OFe) < 2 or liq_OFe[0] != 0.0 or np.any(np.diff(liq_OFe) <= 0):
    raise ValueError("particle.material.rho_liquid: OFe must start at 0, increase, and match rho in length")
M_Fe_mol, M_O_mol = 55.845e-3, 15.999e-3                                             # kg/mol
liq_V       = (M_Fe_mol + liq_OFe*M_O_mol) / liq_rho                                 # m3 per mol of Fe

def liquid_density(pST):
    ''' density of the liquid Fe-O mixture at O/Fe = pST: molar volume per Fe atom linear between the
        compounds of rho_liquid (ideal mixing), linearly extrapolated above the last point '''
    if pST <= liq_OFe[-1]:
        V = np.interp(pST, liq_OFe, liq_V)
    else:
        V = liq_V[-1] + (liq_V[-1] - liq_V[-2]) / (liq_OFe[-1] - liq_OFe[-2]) * (pST - liq_OFe[-1])
    return (M_Fe_mol + pST*M_O_mol) / V

def particle_density(pST):
    if dens_model == 'liquid':
        return liquid_density(pST)
    return rho_p_fe - (rho_p_fe - rho_p_fe2o3)*pST/pST_max
C_pMC       = float(conf['particle']['material']['C_p'])       # particle specific heat capacity (J/kg/K, C_p_mode mass)
C_p_mode    = str(conf['particle']['material'].get('C_p_mode', 'mass'))      # mass: C_p*M, atom: c_atom*k_B per atom
c_atom      = float(conf['particle']['material'].get('c_atom', 3.0)) * k_B   # heat capacity per atom (J/K)
epsilon_p   = float(conf['particle']['material']['epsilon_p']) # particle emissivity

# Gas metal reservoir properties (nucleation properties)
nucl_mode   = str(conf['nucleation']['mode'])
pool_coll   = str(conf['nucleation'].get('pool_collisions', 'monomer'))  # monomer: pool collides as Fe atoms, clusters: each FEk collides itself
# Coagulation closure (one-way, monodisperse): seeds per mass phi from the estimate, minus coagulation at the
# tracked particle's size; Fe in particles per mass psi = nucleated Fe + phi * growth of the tracked particle.
# The tracked particle merges with an identical one at rate beta*N/2 (its expected size then follows Fe/N).
coag_conf  = conf['nucleation'].get('coagulation') or {}
coag_on    = bool(coag_conf.get('enabled', False))
coag_enh   = float(coag_conf.get('enhancement', 1.0))         # kernel enhancement (van der Waals etc.); 0: integral depletion only
coag_mode  = str(coag_conf.get('mode', 'mean'))               # mean: the particle takes in beta*N/2*dt of itself per step
                                                              #       (expected growth, Fe and O carried as fractions);
                                                              # stochastic: it doubles at rate beta*N/2 (large run-to-run spread)
if coag_mode not in ('mean', 'stochastic'):
    raise ValueError(f"nucleation.coagulation.mode: '{coag_mode}' is not one of ('mean', 'stochastic')")
# Remaining variables read further in the code

# Evaporation parameters
H_evap     = float(conf['evaporation']['H_evap']) / N_A        # thermal dissociation of Fe and O expressed as an Arrhenius fit to literature values
A_evap     = float(conf['evaporation']['A_evap'])              # Arrhenius fit preexponential factor
T_Aevap    = float(conf['evaporation']['T_Aevap'])             # Arrhenius fit activation temperature
Evap_relax = float(conf['evaporation']['relax'])               # evaporation relaxation factor
evap_sampling = str(conf['evaporation'].get('sampling', 'trunc'))  # trunc: int(ndot*dt) events (legacy), poisson: Poisson draw
evap_model = str(conf['evaporation'].get('model', 'empirical'))  # empirical: Arrhenius fit (legacy), hk: Hertz-Knudsen + Kelvin
# Hertz-Knudsen (as on the evap branch): Fe(g) from liquid Fe, FeO(g) from liquid FeO, weighted by the surface
# fraction (well-mixed particle: 1-x and x, x = min(O/Fe, 1)); p_sat from G(gas, mechanism) - G(liquid, NASA7 below)
hk_conf     = conf['evaporation'].get('hk') or {}
hk_alpha    = float(hk_conf.get('alpha', 1.0))                 # evaporation coefficient (-)
kelvin_mode = str(hk_conf.get('kelvin_mode', 'tolman'))        # cap: classical Kelvin at max(d_p, d_min); tolman: Khrabry et al. 2025 (Fe)
d_min_K     = float(hk_conf.get('d_min_kelvin', 1.0e-9))       # m, classical Kelvin factor evaluated at max(d_p, d_min)
tol_a, tol_b = float(hk_conf.get('tolman_a', -0.0021)), float(hk_conf.get('tolman_b', 5.46))  # N/m/K, N/m (MD fit)
tol_Tmin, tol_Tmax = float(hk_conf.get('tolman_Tmin', 1600.0)), float(hk_conf.get('tolman_Tmax', 2400.0))  # K, fit range
hk_spec = []                    # (gas name, sigma0 N/m, dsigma/dT N/m/K, T_sigma K, rho_liquid kg/m3, NASA7 [a1, a6, a7] const. C_p)
# (liquid densities by default from particle.material.rho_liquid at O/Fe 0 and 1; a 'rho' given here overrides)
for key, gname, dflt in (('Fe',  'FE',  dict(sigma=[1.92, -3.97e-4, 1811.0], rho=liquid_density(0.0), nasa_liquid=[5.53538332, -1274.28941, -29.4772271])),
                         ('FeO', 'FEO', dict(sigma=[0.585, 0.0, 1650.0],      rho=liquid_density(1.0), nasa_liquid=[8.2022482, -3.3848615e4, -40.079129]))):
    c = dict(dflt, **(hk_conf.get(key) or {}))
    hk_spec.append((gname, *[float(v) for v in c['sigma']], float(c['rho']), [float(v) for v in c['nasa_liquid']]))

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
# Melting (thermo only): equilibrium melting at T_m with latent heat L, both bulk values (per Fe atom, vs O/Fe)
# scaled by (1 - d0/d) for the particle diameter d (no transition at d <= d0); molten fraction follows from the energy
pc_conf  = en_conf.get('phase_change') or {}
melt_on  = bool(pc_conf.get('enabled', False))
melt_OFe = np.array(pc_conf.get('OFe', [0.0, 1.0, 4.0/3.0, 1.5]), dtype=float)
melt_Tm  = np.array(pc_conf.get('T_m', [1811.0, 1650.0, 1870.0, 1870.0]), dtype=float)          # K
melt_L   = np.array(pc_conf.get('L', [13.81, 24.06, 46.02, 46.02]), dtype=float) * 1e3 / N_A    # J per Fe atom
melt_d0  = float(pc_conf.get('d0', 0.6e-9))                                                    # m
if melt_on and energy_model != 'thermo':
    raise ValueError("energy.phase_change needs energy.model: thermo")
if len(melt_OFe) != len(melt_Tm) or len(melt_OFe) != len(melt_L) or melt_OFe[0] != 0.0 or np.any(np.diff(melt_OFe) <= 0):
    raise ValueError("energy.phase_change: OFe must start at 0, increase, and match T_m and L in length")
for key, val, ok in (('energy.model', energy_model, ('legacy', 'thermo')),
                     ('energy.accommodation', accom_model, ('legacy', 'rotational')),
                     ('particle.material.C_p_mode', C_p_mode, ('mass', 'atom')),
                     ('nucleation.pool_collisions', pool_coll, ('monomer', 'clusters')),
                     ('evaporation.sampling', evap_sampling, ('trunc', 'poisson')),
                     ('evaporation.model', evap_model, ('empirical', 'hk')),
                     ('evaporation.hk.kelvin_mode', kelvin_mode, ('cap', 'tolman'))):
    if val not in ok:
        raise ValueError(f"{key}: '{val}' is not one of {ok}")
if len(oxide_OFe) != len(oxide_Hf) or len(oxide_OFe) < 2 or np.any(np.diff(oxide_OFe) <= 0) or oxide_OFe[0] != 0.0:
    raise ValueError("energy.oxide_OFe must start at 0, increase, and match energy.oxide_Hf in length")
print(f"Particle density: {dens_model}" + (f" (liquid {', '.join(f'O/Fe {o:g}: {r:.0f}' for o, r in zip(liq_OFe, liq_rho))} kg/m3)"
      if dens_model == 'liquid' else f" ({rho_p_fe:.0f} -> {rho_p_fe2o3:.0f} kg/m3)") + f"; evaporation liquids: Fe {hk_spec[0][4]:.0f}, FeO {hk_spec[1][4]:.0f} kg/m3")
print(f"Energy model: {energy_model}, accommodation: {accom_model}, C_p: {C_p_mode}, "
      f"pool collisions: {pool_coll}, evaporation: {evap_model}"
      + (f" (alpha {hk_alpha}, Kelvin {kelvin_mode})" if evap_model == 'hk' else f" (sampling {evap_sampling})")
      + (f", phase change (d0 {melt_d0*1e9:g} nm)" if melt_on else ""))

# Collision parameters and definitions
class proto_SOI:        # Define the collision/reaction class
    def __init__(self, name, shape, T_a, Hr, collision_type, star, addO, addFE, sc1, sc2, energy_mode="standard", Hr_surplus=0.0, accommod=1.0, products=None, share=1.0):
        self.name = name
        # gas products (energy model thermo): 'H2O', or 'H2:0.5' for a fractional amount per collision
        self.products, self.product_coef = None, None
        if products is not None:
            self.products = [str(p).split(':')[0].strip() for p in products]
            self.product_coef = [float(str(p).split(':')[1]) if ':' in str(p) else 1.0 for p in products]
        self.share = share          # fraction of this species' collisions that go to this entry (e.g. H: reduction / recombination)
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
    elif c["collision_type"] == "recomb":      # surface recombination: no composition change, any surface site
        sc1, sc2 = 1, 0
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
            products=c.get('products'),
            share=float(c.get('share', 1.0))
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
# (the metal entry, which may hold lumped species, plus every other partner whose molecule carries Fe:
#  FEk clusters, FeO, FeOH, Fe(OH)2 ...); all are depleted by the same fraction
pool_idx, pool_w = [], []
for s in range(n_species):
    nfe = 1.0 if s == metal_idx else gas.species(SOI[s].name).composition.get('Fe', 0.0)
    if nfe > 0.0 and s not in pool_idx and SOI[s].name.upper() not in [SOI[i].name.upper() for i in pool_idx]:
        pool_idx.append(s); pool_w.append(nfe)
pool_w = np.array(pool_w)
print('Fe pool (depleted together): ' + ', '.join(f"{SOI[s].name} (x{w:g})" for s, w in zip(pool_idx, pool_w)))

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
    rho = particle_density(pST)
    return (3.0 * (particle_mass(nFe, nO) / rho) / 4.0 / PI)**(1.0/3.0)

def heat_capacity(nFe, nO):
    ''' Particle heat capacity (J/K): C_p per mass (legacy) or c_atom per atom '''
    if C_p_mode == 'atom':
        return c_atom * (nFe + nO)
    return C_pMC * particle_mass(nFe, nO)

def melt_state(nFe, nO):
    ''' melting temperature (K) and latent heat of the whole particle (J): bulk values at its O/Fe
        (flat beyond the table), scaled by (1 - d0/d); (0, 0) without phase change '''
    if not melt_on:
        return 0.0, 0.0
    pST = nO / nFe
    fac = max(0.0, 1.0 - melt_d0 / (2.0*particle_radius(nFe, nO)))
    return np.interp(pST, melt_OFe, melt_Tm) * fac, nFe * np.interp(pST, melt_OFe, melt_L) * fac

def temperature(E, nFe, nO, C):
    ''' particle temperature from its energy E = C T + f Lam (f: molten fraction): solid below C T_m,
        T = T_m while melting, liquid above C T_m + Lam '''
    if melt_on:
        Tm, Lam = melt_state(nFe, nO)
        if Lam > 0.0 and E > C*Tm:
            return Tm if E < C*Tm + Lam else (E - Lam) / C
    return E / C

def molten_fraction(E, nFe, nO, C):
    Tm, Lam = melt_state(nFe, nO)
    if Lam <= 0.0:
        return 1.0                      # no transition (too small, or phase change off): liquid
    return min(max((E - C*Tm) / Lam, 0.0), 1.0)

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
    Q = h_gas(SOI[s].name, T) - sum(c*h_gas(p, T) for p, c in zip(SOI[s].products, SOI[s].product_coef))
    return Q - (formation_enthalpy(nFe1, nO1) - formation_enthalpy(nFe0, nO0))

# Hertz-Knudsen evaporation of Fe(g) and FeO(g)
hk_mass = [gas.molecular_weights[gas.species_index(sp[0])] * 1e-3 / N_A for sp in hk_spec]   # kg per molecule

def hk_liquid_gh(nasa, T):
    ''' liquid enthalpy and Gibbs energy (J per molecule) from constant-C_p NASA7 [a1, a6, a7] '''
    a1, a6, a7 = nasa
    h = k_B * (a1*T + a6)
    return h, h - T * k_B * (a1*mt.log(T) + a7)

def kelvin_tolman(T, R, sig, m, rho):
    ''' discrete Kelvin factor with the Tolman-corrected surface tension (Khrabry et al. 2025, Eq. 7, 15-17, Fe MD fit) '''
    Tt  = min(max(T, tol_Tmin), tol_Tmax)
    dr  = (tol_a*Tt + tol_b) / (-0.00152*Tt + 4.54)            # delta_T / r_W
    r_W = (3.0*m / (4.0*PI*rho))**(1.0/3.0)                    # Wigner-Seitz radius (m)
    i   = max((R / r_W)**3, 2.0)                               # atoms of a pure particle of this radius
    Es  = lambda n: sig/(1.0 + 2.0*dr*n**(-1.0/3.0)) * 4.0*PI*r_W**2 * (n**(2.0/3.0) - 1.0)
    return mt.exp((Es(i) - Es(i-1.0)) / (k_B*T))

def hk_rates(T, R, nFe, nO):
    ''' gross evaporation rates (1/s) of Fe(g) and FeO(g); the reverse (condensation) is the sticking collision '''
    T = min(max(T, 1000.0), 5000.0)                            # range of the NASA fits
    x = min(nO / nFe, 1.0)                                     # FeO fraction of the (well-mixed) surface
    rates = []
    for w, (gname, s0, ds, Ts, rho, nasa), m in zip((1.0 - x, x), hk_spec, hk_mass):
        th = gas_species[gas.species_index(gname)].thermo
        g_gas = (th.h(T) - T*th.s(T)) / 1e3 / N_A
        p_sat = th.reference_pressure * mt.exp(-(g_gas - hk_liquid_gh(nasa, T)[1]) / (k_B*T))
        sig = s0 + ds*(T - Ts)                                 # flat-surface tension (N/m)
        if kelvin_mode == 'tolman' and gname == 'FE':
            K = kelvin_tolman(T, R, sig, m, rho)
        else:
            K = mt.exp(4.0*sig*(m/rho) / (max(2.0*R, d_min_K)*k_B*T))
        rates.append(w * hk_alpha * p_sat * K / mt.sqrt(2.0*PI*m*k_B*T) * 4.0*PI*R**2)
    return rates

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
        for p, cf in zip(SOI[s].products, SOI[s].product_coef):
            for el, n in gas.species(p).composition.items():
                bal[el] = bal.get(el, 0.0) - cf*n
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
if melt_on and T_pMC > melt_state(ni_FE_pMC, ni_O_pMC)[0]:      # starts molten above its melting point
    E_pMC += melt_state(ni_FE_pMC, ni_O_pMC)[1]
pST_pMC = ni_O_pMC/ni_FE_pMC                                    # particle stoichiometry O/FE
rho_pMC = particle_density(pST_pMC)   # stoichiometry weighted particle density
R_pMC   = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)               # particle radius

# Collision counters
n_ell = 0               # total number of elastic collisions
n_ine = 0               # total number of inelastic collisions
n_coll = 0              # total number of collisions
n_rejected = 0          # reactions rejected because the particle lacked the energy (energy model thermo)
phi = psi = None        # coagulation closure: seeds and Fe atoms in particles, per kg of gas
phi_src_max = psi_src_max = 0.0
nFe_last = None
n_coag = 0
acc_Fe = acc_O = 0.0    # coagulation (mean): Fe and O atoms taken in from other particles, not yet whole
dt_last = 0.0           # previous MC time step (coagulation)
t_phase = [0.0, 0.0, 0.0]   # time solid, melting (at T_m), liquid (phase change)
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
    
    
    # Update gas metal concentration (Fe depletion/coupling): Fe in the nuclei plus the growth
    # of every seed, assumed equal to the growth of the tracked particle (monodisperse)
    Fe_depl = n_FE_nucl + n_FE_seeds * max(ni_FE_pMC - ni_FE_init, 0)
    if coag_on:
        rho_g = np.interp(t, f_time, f_rho)
        if phi is None:
            phi, psi = n_FE_seeds / rho_g, n_FE_nucl / rho_g
            phi_src_max, psi_src_max = phi, psi
        else:
            psi = max(psi + phi * (ni_FE_pMC - nFe_last), 0.0)         # growth (or loss) of every existing particle
            d_phi = max(n_FE_seeds / rho_g - phi_src_max, 0.0)         # new seeds and the Fe they took
            d_psi = max(n_FE_nucl / rho_g - psi_src_max, 0.0)
            phi_src_max += d_phi; psi_src_max += d_psi
            phi += d_phi; psi += d_psi
        N_p = phi * rho_g
        if coag_enh > 0.0 and N_p > 0.0:
            beta = coag_enh * 4.0*PI*R_pMC**2 * mt.sqrt(16.0*k_B*T_g / (PI*M_pMC))   # free-molecular, equal spheres
            # the tracked particle merges with an identical one (before this step's collision)
            g = 0.5*beta*N_p*dt_last                                    # expected relative growth by coagulation
            if coag_mode == 'mean':
                acc_Fe += g*ni_FE_pMC; acc_O += g*ni_O_pMC
                dFe = int(acc_Fe)
                dO  = int(acc_O) if dFe > 0 else 0                      # O comes in with its Fe (whole atoms)
            else:
                dFe, dO = (ni_FE_pMC, ni_O_pMC) if random() < 1.0 - mt.exp(-g) else (0, 0)
            if ni_FE_pMC < 100000 and dFe > 0:
                if coag_mode == 'mean':
                    acc_Fe -= dFe; acc_O -= dO
                nFe0, nO0, C0 = ni_FE_pMC, ni_O_pMC, C_tot
                f0, Lam0 = (molten_fraction(E_pMC, nFe0, nO0, C0), melt_state(nFe0, nO0)[1]) if melt_on else (0.0, 0.0)
                ni_FE_pMC, ni_O_pMC = nFe0 + dFe, nO0 + dO
                M_pMC  = ni_FE_pMC * M_g[metal_idx] + ni_O_pMC * M_g[oxi_idx]
                pST_pMC = ni_O_pMC / ni_FE_pMC
                rho_pMC = particle_density(pST_pMC)
                R_pMC = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)
                C_tot = heat_capacity(ni_FE_pMC, ni_O_pMC)
                # the matter taken in comes from particles at the same temperature: its sensible energy C*T
                E_pMC += (C_tot - C0) * T_pMC
                if melt_on:                                             # ... and the same molten fraction
                    E_pMC += f0 * (melt_state(ni_FE_pMC, ni_O_pMC)[1] - Lam0)
                if energy_model == 'thermo':                            # formation enthalpy released on coalescence
                    # (other particle(s) of the same composition; surface energy if sigma_p > 0)
                    E_pMC += formation_enthalpy(dFe, dO) + formation_enthalpy(nFe0, nO0) - formation_enthalpy(ni_FE_pMC, ni_O_pMC)
                T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)
                n_coag += 1
                outstr = f"{t:1.8e}, {z:1.8e}, {T_g:6.1f}, {T_pMC:6.1f}, {R_pMC*2:1.5e}, {M_pMC:1.5e}, {pST_pMC:4.3f}, {n_ine:6d}, {n_ell:6d}, {n_coll:6d}, {ni_FE_pMC:5d}, {ni_O_pMC:5d}, {'PP':3s}, {'cg':3s}, {T_pMC:6.1f}"
                print(outstr)
                MC_file.write(outstr+'\n')
            phi = phi / (1.0 + 0.5*beta*phi*rho_g*dt_last)              # dN/dt = -beta N^2 / 2 (implicit)
            N_p = phi * rho_g
        nFe_last = ni_FE_pMC
        Fe_depl = psi * rho_g
    
    for s in range(len(SOI)):
        X_g[s]   = np.interp(t, f_time, f_X[s])                 # species mol. frac.
        n_g[s]   = P_g / T_g / k_B * X_g[s]                     # convert to no. of molecules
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
        f_pg[s]   = SOI[s].share * n_g[s] * PI * (R_pMC + s_g[s])**2 * (8.0*k_B*T_g/PI/M_red[s])**0.5   # species collision frequency
    f_cum = sum(f_pg)                                   # Cumulative collision frequency (of any species molecule)        
    dt_av = 1.0/f_cum                                   # Collision characteristic time (average)
    dt = -np.log(max(random(), 1.0e-7)) * dt_av         # MC time step (derived from Poisson distribution)
    dt_last = dt                                        # coagulation acts over the previous step at the next one
    if melt_on:
        fm = molten_fraction(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)
        t_phase[0 if fm <= 0.0 else (2 if fm >= 1.0 else 1)] += dt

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
    T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)                                                   # Updated particle temperature
 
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
                # the test T_cur > T_a means E = 1.5 k_B T_cur > 1.5 k_B T_a, so the energy barrier is 1.5 k_B T_a
                T_a_eff = max(T_a_eff, -Q_r / (1.5*k_B))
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
            rho_pMC = particle_density(pST_pMC)   # compute new particle density
            R_pMC = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)                 # compute new particle radius
            C_tot = heat_capacity(ni_FE_pMC, ni_O_pMC)                      # new particle heat capacity
            if energy_model == 'thermo':
                # C'(T'-T_ref) = C(T-T_ref) + Q: the atoms keep their sensible energy, Q from enthalpies
                E_pMC += Q_r + (C_tot - C0)*T_ref
            else:
                if keep_T:
                    E_pMC *= C_tot / C0                                     # added/removed atoms at T_p
                E_pMC += SOI[s].get_energy(pST_rat, pST_max)                # compute new particle energy (depending on the selected mode)
            T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)                                           # compute new particle temperature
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
    if evap_model == 'hk' and ni_FE_pMC > 8:
        T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)
        r_ev = hk_rates(T_pMC, R_pMC, ni_FE_pMC, ni_O_pMC)
        n_ev = np.random.poisson(sum(r_ev) * dt)               # events in dt (rates at the start of dt)
        while n_ev > 0 and ni_FE_pMC > 8:
            r_ev = hk_rates(T_pMC, R_pMC, ni_FE_pMC, ni_O_pMC)  # channel split for the current particle
            if sum(r_ev) <= 0.0:
                break
            k = 0 if random() < r_ev[0] / sum(r_ev) else 1      # 0: Fe(g), 1: FeO(g)
            if k == 1 and ni_O_pMC < 1:
                break
            gname = hk_spec[k][0]
            nFe0, nO0, C0 = ni_FE_pMC, ni_O_pMC, C_tot
            nFe1, nO1 = nFe0 - 1, nO0 - k
            if energy_model == 'thermo':
                # the molecule leaves at T_p: minus its enthalpy, minus the change of the particle formation enthalpy
                dE_ev = (-h_gas(gname, T_pMC) - (formation_enthalpy(nFe1, nO1) - formation_enthalpy(nFe0, nO0))
                         + (heat_capacity(nFe1, nO1) - C0)*T_ref)
            else:
                # legacy energy: the leaving atoms take their sensible energy, plus the vaporisation enthalpy (liquid)
                dE_ev = (E_pMC * (heat_capacity(nFe1, nO1)/C0 - 1.0)
                         - (h_gas(gname, T_pMC) - hk_liquid_gh(hk_spec[k][5], T_pMC)[0]))
            if E_pMC + dE_ev <= 0.0:                            # not enough energy left for this evaporation
                break
            ni_FE_pMC, ni_O_pMC = nFe1, nO1
            star = 'ev'
            M_pMC  = ni_FE_pMC * M_g[metal_idx] + ni_O_pMC * M_g[oxi_idx]
            pST_pMC = ni_O_pMC / ni_FE_pMC
            rho_pMC = particle_density(pST_pMC)
            R_pMC = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)
            C_tot = heat_capacity(ni_FE_pMC, ni_O_pMC)
            E_pMC += dE_ev                                      # evaporative cooling (no T clamp)
            T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)
            outstr = f"{t:1.8e}, {z:1.8e}, {T_g:6.1f}, {T_pMC:6.1f}, {R_pMC*2:1.5e}, {M_pMC:1.5e}, {pST_pMC:4.3f}, {n_ine:6d}, {n_ell:6d}, {n_coll:6d}, {ni_FE_pMC:5d}, {ni_O_pMC:5d}, {gname:3s}, {star:3s}, {Tbefore_pMC:6.1f}"
            print(outstr)
            MC_file.write(outstr+'\n')
            n_ev -= 1

    if evap_model == 'empirical' and (ni_O_pMC > 5 and ni_FE_pMC > 5):
        T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)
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
            rho_pMC = particle_density(pST_pMC)
            R_pMC = (3.0*(M_pMC/rho_pMC)/4.0/PI)**(1.0/3.0)
            C_tot = heat_capacity(ni_FE_pMC, ni_O_pMC)
            if energy_model == 'thermo':
                E_pMC += dE_ev
                T_pMC = temperature(E_pMC, ni_FE_pMC, ni_O_pMC, C_tot)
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
        if melt_on: print(f'phase: solid {t_phase[0]/max(sum(t_phase),1e-300)*100:.1f} %, melting {t_phase[1]/max(sum(t_phase),1e-300)*100:.1f} %, liquid {t_phase[2]/max(sum(t_phase),1e-300)*100:.1f} % of the time')
        if coag_on: print(f'coagulation: {n_coag} merges of the tracked particle, final N_p {phi*np.interp(t, f_time, f_rho):.3e} 1/m3 vs seed estimate {n_FE_seeds:.3e} 1/m3')
        print('computed vs counted collisions')
        for s in range(len(SOI)):
            print(int(SOI[s].coll_comp), SOI[s].coll_count)
        exit()

print(f'reactions rejected for lack of particle energy: {n_rejected}')
if melt_on: print(f'phase: solid {t_phase[0]/max(sum(t_phase),1e-300)*100:.1f} %, melting {t_phase[1]/max(sum(t_phase),1e-300)*100:.1f} %, liquid {t_phase[2]/max(sum(t_phase),1e-300)*100:.1f} % of the time')
if coag_on: print(f'coagulation: {n_coag} merges of the tracked particle, final N_p {phi*np.interp(t, f_time, f_rho):.3e} 1/m3 vs seed estimate {n_FE_seeds:.3e} 1/m3')
print('computed vs counted collisions')
for s in range(len(SOI)):
    print(int(SOI[s].coll_comp), SOI[s].coll_count)
print('# maximum number of iterations reached')
MC_file.close()
CompTime_file.close()

