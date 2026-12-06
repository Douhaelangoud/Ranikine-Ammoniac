"""
Cycle de Rankine à l'ammoniac (OTEC) - modèle Python avec Peng-Robinson
Comparaison avec la simulation DWSIM.

Dépendances : pip install thermo scipy
"""
from scipy.optimize import brentq
from thermo import ChemicalConstantsPackage, PRMIX, CEOSLiquid, CEOSGas, FlashVL, FlashVLN, FlashPureVLS
from thermo.interaction_parameters import IPDB

ATM = 101325.0

# ------------------------------------------------------------------
# Package thermodynamique Peng-Robinson
# (un flasher par système : NH3 pur, H2O pur, mélange NH3/H2O)
# ------------------------------------------------------------------
def make_flasher(ids, kij=0.0):
    consts, props = ChemicalConstantsPackage.from_IDs(ids)
    kijs = [[0.0, kij], [kij, 0.0]] if len(ids) > 1 else [[0.0]]
    eos_kwargs = dict(Tcs=consts.Tcs, Pcs=consts.Pcs, omegas=consts.omegas, kijs=kijs)
    liquid = CEOSLiquid(PRMIX, HeatCapacityGases=props.HeatCapacityGases, eos_kwargs=eos_kwargs)
    gas = CEOSGas(PRMIX, HeatCapacityGases=props.HeatCapacityGases, eos_kwargs=eos_kwargs)
    if len(ids) == 1:      # corps pur : flasher dédié (gère le diphasique P-S, P-H)
        return FlashPureVLS(consts, props, gas=gas, liquids=[liquid], solids=[]), consts
    return FlashVLN(consts, props, liquids=[liquid], gas=gas), consts

class Sys:
    def __init__(self, ids, kij=0.0):
        self.flasher, self.consts = make_flasher(ids, kij)
        self.MW = self.consts.MWs
    def flash(self, zs, **spec):
        return self.flasher.flash(zs=zs, **spec)
    def mw(self, zs):
        return sum(z * m for z, m in zip(zs, self.MW))       # g/mol
    def h(self, st, zs):                                      # J/kg
        return st.H() / self.mw(zs) * 1000.0
    def flash_h(self, zs, P, h):                              # flash P-H (h en J/kg)
        return self.flash(zs, P=P, H=h * self.mw(zs) / 1000.0)

SYS_NH3  = Sys(['ammonia'])
SYS_H2O  = Sys(['water'])

# --- kij NH3-H2O ---------------------------------------------------
# Le résultat pour le mélange 50/50 (eau profonde) est très sensible au kij.
# On calibre kij pour retrouver la fraction vapeur du flux DEPTH WATER IN
# donnée par DWSIM (0,17236 à 5 °C et 1 atm). Il n'est pas affiché dans l'interface
# de DWSIM : on utilise donc cette valeur comme paramètre d'ajustement.
VF_DEPTH_IN_DWSIM = 0.172357
def _vf_depth_in(kij):
    return Sys(['ammonia', 'water'], kij).flash([0.5, 0.5], T=278.15, P=101325.0).VF
KIJ = brentq(lambda k: _vf_depth_in(k) - VF_DEPTH_IN_DWSIM, -0.249, -0.2, xtol=1e-6)
SYS_MIX = Sys(['ammonia', 'water'], KIJ)
print(f"kij NH3-H2O calibré = {KIJ:.4f}\n")

# ------------------------------------------------------------------
# DONNÉES (identiques à DWSIM)
# ------------------------------------------------------------------
m_nh3 = 1.0                       # kg/s
T1 = 293.15                       # K  (vapeur saturée)
eta_turb = 0.75
eta_pump = 0.75

m_depth, T_depth_in, z_depth = 35.3564, 278.15, [0.5, 0.5]    # mol : NH3/H2O
m_surf,  T_surf_in = 180.7715, 298.15

# ------------------------------------------------------------------
# 1 : vapeur saturée à 20 °C
N = SYS_NH3; z = [1.0]
s1 = N.flash(z, T=T1, VF=1)
P1 = s1.P
h1, S1 = N.h(s1, z), s1.S()

# 2 : détente (turbine) jusqu'à Psat(10 °C)
P2 = N.flash(z, T=283.15, VF=0).P
s2s = N.flash(z, P=P2, S=S1)                       # isentropique
h2s = N.h(s2s, z)
h2 = h1 - eta_turb * (h1 - h2s)
s2 = N.flash_h(z, P2, h2)
W_turb = m_nh3 * (h1 - h2) / 1000.0                # kW

# 3 : liquide saturé à P2
s3 = N.flash(z, P=P2, VF=0)
h3 = N.h(s3, z)

# 4 : pompe (P4 = P1)
P4 = P1
s4s = N.flash(z, P=P4, S=s3.S())
h4s = N.h(s4s, z)
h4 = h3 + (h4s - h3) / eta_pump
s4 = N.flash_h(z, P4, h4)
W_pump = m_nh3 * (h4 - h3) / 1000.0                # kW

# ------------------------------------------------------------------
# HX-3 (condenseur) : Q = m (h2 - h3) -> eau profonde (mélange NH3/H2O)
# ------------------------------------------------------------------
M = SYS_MIX
Q_cond = m_nh3 * (h2 - h3)                         # W
sd_in = M.flash(z_depth, T=T_depth_in, P=ATM)
hd_in = M.h(sd_in, z_depth)
hd_out = hd_in + Q_cond / m_depth
sd_out = M.flash_h(z_depth, ATM, hd_out)

# ------------------------------------------------------------------
# HX-2 (évaporateur) : Q = m (h1 - h4) <- eau de surface (eau pure)
# ------------------------------------------------------------------
W = SYS_H2O; zw = [1.0]
Q_evap = m_nh3 * (h1 - h4)                         # W
ss_in = W.flash(zw, T=T_surf_in, P=ATM)
hs_in = W.h(ss_in, zw)
hs_out = hs_in - Q_evap / m_surf
ss_out = W.flash_h(zw, ATM, hs_out)

# ------------------------------------------------------------------
# AFFICHAGE + comparaison avec DWSIM
# ------------------------------------------------------------------
def C(T): return T - 273.15
def vf(st): return st.VF if st.VF is not None else (0.0 if st.phase == 'L' else 1.0)

dwsim = {
    'T1 (°C)': 20.0, 'P1 (atm)': 8.43441,
    'T2 (°C)': 9.99996, 'VF2': 0.9847, 'P2 (atm)': 6.05127,
    'T4 (°C)': 10.077,
    'W turbine (kW)': 32.21, 'W pompe (kW)': 0.5168,
    'Q condenseur (kW)': 1243.83, 'Q évaporateur (kW)': 1275.53,
    'T eau surface sortie (°C)': 23.4342, 'T eau profonde sortie (°C)': 7.04328,
    'VF eau profonde sortie': 0.1901,
}
python = {
    'T1 (°C)': C(s1.T), 'P1 (atm)': P1 / ATM,
    'T2 (°C)': C(s2.T), 'VF2': vf(s2), 'P2 (atm)': P2 / ATM,
    'T4 (°C)': C(s4.T),
    'W turbine (kW)': W_turb, 'W pompe (kW)': W_pump,
    'Q condenseur (kW)': Q_cond / 1000, 'Q évaporateur (kW)': Q_evap / 1000,
    'T eau surface sortie (°C)': C(ss_out.T), 'T eau profonde sortie (°C)': C(sd_out.T),
    'VF eau profonde sortie': vf(sd_out),
}

print(f"{'Grandeur':32s}{'DWSIM':>12s}{'Python':>12s}{'Écart %':>10s}")
print('-' * 66)
for k in dwsim:
    d, p = dwsim[k], python[k]
    err = abs(p - d) / abs(d) * 100 if d else 0
    print(f'{k:32s}{d:12.5f}{p:12.5f}{err:10.3f}')

eta = (W_turb - W_pump) / (Q_evap / 1000) * 100
print(f"\nRendement thermique net : {eta:.3f} %")