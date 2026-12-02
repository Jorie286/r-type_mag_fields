# plot the ionization front velocity evolution relative to radius
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
from scipy.integrate import quad

# get a range of radii
r = np.logspace(23, 23.5, 100) # (cm) get distances out to ~ 100 pc

E_phot = [2, 10, 20] # (eV) a range of post-reionization energies for electrons

cm_to_pc = 1/3.0857e18 # conversion factor to pc

ev_to_erg = 1.6e-12 # conversion factor to erg

m_e = 9.1093897e-28 # grams (mass of electron)

M_star = 1e5 # solar masses

T_star = 1e5 # K (temperature of the star)

A_sun = 6.082e22 # cm^2 (surface area of the sun)

L_sun = 3.826e33 # erg/s (luminosity of the sun)

R_sun = 6.96e10 # cm (radius of the sun)

h = 6.626e-27 # erg s (Planck's constant)

c = 2.998e10 # cm/s (speed of light)

k_B = 1.38e-16 # erg/K (Boltzmann's constant)

sigma_SB = 5.670374419e-5


# -----------

# get the number of photons emitted per second given the energy of the emitted photon and the star's mass
def N_phot_v1(E, M):
    """
    Function to calculate the number of photons emitted per second given the energy of the emitted photon. This assumes a blackbody spectrum.

    Inputs:
        E, the energy of the emitted photon (eV)
        M, the mass of the star (M_sun)

    Returns:
        N_phot, number of photons emitted per second
    """

    # convert energy to erg
    E_erg = E * ev_to_erg

    # calculate the luminosity of the star
    L = L_sun * 32000 * M # erg/s (mass-luminosity relation for high mass stars)

    # calculate the number of photons emitted per second
    N_phot = L / E_erg

    return N_phot

# calculate the number of photons emitted per second for different post-ionization electron energies
for E in E_phot:
    E_photon = E + 13.6 # eV (add the ionization energy of hydrogen)
    N_phot = N_phot_v1(E_photon, M_star)
    print(f"Number of photons emitted per second for E = {E_photon} eV: {N_phot:.2e} photons/s")


# -----------

# integrate over all energies that can ionize hydrogen to get the total number of photons emitted per second
def N_phot_total(M, R, T, E_min):
    """
    Function to calculate the total number of photons emitted per second given the mass and temperature of the star. This assumes a blackbody spectrum.

    Inputs:
        M, the mass of the star (M_sun)
        T, the temperature of the star (K)
        E_min, the minimum energy of the emitted photon (eV)

    Returns:
        N_phot_total, the total number of photons emitted per second
    """

    # calculate the radius of the star
    #R = 10 * R_sun * (M/400)**(5/11) # cm (mass-radius relation for high mass stars from Yoon et al. 2015)

    # calculate the surface area of the star
    A = 4 * np.pi * R**2

    # Dimensionless minimum energy
    x_min = (E_min * ev_to_erg) / (k_B * T)

    # Dimensionless integrand
    def integrand(x):
        return x**2 / np.expm1(x)

    # integrate from minimum frequency to infinity
    integral, error = quad(integrand, x_min, np.inf)

    # Convert back to photons per second
    N_phot_total = ((2 * np.pi * A / c**2) * (k_B * T / h)**3 * integral)

    return N_phot_total

#N_phot_total_value = N_phot_total(M_star, T_star, 13.6)
#print(f"Total number of photons emitted per second: {N_phot_total_value:.2e} photons/s")

# using table 1 of Bromm et al. 2001, find the number of photons emitted per second (claims to be applicable for above 300 M_sun)
print(f"\nNumber of ionizing photons emitted per second for 13.6 eV: {1.6e48 * 1e5:.2e}")
print(f"Number of ionizing photons emitted per second for 24.6 eV: {1.1e48 * 1e5:.2e}")
print(f"Number of ionizing photons emitted per second for 54.4 eV: {3.8e47 * 1e5:.2e}")

# make a list of E_min to calculate the photon rate over
E_arr = np.linspace(10, 60, 100)

#N_phot_arr=np.array([])
#for E in E_arr:
    #N_phot_arr = np.append(N_phot_arr, N_phot_total(M_star, T_star, E))



# add information from the table in the ch 8 lecture notes as a plotting check
# Table 15.1: M, Teff, log10(Q0), Q1/Q0, log10(L/Lsun)
stars = np.array([
    [58.0, 44850, 49.64, 0.251, 5.84],
    [46.9, 42860, 49.44, 0.224, 5.67],
    [56.0, 44540, 49.77, 0.234, 5.96],
    [47.4, 42240, 49.64, 0.204, 5.85],
    [40.4, 40310, 49.48, 0.186, 5.73],
    [67.5, 42230, 49.78, 0.204, 5.99],
    [58.5, 40420, 49.70, 0.182, 5.93],
    [50.7, 38610, 49.62, 0.158, 5.87],
    [47.3, 37710, 49.58, 0.151, 5.84],
    [44.1, 36800, 49.52, 0.141, 5.81],
    [41.2, 35900, 49.46, 0.132, 5.78]
])

M = stars[:, 0]
T = stars[:, 1]
logQ0 = stars[:, 2]
Q1_Q0 = stars[:, 3]
logL = stars[:, 4]

# Reconstruct reference photon emission rates
Q0_ref = 10**logQ0
Q1_ref = Q0_ref * Q1_Q0

# Calculate stellar radii from luminosity and temperature
L = 10**logL * L_sun
R = np.sqrt(L / (4 * np.pi * sigma_SB * T**4))

# Blackbody photon emission rate
def photon_rate(R, T, E_min):

    x_min = E_min * ev_to_erg / (k_B * T)

    integral, error = quad(
        lambda x: x**2 / np.expm1(x),
        x_min,
        np.inf
    )

    return (8 * np.pi**2 * R**2 / c**2) * \
           (k_B * T / h)**3 * integral

# Calculate blackbody rates for each star
Q0_BB = np.array([
    photon_rate(R[i], T[i], 13.6)
    for i in range(len(M))
])

Q1_BB = np.array([
    photon_rate(R[i], T[i], 24.6)
    for i in range(len(M))
])

# Compare blackbody calculations with table
print("Mass     Q0_BB/Q0_ref     Q1_BB/Q1_ref   Q0_BB/Q1_BB     Q0_ref/Q1_ref")

for i in range(len(M)):
    print(
        f"{M[i]:5.1f}    "
        f"{Q0_BB[i]/Q0_ref[i]:12.4f}    "
        f"{Q1_BB[i]/Q1_ref[i]:12.4f}    "
        f"{Q0_BB[i]/Q1_BB[i]:12.4f}     "
        f"{Q0_ref[i]/Q1_ref[i]:12.4f}   "
    )

print("My model")
Q0_BB = np.array([
    N_phot_total(M[i], R[i], T[i], 13.6)
    for i in range(len(M))
])

Q1_BB = np.array([
    N_phot_total(M[i], R[i], T[i], 24.6)
    for i in range(len(M))
])


plt.rcParams.update({'font.size': 14})
# plot the evolution of the number of photons emitted as a function of energy
fig, ax = plt.subplots()# Compare blackbody calculations with table
print("Mass     Q0_BB/Q0_ref     Q1_BB/Q1_ref   Q0_BB/Q1_BB     Q0_ref/Q1_ref")

for i in range(len(M)):
    print(
        f"{M[i]:5.1f}    "
        f"{Q0_BB[i]/Q0_ref[i]:12.4f}    "
        f"{Q1_BB[i]/Q1_ref[i]:12.4f}    "
        f"{Q0_BB[i]/Q1_BB[i]:12.4f}     "
        f"{Q0_ref[i]/Q1_ref[i]:12.4f}   "
    )


ax.plot(E_arr, N_phot_arr, label="Photon Emission Rate")
ax.set_xlabel("Photon Energy (eV)")
ax.set_ylabel("Emission Rate (photons/s)")
ax.vlines(13.6, min(N_phot_arr), max(N_phot_arr), "r", linestyle = "--", label = "HII")
ax.vlines(24.6, min(N_phot_arr), max(N_phot_arr), "g", linestyle = "--", label = "HeII")
ax.vlines(54.4, min(N_phot_arr), max(N_phot_arr), "m", linestyle = "--", label = "HeIII")
ax.minorticks_on()
ax.grid(which='major', color='#CCCCCC', linestyle='-', linewidth=0.5)
ax.grid(which='minor', color='#EEEEEE', linestyle=':', linewidth=0.5)
plt.legend()
fig.savefig("emission_rate_against_energy.pdf", bbox_inches="tight")
    
# -----------

# define the function for the ionization front velocity
def v_ion(R, N_phot, n_e):
    """
    Function to calculate the ionization front velocity based on photon conservation. This assumes all photons ionize electrons, this will need to be adapted if this is not the case.

    Inputs:
        R, the radius reached by the ionization front (cm)
        N_phot, number of ionizing photons released per second (1/s)
        n_e, number density of electrons within the ionization front (1/cm^3)

    Returns:
        v_ion, the ionization front velocity
    """

    return N_phot/(4 * np.pi * (R**2) * n_e)


v_i = np.empty_like(r)
N_phot = 1e53 # photons/s
f = 0.5 # ionization fraction
p_f = 1e-4 # fraction of the atoms that were already ionized before the front moves through
n_H = 1.607e-3 # number density of protons
n_e = 1.607e-3 * f * (1 - p_f) # number density of electrons correcting for ionization fraction

# calculate the ionization front velocity at each radius
v = 0
for (i, R) in enumerate(r):
    v = v_ion(R, N_phot, n_H)
    v_i[i] = v * 1e-5
    v=0


E_list = [2, 10, 20] # eV
# calculate the electron velocity for a given energy
v_e = []
for E in E_list:
    v_e.append(np.sqrt(2 * (E * ev_to_erg) / m_e)) # cm/s

fig, ax = plt.subplots()
ax.plot(r*cm_to_pc*1e-3, v_i, label = "Ionization Front Velocity")
ax.set_xlabel("Radius (kpc)")
ax.set_ylabel("Velocity (km/s)")
ax.hlines(v_e[0]*1e-5, min(r*cm_to_pc*1e-3), max(r*cm_to_pc*1e-3), "r", linestyle = "--", label = "Electron Energy = 2 eV")
ax.hlines(v_e[1]*1e-5, min(r*cm_to_pc*1e-3), max(r*cm_to_pc*1e-3), "g", linestyle = "--", label = "Electron Energy = 10 eV")
ax.hlines(v_e[2]*1e-5, min(r*cm_to_pc*1e-3), max(r*cm_to_pc*1e-3), "m", linestyle = "--", label = "Electron Energy = 20 eV")
# ax.hlines(3e10*1e-5, min(r*cm_to_pc*1e-3), max(r*cm_to_pc*1e-3), "k", linestyle = "--", label = "Speed of Light")
#ax.xaxis.set_major_formatter(StrMethodFormatter('{x:.0e}'))
# get minor gridlines
ax.minorticks_on()
ax.grid(which='major', color='#CCCCCC', linestyle='-', linewidth=0.5)
ax.grid(which='minor', color='#EEEEEE', linestyle=':', linewidth=0.5)
ax.legend()
fig.savefig("ifront_velocity_against_e_velocity.pdf", bbox_inches="tight")
