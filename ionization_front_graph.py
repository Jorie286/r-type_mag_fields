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

e = 4.8032e-10 # esu (cm^3/2 g^1/2 s^-1) (electron charge)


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
def N_phot_total(M, T, E_min):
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
    R = 10 * R_sun * (M/400)**(5/11) # cm (mass-radius relation for high mass stars from Yoon et al. 2015)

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

def N_phot_v2(E_min, T):
    """                                                                                                                     Function to calculate the total number of photons emitted per second given the mass and temperature of the star. This assumes a blackbody spectrum.

    Inputs:
        T, the temperature of the star (K)
        E_min, the minimum energy of the emitted photon (eV)

    Returns:
        N_phot_total, the total number of photons emitted per second
    """

    # Dimensionless minimum energy
    x_min = (E_min * ev_to_erg) / (k_B * T)

    # Dimensionless integrand
    def integrand(x):
        return x**2 / np.expm1(x)

    # integrate from minimum frequency to infinity
    integral, error = quad(integrand, x_min, np.inf)

    # Convert back to photons per second
    N_phot_total = ((2 * np.pi**2 / c**2) * (k_B * T / h)**3 * integral) # check if the dimensionless conversion should be squared or cubed

    return N_phot_total

def get_mean(E_min, E_max, M, T):
    """
    Function to calculate the average number of photons emitted per second by the Pop III.1 star given a blackbody spectrum and specific energy limits.

    Inputs:
        M, the mass of the star (M_sun)
        T, the temperature of the star (K)
        E_min, the minimum energy of the emitted photon (eV)

    Returns:
        N_phot_total, the total number of photons emitted per second
    """
    # calculate the radius of the star
    R = 10 * R_sun * (M/400)**(5/11) # cm (mass-radius relation for high mass stars from Yoon et al. 2015)

    # calculate the surface area of the star
    A = 4 * np.pi * R**2

    # Dimensionless minimum energy
    x_min = (E_min * ev_to_erg) / (k_B * T)
    x_max = (E_max * ev_to_erg) / (k_B * T)

    # Dimensionless integrand
    def integrand(x):
        return x**2 / np.expm1(x)

    # integrate from minimum frequency to infinity
    integral, error = quad(integrand, x_min, x_max)

    # Convert back to photons per second
    N_phot_avg = ((2 * np.pi * A / c**2) * (k_B * T / h)**3 * integral)/(x_max-x_min)

    return N_phot_avg

N_phot_total_value = N_phot_total(M_star, T_star, 13.6)
print(f"Total number of photons emitted per second: {N_phot_total_value:.2e} photons/s")

N_phot_total_value = N_phot_v2(13.6, T_star)
print(f"Total number of photons emitted per second version 2: {N_phot_total_value:.2e} photons/s")

N_phot_average = get_mean(10, 60, M_star, T_star)
print("Average number of photons emitted per second between HII and HeIII", N_phot_average)

# using table 1 of Bromm et al. 2001, find the number of photons emitted per second (claims to be applicable for above 300 M_sun)
print(f"\nNumber of ionizing photons emitted per second for 13.6 eV: {1.6e48 * 1e5:.2e}")
print(f"Number of ionizing photons emitted per second for 24.6 eV: {1.1e48 * 1e5:.2e}")
print(f"Number of ionizing photons emitted per second for 54.4 eV: {3.8e47 * 1e5:.2e}")

# make a list of E_min to calculate the photon rate over
E_arr = np.linspace(10, 1e3, 100)

N_phot_arr=np.array([])
for E in E_arr:
    N_phot_arr = np.append(N_phot_arr, N_phot_total(M_star, T_star, E))

T = np.linspace(6000, 1e5, 5)
N_phot_arr_T = np.empty((len(T), len(E_arr)))
for (i, t) in enumerate(T):
    for (j, E) in enumerate(E_arr):
        N_phot_arr_T[i, j] = N_phot_total(M_star, t, E)


plt.rcParams.update({'font.size': 14})
# plot the evolution of the number of photons emitted as a function of energy
fig, ax = plt.subplots()
ax.plot(E_arr, N_phot_arr, label="Photon Emission Rate")
ax.set_xlabel("Photon Energy (eV)")
ax.set_ylabel("Emission Rate (photons/s)")
#ax.hlines(N_phot_average, min(E_arr), max(E_arr), "k", label="Average photon emission rate")
#ax.hlines(np.mean(N_phot_arr), min(E_arr), max(E_arr), "b", label="Average photon emission rate numpy")
ax.vlines(13.6, min(N_phot_arr), max(N_phot_arr), "r", linestyle = "--", label = "HII")
ax.vlines(24.6, min(N_phot_arr), max(N_phot_arr), "g", linestyle = "--", label = "HeII")
ax.vlines(54.4, min(N_phot_arr), max(N_phot_arr), "m", linestyle = "--", label = "HeIII")
ax.vlines(100, min(N_phot_arr), max(N_phot_arr), "k", linestyle = "--", label = "100 eV")
ax.minorticks_on()
ax.grid(which='major', color='#CCCCCC', linestyle='-', linewidth=0.5)
ax.grid(which='minor', color='#EEEEEE', linestyle=':', linewidth=0.5)
ax.set_yscale("log")
plt.legend()
fig.savefig("emission_rate_against_energy.pdf", bbox_inches="tight")

# make the same plot but for varying temperatures
cmap = plt.colormaps['Blues']  # Also try 'plasma', 'inferno', 'coolwarm', 'Blues'
colors = cmap(np.linspace(0.4, 1, 5))
fig, ax = plt.subplots()
ax.plot(E_arr, N_phot_arr_T[0], label="Photon Emission Rate for T = {:.0f} K".format(T[0]), color=colors[0])
ax.plot(E_arr, N_phot_arr_T[1], label="Photon Emission Rate for T = {:.0f} K".format(T[1]), color=colors[1])
ax.plot(E_arr, N_phot_arr_T[2], label="Photon Emission Rate for T = {:.0f} K".format(T[2]), color=colors[2])
ax.plot(E_arr, N_phot_arr_T[3], label="Photon Emission Rate for T = {:.0f} K".format(T[3]), color=colors[3])
ax.plot(E_arr, N_phot_arr_T[4], label="Photon Emission Rate for T = {:.0f} K".format(T[4]), color=colors[4])
ax.set_xlabel("Photon Energy (eV)")
ax.set_ylabel("Emission Rate (photons/s)")
# ax.hlines(N_phot_average, min(E_arr), max(E_arr), "k", label="Average photon emission rate")
# ax.hlines(np.mean(N_phot_arr), min(E_arr), max(E_arr), "b", label="Average photon emission rate numpy")
ax.vlines(13.6, min(N_phot_arr_T[0]), max(N_phot_arr_T[4]), "r", linestyle = "--", alpha=0.5, label = "HII")
ax.vlines(24.6, min(N_phot_arr_T[0]), max(N_phot_arr_T[4]), "g", linestyle = "--", alpha=0.5, label = "HeII")
ax.vlines(54.4, min(N_phot_arr_T[0]), max(N_phot_arr_T[4]), "m", linestyle = "--", alpha=0.5, label = "HeIII")
ax.vlines(100, min(N_phot_arr_T[0]), max(N_phot_arr_T[4]), "k", linestyle = "--", alpha=0.5, label = "100 eV")
ax.minorticks_on()
ax.grid(which='major', color='#CCCCCC', linestyle='-', linewidth=0.5)
ax.grid(which='minor', color='#EEEEEE', linestyle=':', linewidth=0.5)
ax.set_yscale("log")
ax.set_ylim(1, max(N_phot_arr_T[4]*1.1))
ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5))
fig.savefig("emission_rate_against_energy_varying_temperatures.pdf", bbox_inches="tight")

# --------------
# for 1 Myr

fig, ax = plt.subplots()
ax.plot(E_arr, N_phot_arr*1e6*np.pi*1e7, label="Photon Emission Rate")
ax.set_xlabel("Photon Energy (eV)")
ax.set_ylabel("Photons Emitted in 1 Myr")
#ax.hlines(N_phot_average, min(E_arr), max(E_arr), "k", label="Average photon emission rate")
#ax.hlines(np.mean(N_phot_arr), min(E_arr), max(E_arr), "b", label="Average photon emission rate numpy")
ax.vlines(13.6, min(N_phot_arr*1e6*np.pi*1e7), max(N_phot_arr*1e6*np.pi*1e7), "r", linestyle = "--", label = "HII")
ax.vlines(24.6, min(N_phot_arr*1e6*np.pi*1e7), max(N_phot_arr*1e6*np.pi*1e7), "g", linestyle = "--", label = "HeII")
ax.vlines(54.4, min(N_phot_arr*1e6*np.pi*1e7), max(N_phot_arr*1e6*np.pi*1e7), "m", linestyle = "--", label = "HeIII")
ax.vlines(100, min(N_phot_arr*1e6*np.pi*1e7), max(N_phot_arr*1e6*np.pi*1e7), "k", linestyle = "--", label = "100 eV")
ax.hlines(6.43e33, min(E_arr), max(E_arr), "k", label = "Minimum photons for \n100 V potential")
ax.minorticks_on()
ax.grid(which='major', color='#CCCCCC', linestyle='-', linewidth=0.5)
ax.grid(which='minor', color='#EEEEEE', linestyle=':', linewidth=0.5)
ax.set_yscale("log")
ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5))
fig.savefig("emission_rate_against_energy_for_1myr.pdf", bbox_inches="tight")
    
# -----------

# define the function for the ionization front velocity
def v_ion(R, N_phot, n_H, f):
    """
    Function to calculate the ionization front velocity based on photon conservation. This assumes all photons ionize electrons, this will need to be adapted if this is not the case.

    Inputs:
        R, the radius reached by the ionization front (cm)
        N_phot, number of ionizing photons released per second (1/s)
        n_H, number density of hydorgen atoms within the ionization front (1/cm^3)

    Returns:
        v_ion, the ionization front velocity
    """

    return N_phot/(4 * np.pi * (R**2) * n_H * f)


v_i = np.empty_like(r)
N_phot = 1e53 # photons/s
f = 0.5 # ionization fraction
p_f = 1e-4 # fraction of the atoms that were already ionized before the front moves through
n_H = 1.607e-3 # number density of protons
n_e = 1.607e-3 * f * (1 - p_f) # number density of electrons correcting for ionization fraction

# calculate the ionization front velocity at each radius
v = 0
for (i, R) in enumerate(r):
    v = v_ion(R, N_phot, n_H, p_f)
    v_i[i] = v * 1e-5
    v=0

v_ion_50 = v_ion(10*1e3/cm_to_pc, 1e53, n_H, (1-p_f))*1e-5
print("Ionization front velocity at 50 kpc:", v_ion_50)


E_list = [2, 10, 20, 100] # eV
# calculate the electron velocity for a given energy
v_e = []
for E in E_list:
    v_e.append(np.sqrt(2 * (E * ev_to_erg) / m_e)) # cm/s

print("Electron velocity at 10 eV in km/s:", v_e[3]*1e-5)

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


# ----------------
# final calc (hopefully)

V = 0.3335640484669 # 100 Volts to statV
R_p = 10 * 1e3 / cm_to_pc  # 10 kpc to cm
N_e = (V * R_p)/e

print("\nNumber of electrons in 10 kpc bubble", N_e)
