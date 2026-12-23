import oqupy
import numpy as np
import pandas as pd
import time
from tqdm.auto import tqdm
import matplotlib.pyplot as plt

# Pauli matrices
sigma_x = oqupy.operators.sigma("x")
sigma_y = oqupy.operators.sigma("y")
sigma_z = oqupy.operators.sigma("z")

# Initial state
up_density_matrix = oqupy.operators.spin_dm('up')
initial_state = up_density_matrix

# Control parameters
e = 0.5 # energy constant
print("Energy constant:", e)
T_min = 0.0
T_max = 10.0
T_offset = 0.1
n_bins_T = 21
T_list = np.linspace(T_min + T_offset, T_max + T_offset, n_bins_T) # pulse duration
print("Pulse durations:", T_list)

# Bath parameters
omega_cutoff = 3.04    # ps^-1
alpha = 0.126     # dimensionless
temp_const = 0.1309    # 1/(ps*kB)
temp_min = 0.0
temp_max = 100.0
temp_offset = 5.0
n_bins_temp = 21
temp = 75 # in Kelvin (multiply by 0.1309 to get 1/(ps*kB)

# TEMPO parameters
dt_list = T_list/100.0
tcut=2.5
epsrel = 10**(-7) #10**(-4)

# Save paths
population_fig_path = 'figures_tempo/TQD_RAP/populations_' + str(np.round(temp,1)) + 'K.png'

# Transitionless Quantum Driving (TQD) control parameters
def E_0(t, T, e):
    t = np.asanyarray(t)
    s = t/T
    return e*s*(1-s)

def E_0_dot(t, T, e):
    t = np.asanyarray(t)
    s = t/T
    return e*(1-2*s)/T

def theta(t, T):
    t = np.asanyarray(t)
    s = t/T
    return np.pi*s**2*(3-2*s)

def theta_dot(t, T):
    t = np.asanyarray(t)
    s = t/T
    return 6*np.pi*(s-s**2)/T

def theta_2dot(t, T):
    t = np.asanyarray(t)
    s = t/T
    return 6*np.pi*(1-2*s)/T**2

def Delta(T, e):
    return lambda t : (E_0(t=t, T=T, e=e)**3 * np.sin(theta(t=t, T=T))**2 * np.cos(theta(t=t, T=T)) + E_0_dot(t=t, T=T, e=e)*theta_dot(t=t, T=T)*np.sin(theta(t=t, T=T)) + \
            E_0(t=t, T=T, e=e)*(2*theta_dot(t=t, T=T)*np.cos(theta(t=t, T=T)) - theta_2dot(t=t, T=T)*np.sin(theta(t=t, T=T))))/(E_0(t=t, T=T, e=e)**2 * np.sin(theta(t=t, T=T))**2 + theta_dot(t=t, T=T)**2)


def Omega(T, e):
    return lambda t : np.sqrt((E_0(t=t, T=T, e=e)**2 * np.sin(theta(t=t, T=T))**2 + theta_dot(t=t, T=T)**2)/2)

# Define a factory that "pre-resolves" the Delta and Omega lambdas
def get_system(T_val, e_val):
    d_func = Delta(T=T_val, e=e_val)
    o_func = Omega(T=T_val, e=e_val)

    # This is the "clean" function we give to oqupy
    def h_t(t):
        # Using np.array(...) ensures the output is a standard NDArray
        matrix = d_func(t) * sigma_z / 2.0 + o_func(t) * sigma_x / np.sqrt(2.0)
        return np.array(matrix, dtype=complex)
    
    # Return the oqupy system object directly
    return oqupy.TimeDependentSystem(h_t)

final_pop_list = np.zeros((len(T_list)))

start = time.time()

for j, T in enumerate(tqdm(T_list, desc="Processing durations")):
    # Define system dynamics
    system = get_system(T, e)
    # Define bath
    correlations = oqupy.PowerLawSD(alpha=alpha, zeta=3, cutoff=omega_cutoff,
                            cutoff_type='gaussian', temperature=temp_const*temp)
    bath = oqupy.Bath(sigma_z/2.0, correlations)

    # Computation parameters
    tempo_parameters = oqupy.TempoParameters(dt=dt_list[j], tcut=tcut, epsrel=epsrel)

    # Compute dynamics
    tempo_sys = oqupy.Tempo(system=system,
                        bath=bath,
                        initial_state=initial_state,
                        start_time=0.0,
                        parameters=tempo_parameters)
    dynamics = tempo_sys.compute(end_time=T, progress_type="silent")
    final_pop = np.abs(dynamics.states[-1][1, 1])
    final_pop_list[j] = final_pop

print("Done...!\n")
print("Time elapsed : ",((time.time()-start)/60).__round__(2),"minutes")

# RAP Hamiltonian
area = np.pi
chirp = 10

def chirped_pulse_length(chirp, tau_0):
    return np.sqrt((chirp/tau_0)**2 + tau_0**2)

def chirp_rate(chirp, tau_0):
    return chirp/(chirp**2 + tau_0**4)

def pulse_envelope(area, chirp, tau_0):
    tau = chirped_pulse_length(chirp=chirp, tau_0=tau_0)
    return lambda t : area * np.exp(-0.5*(t/tau)**2) / np.sqrt(2*np.pi*tau_0*tau)

def detuning(chirp, tau_0):
    a = chirp_rate(chirp=chirp, tau_0=tau_0)
    return lambda t : a*t

def hamiltonian_gaussian(area, chirp, tau_0):
    return lambda t : detuning(chirp=chirp, tau_0=tau_0)(t)*sigma_z/2 - pulse_envelope(area=area, chirp=chirp, tau_0=tau_0)(t)*sigma_x/2

RAP_final_pop_list = np.zeros((len(T_list)))

start = time.time()

for j, T in enumerate(tqdm(T_list, desc="Processing durations")):
    # Define bath
    correlations = oqupy.PowerLawSD(alpha=alpha, zeta=3, cutoff=omega_cutoff,
                            cutoff_type='gaussian', temperature=temp_const*temp)
    bath = oqupy.Bath(sigma_z/2.0, correlations)

    # Computation parameters
    tempo_parameters = oqupy.TempoParameters(dt=dt_list[j], tcut=tcut, epsrel=epsrel)

    # Compute dynamics
    system = oqupy.TimeDependentSystem(hamiltonian_gaussian(area=area, chirp=chirp, tau_0=T))
    tempo_sys = oqupy.Tempo(system=system,
                        bath=bath,
                        initial_state=initial_state,
                        start_time=0.0,
                        parameters=tempo_parameters)
    dynamics = tempo_sys.compute(end_time=T, progress_type="silent")
    final_pop = np.abs(dynamics.states[-1][1, 1])
    RAP_final_pop_list[j] = final_pop

print("Done...!\n")
print("Time elapsed : ",((time.time()-start)/60).__round__(2),"minutes")

# Pi pulse
def hamiltonian_pipulse(T):
    return lambda t: - np.pi/T * sigma_x/2

Pi_final_pop_list = np.zeros((len(T_list)))

start = time.time()

for j, T in enumerate(tqdm(T_list, desc="Processing durations")):
    # Define bath
    correlations = oqupy.PowerLawSD(alpha=alpha, zeta=3, cutoff=omega_cutoff,
                            cutoff_type='gaussian', temperature=temp_const*temp)
    bath = oqupy.Bath(sigma_z/2.0, correlations)

    # Computation parameters
    tempo_parameters = oqupy.TempoParameters(dt=dt_list[j], tcut=tcut, epsrel=epsrel)

    # Compute dynamics
    system = oqupy.TimeDependentSystem(hamiltonian_pipulse(T))
    tempo_sys = oqupy.Tempo(system=system,
                        bath=bath,
                        initial_state=initial_state,
                        start_time=0.0,
                        parameters=tempo_parameters)
    dynamics = tempo_sys.compute(end_time=T, progress_type="silent")
    final_pop = np.abs(dynamics.states[-1][1, 1])
    Pi_final_pop_list[j] = final_pop

print("Done...!\n")
print("Time elapsed : ",((time.time()-start)/60).__round__(2),"minutes")

plt.rcParams.update({'font.size': 20})
fig, axes = plt.subplots(1, 1, figsize=(10, 6))
axes.set_title("Temperature : {}K".format(temp))
axes.plot(T_list, RAP_final_pop_list, label="Rapid Adiabatic Passage", color="tab:blue", linewidth=3)
axes.plot(T_list, Pi_final_pop_list, label=r"Constant $\pi$-pulse", color="tab:green", linewidth=3)
axes.plot(T_list, final_pop_list, label="TQD", color="tab:red", linewidth=3)
axes.set_xlabel("Pulse duration (ps)")
axes.set_ylabel(r"Final population of $|1\rangle$")
axes.legend(fontsize=20)
axes.set_xlim(0,4)
axes.set_ylim(ymax=1)
plt.savefig(population_fig_path, bbox_inches='tight')
plt.show()