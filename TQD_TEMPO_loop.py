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
e = 1.5 # energy constant
print("Energy constant:", e)
T_min = 0.0
T_max = 10.0
T_offset = 0.5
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
temp_list = np.linspace(temp_min + temp_offset, temp_max + temp_offset, n_bins_temp) # in Kelvin (multiply by 0.1309 to get 1/(ps*kB)
print("Temperatures:", temp_list)

# TEMPO parameters
dt_list = T_list/100.0
tcut=2.0
epsrel = 3e-6 #10**(-4)

# Save paths
population_fig_path = 'figures_tempo/varying_parameters_new/populations_' + str(np.round(e,1)) + 'ps-1.png'

# Control parameters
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


final_pop_list = np.zeros((len(temp_list),len(T_list)))

start = time.time()
print(
    f"Starting TEMPO computations for {len(temp_list)*len(T_list)} parameter combinations..."
)

for i, temp in enumerate(tqdm(temp_list, desc="Processing temperatures")):
    for j, T in enumerate(T_list):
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
        final_pop_list[i, j] = final_pop

print("Done...!\n")
print("Time elapsed : ",((time.time()-start)/60).__round__(2),"minutes")


plt.rcParams.update({'font.size': 20})

# Plot figure
plt.figure(figsize=(6,5))

plt.imshow(
    final_pop_list, origin='lower', aspect='auto', vmin=final_pop_list.min(), 
    vmax=final_pop_list.max(),interpolation='gaussian',
    extent=[
        T_list.min()-T_offset, T_list.max()-T_offset,
        temp_list.min()-temp_offset, temp_list.max()-temp_offset
    ]
)

plt.colorbar(label=r'$P_1 (T)$')
plt.xlabel('Pulse duration T (ps)')
plt.ylabel('Temperature (K)')
plt.title(r'$\Omega_0$' +  f'= {e}' + r' ps$^{-1}$')
plt.savefig(population_fig_path, bbox_inches='tight')
plt.show()