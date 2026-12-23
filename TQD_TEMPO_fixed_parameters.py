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
T = 0.5 # pulse duration
e = 1 # energy constant

# Bath parameters
omega_cutoff = 3.04    # ps^-1
alpha = 0.126     # dimensionless
temp = 0.1309    # 1/(ps*kB)

# TEMPO parameters
dt=T/100
tcut=2.0
epsrel=10**(-4)

# Save paths
population_fig_path = 'figures_tempo/fixed_parameters/populations_' + str(np.round(temp/0.1309,1)) + \
    'K_' + str(np.round(T, 1))+ 'ps.png'
control_fig_path = 'figures_tempo/fixed_parameters/control_parameters_' + str(np.round(temp/0.1309,1)) + \
    'K_' + str(np.round(T, 1))+ 'ps.png'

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

# 1. Define a factory that "pre-resolves" the Delta and Omega lambdas
def get_system(T_val, e_val):
    d_func = Delta(T=T_val, e=e_val)
    o_func = Omega(T=T_val, e=e_val)

    # "clean" function we give to oqupy
    def h_t(t):
        matrix = d_func(t) * sigma_z / 2.0 + o_func(t) * sigma_x / np.sqrt(2.0)
        return np.array(matrix, dtype=complex)
    
    # Return the oqupy system object directly
    return oqupy.TimeDependentSystem(h_t)

# 2. Call it for specific parameters
system = get_system(T, e)

# Define bath
correlations = oqupy.PowerLawSD(alpha=alpha,
                                zeta=3,
                                cutoff=omega_cutoff,
                                cutoff_type='gaussian',
                                temperature=temp)
bath = oqupy.Bath(sigma_z/2.0, correlations)

# Computation parameters
tempo_parameters = oqupy.TempoParameters(dt=dt, tcut=tcut, epsrel=epsrel)

# Compute dynamics
tempo_sys = oqupy.Tempo(system=system,
                        bath=bath,
                        initial_state=initial_state,
                        start_time=0.0,
                        parameters=tempo_parameters)
dynamics = tempo_sys.compute(end_time=T)

# Extract times and populations from the reduced density matrices
times = np.array(dynamics.times)
states = dynamics.states   # list of 2x2 density matrices rho(t)

p0 = np.array([np.real(rho[0, 0]) for rho in states])
p1 = np.array([np.real(rho[1, 1]) for rho in states])

# Plot populations
plt.figure()
plt.plot(times, p0, linewidth=2, color='steelblue',label=r'$P_0(t)$')
plt.plot(times, p1, linewidth=2, color='crimson', label=r'$P_1(t)$')
plt.xlabel('t (ps)')
plt.ylabel('Population')
plt.ylim(0, 1.05)
plt.legend()
plt.tight_layout()
plt.savefig(population_fig_path, bbox_inches='tight')
plt.show()

# Plot control parameters
f, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2)
f.set_figwidth(7)
f.set_figheight(6)
f.tight_layout(w_pad=3.0, h_pad = 3.0)
ax1.plot(times, E_0(times, T, e), linewidth=2)
ax1.set_xlabel('t (ps)')
ax1.set_ylabel(r'$E_0 (ps^{-1})$')
ax2.plot(times, theta(times, T), linewidth=2)
ax2.set_xlabel('t (ps)')
ax2.set_ylabel(r'$\theta (rad)$')
ax3.plot(times, Delta(T, e)(times), linewidth=2)
ax3.set_xlabel('t (ps)')
ax3.set_ylabel(r'$\Delta (ps^{-1})$')
ax4.plot(times, Omega(T, e)(times), linewidth=2)
ax4.set_xlabel('t (ps)')
ax4.set_ylabel(r'$\Omega (ps^{-1})$')

plt.show()