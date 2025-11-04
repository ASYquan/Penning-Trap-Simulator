import matplotlib.pyplot as plt
import numpy as np
import os
from os.path import join
from typing import Tuple

filepath = os.path.dirname(os.path.abspath(__file__))
datapath = join(filepath.split("scripts")[0], "data")


from plotting_funcs import read_pos_vel, plot_particles_pos, plot_particle_phase, read_file_resonance

############### SINGLE PARTICLE SIMULATIONS #################

N = np.array([4000, 8000, 16000, 32000])
c_FE = np.array(["#ff0081", "#ff48a5", "#ff77bc", "#ffaed7"])
c_RK4 = np.array(["#00abf0", "#55ceff", "#91e0ff", "#b9ebff"])
for i in range(4):
    t = np.linspace(0, 50, N[i])
    num_particles, r_FE, v_FE = read_pos_vel(f"1_FE_{N[i]}")
    num_particles, r_RK4, v_RK4 = read_pos_vel(f"1_RK4_{N[i]}")

    plt.plot(t, r_FE[:,0,2], linestyle = "dotted", color = c_FE[i], label = r"FE, $N_" + f"{i+1}" + r"$", zorder = 2)
    plt.plot(t, r_RK4[:,0,2], linestyle = "dashed", color = c_RK4[i], label = r"RK4, $N_" + f"{i+1}" + r"$", zorder = 1)

num_particles, r_A = read_pos_vel(f"1_A_32000", False)
plt.plot(t, r_A[:,0,2], color = 'k', label = r"Analytic", zorder = 0)
plt.legend(loc = "lower left", fontsize = 12)
plt.xlabel(r"Time $t$ [$\mu$s]", fontsize = 12)
plt.ylabel(r"Vertical position $z$ [$\mu$m]", fontsize = 12)
plt.tight_layout()
plt.savefig(join(datapath, "singleparticle_Ns.pdf"))
plt.show()


rel_err_1 = np.zeros((2, N[0]))
rel_err_2 = np.zeros((2, N[1]))
rel_err_3 = np.zeros((2, N[2]))
rel_err_4 = np.zeros((2, N[3]))
rel_err = [rel_err_1, rel_err_2, rel_err_3, rel_err_4]
Δmax = np.zeros((2, 4)) 

for i in range(4):
    num_particles, r_FE, v_FE = read_pos_vel(f"1_FE_{N[i]}")
    num_particles, r_RK4, v_RK4 = read_pos_vel(f"1_RK4_{N[i]}")
    num_particles, r_A = read_pos_vel(f"1_A_{N[i]}", vel = False)

    max_err_FE = np.zeros(N[i])
    max_err_RK4 = np.zeros(N[i])
    for j in range(N[i]):
        max_err_FE[j] = np.linalg.norm(r_FE[j, 0] - r_A[j, 0])
        max_err_RK4[j] = np.linalg.norm(r_RK4[j, 0] - r_A[j, 0])
        rel_err[i][0, j] = max_err_FE[j]/np.linalg.norm(r_A[j, 0])
        rel_err[i][1, j] = max_err_RK4[j]/np.linalg.norm(r_A[j, 0])

    Δmax[0, i] = np.max(max_err_FE)
    Δmax[1, i] = np.max(max_err_RK4)


r_err_FE = 0
for i in range(4):
    t = np.linspace(0, 50, N[i])
    plt.scatter(t, rel_err[i][0], color = c_FE[i], s = 2, label = r"$N_" + f"{i+1}" + r"$")
    if i > 0:
        r_err_FE += np.log10(Δmax[0, i]/Δmax[0, i-1])/np.log10(N[i-1]/N[i])

r_err_FE /= 3
plt.legend(markerscale = 5, fontsize = 12)
plt.xlabel(r"Time $t$ [$\mu$s]", fontsize = 12)
plt.ylabel(r"Relative error $\left|\frac{\mathbf{r}_{i,\mathrm{exact}} - \mathbf{r}_i}{\mathbf{r}_{i,\mathrm{exact}}}\right|$", fontsize = 12)
plt.tight_layout()
plt.savefig(join(datapath, "rel_err_FE.pdf"))
plt.show()


r_err_RK4 = 0
for i in range(4):
    t = np.linspace(0, 50, N[i])
    plt.scatter(t, rel_err[i][1], color = c_RK4[i], s = 2, label = r"$N_" + f"{i+1}" + r"$")
    if i > 0:
        r_err_RK4 += np.log10(Δmax[1, i]/Δmax[1, i-1])/np.log10(N[i-1]/N[i])

r_err_RK4 /= 3
plt.legend(markerscale = 5, fontsize = 12)
plt.xlabel(r"Time $t$ [$\mu$s]", fontsize = 12)
plt.ylabel(r"Relative error $\left|\frac{\mathbf{r}_{i,\mathrm{exact}} - \mathbf{r}_i}{\mathbf{r}_{i,\mathrm{exact}}}\right|$", fontsize = 12)
plt.tight_layout()
plt.savefig(join(datapath, "rel_err_RK4.pdf"))
plt.show()

print(r_err_FE, r_err_RK4)



###################### TWO-PARTICLE SIMULATIONS #####################

num_particles, positions_int,    velocities_int    = read_pos_vel("2_RK4_4000_interacting")
num_particles, positions_nonint, velocities_nonint = read_pos_vel("2_RK4_4000_noninteracting")


# 3D plot of the trajectories 
## With interaction between particles

plot_particles_pos(num_particles, positions_int, "3D_interacting", dim3 = True)
plt.show(block = False)

## Without interaction between particles

plot_particles_pos(num_particles, positions_nonint, "3D_noninteracting", dim3 = True)
plt.show()

# 2D plot xy-plane
## With interaction between particles
plot_particles_pos(num_particles, positions_int, "2D_interacting")
plt.show(block = False)

## Without interaction between particles
plot_particles_pos(num_particles, positions_nonint, "2D_noninteracting")
plt.show()

# 2D Phase space plot x-vx
## With interaction between particles
x_int = positions_int[:,:,0]; vx_int = velocities_int[:,:,0]

plot_particle_phase(num_particles, np.stack((x_int, vx_int), axis = 2), "x_phase_interacting", "x")
plt.show()

# ## Without interaction between particles
x_nonint = positions_nonint[:,:,0]; vx_nonint = velocities_nonint[:,:,0]
plot_particle_phase(num_particles, np.stack((x_nonint, vx_nonint), axis = 2), "x_phase_noninteracting", "x")
plt.show()

# 2D Phase space plot z-vz
## With interaction between particles
z_int = positions_int[:,:,2]; vz_int = velocities_int[:,:,2]
plot_particle_phase(num_particles, np.stack((z_int, vz_int), axis = 2), "z_phase_interacting", "z")
plt.show(block = False)

## Without interaction between particles
z_nonint = positions_nonint[:,:,2]; vz_nonint = velocities_nonint[:,:,2]
plot_particle_phase(num_particles, np.stack((z_nonint, vz_nonint), axis = 2), "z_phase_noninteracting", "z")
plt.show()



############ N-PARTICLE SIMULATIONS W/ BROAD RANGE OF ω_V ############

f, ω_V, n_particles = read_file_resonance("resonance.txt")

c = ["#de82b4", "#37c6ff", "olivedrab"]
for i in range(len(f)):
    plt.scatter(ω_V, n_particles[i], color = c[i], label = r"$f = $" + f"{f[i]}", s = 5)
    plt.plot(ω_V, n_particles[i], color = c[i], linestyle = '--', alpha = 0.5)
plt.legend(markerscale = 2, fontsize = 12)
plt.xlabel(r"Applied frequency $\omega_V$ [MHz]", fontsize = 12)
plt.ylabel(r"Number of particles left", fontsize = 12)
plt.tight_layout()
plt.savefig(join(datapath, "particles_left_broadrange.pdf"))
plt.show()



############ N-PARTICLE SIMULATIONS W/ NARROW RANGE OF ω_V ############

f, ω_V, n_particles = read_file_resonance("resonance_wo_Coulomb.txt")

for i in range(len(f)):
    plt.scatter(ω_V, n_particles[i], color = c[i], label = r"$f = $" + f"{f[i]}", s = 5)
    plt.plot(ω_V, n_particles[i], color = c[i], linestyle = '--', alpha = 0.5)
plt.legend(markerscale = 2, fontsize = 12)
plt.xlabel(r"Applied frequency $\omega_V$ [MHz]", fontsize = 12)
plt.ylabel(r"Number of particles left", fontsize = 12)
plt.tight_layout()
plt.savefig(join(datapath, "particles_left_narrowrange.pdf"))
plt.show()


f, ω_V, n_particles = read_file_resonance("resonance_w_Coulomb.txt")

for i in range(len(f)):
    plt.scatter(ω_V, n_particles[i], color = c[i], label = r"$f = $" + f"{f[i]}", s = 5)
    plt.plot(ω_V, n_particles[i], color = c[i], linestyle = '--', alpha = 0.5)
plt.legend(markerscale = 2, fontsize = 12)
plt.xlabel(r"Applied frequency $\omega_V$ [MHz]", fontsize = 12)
plt.ylabel(r"Number of particles left", fontsize = 12)
plt.tight_layout()
plt.savefig(join(datapath, "particles_left_narrowrange_Coloumb.pdf"))
plt.show()