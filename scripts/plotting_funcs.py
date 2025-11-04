import numpy as np
import matplotlib.pyplot as plt
import os
from os.path import join
from typing import Tuple

filepath = os.path.dirname(os.path.abspath(__file__))
datapath = join(filepath.split("scripts")[0], "data")



def read_file(filename: str) -> Tuple[int, np.ndarray]:
    '''
    Extracts particle data from a file and returns it as a numpy array.
    ## Params
    - filename: name of the file without the extension
    ## Returns
    - num_particles: [int] number of particles
    - data: [np.ndarray] data of the particles
    '''
    with open(join(datapath, filename)) as file:
        #number of particles is the first line in the file
        num_particles = int(file.readline())
        lines = file.readlines()
        rows = len(lines)
        colums = num_particles
        dims = 3
        data = np.zeros((rows, colums, dims))

        for row, line in enumerate(lines):
            for col, val in enumerate(line.split(",")[:-1]):
                data[row,col,:] = np.array(val.split(), dtype=np.float64)
    
    return num_particles, data


def read_pos_vel(filename: str, vel: bool = True) -> Tuple[int, np.ndarray, np.ndarray]:
    '''
    Extracts, number of particles, positions and velocities from a file and returns it as a numpy arrays. Assumes number of particles is the same in both files.
    ## Params
    - filename: name of the file without the extension
    - vel: whether or not to extract velocity data

    ## Returns
    - num_particles: [int] number of particles
    - positions: [np.ndarray] positions of the particles
    - velocities: [np.ndarray] velocities of the particles
    '''
    num_particles, positions = read_file(join(datapath, filename + "_position.txt")) 

    if vel == True:
        num_particles, velocities = read_file(join(datapath, filename + "_velocity.txt"))
        return num_particles, positions, velocities
    else:
        return num_particles, positions


def plot_particles_pos(n: int, pos: np.ndarray, filename: str, dim3: bool = False) -> None:
    '''
    Plots the positions of the particles in 3D or the xy-plane. 
    ## Params
    - n: [int] number of particles
    - pos: [np.ndarray] pos of the particles
    - filename: [str] name of the file to save the plot as
    - dim3: [bool] whether or not to plot in 3D
    '''
    if dim3:
        ax = plt.figure().add_subplot(projection = '3d')

        for particle in range(n):
            x = pos[:,particle,0]; y = pos[:,particle,1]; z = pos[:,particle,2]
            ax.plot(x, y, z, label = f"Particle {particle+1}")
            ax.scatter(x[-1], y[-1], z[-1], 'o', label = f"Particle {particle+1} end", color='magenta')

        plt.xlabel(r"$x$ [µm]")
        plt.ylabel(r"$y$ [µm]")
        ax.set_zlabel(r"$z$ [µm]")
        ax.legend(loc='upper left')
        plt.axis('equal')
        plt.savefig(join(datapath, filename + ".pdf"))

    else: 
        ax = plt.figure().add_subplot()
        for particle in range(n):
            x = pos[:,particle,0]; y = pos[:,particle,1];
            plt.plot(x, y, label = f"Particle {particle+1}")
            plt.plot(x[-1], y[-1], 'o', label = f"Particle {particle+1} end", color='magenta')

        plt.xlabel(r"$x$ [µm]")
        plt.ylabel(r"$y$ [µm]")
        plt.legend(loc='upper left')
        plt.axis('equal')
        plt.savefig(join(datapath, filename + ".pdf"))


def plot_particle_phase(n: int, phase: np.ndarray, filename: str, axis: str) -> None:
    '''
    Plot the phase space of the particles on a given axis.
    ## Params
    - n: [int] number of particles
    - phase: [np.ndarray] phase space of the particles
    - filename: [str] name of the file to save the plot as
    - axis: [str] axis to plot the phase space on
    '''
    ax = plt.figure().add_subplot()
    for particle in range(n):
        x = phase[:,particle,0]; vx = phase[:,particle,1];
        plt.plot(x, vx, label = f"Particle {particle+1}")
        plt.plot(x[-1], vx[-1], 'o', label = f"Particle {particle+1} end", color='magenta')


    plt.xlabel(rf"${axis}$ [µm]")
    plt.ylabel(rf"$v_{axis}$ [µm/s]")
    plt.legend(loc='upper left')
    plt.axis('equal')
    plt.savefig(join(datapath, filename + ".pdf"))


def read_file_resonance(filename: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    '''
    Extracts potential amplitude f, frequency ω_V and number of particles left and returns information in two seperate numpy arrays.
    ## Params
    - filename: name of the file without the extension
    ## Returns
    - f: [np.ndarray] array of amplitudes with length N_f
    - ω_V: [np.ndarray] array of applied frequencies with length N_ω
    - n_particles: [np.ndarray] array of size (N_f, N_ω) that contains number of particles left in the trap for each amplitude f and frequency ω_V
    '''
    with open(join(datapath, filename)) as file:
        f = []
        ω_V = []
        n_particles = [[]]

        amp, freq, n = file.readline().split(',')
        f.append(float(amp))
        ω_V.append(float(freq))
        n_particles[0].append(int(n))

        for line in file:
            amp, freq, n = line.split(',')
            amp = float(amp)

            if amp != f[-1]:
                f.append(amp)
                n_particles.append([])

            if len(f) == 1:
                ω_V.append(float(freq))

            n_particles[len(f)-1].append(int(n))
        
        f = np.array(f)
        ω_V = np.array(ω_V)
        n_particles = np.array(n_particles, dtype=np.float64)
        return f, ω_V, n_particles