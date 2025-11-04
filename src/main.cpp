#include <iostream>
#include <armadillo>
#include <chrono>

#include "../include/Particle.h"
#include "../include/PenningTrap.h"


using arma::vec;


int main() {
    /*
    Units:
    - Length: [µm] Micrometers
    - Time:   [µs] Microseconds
    - Mass:    [u] Atomic mass unit
    - Charge:  [e] Elementary charge
    */
    double B  {9.64852558e1};   // Magnetic field strength
    double B0 {B};              // Applied magnetic field
    double V  {9.65e7};         // [V] Voltage
    double V0 {25*V*1e-3};      // [V] Applied potential
    double d  {500};            // [µm] characteristic dimension of trap
    double m  {40.07745};       // [u] Proton mass
    double q  {1};              // [e] Proton charge


    // Create Particle objects
    Particle p1 {q, m, vec {20,  0, 20}, vec {0, 25, 0}}; 
    Particle p2 {q, m, vec {25, 25,  0}, vec {0, 40, 5}};

    // Create PenningTrap object for singular particle simulation
    {
        double T {50};                               // [µs] Total time
        vec N_vals {4'000, 8'000, 16'000, 32'000};   // Number of steps

        for (int N : N_vals) {
            // Create PenningTrap object for singular particle simulation
            std::vector<Particle> particle_FE {p1};
            std::vector<Particle> particle_RK4 {p1};
            std::vector<Particle> particle_A {p1};
            
            PenningTrap PT_FE {B0, V0, d, particle_FE};
            PenningTrap PT_RK4 {B0, V0, d, particle_RK4};
            PenningTrap PT_A {B0, V0, d, particle_A};

            std::string fileName_FE = "1_FE_" + std::to_string(N);
            std::string fileName_RK4 = "1_RK4_" + std::to_string(N);
            std::string fileName_A = "1_A_" + std::to_string(N);
            
            PT_FE.TimeEvolution(T, N, "ForwardEuler", fileName_FE, false, false);
            PT_RK4.TimeEvolution(T, N, "RK4", fileName_RK4, false, false);
            PT_A.TimeEvolution(T, N, "Analytic", fileName_A, false, false);
        }
    }

    // Penning trap with two particles
    {
        std::vector<Particle> particles {p1, p2};

        // Simulating with Coulomb interactions
        PenningTrap PT {B0, V0, d, particles};
        int n_particles = PT.get_n_Particles(); // Number of particles before time evolution
        double T {50};                      // [µs] Total time
        int N {4'000};                      // Number of steps
        std::string method {"RK4"};         // Integration method
        bool Coulomb_interactions {true};
        bool Time_dependency {false};

        // Use the format "<N_particles_>_<method>_<steps>_<interacting>"
        std::string fileName {std::to_string(n_particles) + "_" + method + "_" + std::to_string(N) + "_interacting"};    
        PT.TimeEvolution(T, N, method, fileName, Coulomb_interactions, Time_dependency);

        std::cout << "Number of particles left in trap: " << PT.get_n_Particles() << "/" << n_particles << "\n";


        // Simulating without Coulomb interactions
        PT.ClearParticles();
        PT.AddParticles(particles);
        Coulomb_interactions = false;
        fileName = std::to_string(n_particles) + "_" + method + "_" + std::to_string(N) + "_noninteracting";
        PT.TimeEvolution(T, N, method, fileName, Coulomb_interactions, Time_dependency);

        std::cout << "Number of particles left in trap: " << PT.get_n_Particles() << "/" << n_particles << "\n";
    }  

    {
        // Add random particles to PenningTrap
        std::vector<Particle> particles {};
        PenningTrap PT {B0, V0, d, particles};
        PT.AddRandomParticles(100);

        double T {500};     // [µs] Total time
        double N {40'000};  // Number of steps
        bool Coulomb_interactions {false};
        bool Time_dependency {true};
        std::vector<double> amplitudes = {0.1, 0.4, 0.7};
        std::string fileName {"f_ω_v_neglect"};
        
        // Open file for writing amplitudes and frequencies and write number of particles left in the box
        {
            std::ofstream resonance;
            resonance.open("data/resonance.txt");

            for (double f : amplitudes) {
                for (double ω_v {0.2}; ω_v <= 2.5; ω_v += 0.02) {
                    PT.ClearParticles();
                    PT.AddRandomParticles(100);

                    PT.TimeEvolution(T, N, "RK4", fileName, Coulomb_interactions, Time_dependency, f, ω_v);

                    resonance << f << ", " << ω_v << ", " << PT.get_n_Particles() << std::endl;
                    std::cout << "f: " << f << ", ω_v: " << ω_v << "\n";
                    std::cout << "Number of particles left in trap: " << PT.get_n_Particles() << "/" << 100 << "\n";
                }
            }
        }

        // Repeat last step with narrow frequency range both with and without Coloumb-interactions
        {
            std::ofstream resonance_wo_Coulomb;
            resonance_wo_Coulomb.open("data/resonance_wo_Coulomb.txt");

            for (double f : amplitudes) {
                for (double ω_v {1.34}; ω_v <= 1.44; ω_v += 0.005) {
                    Coulomb_interactions = false;
                    PT.ClearParticles();
                    PT.AddRandomParticles(100);

                    PT.TimeEvolution(T, N, "RK4", fileName, Coulomb_interactions, Time_dependency, f, ω_v);

                    resonance_wo_Coulomb << f << ", " << ω_v << ", " << PT.get_n_Particles() << std::endl;
                    std::cout << "f: " << f << ", ω_v: " << ω_v << "\n";
                    std::cout << "Number of particles left in trap: " << PT.get_n_Particles() << "/" << 100 << "\n";
                }
            }

            std::ofstream resonance_w_Coulomb;
            resonance_w_Coulomb.open("data/resonance_w_Coulomb.txt");

            Coulomb_interactions = true;
            for (double f : amplitudes) {
                for (double ω_v {1.34}; ω_v <= 1.44; ω_v += 0.005) {
                    PT.ClearParticles();
                    PT.AddRandomParticles(100);

                    PT.TimeEvolution(T, N, "RK4", fileName, Coulomb_interactions, Time_dependency, f, ω_v);

                    resonance_wo_Coulomb << f << ", " << ω_v << ", " << PT.get_n_Particles() << std::endl;
                    std::cout << "f: " << f << ", ω_v: " << ω_v << "\n";
                    std::cout << "Number of particles left in trap: " << PT.get_n_Particles() << "/" << 100 << "\n";
                }
            }
        }

    }    
    return 0;
}