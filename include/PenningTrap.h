#pragma once
#include "Particle.h"
#include <vector>
#include <string>
#include <armadillo>
#include <complex>
using arma::vec;
using std::vector;

/**
 * - The PenningTrap class uses an electric field potential and magnetic field to calculate the forces on the particles in the trap. 
 * - It it can also calculate the time evolution of the particles in the trap, takin into account the Coulomb interactions between the particles, and the time dependency of the electric field.
*/
class PenningTrap {
private:
    double B0;
    double V0;
    double d;
    vector<Particle> particles;

public:
    /**
    * @brief Construct a new Penning Trap object
    * @param B0 Magnetic field strength
    * @param V0 Applied potential
    * @param d Width of trap
    * @param particles Vector of particles in trap
    */
    PenningTrap(double B0, double V0, double d, vector<Particle> particles);

    // Destructor
    ~PenningTrap();

    /**
     * @brief Add particle to trap
     * @param p Particle to be added
    */
    void AddParticle(const Particle& p);

    /**
     * @brief Add vector of particles to trap
     * @param particles Vector of particles to be added
    */
    void AddParticles(vector<Particle> const &particles);

    /**
     * @brief Add random particle to trap
     * @param n_particles Number of particles to be added
     * @param q Charge of particles
     * @param m Mass of particles
     * @param seed_value Seed value for random number generator
    */
    void AddRandomParticles(size_t n_particles, double q = 1.0, double m = 40.078, int seed_value = 123);

    //Remove all particles from trap
    void ClearParticles();

    /**
     * @return Number of particles in trap
    */
    int get_n_Particles();

    /**
     * @brief Evaluates the electric field at point r=(x,y,z). Return zero if the particle is outside the trap.
     * @param r Position vector
     * @return Electric field vector
    */
    vec E_field(vec const &r);

    /**
     * @brief Evaluates the electric field at point r=(x,y,z) at time t. Return zero if the particle is outside the trap.
     * @param r Position vector
     * @param t Time
     * @param f Frequency of electric field
     * @param ω Angular frequency of electric field
     * @return Electric field vector
    */
    vec E_field(vec const &r, double t, double f, double ω);

    /**
     * @brief Evaluates the magnetic field as long as the particle is inside the trap. 
     * @param r Position vector
     * @return Magnetic field vector
    */
    vec B_field(vec const &r);

    /**
     * @brief Evaluates the force on a particle from the magnetic and electric field. 
     * @param q Charge of particle
     * @param r Position vector
     * @param v Velocity vector
     * @return Force vector
     */
    vec ForceField(double q, vec const &r, vec const &v);

    /**
     * @brief Evaluates the force on a particle from the magnetic field and time-dependent electric.
     * @param q Charge of particle
     * @param r Position vector
     * @param v Velocity vector
     * @param t Time
     * @param f Amplitude 
     * @param ω Angular frequency of electric field
     * @return Force vector
    */
    vec ForceField(double q, vec const &r, vec const &v, double t, double f, double ω);

    /**
     * @brief Evaluates the force on a particle from another particle. 
     * @param p1 Particle acted on
     * @param p2 Particle acting
     * @param r1 Position vector of p1
     * @param r2 Position vector of p2
    */
    vec ForceParticle(Particle const &p1, Particle const &p2, vec const &r1, vec const &r2);

    /**
     * @brief Evaluates the force on a particle from a set of particles. Makes sure not to include the force from itself.
     * @param particles Vector of particles
     * @param p Particle
     * @param r Position vector
     * @return Force vector
    */
    vec ForceParticles(vector<Particle> const &particles, Particle const &p, vec const &r);

    /**
     * @brief Uses the analytical formulas to calculate the trajectory of a single partcle in the trap
     * @param T Total time
     * @param N Number of steps
     * @return Vector of x-positions
     * @return Vector of y-positions
     * @return Vector of z-positions
    */
   void Analytic(double T, size_t N, vec &x, vec &y, vec &z);


    /**
     * @brief Uses the Forward Euler method to calculate the time evolution of the particles in the trap.
     * @param T Total time
     * @param N Number of steps
     * @param Coulomb_interactions If true, includes Coulomb interactions between particles
     * @param Time_dependency If true, includes time dependency of electric field
     * @param t Current time-step
     * @param f Amplitude of electric field
     * @param ω Angular frequency of electric field
    */
    void ForwardEuler(double T, size_t N, bool Coulomb_interactions = false, 
             bool Time_dependency = false, double t = 0, double f = 0.0, double ω = 0.0);

    /**
     * @brief Uses the Runge-Kutta 4 method to calculate the time evolution of the particles in the trap.
     * @param T Total time
     * @param N Number of steps
     * @param Coulomb_interactions If true, includes Coulomb interactions between particles
     * @param Time_dependency If true, includes time dependency of electric field
     * @param t Current time-step
     * @param f Amplitude of electric field
     * @param ω Angular frequency of electric field
    */
    void RK4(double T, size_t N, bool Coulomb_interactions = false, 
             bool Time_dependency = false, double t = 0, double f = 0.0, double ω = 0.0);


    /**
     * @brief Calculates the time evolution of the particles in the trap using the specified method.
     * @param T Total time
     * @param N Number of steps
     * @param method Method used to calculate time evolution. Can be "ForwardEuler" or "RK4"
     * @param fileName Name of text file to write position and velocity data, without file extension
     * @param Coulomb_interactions If true, includes Coulomb interactions between particles
     * @param Time_dependency If true, includes time dependency of electric field
     * @param f Amplitude of electric field
     * @param ω Angular frequency of electric field
    */
    void TimeEvolution(double T, size_t N, std::string method, std::string fileName, bool Coulomb_interactions = false, 
             bool Time_dependency = false, double f = 0.0, double ω = 0.0);

};