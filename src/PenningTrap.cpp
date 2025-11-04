#include <vector>
#include <string>
#include <chrono>
#include <complex>

#include "../include/PenningTrap.h"
#include "../include/Particle.h"

using arma::sin;
using arma::cos;
using arma::vec;

// constructor
PenningTrap::PenningTrap(double B0, double V0, double d, std::vector<Particle> particles)
    : B0{B0}, V0{V0}, d{d}, particles{particles} {}

// destructor
PenningTrap::~PenningTrap() {}


void PenningTrap::AddParticle(Particle const &p) {
    particles.push_back(p);
}

void PenningTrap::AddParticles(std::vector<Particle> const &particles) {
    for (Particle const &p : particles) {
        AddParticle(p);
    }
}

// add random particle to trap
void PenningTrap::AddRandomParticles(size_t n_particles, double q, double m, int seed_value) {
    arma::arma_rng::set_seed(seed_value);
    for (size_t i {}; i < n_particles; i++) {
        arma::vec r = arma::vec(3).randn() * 0.1 * d;  // random initial position
        arma::vec v = arma::vec(3).randn() * 0.1 * d;  // random initial velocity
        Particle p {q, m, r, v};
        particles.push_back(p);
    }
}

void PenningTrap::ClearParticles() {
    particles.clear();
}

// number of particles in trap
int PenningTrap::get_n_Particles() {
    int n_particles {0};
    for (size_t i{};i < particles.size(); i++) {
        double abs_r = arma::norm(particles.at(i).get_r());
        if (abs_r < d) {
            n_particles++;
        }
    }
    return n_particles;
}

// External electric field at point r=(x,y,z)
arma::vec PenningTrap::E_field(arma::vec const &r) {
    double abs_r = arma::norm(r);
    if (abs_r > d) {
        return arma::vec{0, 0, 0};
    }
    else{
        double x = r.at(0), y =  r.at(1), z =  r.at(2);
    
        double V0_d = V0/(2*d*d);  // V0/(2d^2)
        double E_x  =  V0_d * 2*x;
        double E_y  =  V0_d * 2*y;
        double E_z  = -V0_d * 4*z;
        return arma::vec{E_x, E_y, E_z};
    }
}

arma::vec PenningTrap::E_field(arma::vec const &r, double t, double f, double ω) {
    arma::vec E = E_field(r)*(1 + f*cos(ω*t));
    return E;
}

// External magnetic field at point r=(x,y,z)
arma::vec PenningTrap::B_field(arma::vec const &r) {
    double abs_r = arma::norm(r);
    if (abs_r > d) {
        return arma::vec{0,0,0};
    }
    else {
        return arma::vec{0, 0, B0};
    }
}


vec PenningTrap::ForceField(double q, vec const &r, vec const &v) {
    return q*E_field(r) + q*arma::cross(v, B_field(r));
}

vec PenningTrap::ForceField(double q, vec const &r, vec const &v, double t, double f, double ω) {
    return q*E_field(r, t, f, ω) + q*arma::cross(v, B_field(r));
}

vec PenningTrap::ForceParticle(Particle const &p1, Particle const &p2, vec const &r1, vec const &r2) {
    double k_e  {1.38935333e5}; // u(µm)^3 (µs)^(-2) * e^(-1)
    double q1 {p1.get_q()}, q2 {p2.get_q()}; // Particle charges
    double r_norm = arma::norm(r1 - r2); // Distance between particles
    vec    r_unit = (r1 - r2)/r_norm; // Unit vector pointing from p2 to p1

    vec F {k_e*(q1*q2)/(pow(r_norm, 2)) * r_unit};
    return F;
}

vec PenningTrap::ForceParticles(std::vector<Particle> const &particles, Particle const &p, vec const &r) {
    vec F {0, 0, 0};
    for (Particle const &p2 : particles) {
        if (&p != &p2) {
            F += ForceParticle(p, p2, r, p2.get_r());
        }
    }
    return F;
}


void PenningTrap::Analytic(double T, size_t N, vec &x, vec &y, vec &z) {
    Particle &p = particles.at(0);

    double ω0 = p.get_q()*B0/p.get_m();
    double ωz = std::sqrt(2*p.get_q()*V0/(p.get_m()*pow(d, 2)));

    double ωp = (ω0 + std::sqrt(pow(ω0, 2) - 2*pow(ωz, 2)))/2;
    double ωm = (ω0 - std::sqrt(pow(ω0, 2) - 2*pow(ωz, 2)))/2;
    double Ap = (p.get_v()(1) + ωm*p.get_r()(0))/(ωm - ωp);
    double Am = - (p.get_v()(1) + ωp*p.get_r()(0))/(ωm - ωp);

    vec t = arma::linspace(0.0, T, N);
    std::complex<double> iota(0.0, 1.0);

    x = arma::real(Ap*arma::exp(- iota*ωp*t) + Am*arma::exp(- iota*ωm*t));
    y = arma::imag(Ap*arma::exp(- iota*ωp*t) + Am*arma::exp(- iota*ωm*t));
    z = p.get_r()(2)*cos(ωz*t);
}


void PenningTrap::ForwardEuler(double T, size_t N, bool Coulomb_interactions, bool Time_dependency, double t, double f, double ω) {
    double dt {T/N};
    //Loop over all particles in the trap
    for (size_t i{}; i < particles.size(); i++) {
        Particle &p = particles.at(i);
        vec v = p.get_v();
        vec r = p.get_r();
        vec F_total {0, 0, 0};

        if (Time_dependency) {
            F_total += ForceField(p.get_q(), r, v, t, f, ω); 
        }
        
        else {
            F_total += ForceField(p.get_q(), r, v);
        }

        
        //Force from other particles
        if (Coulomb_interactions) {
            F_total += ForceParticles(particles, p, r);
        }

        //Update velocity and position
        p.set_v(v + dt*F_total/p.get_m());
        p.set_r(r + dt*v);
    }
}


void PenningTrap::RK4(double T, size_t N, bool Coulomb_interactions, bool Time_dependency, double t, double f, double ω) {
    double dt {T/N};
    //Loop over all particles in the trap
    for (size_t i {}; i < particles.size(); i++) {
        Particle &p = particles.at(i);
        vec v = p.get_v();
        vec r = p.get_r();
        double m = p.get_m();
        double q = p.get_q();

        //init k1, k2, k3, k4
        vec k1_v{}, k2_v{}, k3_v{}, k4_v{};
        vec k1_r{}, k2_r{}, k3_r{}, k4_r{};

        vec F1 {}, F2 {}, F3 {}, F4 {};

        vec E = E_field(r);
        if (Time_dependency && Coulomb_interactions) {
            F1 = ForceField(q, r, v, t, f, ω) + ForceParticles(particles, p, r);
            k1_v = F1/m;
            k1_r = v;

            F2 =  ForceField(q, r + dt*k1_r/2, v + dt*k1_v/2, t + dt/2, f, ω) + ForceParticles(particles, p, r + dt*k1_r/2);
            k2_v = F2/m;
            k2_r = v + dt*k1_v/2;

            F3 =  ForceField(q, r + dt*k2_r/2, v + dt*k2_v/2, t + dt/2, f, ω) + ForceParticles(particles, p, r + dt*k2_r/2);
            k3_v = F3/m;
            k3_r = v + dt*k2_v/2;

            F4 =  ForceField(q, r + dt*k3_r, v + dt*k3_v, t + dt, f, ω) + ForceParticles(particles, p, r + dt*k3_r);
            k4_v = F4/m;
            k4_r = v + dt*k3_v;
        }
        
        else if (Time_dependency) {
            F1 = ForceField(q, r, v, t, f, ω);
            k1_v = F1/m;
            k1_r = v;

            F2 =  ForceField(q, r + dt*k1_r/2, v + dt*k1_v/2, t + dt/2, f, ω);
            k2_v = F2/m;
            k2_r = v + dt*k1_v/2;

            F3 =  ForceField(q, r + dt*k2_r/2, v + dt*k2_v/2, t + dt/2, f, ω);
            k3_v = F3/m;
            k3_r = v + dt*k2_v/2;

            F4 =  ForceField(q, r + dt*k3_r, v + dt*k3_v, t + dt, f, ω);
            k4_v = F4/m;
            k4_r = v + dt*k3_v;
        }

        else if (Coulomb_interactions) {
            F1 = ForceField(q, r, v) + ForceParticles(particles, p, r);
            k1_v = F1/m;
            k1_r = v;

            F2 =  ForceField(q, r + dt*k1_r/2, v + dt*k1_v/2) + ForceParticles(particles, p, r + dt*k1_r/2);
            k2_v = F2/m;
            k2_r = v + dt*k1_v/2;

            F3 =  ForceField(q, r + dt*k2_r/2, v + dt*k2_v/2) + ForceParticles(particles, p, r + dt*k2_r/2);
            k3_v = F3/m;
            k3_r = v + dt*k2_v/2;

            F4 =  ForceField(q, r + dt*k3_r, v + dt*k3_v) + ForceParticles(particles, p, r + dt*k3_r);
            k4_v = F4/m;
            k4_r = v + dt*k3_v;
        }

        else {
            F1 = ForceField(q, r, v);
            k1_v = F1/m;
            k1_r = v;

            F2 =  ForceField(q, r + dt*k1_r/2, v + dt*k1_v/2);
            k2_v = F2/m;
            k2_r = v + dt*k1_v/2;

            F3 =  ForceField(q, r + dt*k2_r/2, v + dt*k2_v/2);
            k3_v = F3/m;
            k3_r = v + dt*k2_v/2;

            F4 =  ForceField(q, r + dt*k3_r, v + dt*k3_v);
            k4_v = F4/m;
            k4_r = v + dt*k3_v;
        } 

        //Update velocity and position
        p.set_v(v + dt * (k1_v + 2*k2_v + 2*k3_v + k4_v)/6);
        p.set_r(r + dt * (k1_r + 2*k2_r + 2*k3_r + k4_r)/6);
    }
}


void PenningTrap::TimeEvolution(double T, size_t N, std::string method, std::string fileName, bool Coulomb_interactions, 
                                bool Time_dependency, double f, double ω) {

    std::ofstream PositionFile;
    std::ofstream VelocityFile;

    PositionFile.open("data/" + fileName + "_position.txt");
    PositionFile << particles.size() << std::endl;

    if (method != "Analytic") {
        VelocityFile.open("data/" + fileName + "_velocity.txt"); // TODO: Write positions
        VelocityFile << particles.size() << std::endl;
    }
    
    if (method == "RK4") {
        double dt {T/N};    // [µs] Time step
        for (size_t i {}; i < N; i++) {
            //write positions to file
            for (size_t j {}; j < particles.size(); j++) {
                Particle p = particles.at(j);
                PositionFile << p.get_r()(0) << " " << p.get_r()(1) << " " << p.get_r()(2) << ", ";
                VelocityFile << p.get_v()(0) << " " << p.get_v()(1) << " " << p.get_v()(2) << ", ";
            }
            PositionFile << "\n";
            VelocityFile << "\n";
            RK4(T, N, Coulomb_interactions, Time_dependency, i*dt, f, ω);
        }
    }

    else if (method == "ForwardEuler") {
        double dt {T/N};    // [µs] Time step
        for (size_t i {}; i < N; i++) {
            //write positions to file
            for (size_t j {}; j < particles.size(); j++) {
                Particle p = particles.at(j);
                PositionFile << p.get_r()(0) << " " << p.get_r()(1) << " " << p.get_r()(2) << ", ";
                VelocityFile << p.get_v()(0) << " " << p.get_v()(1) << " " << p.get_v()(2) << ", ";
            }
            PositionFile << "\n";
            VelocityFile << "\n";
            ForwardEuler(T, N, Coulomb_interactions, Time_dependency, i*dt, f, ω);
        }
    }

    else if (method == "Analytic") {
        vec x {}; vec y {}; vec z {};
        Analytic(T, N, x, y, z);
        for (size_t i {}; i < N; i++) {
            //write positions to file
            PositionFile << x.at(i) << " " << y.at(i) << " " << z.at(i) << ", ";
            PositionFile << "\n";
        }
    }

    else {throw std::invalid_argument("'Method' must be either 'RK4', 'ForwardEuler' or 'Analytic', not: '" + method );} // TODO: Raise error
    }
