#include "../include/Particle.h"
#include <armadillo>

using arma::vec;

// Partial constructor
Particle::Particle(double q, double m) 
    : Particle(q, m, vec{0,0,0}, vec{0,0,0}) {}

// Full constructor
Particle::Particle(double q, double m, vec r, vec v) 
    : q{q}, m{m}, r{r}, v{v} {}

Particle::~Particle() {}

double Particle::get_q() const { return q; }
double Particle::get_m() const { return m; }
vec    Particle::get_r() const { return r; }
vec    Particle::get_v() const { return v; }

void Particle::set_r(vec r) { this->r = r; }
void Particle::set_v(vec v) { this->v = v; }


