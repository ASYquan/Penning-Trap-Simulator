#pragma once
#include <armadillo>

/**
 * @brief Class for particle objects
 * @param q Charge of particle
 * @param m Mass of particle
 * @param r Position of particle
 * @param v Velocity of particle 
*/
class Particle {
private:
    double q;
    double m;
    arma::vec r;
    arma::vec v;

public:
    Particle(double q, double m);
    Particle(double q, double m, arma::vec r, arma::vec v);
    ~Particle();

    double    get_q() const;
    double    get_m() const;
    arma::vec get_r() const;
    arma::vec get_v() const;

    void set_r(arma::vec r);
    void set_v(arma::vec v);

};