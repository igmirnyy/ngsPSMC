#ifndef BAYES_H
#define BAYES_H
#include <vector>
#include <random>
#include <limits>
#include <psmcreader.h>

class Trajectory {
public:
    double* tk;
    double* epsize;
    double* emis;
    double* stationary;
    double** P;
    int tk_l;
    double loglikelihood;
    Trajectory(int tk_l) : tk_l(tk_l), loglikelihood(-std::numeric_limits<double>::infinity()) {
        this->tk = new double[tk_l];
        this->epsize = new double[tk_l];
        this->emis = new double[2 * this->tk_l ];
        this->stationary = new double[tk_l];
        this->P = new double*[8];
        for (int i = 0; i < 8; i++) {
            this->P[i] = new double[this->tk_l];
        }
    };

    Trajectory(double value, int tk_length, double from, double to);
    void calculate_P(double rho);
    void calculate_emission(double theta);
    ~Trajectory(){
        delete[] this->tk;
        delete[] this->epsize;
        delete[] this->emis;
        delete[] this->stationary;
        for (int i = 0; i < 8; i++) {
            delete[] this->P[i];
        }
        delete[] this->P;
    }
};

template<typename D1, typename D2, typename D3>
class TrajectoryFactory {
public:
    TrajectoryFactory(D1 dist_t0, D2 dist_tn, D3 dist_epsize) : dist_t0(dist_t0), dist_tn(dist_tn), dist_epsize(dist_epsize), rng(rd()) {};
    Trajectory create_trajectory(int tk_length) {
        double t0 = exp(dist_t0(rng)), tn = exp(dist_tn(rng));
        auto traj = Trajectory(tk_length);
        for (int i = 0; i < tk_length; i++) {
            traj.tk[i] = t0 + (tn - t0) * i / (tk_length - 1);
            traj.epsize[i] = exp(dist_epsize(rng));
        }
        return traj;
    };

    Trajectory* create_trajectories(int num_trajectories, int tk_length, double theta, double rho) {
        Trajectory* trajectories = new Trajectory[num_trajectories];
        # pragma omp parallel for
        for (int i = 0; i < num_trajectories; i++) {
            trajectories[i] = this->create_trajectory(tk_length);
            trajectories[i].calculate_emission(theta);
            trajectories[i].calculate_P(rho);
        }
        return trajectories;
    }

private:
    std::random_device rd;
    std::mt19937 rng;
    D1 dist_t0;
    D2 dist_tn;
    D3 dist_epsize;
};

void integrate_trajectories(Trajectory* trajectories, int num_trajectories, double from, double to);
void bayes_fit(rawdata* data, int n_chr, int num_trajectories, int tk_l, double theta, double rho);
double forward(Trajectory const& traj, double* gls, int length);
#endif