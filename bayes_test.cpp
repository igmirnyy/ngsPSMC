#include "bayes.h"
#include <vector>
#include <random>

int main(){
    int tk_length = 16;
    double from = 0.0, to = 15.0;
    std::normal_distribution<double> d1(from, 1);
    std::normal_distribution<double> d2(to, 1);
    std::normal_distribution<double> d3(2, 1);
    TrajectoryFactory<std::normal_distribution<double>,std::normal_distribution<double>,std::normal_distribution<double>> fact(d1,d2,d3);
    std::vector<Trajectory> trajectories= fact.create_trajectories(100, 20);
    for(auto& traj: trajectories){
        traj.loglikelihood = 0;
    }
    // for (double i = 1; i < 10.5; i += 1) {
    //     Trajectory traj = Trajectory::create_constant(i, tk_length, from, to);
    //     traj.loglikelihood = 0;
    //     trajectories.push_back(traj);
    // }
    integrate_trajectories(trajectories, from, to);
    return 0;
}