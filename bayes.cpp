#include "bayes.h"
#include <cmath>
#include <stdio.h>
#include <compute.h>

const int INTEGRATION_POINTS = 25;

double addProtect2(double a, double b) {
    //function does: log(exp(a)+exp(b)) while protecting for underflow
    if (!isfinite(a) && !isfinite(b))
        return a;
    double maxVal;// = std::max(a,b));
    if (a > b)
        maxVal = a;
    else
        maxVal = b;
    double sumVal = exp(a - maxVal) + exp(b - maxVal);
    return log(sumVal) + maxVal;
}

Trajectory::Trajectory(double value, int tk_length, double from, double to) {
    this->tk = new double[tk_length];
    this->epsize = new double[tk_length];
    for (int i = 0; i < tk_length; i++) {
        tk[i] = from + (to - from) * i / (tk_length - 1);
        epsize[i] = value;
    }
}


void integrate_trajectories(Trajectory* trajectories, int num_trajectories, double from, double to) {
    double addProtect2(double a, double b);
    double log_sum = -std::numeric_limits<double>::infinity();
    std::array<double, INTEGRATION_POINTS> tk;
    std::array<double, INTEGRATION_POINTS> epsize;
    for (int i = 0; i < INTEGRATION_POINTS; i++) {
        tk[i] = from + (to - from) * i / (INTEGRATION_POINTS - 1);
        epsize[i] = 0;
        printf("%f\t%f\n", tk[i], epsize[i]);
    }
    for (int i = 0; i < num_trajectories; i++) {
        printf("%lf %lf\n", log_sum, trajectories[i].loglikelihood);
        log_sum = addProtect2(log_sum, trajectories[i].loglikelihood);
    }
    printf("%lf\n", log_sum);
    for (int i = 0; i < num_trajectories; i++) {
        double weight = exp(trajectories[i].loglikelihood - log_sum);
        printf("weight %lf\n", weight);
        int j = 0, tk_index = 0;
        while (j < trajectories[i].tk_l) {
            while (tk_index < INTEGRATION_POINTS && trajectories[i].tk[i] >= tk[tk_index]) {
                epsize[tk_index] += weight * trajectories[i].epsize[i];
                // printf("%d, %d, traj.tk[i]=%lf, tk[tk_index]=%lf\n", i, tk_index, trajectories[i].tk[i], tk[tk_index]);
                tk_index++;
            }
            i++;
        }
    }
    for (int i = 0; i < INTEGRATION_POINTS; i++) {
        printf("%f\t%f\n", tk[i], epsize[i]);
    }
}

void Trajectory::calculate_P(double rho) {
    ComputeP1(this->tk, this->tk_l, P[1], this->epsize, rho);
    ComputeP5(this->tk, this->tk_l, P[5], this->epsize);
    ComputeP6(this->tk, this->tk_l, P[6], this->epsize, rho);
    ComputeP2(this->tk_l, P[2], P[5]);
    ComputeP3(this->tk, this->tk_l, P[3], this->epsize, rho);
    ComputeP4(this->tk, this->tk_l, P[4], this->epsize, rho);
    ComputeP7(this->tk, this->tk_l, P[7], P[3], this->epsize, rho);
    ComputeP0(this->tk_l, P[0], P[5]);
    calculate_stationary_norm(this->tk_l, this->stationary, this->P);
}

void Trajectory::calculate_emission(double theta) {
    double nontmpdir[tk_l];
    double expectCoalT[tk_l];
    int emis_approx = 0;
    if (emis_approx == 0)
        ComputeP1(tk, tk_l, nontmpdir, epsize, theta);
    else if (emis_approx == 1) {
        ComputeExpectedCoalTime(tk, tk_l, expectCoalT, epsize);
        for (int i = 0; i < tk_l; i++)
            nontmpdir[i] = -2 * theta * expectCoalT[i];
    }

    for (int j = 0;j < tk_l;j++) {//for each interval/state
        double inner = nontmpdir[j];///exp(-2.0*tk[j]*theta); // this part relates to issue #1
        this->emis[j] = inner;
        this->emis[j + tk_l] = 1 - inner;
    }
}



void ComputeR1(double* RS, int tk_l, double** P, double* fw_row) {
    RS[tk_l - 1] = 0;
    for (int i = tk_l - 2; i >= 0; i--) {
        RS[i] = RS[i + 1] + fw_row[i + 1];
    }
}
void ComputeR2(double* RS, int tk_l, double** P, double* fw_row) {
  double tmp = 0;
  for (unsigned i = 0; i < tk_l; i++) {
    double p1 = tmp * P[5][i];
    double p2 = fw_row[i] * P[6][i];
    double p3 = RS[i] * P[7][i];
    RS[tk_l + i] = p1 + p2 + p3;
    if (std::isnan(RS[tk_l + i])) {
      fprintf(stderr, "[hmm_psmc.h:computeR2] R2[%d] evaluates to NaN p5:%f tmp:%f p1:%f p2:%f p3:%f\n", i, P[5][i], tmp, p1, p2, p3);
      exit(0);
    }
    tmp = RS[tk_l + i];
  }
}

  void ComputeRs(double* RS, int tk_l,  double** P ,double* fw_row) {
    ComputeR1(RS, tk_l, P, fw_row);
    ComputeR2(RS, tk_l, P, fw_row);
  }

double forward(Trajectory const& traj, double* gls, int length, double* fw, double* RS) {
    double* R1 = RS;
    double* R2 = RS + traj.tk_l;
    double* prev = fw;
    double* curr = fw + traj.tk_l;
    double* tmp;
    for (int i = 0;i < traj.tk_l;i++) {
        prev[i] = traj.stationary[i];
    }

    double norm = 0, loglikelihood = 0;
    for (int v = 0;v < length ;v++) {
        ComputeRs(RS, traj.tk_l, traj.P, prev);//<-prepare R1,R2
        curr[0] = (prev[0] * (traj.P[1][0] + traj.P[4][0]) + R1[0] * traj.P[3][0]) * traj.emis[traj.tk_l * (gls[v]==500)];
        norm = curr[0];
        for (unsigned i = 1; i < traj.tk_l; i++) {
            curr[i] = (prev[i] * (traj.P[1][i] + traj.P[4][i]) + R2[i - 1] * traj.P[2][i] + R1[i] * traj.P[3][i]) * traj.emis[traj.tk_l * (gls[v]==500) + i];
            norm += curr[i];
        }
        for (unsigned i = 0; i < traj.tk_l; i++) {
            curr[i] /= norm;
        }
        loglikelihood += log(norm);
        tmp = prev;
        prev = curr;
        curr = tmp;

    }
    return loglikelihood;
}

void bayes_fit(rawdata* data, int n_chr, int num_trajectories, int tk_l, double theta, double rho){
    auto Factory = TrajectoryFactory<std::uniform_real_distribution<double>, std::uniform_real_distribution<double>, std::uniform_real_distribution<double>>
                (std::uniform_real_distribution<double>(0, 1), std::uniform_real_distribution<double>(0, 1), std::uniform_real_distribution<double>(0, 1));
}