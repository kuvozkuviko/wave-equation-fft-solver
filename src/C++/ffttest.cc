#include "ffttest.h"
#include <iostream>
#include <fstream>
#include <boost/numeric/odeint.hpp>

using namespace std;

namespace odeint = boost::numeric::odeint;

typedef vector<double> state_type;

void WavePDESolver::initialise() {
    for(size_t i=0; i<N; i++){
        n[i] = i;
    }
    for(size_t i=0; i<N; i++){
        x_n[i] = i*L/N;
    }
    for(size_t i=0; i<N; i++){
        phi[i] = exp(-pow(x_n[i]-x0, 2)/20.0);
    }
}

void WavePDESolver::integrate_PDE(vector<double> &phi) {
    state_type y(n.size(), 0.0);
    initialise();
    for (size_t i = 0; i < n.size(); ++i) {
        y[i] = phi[i];
    }

    odeint::runge_kutta_dopri5<state_type> stepper;
    
    outres << "Integrating:" << endl;

    while (t < Tmax) {
        stepper.do_step([this](const state_type &state, state_type &dxdt, double /*current_time*/) {
            this->equations(state, dxdt, c);
        }, y, t, dt);

        inverseFourierTransform(y, phi);

        outres << t << " ";
        
        for (const auto &val : phi) {
            outres << val << " ";
        }

        outres << endl;

        t += dt;
    }

}


void WavePDESolver::equations(const state_type &state, state_type &dxdt, const double c) {
    size_t M = state.size() / 2;
    for (size_t k = 0; k < M; ++k) {
        complex<double> phi_k = state[k];
        complex<double> psi_k = state[M + k];
        double omega_k = 2.0 * M_PI * k / L;        
        dxdt[k] = psi_k;
        dxdt[M + k] = -pow(c, 2) * pow(omega_k, 2) * phi_k;
    }
}

void WavePDESolver::inverseFourierTransform(const state_type &phi_hat, vector<double> &phi) {
    size_t phisize = phi.size();

    for (size_t i = 0; i < phisize; ++i) {
        phi[i] = real(phi_hat[i]);
    }

    fftw_execute(getFFTBK());

    double norm = 1.0 / N;
    for (size_t i = 0; i <phisize; ++i) {
        phi[i] *= norm;
    }
}


void WavePDESolver::parametersFile() const {
    outparam << "The parameters used are: " << endl;
    outparam << "N: " << N << endl;
    outparam << "L: " << L << endl;
    outparam << "dt: " << dt << endl;
    outparam << "Tmax: " << Tmax << endl;
    outparam << "c: " << c << endl;
    outparam << "x0: " << x0 << endl;
}