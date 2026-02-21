#pragma once

#include "main.h"

using namespace std;

class WavePDESolver {
public:
    using state_type = vector<complex<double>>;
    WavePDESolver(size_t _N, double _L, double _dt, double _Tmax, double _c, double _x0, ofstream &_outres, ofstream &_outparam)
        : N(_N), L(_L), dt(_dt), Tmax(_Tmax), c(_c), x0(_x0), outres(_outres), outparam(_outparam), t(0), n(_N), x_n(_N), phi(_N, 0.0) {

        fftfw = fftw_plan_r2r_1d(N, 0, 0, FFTW_R2HC, FFTW_ESTIMATE);
        fftbk = fftw_plan_r2r_1d(N, 0, 0, FFTW_HC2R, FFTW_ESTIMATE);
        }

    ~WavePDESolver() {

        fftw_destroy_plan(fftfw);
        fftw_destroy_plan(fftbk);
    }
    
    vector<double>& getPhi() {
        return phi; 
    }

    const vector<double>& getPhi() const {
        return phi;
    }

    const fftw_plan& getFFTFW() const {
    return fftfw;
    }
    const fftw_plan& getFFTBK() const {
    return fftbk;
    }

    void initialise();
    void equations(const state_type&, state_type&, const double);
    void integrate_PDE(vector<double>&);
    void inverseFourierTransform(const state_type&, vector<double>&);
    void parametersFile() const;

private:
    size_t N;
    double L;
    double dt;
    double Tmax;
    double c;
    double x0;
    ofstream &outres;
    ofstream &outparam;
    double t;
    vector<int> n;
    vector<double> x_n;
    vector<double> phi;
    fftw_plan fftfw;
    fftw_plan fftbk;
};

