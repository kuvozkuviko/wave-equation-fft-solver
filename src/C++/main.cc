#include "main.h"
#include "ffttest.h"

using namespace std;
typedef vector<double> state_type;

const size_t N = 210;
const double L = 20;
const double dt = 0.1;
const double Tmax = 50;
const double c = 0.5;
const double x0 = L / 2;


string results_file("Results.txt");
string parameters_file("Parameters.txt");


int main(int argc, char **argv) {

    ofstream outres(results_file);
    ofstream outparam(parameters_file);

    WavePDESolver solver{N, L, dt, Tmax, c, x0, outres, outparam};

    solver.initialise();
    
    cout << "Initial state of wave function:" << endl;
    for (auto I : solver.getPhi()) {
        cout << I << " ";
    }
    cout << endl;

    fftw_execute_r2r(solver.getFFTFW(), solver.getPhi().data(), solver.getPhi().data());

    cout << "DFT values:" << endl;
    for (auto I : solver.getPhi()) {
        cout << I << " ";
    }
        cout << endl;

    solver.integrate_PDE(solver.getPhi());

    cout << "After integration:" << endl;
    for (auto I : solver.getPhi()) {
        cout << I << " ";
    }
    cout << endl;

    solver.parametersFile();
    
    outres.close();
    outparam.close();
    return 0;
}
