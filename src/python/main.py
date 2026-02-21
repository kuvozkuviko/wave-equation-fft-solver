import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt
import pyfftw
from scipy.fftpack import fft, ifft

class WavePDESolver:
    def __init__(self, N, L, dt, Tmax, c, x0, outres, outparam):
        self.N = N
        self.L = L
        self.dt = dt
        self.Tmax = Tmax
        self.c = c
        self.x0 = x0
        self.outres = outres
        self.outparam = outparam
        self.t = 0
        self.n = np.arange(N)
        self.x_n = self.n * L / N
        self.phi = np.zeros(N)

        self.fftfw = pyfftw.interfaces.numpy_fft.fft
        self.fftbk = pyfftw.interfaces.numpy_fft.ifft

    def getPhi(self):
        return self.phi

    def initialise(self):
        self.phi = np.exp(-np.power(self.x_n - self.x0, 2) / 20.0)

    def equations(self, state, t, c):
        M = len(state) // 2
        dxdt = np.zeros_like(state)
        for k in range(M):
            phi_k = state[k]
            psi_k = state[M + k]
            omega_k = 2.0 * np.pi * k / self.L
            dxdt[k] = psi_k
            dxdt[M + k] = -np.power(c, 2) * np.power(omega_k, 2) * phi_k
        return dxdt
            

    def integrate_PDE(self):

        phi_hat = self.fftfw(self.phi)

        k = 2 * np.pi * np.fft.fftfreq(self.N, d=self.L/self.N)
        omega_k = self.c * np.abs(k)

        t = 0.0

        while t <= self.Tmax:

            phi_hat_t = phi_hat * np.cos(omega_k * t)

            phi_t = np.real(self.fftbk(phi_hat_t))

            self.outres.write(
                f"{t} {' '.join(map(str, phi_t.tolist()))}\n"
            )

            t += self.dt
            
    def inverseFourierTransform(self, phi_hat):
        self.phi = np.real(self.fftbk(phi_hat))
    
    def parametersFile(self):
        self.outparam.write("The parameters used are:\n")
        self.outparam.write(f"N: {self.N}\n")
        self.outparam.write(f"L: {self.L}\n")
        self.outparam.write(f"dt: {self.dt}\n")
        self.outparam.write(f"Tmax: {self.Tmax}\n")
        self.outparam.write(f"c: {self.c}\n")
        self.outparam.write(f"x0: {self.x0}\n")


N = 210
L = 20
dt = 0.1
Tmax = 50
c = 0.5
x0 = L / 2

results_file = "res.txt"
parameters_file = "param.txt"

with open(results_file, "w") as outres, open(parameters_file, "w") as outparam:
    solver = WavePDESolver(N, L, dt, Tmax, c, x0, outres, outparam)

    solver.initialise()

    print("Initial state of wave function:")
    print(solver.getPhi())

    solver.phi = solver.fftfw(solver.getPhi())

    print("DFT values:")
    print(solver.getPhi())

    solver.integrate_PDE()

    print("After integration:")
    print(solver.getPhi())

    solver.parametersFile()
