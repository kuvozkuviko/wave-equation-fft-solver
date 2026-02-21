import numpy as np

def FFT(P):
    P = np.asarray(P, dtype=complex)
    n = len(P)

    if n == 1:
        return P

    if n % 2 != 0:
        raise ValueError("Size must be a power of 2")

    ω = np.exp(2j * np.pi / n)

    P_e = FFT(P[::2])
    P_o = FFT(P[1::2])

    y = np.zeros(n, dtype=complex)

    for j in range(n // 2):
        factor = ω ** j
        y[j] = P_e[j] + factor * P_o[j]
        y[j + n // 2] = P_e[j] - factor * P_o[j]

    return y


def IFFT(P):
    P = np.asarray(P, dtype=complex)
    n = len(P)

    if n == 1:
        return P

    if n % 2 != 0:
        raise ValueError("Size must be a power of 2")

    ω = np.exp(-2j * np.pi / n)

    P_e = IFFT(P[::2])
    P_o = IFFT(P[1::2])

    y = np.zeros(n, dtype=complex)

    for j in range(n // 2):
        factor = ω ** j
        y[j] = P_e[j] + factor * P_o[j]
        y[j + n // 2] = P_e[j] - factor * P_o[j]

    return y / 2