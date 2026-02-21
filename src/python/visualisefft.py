from FFT import FFT, IFFT
import numpy as np
import matplotlib.pyplot as plt

N = 1024

t = np.linspace(0, 1, N, endpoint=False)
signal = np.sin(2 * np.pi * 5 * t) + 0.5 * np.sin(2 * np.pi * 20 * t)

fft_result = FFT(signal)
ifft_result = IFFT(fft_result)

plt.figure(figsize=(12, 6))

plt.subplot(3, 1, 1)
plt.plot(t, signal)
plt.title('Original Signal')

plt.subplot(3, 1, 2)
plt.plot(np.abs(fft_result))
plt.title('FFT Result')

plt.subplot(3, 1, 3)
plt.plot(t, ifft_result.real)
plt.title('IFFT Result')

plt.tight_layout()
plt.show()