import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("res.txt")

t = data[:, 0]
val = data[:, 1:]

time = t[10:]
values = val[10:]

plt.figure(figsize=(10, 6))
plt.plot(time, values)
plt.xlabel('Time')
plt.ylabel('Wave Function Values')
plt.title('Wave Function Evolution Over Time')
plt.legend([f'Point {i}' for i in range(1, values.shape[1] + 1)])
plt.grid(True)
plt.show()