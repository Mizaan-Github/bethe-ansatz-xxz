"""Program from the appendix of the report: plot of the two curves of the special case."""
import numpy as np
import matplotlib.pyplot as plt

def f1(p1):
    return 1 + np.cos(4*p1) - np.cos(5*p1) - np.sin(4*p1) - np.sin(p1)

def f2(p1):
    return 1 + np.sin(4*p1) - np.sin(5*p1) + np.cos(4*p1) - np.cos(p1)

def find_intersections():
    p1_values = np.linspace(0, 2*np.pi, 1000)
    intersections = []

    for i in range(len(p1_values)-1):
        p1_start = p1_values[i]
        p1_end = p1_values[i+1]

        if f1(p1_start) * f1(p1_end) < 0 and f2(p1_start) * f2(p1_end) < 0:
            intersection = np.interp(0, [f1(p1_start), f1(p1_end)], [p1_start, p1_end])
            intersections.append(intersection)

    return intersections

# Plot the functions
p1_values = np.linspace(0, 2*np.pi, 1000)
f1_values = f1(p1_values)
f2_values = f2(p1_values)

plt.plot(p1_values, f1_values, label='1 + cos(4p1) - cos(5p1) - sin(4p1) - sin(p1) = 0')
plt.plot(p1_values, f2_values, label='1 + sin(4p1) - sin(5p1) + cos(4p1) - cos(p1) = 0')
plt.axhline(0, color='black', linewidth=0.5)  # Add a horizontal line at y = 0
plt.xlabel('p1')
plt.ylabel('y')
plt.title('Intersection of the functions')
plt.legend()

# Find and display the intersection points
intersections = find_intersections()
for intersection in intersections:
    plt.scatter(intersection, 0, color='red')

# Display the values of p1, p2 and the energies next to the plot
delta = 1/2
p2_values = np.subtract(np.pi/2, intersections)
energies = []

for p1, p2 in zip(intersections, p2_values):
    energy = 2*delta - np.cos(p1) - np.cos(p2)
    energies.append(energy)
    text = f'p1 = {p1:.2f}\np2 = {p2:.2f}\nE = {energy:.2f}'
    plt.text(p1, -0.2, text, ha='center', va='top', fontsize=8)

plt.show()

# Print the values of p1, p2 and the energies in the console
print('Intersection points (p1):', intersections)
print('Values of p2:', p2_values)
print('Associated energies:', energies)
