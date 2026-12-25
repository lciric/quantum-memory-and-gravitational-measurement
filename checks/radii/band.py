"""Two normalized ball averages. Python 3, no external packages.
Finite-band diagnostics only. No grid is used in the asymptotic proof."""
from math import pi, sin, cos, sqrt, hypot
import csv

def m(x):
    if abs(x) < .1:
        return 1 - x*x/14 + x**4/504 - x**6/33264 + x**8/3459456
    return 15*((3-x*x)*sin(x)-3*x*cos(x))/x**5

def measure(Z, a, steps):
    r = 1 + a/Z
    def gain(x):
        return hypot(m(x), m(r*x))
    # Refine every candidate local minimum, and include both endpoints.
    best = min((gain(0),0), (gain(Z),Z))
    f0, f1 = gain(0), gain(1/steps)
    h = (sqrt(5)-1)/2
    for j in range(1, Z*steps):
        f2 = gain((j+1)/steps)
        if f0 >= f1 <= f2:
            lo,hi = (j-1)/steps, (j+1)/steps
            for _ in range(65):
                l, u = hi-h*(hi-lo), lo+h*(hi-lo)
                if gain(l) < gain(u):
                    hi = u
                else:
                    lo = l
            x = (lo+hi)/2
            best = min(best, (gain(x),x))
        f0, f1 = f1, f2
    return best[0]*Z**3, best[1]

if __name__ == "__main__":
    with open("band.csv", "w", newline="", encoding="utf-8") as file:
        w = csv.writer(file)
        w.writerow(["Z","a","Z3b_64","x_64","Z3b_147","x_147","asymptote"])
        for Z in (20,50,100,200,500,1000,2000):
            row = []
            for a in (1, 1.5, pi/2):
                g, x = measure(Z, a, 64)
                h, y = measure(Z, a, 147)
                assert abs(g-h) < 1e-8, (Z,a,g,h)
                w.writerow([Z,a,g,x,h,y,15*sqrt(1-abs(cos(a)))])
                row.append(h)
            print(Z, *(f"{v:.5f}" for v in row))
