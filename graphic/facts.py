#!/usr/bin/env python3
"""Counts and dates used in 'From a ripple to a cell'. Pieces = quarks + electrons in the example drawn."""
import math
from scipy import integrate
u = {"H": (1, 1, 1.008), "He": (2, 4, 4.0026), "C": (6, 12, 12.011), "N": (7, 14, 14.007), "O": (8, 16, 15.999), "P": (15, 31, 30.974),
     "Fe": (26, 56, 55.845), "Au": (79, 197, 196.97), "U": (92, 238, 238.05)}
pieces = lambda f: sum(n*(3*u[e][1] + u[e][0]) for e, n in f.items())
atoms = lambda f: sum(f.values())
print("proton", 3, "| helium nucleus", 3*4)
for name, f in (("helium atom", {"He": 1}), ("hydrogen atom", {"H": 1}), ("carbon atom", {"C": 1}), ("oxygen atom", {"O": 1}), ("iron atom", {"Fe": 1}),
                ("gold atom", {"Au": 1}), ("uranium atom", {"U": 1}), ("water", {"H": 2, "O": 1}),
                ("one RNA letter, AMP", {"C": 10, "H": 14, "N": 5, "O": 7, "P": 1})):
    print(f"{name:22s} pieces {pieces(f):6d}   atoms {atoms(f)}")
# 45-letter chain, even mix of the four letters inside a chain
res = {"A": {"C": 10, "H": 12, "N": 5, "O": 6, "P": 1}, "U": {"C": 9, "H": 11, "N": 2, "O": 8, "P": 1},
       "G": {"C": 10, "H": 12, "N": 5, "O": 7, "P": 1}, "C": {"C": 9, "H": 12, "N": 3, "O": 7, "P": 1}}
p = sum(pieces(f) for f in res.values())/4*45
a = sum(atoms(f) for f in res.values())/4*45
print(f"45-letter RNA chain    pieces {p:,.0f}   atoms {a:,.0f}")
r = 200e-7                                     # cm, simplest lab cell (JCVI-syn3A, about 400 nm across)
m = 4/3*math.pi*r**3*1.1                       # g
nuc = m*6.022e23
print(f"simplest lab cell      pieces {nuc*3 + nuc*0.55:.1e}   atoms {nuc/6.2:.1e}")
# clock
H0 = 67.36e5/3.0857e24; Om, Or = 0.3153, 9.2e-5; OL = 1-Om-Or; yr = 3.15576e7
E = lambda z: math.sqrt(Om*(1+z)**3+Or*(1+z)**4+OL)
age = lambda z: integrate.quad(lambda x: 1/E(math.exp(x)-1), math.log(1+z), 60, limit=500)[0]/H0/yr
for z in (6000, 2000, 1090, 30, 20, 14.18):
    print(f"z = {z}: {age(z):.3g} years, radiation at {2.7255*(1+z):.0f} K")
now = age(0)
print(f"now {now/1e9:.2f} Gyr; Sun and Earth form {now/1e9-4.567:.1f} Gyr after the start; 4.2 and 3.5 Gyr ago = {now/1e9-4.2:.1f} and {now/1e9-3.5:.1f} Gyr after the start")
print(f"quark lock-up: T ~ 156 MeV = {156e6/8.617e-5:.1e} K, t ~ {2.42/math.sqrt(30)/0.156**2*1e-6:.0e} s")
