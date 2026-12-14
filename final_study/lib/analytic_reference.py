"""Frozen Stoker/Ritter functions from the previous comparison, 2026-12-14.

Same arithmetic as OpenFoamSeminars/Project/SWEshockFoam/analyze_all.py;
kept here so that future project edits cannot change this experiment's reference.
"""
import numpy as np
G=9.81

def stoker(hL, hR, g=G):
    cL = np.sqrt(g*hL)
    def f(h2):
        c2 = np.sqrt(g*h2)
        return 2.0*(cL - c2) - (h2 - hR)*np.sqrt(0.5*g*(h2 + hR)/(h2*hR))
    a, b = hR, hL
    for _ in range(200):
        m = 0.5*(a + b)
        if f(a)*f(m) <= 0: b = m
        else: a = m
    h2 = 0.5*(a + b)
    c2 = np.sqrt(g*h2)
    u2 = 2.0*(cL - c2)
    return h2, u2, h2*u2/(h2 - hR)

def stoker_profile(x, t, hL, hR, g=G):
    h2, u2, cs = stoker(hL, hR, g)
    cL = np.sqrt(g*hL)
    c2 = np.sqrt(g*h2)
    h = np.full_like(x, hR)
    u = np.zeros_like(x)
    h[x < -cL*t] = hL
    fan = (x >= -cL*t) & (x <= (u2 - c2)*t)
    c = (2.0*cL - x[fan]/t)/3.0
    h[fan] = c*c/g
    u[fan] = (2.0/3.0)*(cL + x[fan]/t)
    pl = (x > (u2 - c2)*t) & (x < cs*t)
    h[pl] = h2
    u[pl] = u2
    return h, u, h2, u2, cs

def ritter(x, t, hL, g=G):
    c0 = np.sqrt(g*hL)
    h = np.where(x < -c0*t, hL, np.where(x < 2.0*c0*t, (2.0*c0 - x/t)**2/(9.0*g), 0.0))
    return h, c0
