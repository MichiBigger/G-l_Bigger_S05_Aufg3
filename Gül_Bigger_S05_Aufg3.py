#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from typing import Callable, Tuple
import math

def secant(f: Callable[[float], float],
           x0: float,
           x1: float,
           tol: float = 1e-10,
           nmax: int = 10_000) -> Tuple[float, int]:
    """
    Sekanten-Verfahren zur Nullstellensuche.
    
    xn+1 = xn - (xn - xn-1) / (f(xn) - f(xn-1)) * f(xn)
    
    Parameter

    f     : Funktion f(x)
    x0    : erster Startwert
    x1    : zweiter Startwert
    tol   : Toleranz für |x_{n+1} - x_n|
    nmax  : maximale Iterationen
    
    Rückgabe
 
    (x, n) mit x ≈ Nullstelle und n = benötigte Iterationen
    """
    f0 = f(x0)
    f1 = f(x1)

    for n in range(1, nmax + 1):
        den = f1 - f0
        if den == 0.0:
            # Sekantensteigung 0 → Abbruch
            return x1, n-1

        x2 = x1 - (x1 - x0) / den * f1
        if abs(x2 - x1) < tol:
            return x2, n

        x0, x1 = x1, x2
        f0, f1 = f1, f(x1)

    return x1, nmax

def tank_residual(h: float) -> float:
    """
    Aufgabe 2: Residuum F(h) = V(h) - 471
    V(h) = π * h^2 * (R - h/3), R = 5 m
    """
    R = 5.0
    return math.pi * h*h * (R - h/3.0) - 471.0

if __name__ == "__main__":
    # Startwerte aus Aufgabe 2
    h0, h1 = 7.6, 9.0
    
    # Sekanten-Verfahren
    h, iterations = secant(tank_residual, h0, h1, tol=1e-12)
    
    # Ausgabe der Lösung
    print(f"h ≈ {h:.6f}  (Iterationen: {iterations})")
    
    # Verifikation: Residuum und Plausibilitäts-Check
    Fh = tank_residual(h)
    print(f"Residual F(h) = {Fh:.6e} (sollte ≈ 0 sein)")
    
    # Plausibilitäts-Check: Gesamtvolumen der Kugel
    V_full = 4/3 * math.pi * 5**3
    print(f"Volumen ganze Kugel ≈ {V_full:.3f} m³")
    
    # Kommentar zur Verifikation
    # - Residuum |F(h)| < 1e-3 erfüllt die Genauigkeitsanforderung aus Aufgabe 2.
    # - Gesuchte Höhe h ≈ 8.037174 m liegt in [0, 2R] = [0, 10].
    # - Vergleich: Ergebnis aus handschriftlicher Lösung: h ≈ 8.037 m.

    
    # Kurz-Kommentar: Schwierigkeiten beim Newton-/Sekanten-Verfahren

    # – Man braucht f'(x). Die analytische Ableitung ist nicht immer verfügbar.
    #   Numerische Ableitungen (Differenzenquotient) sind fehleranfällig.
    # – Division durch 0 oder sehr kleine Ableitung:
    #   Wenn f'(xₙ)=0 oder f(xₙ)=f(xₙ₋₁), wird der Schritt instabil.
    # – Startwert-Sensitivität:
    #   Ungünstige Startwerte können zu Divergenz führen oder falsche Nullstellen liefern.
    # – Implementationsaufwand:
    #   Pro Schritt zusätzliche (und evtl. teure) Ableitungs- bzw. Funktionswerte-Berechnung.
    #   Siehe Vorlesungsfolien zu Newton, vereinfachtem Newton und Sekantenverfahren.


    