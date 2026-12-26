# -*- coding: utf-8 -*-
"""
Complementos do Problema 4 (não são itens obrigatórios do enunciado).

1) Razão das diferenças entre h = 0,5, 0,25 e 0,125 dia (consistência com a ordem 4).
2) Cenário alternativo literal: E(t) = E0*[1 + 0,25*sen(2*pi/30)], constante no tempo.
3) Balanço volumétrico acumulado no cenário sazonal (afluente, retirada, evaporado
   e ganho armazenado), integrado com as mesmas quatro etapas do RK4.
4) Comparação com o método de Euler explícito com o mesmo passo h = 0,5 dia.

Usa as funções de reservatorio_rk4.py.  Requer apenas NumPy (e Matplotlib importado
pelo módulo principal).  Execução:  python complementos_rk4.py
"""
import numpy as np
import reservatorio_rk4 as m


def volume(H):
    """Volume armazenado V(H) = integral de A(H) dH = A0*H + alfa*H³/3 [m³]."""
    return m.A0 * H + m.ALFA * H**3 / 3.0


def rk4_generico(f, h):
    """RK4 de passo fixo para uma taxa f(t, H) qualquer (mesmo laço do principal)."""
    n = int(round(m.T_FINAL / h))
    t = np.zeros(n + 1)
    H = np.zeros(n + 1)
    H[0] = m.H0
    for i in range(n):
        k1 = f(t[i],           H[i])
        k2 = f(t[i] + h / 2.0, H[i] + (h / 2.0) * k1)
        k3 = f(t[i] + h / 2.0, H[i] + (h / 2.0) * k2)
        k4 = f(t[i] + h,       H[i] + h * k3)
        H[i + 1] = H[i] + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        t[i + 1] = (i + 1) * h
    return t, H


# ---------------------------------------------------------------------------
# 1) Razão das diferenças
# ---------------------------------------------------------------------------
Hf = {h: m.resolver_rk4(h)[1][-1] for h in (0.5, 0.25, 0.125)}
d1 = Hf[0.5] - Hf[0.25]
d2 = Hf[0.25] - Hf[0.125]
print("1) RAZÃO DAS DIFERENÇAS EM H(60)")
for h, v in Hf.items():
    print(f"   h = {h:<5}  H(60) = {v:.10f} m")
print(f"   H(0,5) - H(0,25)   = {d1:.4e} m")
print(f"   H(0,25) - H(0,125) = {d2:.4e} m")
print(f"   razão = {d1 / d2:.2f}   (ordem 4 => 2^4 = 16)")


# ---------------------------------------------------------------------------
# 2) Cenário literal: E constante
# ---------------------------------------------------------------------------
E_LITERAL = m.E0 * (1.0 + 0.25 * np.sin(2.0 * np.pi / 30.0))


def taxa_nivel_literal(t, H):
    A = m.area(H)
    return (m.afluencia(t) - m.Q_OUT - E_LITERAL * A) / A


print("\n2) CENÁRIO LITERAL (E constante)")
print(f"   E = {E_LITERAL:.8f} m/dia = {E_LITERAL * 1000:.4f} mm/dia")
for h in (0.5, 0.25):
    t, H = rk4_generico(taxa_nivel_literal, h)
    i = int(np.argmax(H))
    print(f"   h = {h:<4}  pico amostrado {H[i]:.5f} m no dia {t[i]:.2f};"
          f"  H(60) = {H[-1]:.6f} m;  menor nível {H.min():.4f} m;"
          f"  verte? {'SIM' if H.max() > m.H_MAX else 'NÃO'}")


# ---------------------------------------------------------------------------
# 3) Balanço volumétrico acumulado (cenário sazonal, h = 0,25)
#    As integrais usam os mesmos instantes e estados intermediários do RK4,
#    com pesos 1, 2, 2, 1 (divididos por 6).
# ---------------------------------------------------------------------------
h = 0.25
n = int(round(m.T_FINAL / h))
H = m.H0
V_afl = V_ret = V_evap = 0.0
for i in range(n):
    t = i * h
    k1 = m.taxa_nivel(t,           H)
    k2 = m.taxa_nivel(t + h / 2.0, H + (h / 2.0) * k1)
    k3 = m.taxa_nivel(t + h / 2.0, H + (h / 2.0) * k2)
    k4 = m.taxa_nivel(t + h,       H + h * k3)
    etapas = [(t, H), (t + h / 2.0, H + (h / 2.0) * k1),
              (t + h / 2.0, H + (h / 2.0) * k2), (t + h, H + h * k3)]
    pesos = [1.0, 2.0, 2.0, 1.0]
    V_afl += h / 6.0 * sum(p * m.afluencia(te) for p, (te, _) in zip(pesos, etapas))
    V_evap += h / 6.0 * sum(p * m.evaporacao(te) * m.area(He)
                            for p, (te, He) in zip(pesos, etapas))
    V_ret += h * m.Q_OUT
    H = H + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

V0, V60 = volume(m.H0), volume(H)
ganho = V60 - V0
residuo = V_afl - V_ret - V_evap - ganho
print("\n3) BALANÇO VOLUMÉTRICO ACUMULADO (cenário sazonal, h = 0,25 dia)")
print(f"   V(H0)  = {V0:,.2f} m³     V(H60) = {V60:,.2f} m³")
print(f"   Volume afluente   = {V_afl:,.2f} m³")
print(f"   Volume retirado   = {V_ret:,.2f} m³")
print(f"   Volume evaporado  = {V_evap:,.2f} m³")
print(f"   Ganho armazenado  = {ganho:,.2f} m³")
print(f"   Resíduo (afl - ret - evap - ganho) = {residuo:.4f} m³")


# ---------------------------------------------------------------------------
# 4) Comparação com Euler explícito (mesmo passo h = 0,5)
# ---------------------------------------------------------------------------
h = 0.5
n = int(round(m.T_FINAL / h))
H = m.H0
for i in range(n):
    H = H + h * m.taxa_nivel(i * h, H)
H_rk4_fino = m.resolver_rk4(0.125)[1][-1]
print("\n4) EULER EXPLÍCITO x RK4 (h = 0,5 dia)")
print(f"   Euler: H(60) = {H:.6f} m   |   RK4: H(60) = {Hf[0.5]:.6f} m")
print(f"   Desvio em relação ao RK4 com h = 0,125: Euler {abs(H - H_rk4_fino):.4f} m;"
      f" RK4 {abs(Hf[0.5] - H_rk4_fino):.2e} m")
