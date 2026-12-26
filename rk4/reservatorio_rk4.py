# -*- coding: utf-8 -*-
"""
Projeto Final - Cálculo Numérico 2026.2 - UFPE / Centro Acadêmico do Sertão
Problema 4 (Tomás): nível d'água H(t) de um reservatório do semiárido
Método: Runge-Kutta clássico explícito de 4ª ordem (RK4), passo fixo

Aluno:     Roberto Thomás Siqueira dos Santos

EDO:  dH/dt = [Qin(t) - Qout - E(t)*A(H)] / A(H)
      A(H)   = A0 + alfa*H^2
      Qin(t) = Qbase + Qpico*exp(-(t - tp)^2 / (2*sigma^2))
      E(t)   = E0*[1 + 0,25*sen(2*pi*t/30)]

Hipótese: o enunciado imprime o seno como sen(2*pi/30), sem t. Este programa
adota a interpretação sazonal sen(2*pi*t/30), porque o texto diz que E(t)
varia com o tempo. O cenário literal (E constante) está em complementos_rk4.py.

Requer apenas NumPy e Matplotlib.  Execução:  python reservatorio_rk4.py
"""
import numpy as np
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# CONSTANTES DO PROBLEMA (unidades: m, m², m³ e dia)
# ---------------------------------------------------------------------------
H0 = 6.5           # nível inicial H(0) [m]
A0 = 40000.0       # área mínima de fundo [m²]
ALFA = 1500.0      # coeficiente de abertura topográfica [m²/m²]
Q_OUT = 18000.0    # retirada constante para abastecimento [m³/dia]
H_MAX = 12.0       # cota da crista do sangradouro [m]
H_MIN = 3.0        # nível do volume morto [m]
Q_BASE = 12000.0   # vazão de base afluente [m³/dia]
Q_PICO = 95000.0   # incremento de vazão no evento de cheia [m³/dia]
T_PICO = 18.0      # instante do pico de cheia [dia]
SIGMA = 4.0        # dispersão temporal do hidrograma [dia]
E0 = 0.007         # taxa média de evaporação líquida [m/dia]
T_FINAL = 60.0     # horizonte de simulação [dia]
H_PASSO = 0.5      # passo temporal base h [dia]; o refinado é h/2


# ---------------------------------------------------------------------------
# FUNÇÕES DO MODELO
# ---------------------------------------------------------------------------
def area(H):
    """Área do espelho d'água A(H) = A0 + alfa*H² [m²]."""
    return A0 + ALFA * H**2


def afluencia(t):
    """Hidrograma de afluência Qin(t), pulso gaussiano [m³/dia]."""
    return Q_BASE + Q_PICO * np.exp(-(t - T_PICO)**2 / (2.0 * SIGMA**2))


def evaporacao(t):
    """Evaporação líquida E(t) com ciclo de 30 dias [m/dia] (hipótese sazonal)."""
    return E0 * (1.0 + 0.25 * np.sin(2.0 * np.pi * t / 30.0))


def taxa_nivel(t, H):
    """Lado direito da EDO: f(t, H) = dH/dt [m/dia]."""
    A = area(H)
    return (afluencia(t) - Q_OUT - evaporacao(t) * A) / A


# ---------------------------------------------------------------------------
# MÉTODO DE RUNGE-KUTTA DE 4ª ORDEM (explícito, passo fixo)
# ---------------------------------------------------------------------------
def resolver_rk4(h, n_registro=2):
    """
    Integra H(t) de t = 0 até T_FINAL com passo h.
    Em cada passo são feitas quatro avaliações de taxa_nivel (k1 a k4).
    Retorna os arrays t e H e o detalhe dos primeiros n_registro passos.
    """
    n = int(round(T_FINAL / h))          # número de avanços (120 para h = 0,5)
    t = np.zeros(n + 1)
    H = np.zeros(n + 1)
    H[0] = H0
    detalhes = []
    for i in range(n):
        k1 = taxa_nivel(t[i],           H[i])
        k2 = taxa_nivel(t[i] + h / 2.0, H[i] + (h / 2.0) * k1)
        k3 = taxa_nivel(t[i] + h / 2.0, H[i] + (h / 2.0) * k2)
        k4 = taxa_nivel(t[i] + h,       H[i] + h * k3)
        H[i + 1] = H[i] + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        t[i + 1] = (i + 1) * h
        if i < n_registro:
            detalhes.append({
                "t0": t[i], "t1": t[i + 1], "H0": H[i], "H1": H[i + 1],
                "Hk2": H[i] + (h / 2.0) * k1, "Hk3": H[i] + (h / 2.0) * k2,
                "Hk4": H[i] + h * k3, "k": (k1, k2, k3, k4)})
    return t, H, detalhes


def pico_interpolado(t, H):
    """
    Pico amostrado: maior valor de H nos instantes da malha.
    Pico interpolado: vértice da parábola que passa pelo ponto amostrado
    e pelos seus dois vizinhos (estimativa entre os nós da malha).
    """
    i = int(np.argmax(H))
    if i == 0 or i == len(H) - 1:
        return t[i], H[i]
    h = t[1] - t[0]
    y0, y1, y2 = H[i - 1], H[i], H[i + 1]
    d = 0.5 * (y0 - y2) / (y0 - 2.0 * y1 + y2)      # deslocamento em passos
    return t[i] + d * h, y1 - 0.25 * (y0 - y2) * d


# ---------------------------------------------------------------------------
# PROGRAMA PRINCIPAL
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    resultados = {}
    for h in (H_PASSO, H_PASSO / 2.0):
        t, H, det = resolver_rk4(h)
        resultados[h] = (t, H, det)

    # Dois primeiros passos com h = 0,5 dia
    print("=" * 78)
    print(" DOIS PRIMEIROS PASSOS DO RK4 (h = 0,5 dia) - k em m/dia")
    print("=" * 78)
    for j, d in enumerate(resultados[H_PASSO][2], start=1):
        k1, k2, k3, k4 = d["k"]
        print(f"\n Passo {j}: t = {d['t0']:.1f} -> {d['t1']:.1f} dia, H(t) = {d['H0']:.10f} m")
        print(f"   k1 = f({d['t0']:.2f}, {d['H0']:.10f})  = {k1:.10f}")
        print(f"   k2 = f({d['t0'] + 0.25:.2f}, {d['Hk2']:.10f})  = {k2:.10f}")
        print(f"   k3 = f({d['t0'] + 0.25:.2f}, {d['Hk3']:.10f})  = {k3:.10f}")
        print(f"   k4 = f({d['t1']:.2f}, {d['Hk4']:.10f})  = {k4:.10f}")
        print(f"   H = {d['H0']:.10f} + (0,5/6)*({k1:.10f} + 2*({k2:.10f})"
              f" + 2*({k3:.10f}) + ({k4:.10f}))")
        print(f"     = {d['H1']:.10f} m")

    # Resultados para h e h/2
    print("\n" + "=" * 78)
    print(" RESULTADOS")
    print("=" * 78)
    for h, (t, H, _) in resultados.items():
        i = int(np.argmax(H))
        tp_i, Hp_i = pico_interpolado(t, H)
        print(f"\n h = {h} dia  ({len(t) - 1} avanços, {4 * (len(t) - 1)} avaliações de f)")
        print(f"   Pico amostrado     H = {H[i]:.6f} m  no dia {t[i]:.2f}")
        print(f"   Pico interpolado   H = {Hp_i:.6f} m  no dia {tp_i:.2f}")
        print(f"   Vertimento (H > {H_MAX} m)?  {'SIM' if H.max() > H_MAX else 'NÃO'}"
              f"  (folga {H_MAX - H.max():.3f} m)")
        print(f"   H(60)              = {H[-1]:.10f} m")
        print(f"   Acima do volume morto (H > {H_MIN} m)?  {'SIM' if H.min() > H_MIN else 'NÃO'}"
              f"  (menor nível {H.min():.4f} m)")
    H1 = resultados[H_PASSO][1]
    H2 = resultados[H_PASSO / 2.0][1]
    print(f"\n Diferença |H(60; h/2) - H(60; h)| = {abs(H2[-1] - H1[-1]):.4e} m")

    # Gráfico de H(t) com as cotas de 3 m e 12 m
    t1, H1, _ = resultados[H_PASSO]
    t2, H2, _ = resultados[H_PASSO / 2.0]
    tp_i, Hp_i = pico_interpolado(t2, H2)
    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.plot(t1, H1, "o", ms=3, color="#7d8b96", label="RK4, h = 0,5 dia")
    ax.plot(t2, H2, "-", lw=2.2, color="#1f5fa8", label="RK4, h/2 = 0,25 dia")
    ax.axhline(H_MAX, ls="--", color="#c0392b", lw=1.6, label="Sangradouro (12,0 m)")
    ax.axhline(H_MIN, ls="--", color="#8e5a2b", lw=1.6, label="Volume morto (3,0 m)")
    ax.plot(tp_i, Hp_i, "*", ms=15, color="#e67e22",
            label=f"Pico: {Hp_i:.2f} m (dia {tp_i:.2f})".replace(".", ","))
    ax.plot(t2[-1], H2[-1], "s", ms=8, color="#2e7d32",
            label=f"Final: {H2[-1]:.2f} m (dia 60)".replace(".", ","))
    ax.set_xlabel("Tempo t (dias)")
    ax.set_ylabel("Nível H (m)")
    ax.set_title("Nível d'água H(t) - Runge-Kutta de 4ª ordem")
    ax.set_xlim(0, T_FINAL)
    ax.set_ylim(0, 13.5)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    fig.savefig("grafico_nivel_H.png", dpi=200)
    plt.show()
