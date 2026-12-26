"""APS de Cálculo Numérico: AB2–AM2 (PECE), para y' = y e y(0) = 1."""
from math import exp, log2


def heun(f, t, y, h):
    k1 = f(t, y)
    k2 = f(t + h, y + h * k1)
    return y + h * (k1 + k2) / 2


def abm2(f, t0, y0, h, n):
    """Retorna ((t, y), ...) e o histórico de cada passo preditor-corretor."""
    pontos, passos = [(t0, y0)], []
    if n == 0:
        return pontos, passos
    y = heun(f, t0, y0, h)
    pontos.append((t0 + h, y))
    f_anterior, f_atual = f(t0, y0), f(t0 + h, y)
    for i in range(1, n):
        t_novo = t0 + (i + 1) * h
        y_previsto = y + h * (3 * f_atual - f_anterior) / 2
        f_previsto = f(t_novo, y_previsto)
        y_corrigido = y + h * (f_atual + f_previsto) / 2
        f_novo = f(t_novo, y_corrigido)
        passos.append((t_novo, y_previsto, y_corrigido,
                       abs(y_corrigido - y_previsto) / 6))
        pontos.append((t_novo, y_corrigido))
        y, f_anterior, f_atual = y_corrigido, f_atual, f_novo
    return pontos, passos


def f(t, y):
    return y


if __name__ == "__main__":
    pontos, passos = abm2(f, 0.0, 1.0, 0.1, 3)
    for t, y in pontos:
        print(f"t={t:.1f}: y={y:.10f}; exato={exp(t):.10f}; "
              f"erro absoluto={abs(exp(t)-y):.3e}")
    erro_anterior = None
    for n in (10, 20, 40, 80, 160, 320):
        h = 1 / n
        pontos, _ = abm2(f, 0.0, 1.0, h, n)
        erro = abs(exp(1) - pontos[-1][1])
        y_heun = 1.0
        for i in range(n):
            y_heun = heun(f, i*h, y_heun, h)
        ordem = "—" if erro_anterior is None else f"{log2(erro_anterior/erro):.4f}"
        print(f"h={h:.6f}; ABM2={erro:.6e}; "
              f"Heun={abs(exp(1)-y_heun):.6e}; ordem={ordem}")
        erro_anterior = erro
