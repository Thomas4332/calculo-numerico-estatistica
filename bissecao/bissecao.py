import math
import pandas as pd
import matplotlib.pyplot as plt

# ===========================================================
# PROBLEMA
# Tanque esférico: V(h) = pi*h^2*(R - h/3), R = 3 m
# Encontrar h tal que V(h) = 30 m³
# Buscamos a raiz de: f(h) = V(h) - 30
# ===========================================================
R = 3
ALVO = 30

def V(h, R=R):
    return math.pi * h**2 * (R - h/3)

def f(h, R=R, alvo=ALVO):
    return V(h, R) - alvo


# ===========================================================
# MÉTODO DA BISSECÇÃO (com todas as colunas da planilha)
# ===========================================================
def bissecao_completo(a, b, tol=0.001, max_iter=100):
    historico = []
    for i in range(1, max_iter + 1):
        fa = f(a)
        fb = f(b)
        x = (a + b) / 2
        fx = f(x)

        historico.append({
            "iter": i,
            "a": a,
            "b": b,
            "Xns": x,
            "F(xns)": fx,
            "f(a)": fa,
            "f(b)": fb,
            "F(a)xF(xns)": fa * fx,
            "F(b)xF(xns)": fb * fx,
            "Tolerância": fx,
        })

        erro = abs(b - a) / 2
        if erro < tol or fx == 0:
            break

        if fa * fx < 0:
            b = x
        else:
            a = x
    return x, historico


# ===========================================================
# MÉTODO DA FALSA POSIÇÃO / REGULA FALSI (com todas as colunas)
# ===========================================================
def falsa_posicao_completo(a, b, tol=0.001, max_iter=100):
    historico = []
    x_ant = a
    for i in range(1, max_iter + 1):
        fa = f(a)
        fb = f(b)
        x = (fa * b - fb * a) / (fa - fb)   # equivalente a: b - fb*(b-a)/(fb-fa)
        fx = f(x)

        historico.append({
            "iter": i,
            "a": a,
            "b": b,
            "Xns": x,
            "F(xns)": fx,
            "f(a)": fa,
            "f(b)": fb,
            "F(a)xF(xns)": fa * fx,
            "F(b)xF(xns)": fb * fx,
            "Tolerância": fx,
        })

        erro = abs(x - x_ant)
        if erro < tol or fx == 0:
            break

        if fa * fx < 0:
            b = x
        else:
            a = x
        x_ant = x
    return x, historico


# ===========================================================
# EXECUÇÃO
# ===========================================================
a, b, tol = 1.0, 3.0, 0.001

h_bissecao, hist_bissecao = bissecao_completo(a, b, tol)
h_falsa, hist_falsa = falsa_posicao_completo(a, b, tol)

tabela_bissecao = pd.DataFrame(hist_bissecao)
tabela_falsa = pd.DataFrame(hist_falsa)

# Salva as tabelas em CSV
tabela_bissecao.to_csv("tabela_bissecao.csv", index=False, float_format="%.6f")
tabela_falsa.to_csv("tabela_falsa_posicao.csv", index=False, float_format="%.6f")

print("="*130)
print("TABELA - MÉTODO DA BISSECÇÃO")
print("="*130)
print(tabela_bissecao.to_string(index=False, float_format=lambda x: f"{x:.6f}"))
print(f"\n>> Raiz: h = {h_bissecao:.6f} m | V(h) = {V(h_bissecao):.6f} m³ | Iterações: {len(hist_bissecao)}\n")

print("="*130)
print("TABELA - MÉTODO DA FALSA POSIÇÃO (REGULA FALSI)")
print("="*130)
print(tabela_falsa.to_string(index=False, float_format=lambda x: f"{x:.6f}"))
print(f"\n>> Raiz: h = {h_falsa:.6f} m | V(h) = {V(h_falsa):.6f} m³ | Iterações: {len(hist_falsa)}\n")

print("="*130)
print("COMPARAÇÃO")
print("="*130)
print(f"Bissecção:     h = {h_bissecao:.6f} m  ({len(hist_bissecao)} iterações)")
print(f"Falsa Posição: h = {h_falsa:.6f} m  ({len(hist_falsa)} iterações)")


# ===========================================================
# GRÁFICOS: V(h) com raiz + convergência do erro
# ===========================================================
h_vals = [i/1000 for i in range(0, 3001)]
V_vals = [V(h) for h in h_vals]

fig, axs = plt.subplots(1, 2, figsize=(14, 5.5))

axs[0].plot(h_vals, V_vals, label="V(h) = πh²(3 - h/3)", color="#1f77b4", linewidth=2)
axs[0].axhline(30, color="crimson", linestyle="--", label="V = 30 m³ (alvo)")
axs[0].axvline(h_bissecao, color="green", linestyle=":", label=f"h ≈ {h_bissecao:.4f} m (raiz)")
axs[0].scatter([h_bissecao], [V(h_bissecao)], color="green", zorder=5)
axs[0].set_xlabel("h (m)")
axs[0].set_ylabel("V (m³)")
axs[0].set_title("Volume do tanque em função da altura h")
axs[0].legend()
axs[0].grid(alpha=0.3)

axs[1].plot(tabela_bissecao["iter"], tabela_bissecao["Tolerância"].abs(), marker="o", label="Bissecção")
axs[1].plot(tabela_falsa["iter"], tabela_falsa["Tolerância"].abs(), marker="s", label="Falsa Posição")
axs[1].axhline(tol, color="crimson", linestyle="--", label=f"tolerância = {tol}")
axs[1].set_yscale("log")
axs[1].set_xlabel("Iteração")
axs[1].set_ylabel("|F(xns)| (escala log)")
axs[1].set_title("Convergência dos métodos")
axs[1].legend()
axs[1].grid(alpha=0.3, which="both")

plt.tight_layout()
plt.savefig("grafico_tanque", dpi=150)
plt.show()
print("\nGráfico salvo em grafico_tanque")


# ===========================================================
# TABELAS COMO IMAGENS SEPARADAS
# ===========================================================
def salvar_tabela_imagem(df, titulo, nome_arquivo):
    fig, ax = plt.subplots(figsize=(15, 0.6 + 0.45 * len(df)))
    ax.axis("off")
    ax.set_title(titulo, fontsize=13, fontweight="bold", pad=12)

    tabela = ax.table(
        cellText=df.round(6).values,
        colLabels=df.columns,
        cellLoc="center",
        loc="center",
    )
    tabela.auto_set_font_size(False)
    tabela.set_fontsize(8)
    tabela.scale(1, 1.5)

    for j in range(len(df.columns)):
        tabela[0, j].set_facecolor("#8B1E3F")
        tabela[0, j].set_text_props(color="white", fontweight="bold")

    plt.tight_layout()
    plt.savefig(nome_arquivo, dpi=150, bbox_inches="tight")
    plt.show()
    print(f"Tabela salva em {nome_arquivo}")


salvar_tabela_imagem(tabela_bissecao, "Método da Bissecção", "tabela_bissecao")
salvar_tabela_imagem(tabela_falsa, "Método da Falsa Posição (Regula Falsi)", "tabela_falsa_posicao")