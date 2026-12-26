# Cálculo Numérico e Estatística aplicados à Engenharia

Portfólio acadêmico de **Roberto Thomás Siqueira dos Santos**, estudante de Engenharia de Recursos Hídricos e do Meio Ambiente na UFPE — 2026.2.

Esta coleção reúne trabalhos efetivamente entregues, em versões preparadas para portfólio. Os nomes dos docentes foram removidos; os materiais didáticos continuam referenciados institucionalmente. Os originais não foram alterados.

## 1. Monitoramento de um reservatório do semiárido (RK4)

**Objetivo:** estimar o nível de água ao longo de 60 dias com base no balanço hídrico, para verificar se o reservatório supera a cota de vertimento de 12 m ou desce abaixo da cota de volume morto de 3 m.

**Método:** modelagem de uma equação diferencial do nível em função das vazões de entrada e saída, evaporação sazonal e geometria idealizada. Implementação do Runge–Kutta clássico de quarta ordem, com passos de 0,5 e 0,25 dia, comparação com Euler e análise de sensibilidade.

**Resultados reproduzidos:** pico de 11,202 m no dia 27; nível de 10,083 m no dia 60; diferença de 4,5454 × 10⁻⁷ m entre os passos; nas hipóteses adotadas não ocorreu vertimento. Modelo acadêmico, não previsão operacional.

**Tecnologias:** Python, NumPy, Matplotlib e Jupyter/Google Colab.

[Relatório](rk4/relatorio.pdf) · [Apresentação](rk4/apresentacao.pptx) · [Notebook](rk4/reservatorio-rk4.ipynb) · [Código principal](rk4/reservatorio_rk4.py) · [Complementos](rk4/complementos_rk4.py)

## 2. Método Adams–Bashforth–Moulton de segunda ordem (ABM2)

**Objetivo:** compreender e implementar um método preditor-corretor de passos múltiplos para equações diferenciais ordinárias.

**Método:** iniciar com Heun, usar Adams–Bashforth como preditor e Adams–Moulton como corretor (PECE); resolver y' = y, y(0) = 1, comparar com a solução exata e com Heun; reduzir o passo para avaliar a ordem observada.

**Resultado reproduzido:** para h = 0,003125, erro absoluto de aproximadamente 2,17 × 10⁻⁶ e ordem observada 1,9725, próxima da ordem teórica 2.

**Tecnologias:** Python e biblioteca padrão `math`.

[Relatório](adams-bashforth-moulton/relatorio.pdf) · [Código do apêndice](adams-bashforth-moulton/abm2.py)

## 3. Método da bisseção e da falsa posição

**Objetivo:** encontrar a altura de água em um tanque esférico de raio 3 m para atingir 30 m³.

**Método:** resolver numericamente V(h) − 30 = 0 com bisseção e falsa posição; registrar os intervalos, as aproximações e resíduos, comparar convergência e gerar gráficos e tabelas.

**Resultado reproduzido:** bisseção ≈ 2,026367 m (11 iterações), falsa posição ≈ 2,026852 m (4 iterações), com os critérios do código original.

**Tecnologias:** Python, Pandas, Matplotlib.

[Notebook](bissecao/metodo-bissecao.ipynb) · [Código](bissecao/bissecao.py)

## 4. Regressão linear por mínimos quadrados — turbidez e SST

**Objetivo:** ajustar uma reta relacionando turbidez (NTU) à concentração de sólidos suspensos totais (mg/L) e estimar carga de sedimentos.

**Método:** calcular somatórios, coeficientes, resíduos, erro quadrático e R²; comparar com as funções de regressão da planilha; estimar SST na turbidez de pico e converter concentração e vazão em carga.

**Resultado registrado:** reta SST ≈ 1,39797 T + 1,88325; R² ≈ 0,99514; para T = 110 NTU e Q = 12 m³/s, carga estimada de aproximadamente 1,868 kg/s. O ajuste é um exercício, não uma calibração operacional.

**Tecnologias:** planilha eletrônica, fórmulas, gráficos e regressão.

[Planilha](regressao-linear/regressao-turbidez-sst.xlsx)

## 5. Estatística descritiva aplicada à precipitação

**Objetivo:** resumir 15 observações diárias de precipitação usando tabelas de frequência e medidas de tendência central.

**Método:** organizar valores e calcular soma, média, moda, mediana e distribuição. O arquivo entregue é preservado como exercício de aprendizagem; algumas fórmulas de frequência acumulada e relativa nele não correspondem às frequências de ocorrências. A conferência em Python abaixo fornece a distribuição corrigida, sem alterar os dados.

**Resultado conferido:** 210 mm acumulados, média 14 mm, mediana 12 mm e moda 12 mm. As frequências são calculadas por valor distinto, com acumuladas e proporções.

**Tecnologias:** planilha eletrônica e Python (biblioteca padrão).

[Planilha entregue](estatistica/precipitacao-exercicio.xlsx) · [Conferência revisada do portfólio](estatistica/conferencia-frequencias.py)

## Execução

```bash
pip install -r requirements.txt
python rk4/reservatorio_rk4.py
python rk4/complementos_rk4.py
python adams-bashforth-moulton/abm2.py
python bissecao/bissecao.py
python estatistica/conferencia-frequencias.py
```

O código dos três métodos numéricos foi executado com sucesso para os parâmetros apresentados. As planilhas foram inspecionadas e os valores citados foram conferidos. As referências aos materiais didáticos foram mantidas de forma institucional para preservar sua origem.
