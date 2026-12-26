"""Conferência revisada para portfólio, a partir dos valores da planilha entregue."""
from collections import Counter
from statistics import mean, median, multimode

chuva = [12, 8, 15, 12, 20, 5, 12, 18, 8, 25, 12, 15, 30, 8, 10]
frequencias = Counter(chuva)
acumulada = 0
print("mm | frequência | acumulada | relativa | relativa acumulada")
for valor, freq in sorted(frequencias.items()):
    acumulada += freq
    print(f"{valor:2} | {freq:10} | {acumulada:9} | {freq/len(chuva):8.2%} | {acumulada/len(chuva):8.2%}")
print("Soma:", sum(chuva), "Média:", mean(chuva), "Mediana:", median(chuva), "Moda:", multimode(chuva))
assert acumulada == len(chuva) and sum(chuva) == 210
