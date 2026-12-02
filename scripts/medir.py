"""Executa cinco medições com o mesmo binário e os vetores b já existentes."""
import csv
from pathlib import Path
import subprocess
import sys

binario = str(Path(sys.argv[1] if len(sys.argv) > 1 else 'build/trabalho').resolve())
with open('results/medicoes.csv', 'w') as arquivo:
    saida = csv.writer(arquivo)
    saida.writerow(['execucao', 'matriz', 'metodo', 'segundos'])
    for repeticao in range(1, 6):
        subprocess.run([binario], check=True)
        for resumo in sorted(Path('results').glob('*/*/summary.txt')):
            campos = dict(linha.split(': ', 1) for linha in resumo.read_text().splitlines() if ': ' in linha)
            saida.writerow([repeticao, resumo.parent.parent.name, resumo.parent.name,
                            campos['Tempo do método (segundos)']])
        arquivo.flush()
        print(f'Medição {repeticao}/5 concluída.', flush=True)
